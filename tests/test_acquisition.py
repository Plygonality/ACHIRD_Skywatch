"""Downloads and archive searches with fake sessions/services; no network."""

from __future__ import annotations

import hashlib
import io
import json
import os
import stat
import tarfile

import numpy as np
import pandas as pd
import pytest
from astropy.table import Table

import achird.acquisition.downloader as dl
from achird.acquisition import download, mast_products, mast_search, obscore_search, verify_download
from achird.acquisition.derived import cutout
from achird.adapters.base import classify_kind, open_dataset
from achird.cli import main as cli_main
from achird.core.errors import ArchiveError, IntegrityError, InvalidDataError


class Resp:
    def __init__(self, code, body=b"", headers=None):
        self.status_code, self.body, self.headers = code, body, headers or {}

    def iter_content(self, chunk_size):
        for i in range(0, len(self.body), chunk_size):
            yield self.body[i : i + chunk_size]


class Session:
    def __init__(self, body, drop_after=None, status=200):
        self.body, self.drop_after, self.status, self.calls = body, drop_after, status, []

    def get(self, url, headers=None, **kw):
        self.calls.append((url, dict(headers or {})))
        if self.status != 200:
            return Resp(self.status)
        rng = (headers or {}).get("Range")
        if rng:
            return Resp(206, self.body[int(rng.split("=")[1].rstrip("-")) :])
        if self.drop_after:
            part, self.drop_after = self.body[: self.drop_after], None

            class Broken(Resp):
                def iter_content(self, chunk_size):
                    yield part
                    raise ConnectionError("connection reset")

            return Broken(200)
        return Resp(200, self.body)


@pytest.fixture(autouse=True)
def no_sleep(monkeypatch):
    monkeypatch.setattr(dl.time, "sleep", lambda s: None)


@pytest.fixture
def fits_bytes(small_fits):
    return small_fits.read_bytes()


URL = "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:TEST/x.fits"


def test_resume_checksum_readonly_sidecar(tmp_path, fits_bytes):
    sha = hashlib.sha256(fits_bytes).hexdigest()
    rec = download(
        URL,
        tmp_path,
        archive="MAST",
        archive_id="mast:TEST/x.fits",
        filename="x.fits",
        expected_size=len(fits_bytes),
        expected_checksum=sha,
        session=Session(fits_bytes, drop_after=5000),
    )
    assert rec.resumed and rec.checksum_verified and rec.format == "FITS"
    assert not os.stat(rec.path).st_mode & stat.S_IWUSR
    assert verify_download(rec.path)["status"] == "VERIFIED"
    assert (tmp_path / "manifest.jsonl").read_text().count("\n") == 1
    again = download(URL, tmp_path, archive="MAST", filename="x.fits", session=Session(b""))
    assert again.sha256 == sha  # verified existing file is reused, not re-downloaded


def test_checksum_mismatch_removes_file(tmp_path, fits_bytes):
    with pytest.raises(IntegrityError):
        download(
            URL,
            tmp_path,
            archive="MAST",
            filename="x.fits",
            expected_checksum="0" * 64,
            session=Session(fits_bytes),
        )
    assert not (tmp_path / "x.fits").exists()


@pytest.mark.parametrize(
    "url", ["http://mast.stsci.edu/a.fits", "https://example.org/a.fits", "https://mast.stsci.edu/a.exe"]
)
def test_refused_urls(tmp_path, url, fits_bytes):
    with pytest.raises(ArchiveError):
        download(url, tmp_path, archive="MAST", session=Session(fits_bytes))


def test_html_error_page_rejected(tmp_path):
    with pytest.raises(IntegrityError):
        download(
            URL,
            tmp_path,
            archive="MAST",
            filename="y.fits",
            session=Session(b"<!DOCTYPE html><html>Sign in</html>"),
        )


def test_access_denied_is_reported_not_bypassed(tmp_path, fits_bytes):
    s = Session(fits_bytes, status=403)
    with pytest.raises(ArchiveError, match="does not bypass"):
        download(URL, tmp_path, archive="MAST", filename="z.fits", session=s)
    assert len(s.calls) == 1


def test_token_only_sent_to_its_host(tmp_path, fits_bytes, monkeypatch):
    monkeypatch.setenv("MAST_API_TOKEN", "secret-value")
    s = Session(fits_bytes)
    rec = download(URL + "&token=leak", tmp_path, archive="MAST", filename="t.fits", session=s)
    assert s.calls[0][1]["Authorization"] == "Bearer secret-value"
    side = (tmp_path / "t.fits.achird.json").read_text()
    assert "secret-value" not in side and "leak" not in side and "token" not in rec.url


def test_redirect_to_unknown_host_refused(tmp_path, fits_bytes):
    class Redirect(Session):
        def get(self, url, headers=None, **kw):
            return Resp(302, headers={"Location": "https://example.org/a.fits"})

    with pytest.raises(ArchiveError):
        download(URL, tmp_path, archive="MAST", filename="r.fits", session=Redirect(fits_bytes))


class Hops(Session):
    """Answers the first request with a redirect."""

    def __init__(self, body, location):
        super().__init__(body)
        self.location = location

    def get(self, url, headers=None, **kw):
        if not self.calls:
            self.calls.append((url, dict(headers or {})))
            return Resp(302, headers={"Location": self.location})
        return super().get(url, headers, **kw)


LTA = "https://webdav.grid.example.org:2881/disk/a.tar"


def test_bearer_token_stays_on_its_host_and_out_of_the_records(tmp_path, fits_bytes, monkeypatch):
    monkeypatch.setenv("MAST_API_TOKEN", "from-environment")
    s = Hops(fits_bytes, "https://archive.eso.org/x.fits")
    download(URL, tmp_path, archive="MAST", filename="b.fits", session=s, bearer_token="per-request")
    assert s.calls[0][1]["Authorization"] == "Bearer per-request"  # takes precedence over the environment
    assert "Authorization" not in s.calls[1][1]
    assert not any("per-request" in p.read_text(errors="ignore") for p in tmp_path.glob("*.json*"))


def test_relative_redirect_keeps_the_token(tmp_path, fits_bytes):
    s = Hops(fits_bytes, "/elsewhere/x.fits")
    download(URL, tmp_path, archive="MAST", filename="c.fits", session=s, bearer_token="t")
    assert (
        s.calls[1][0] == "https://mast.stsci.edu/elsewhere/x.fits"
        and s.calls[1][1]["Authorization"] == "Bearer t"
    )


@pytest.mark.parametrize(
    ("allow", "ok"),
    [
        ({".example.org"}, True),
        ({"webdav.grid.example.org"}, True),
        ({"example.org"}, False),
        ({".ample.org"}, False),
        (None, False),
    ],
)
def test_allowing_a_domain(allow, ok):
    if ok:
        assert dl.check_url(LTA, allow) == "webdav.grid.example.org"
    else:
        with pytest.raises(ArchiveError):
            dl.check_url(LTA, allow)


def test_tar_files_need_permission(tmp_path):
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w") as t:
        t.addfile(tarfile.TarInfo("SB000.MS/table.dat"), io.BytesIO())
    body = buf.getvalue()
    kw = {"archive": "LTA", "allow_host": {".example.org"}}
    assert (
        download(LTA, tmp_path / "a", session=Session(body), allowed_formats=("TAR",), **kw).format == "TAR"
    )
    with pytest.raises(IntegrityError):
        download(LTA, tmp_path / "b", session=Session(body), **kw)


def test_macaroon_in_a_url_is_not_recorded(tmp_path, fits_bytes):
    rec = download(
        URL + "&macaroon=secret", tmp_path, archive="MAST", filename="m.fits", session=Session(fits_bytes)
    )
    assert "secret" not in rec.url and "secret" not in (tmp_path / "m.fits.achird.json").read_text()


class FakeObservations:
    @staticmethod
    def query_criteria(**kw):
        FakeObservations.last = kw
        return Table(
            {
                "obsid": ["1", "2"],
                "obs_collection": ["JWST", "HST"],
                "instrument_name": ["NIRCAM", "WFC3"],
                "s_ra": [150.0, 150.0],
                "s_dec": [2.0, 2.0],
                "dataRights": ["PUBLIC", "EXCLUSIVE_ACCESS"],
                "calib_level": [3, 3],
                "dataproduct_type": ["image", "image"],
            }
        )

    @staticmethod
    def get_product_list(obsids):
        return Table(
            {
                "obsID": obsids,
                "productFilename": [f"p{o}_cal.fits" for o in obsids],
                "dataURI": [f"mast:JWST/product/p{o}_cal.fits" for o in obsids],
                "productSubGroupDescription": ["CAL"] * len(obsids),
                "size": [100] * len(obsids),
                "dataRights": ["PUBLIC"] * len(obsids),
                "productType": ["SCIENCE"] * len(obsids),
            }
        )

    @staticmethod
    def filter_products(products, **kw):
        return products


def test_mast_search_and_products():
    df = mast_search(150.0, 2.0, 1.0, missions=("jwst", "hst"), observations=FakeObservations)
    assert FakeObservations.last["obs_collection"] == ["JWST", "HST"]
    assert list(df["public"]) == [True, False]
    prods = mast_products(["1"], observations=FakeObservations)
    assert prods["download_url"].iloc[0].startswith("https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:")


def test_obscore_query_is_parameterised():
    class FakeTAP:
        def search(self, query, maxrec):
            self.query = query
            return Table(
                {
                    "obs_id": ["a"],
                    "s_ra": [1.0],
                    "s_dec": [2.0],
                    "access_url": ["https://archive.eso.org/x"],
                    "access_format": ["application/fits"],
                    "dataproduct_type": ["spectrum"],
                }
            )

    tap = FakeTAP()
    df = obscore_search("eso", 10.0, -20.0, 0.1, dataproduct_type="spectrum", tap_service=tap)
    assert "CIRCLE('ICRS', 10.0, -20.0, 0.1)" in tap.query and "dataproduct_type = 'spectrum'" in tap.query
    assert isinstance(df, pd.DataFrame) and not df["needs_datalink"].iloc[0]
    with pytest.raises(ArchiveError):
        obscore_search("eso", 10.0, -20.0, 0.1, dataproduct_type="x'; DROP", tap_service=tap)


def test_records_with_the_old_name_still_count(tmp_path, fits_bytes):
    """Files downloaded before the software was renamed have a record called .astron.json."""
    s = Session(fits_bytes)
    rec = download(URL, tmp_path, archive="MAST", filename="o.fits", session=s)
    data = json.loads((tmp_path / "o.fits.achird.json").read_text())
    data["astron_version"] = data.pop("achird_version")
    (tmp_path / "o.fits.achird.json").unlink()
    (tmp_path / "o.fits.astron.json").write_text(json.dumps(data))
    assert verify_download(tmp_path / "o.fits")["status"] == "VERIFIED"
    again = download(URL, tmp_path, archive="MAST", filename="o.fits", session=s)
    assert len(s.calls) == 1 and again.sha256 == rec.sha256 and again.achird_version == rec.achird_version


# ---------------------------------------------------------------- redirects, folders and derived files

BUCKET = "https://stpubdata.s3.us-east-1.amazonaws.com/tess/public/x_lc.fits"


class Redirect(Session):
    """MAST answers with a redirect to where the file is."""

    def __init__(self, body, target):
        super().__init__(body)
        self.target = target

    def get(self, url, headers=None, **kw):
        if "mast.stsci.edu" in url:
            self.calls.append((url, dict(headers or {})))
            return Resp(307, headers={"Location": self.target})
        return super().get(url, headers, **kw)


def test_mast_may_redirect_to_its_public_bucket(tmp_path, fits_bytes, monkeypatch):
    monkeypatch.setenv("MAST_API_TOKEN", "secret")
    s = Redirect(fits_bytes, BUCKET)
    rec = download(
        "https://mast.stsci.edu/api/v0.1/Download/file?uri=x",
        tmp_path,
        archive="MAST",
        filename="l.fits",
        session=s,
    )
    assert rec.served_by == "stpubdata.s3.us-east-1.amazonaws.com"
    assert "Authorization" in s.calls[0][1] and "Authorization" not in s.calls[1][1]
    assert verify_download(tmp_path / "l.fits")["status"] == "VERIFIED"


@pytest.mark.parametrize(
    "target",
    [
        BUCKET.replace("https", "http"),
        BUCKET.replace("stpubdata", "evil"),
        BUCKET.replace("stpubdata", "stpubdata.evil"),
        "https://s3.us-east-1.amazonaws.com/evil/x.fits",
    ],
)
def test_other_buckets_are_refused(tmp_path, fits_bytes, target):
    with pytest.raises(ArchiveError):
        download(
            "https://mast.stsci.edu/f",
            tmp_path,
            archive="MAST",
            filename="l.fits",
            session=Redirect(fits_bytes, target),
        )
    assert not (tmp_path / "l.fits").exists()


@pytest.fixture
def folder(tmp_path, fits_bytes):
    for name in ("a.fits", "sub/b.fits"):
        target = tmp_path / name
        download(URL, target.parent, archive="MAST", filename=target.name, session=Session(fits_bytes))
    (tmp_path / "notes.txt").write_text("no record")
    return tmp_path


def test_verify_a_folder(folder, capsys):
    assert cli_main(["verify", str(folder)]) == 0
    reports = json.loads(capsys.readouterr().out)
    assert [r["status"] for r in reports] == ["VERIFIED", "VERIFIED"]
    (folder / "a.fits").chmod(0o644)
    (folder / "a.fits").write_bytes(b"changed")
    (folder / "sub" / "b.fits").chmod(0o644)  # Windows does not delete a read-only file
    (folder / "sub" / "b.fits").unlink()
    assert cli_main(["verify", str(folder)]) == 1
    captured = capsys.readouterr()
    assert [r["status"] for r in json.loads(captured.out)] == ["MODIFIED_SINCE_DOWNLOAD", "FILE_MISSING"]
    assert "0 of 2 files verified" in captured.err


def test_verify_an_empty_folder_is_no_success(tmp_path, capsys):
    assert cli_main(["verify", str(tmp_path)]) == 1
    assert json.loads(capsys.readouterr().out)[0]["status"] == "NO_ACQUISITION_RECORD"


def test_a_cutout_keeps_the_record_of_its_parent(folder, capsys):
    out = folder / "cut.fits"
    args = ["cutout", str(folder / "a.fits"), "--out", str(out), "--x", "80", "--y", "70", "--size", "64"]
    assert cli_main(args) == 0
    report = json.loads(capsys.readouterr().out)
    assert report["status"] == "VERIFIED_DERIVED"
    parent = verify_download(folder / "a.fits")
    assert report["derived_from"][0]["sha256"] == parent["sha256"]
    whole, part = open_dataset(folder / "a.fits"), open_dataset(out)
    assert part.shape == (64, 64)
    np.testing.assert_array_equal(part.science, whole.science[38:102, 48:112])
    np.testing.assert_allclose(part.pixel_to_world(0, 0), whole.pixel_to_world(48, 38))
    # and a cutout of the cutout still leads back to the download
    again = cutout(out, folder / "again.fits", 30, 30, 20)
    assert verify_download(again)["status"] == "VERIFIED_DERIVED"
    assert verify_download(again)["derived_from"][0]["derived_from"][0]["sha256"] == parent["sha256"]


def test_what_a_derived_file_counts_as(folder):
    verified = {
        "derived_from": [{"file": "a", "sha256": "1", "verified": True}],
        "archive": "MAST",
        "operation": "cut",
    }
    kind, note = classify_kind(verified, observatory="HST")
    assert kind == "OBSERVATION" and "Derived product" in note and "Not an archive product" in note
    verified["derived_from"][0]["verified"] = False
    kind, note = classify_kind(verified, observatory="HST")
    assert kind == "UNVERIFIED" and "Derived product" in note
    assert "Derived" not in classify_kind(None, observatory="HST")[1]


def test_a_cutout_of_an_unknown_file_stays_unverified(tmp_path, small_fits):
    out = cutout(small_fits, tmp_path / "c.fits", 50, 50, 30)
    assert verify_download(out)["status"] == "DERIVED_FROM_UNVERIFIED"
    with pytest.raises(InvalidDataError):
        cutout(small_fits, tmp_path / "c.fits", 5000, 50, 30)
    with pytest.raises(InvalidDataError):
        cutout(out, out, 5, 5, 3)

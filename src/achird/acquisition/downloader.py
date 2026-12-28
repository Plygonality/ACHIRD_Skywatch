"""Safe, resumable, verified archive downloads.

Safety rules (from the ACHIRD security policy):

* HTTPS only, and only to hosts in :data:`ARCHIVE_HOSTS` unless the caller
  explicitly passes ``allow_host``. Redirects are followed only to allowed hosts.
* Credentials come from environment variables (e.g. ``MAST_API_TOKEN``) and
  are sent only to the host they belong to. They are never written to disk,
  logs or sidecars. ACHIRD never bypasses access controls: a 401/403 is
  reported, not retried with other means.
* Downloads go to ``<file>.part`` and are resumed with HTTP ``Range`` when the
  server supports it. The finished file is checked against the expected size
  and checksum (when the archive provides one) and against its format's magic
  bytes (FITS, ASDF, gzip, VOTable/XML, CSV/text). Executable or script
  extensions are refused. Nothing downloaded is ever executed.
* The final file is made read-only, and an acquisition sidecar
  ``<file>.achird.json`` (URL, archive, product ID, SHA-256, size, UTC time,
  ACHIRD version) is written next to it. The adapters use that sidecar,
  together with the matching checksum, to mark data as ``OBSERVATION``.
* Every download is appended to ``manifest.jsonl`` in the download root.
"""

from __future__ import annotations

import hashlib
import json
import logging
import os
import stat
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any
from urllib.parse import urljoin, urlparse

from achird.core.errors import ArchiveError, IntegrityError
from achird.core.provenance import OLD_SIDECAR_SUFFIX, SIDECAR_SUFFIX, sidecar_path, utc_now
from achird.version import __version__

logger = logging.getLogger(__name__)

ARCHIVE_HOSTS = frozenset(
    {
        "mast.stsci.edu",
        "archive.stsci.edu",
        "stpubdata-jwst.stsci.edu",
        # the public bucket of the STScI, to which MAST redirects (not all of Amazon S3)
        "stpubdata.s3.us-east-1.amazonaws.com",
        "stpubdata.s3.amazonaws.com",
        "archive.eso.org",
        "dataportal.eso.org",
        "almascience.org",
        "almascience.eso.org",
        "almascience.nrao.edu",
        "almascience.nao.ac.jp",
        "irsa.ipac.caltech.edu",
        "heasarc.gsfc.nasa.gov",
        "ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca",
        "www.cadc-ccda.hia-iha.nrc-cnrc.gc.ca",
        "eas.esac.esa.int",
        "easidr.esac.esa.int",
        "archives.esac.esa.int",
        "data.lsst.cloud",
    }
)
TOKEN_ENV = {  # host -> environment variable holding a bearer token
    "mast.stsci.edu": "MAST_API_TOKEN",
    "data.lsst.cloud": "RUBIN_RSP_TOKEN",
}
FORBIDDEN_SUFFIXES = {
    ".exe",
    ".bat",
    ".cmd",
    ".com",
    ".ps1",
    ".sh",
    ".py",
    ".pyc",
    ".js",
    ".jar",
    ".msi",
    ".dll",
    ".so",
    ".dylib",
    ".app",
    ".vbs",
    ".scr",
    ".pkg",
    ".deb",
    ".rpm",
}
MAGIC = {
    "FITS": b"SIMPLE  =",
    "ASDF": b"#ASDF",
    "GZIP": b"\x1f\x8b",
}


@dataclass
class DownloadRecord:
    url: str
    path: str
    archive: str
    archive_id: str | None
    sha256: str
    nbytes: int
    format: str
    utc: str
    resumed: bool
    achird_version: str = __version__
    expected_checksum: str | None = None
    checksum_verified: bool = False
    access_rights: str | None = None
    query: dict | None = None
    served_by: str | None = None  # the host after redirects


def check_url(url: str, allow_host: set[str] | None = None) -> str:
    u = urlparse(url)
    if u.scheme != "https":
        raise ArchiveError(f"Refusing non-HTTPS URL: {url}")
    host = (u.hostname or "").lower()
    # An allow_host entry that starts with a dot allows every host below that domain.
    extra = allow_host or set()
    allowed = (
        host in ARCHIVE_HOSTS or host in extra or any(h.startswith(".") and host.endswith(h) for h in extra)
    )
    if not allowed:
        raise ArchiveError(
            f"Host {host!r} is not a known archive host. Pass allow_host={{'{host}'}} "
            "deliberately if you trust it."
        )
    return host


def safe_filename(name: str) -> str:
    base = os.path.basename(name.replace("\\", "/")).strip()
    if not base or base in (".", ".."):
        raise ArchiveError(f"Unsafe file name {name!r}.")
    lowered = base.lower()
    for suffix in FORBIDDEN_SUFFIXES:
        if lowered.endswith(suffix) or lowered.endswith(suffix + ".gz"):
            raise ArchiveError(f"Refusing to download a file with executable/script extension: {base}")
    return base


def sniff_format(path: Path) -> str:
    with open(path, "rb") as fh:
        head = fh.read(2880)
    for name, magic in MAGIC.items():
        if head.startswith(magic):
            return name
    text = head.lstrip()
    if text.startswith(b"<?xml") or text.startswith(b"<VOTABLE"):
        return "XML"
    if text.startswith(b"<!DOCTYPE html") or text.lower().startswith(b"<html"):
        return "HTML"
    if text.startswith(b"PK\x03\x04"):
        return "ZIP"
    if head[257:262] == b"ustar":
        return "TAR"
    if text.startswith(b"\x89HDF"):
        return "HDF5"
    try:
        head.decode("utf-8")
        return "TEXT"
    except UnicodeDecodeError:
        return "UNKNOWN"


def _session():
    try:
        import requests
    except ImportError as exc:
        from achird.core.errors import OptionalDependencyError

        raise OptionalDependencyError("requests", "archives", "downloading archive files") from exc
    s = requests.Session()
    s.headers["User-Agent"] = f"ACHIRD/{__version__} (astronomical research software)"
    return s


def download(
    url: str,
    dest_dir: str | Path,
    *,
    archive: str,
    archive_id: str | None = None,
    filename: str | None = None,
    expected_size: int | None = None,
    expected_checksum: str | None = None,
    checksum_algorithm: str = "sha256",
    allow_host: set[str] | None = None,
    allowed_formats: tuple[str, ...] = ("FITS", "ASDF", "GZIP", "XML", "TEXT", "HDF5"),
    session=None,
    resume: bool = True,
    timeout: float = 60.0,
    retries: int = 3,
    access_rights: str | None = None,
    query: dict | None = None,
    overwrite: bool = False,
    bearer_token: str | None = None,
) -> DownloadRecord:
    """Download one file and verify it. See the module docstring for the safety rules.

    ``bearer_token`` is for archives that issue a credential per request, such as the LOFAR archive's
    macaroons. It takes precedence over :data:`TOKEN_ENV`, is sent only to the host in ``url`` (never to
    a redirect target on another host), and is not logged or recorded.
    """
    host = check_url(url, allow_host)
    dest_dir = Path(dest_dir)
    dest_dir.mkdir(parents=True, exist_ok=True)
    name = safe_filename(filename or Path(urlparse(url).path).name)
    final = dest_dir / name
    if final.exists() and not overwrite:
        return _earlier_download(final)
    part = final.with_name(final.name + ".part")
    token = bearer_token or (os.environ.get(TOKEN_ENV[host]) if host in TOKEN_ENV else None)
    resumed, served_by = _fetch_with_retries(
        session or _session(), url, part, token, allow_host, resume=resume, timeout=timeout, retries=retries
    )
    sha, size = _hash(part)
    if expected_size is not None and size != int(expected_size):
        raise IntegrityError(
            f"{name}: size {size} != expected {expected_size}. Partial file kept as {part.name} for resume."
        )
    if expected_checksum:
        _check_checksum(part, name, expected_checksum, checksum_algorithm)
    fmt = _check_format(part, name, allowed_formats)
    os.replace(part, final)
    os.chmod(final, stat.S_IRUSR | stat.S_IRGRP | stat.S_IROTH)  # raw data is read-only
    rec = DownloadRecord(
        url=_redact(url),
        path=str(final.resolve()),
        archive=archive,
        archive_id=archive_id,
        sha256=sha,
        nbytes=size,
        format=fmt,
        utc=utc_now(),
        resumed=resumed,
        expected_checksum=expected_checksum,
        checksum_verified=bool(expected_checksum),
        access_rights=access_rights,
        query=query,
        served_by=served_by,
    )
    data = asdict(rec)
    final.with_name(final.name + SIDECAR_SUFFIX).write_text(json.dumps(data, indent=2))
    with open(dest_dir / "manifest.jsonl", "a", encoding="utf-8") as fh:
        fh.write(json.dumps(data) + "\n")
    logger.info("Downloaded %s (%d bytes, sha256 %s…)", final.name, size, sha[:12])
    return rec


def _earlier_download(final: Path) -> DownloadRecord:
    """The record of a file that was downloaded before and has not changed since."""
    sidecar = sidecar_path(final)
    if sidecar.exists():
        rec = json.loads(sidecar.read_text())
        # name of the field before the software was renamed
        rec.setdefault("achird_version", rec.get("astron_version"))
        sha, _ = _hash(final)
        if sha == rec.get("sha256"):
            logger.info("Already downloaded and verified: %s", final)
            return DownloadRecord(**{k: rec.get(k) for k in DownloadRecord.__dataclass_fields__})
    raise ArchiveError(
        f"{final} exists without a matching acquisition record; remove it or pass overwrite=True."
    )


def _fetch_with_retries(
    session, url: str, part: Path, token: str | None, allow_host, *, resume: bool, timeout, retries: int
) -> tuple[bool, str]:
    """Download into ``part``. Returns whether any attempt continued a partial file, and the host."""
    resumed = False
    attempt = 0
    while True:
        attempt += 1
        start = part.stat().st_size if (resume and part.exists()) else 0
        headers = {"Authorization": f"Bearer {token}"} if token else {}
        if start:
            headers["Range"] = f"bytes={start}-"
        try:
            resp, served_by = _get(session, url, headers, allow_host, timeout)
            _check_status(resp.status_code, url)
            if resp.status_code == 416:  # range not satisfiable: .part already complete
                return resumed, served_by
            mode = "ab" if (start and resp.status_code == 206) else "wb"
            resumed = resumed or mode == "ab"
            with open(part, mode) as fh:
                for chunk in resp.iter_content(chunk_size=1 << 20):
                    if chunk:
                        fh.write(chunk)
            return resumed, served_by
        except ArchiveError:
            raise
        except Exception as exc:  # noqa: BLE001 - network errors are retried with back-off
            if attempt > retries:
                raise ArchiveError(f"Download failed after {retries} retries: {exc}") from exc
            wait = 2**attempt
            logger.warning("Download error (%s); retrying in %ss (partial data kept for resume).", exc, wait)
            time.sleep(wait)


def _get(session, url: str, headers: dict[str, str], allow_host, timeout):
    """GET that follows redirects to allowed hosts only. Returns the answer and the host that gave it."""
    host = served_by = check_url(url, allow_host)
    resp = session.get(url, headers=headers, stream=True, timeout=timeout, allow_redirects=False)
    hops = 0
    while getattr(resp, "status_code", 200) in (301, 302, 303, 307, 308) and hops < 5:
        loc = urljoin(url, resp.headers.get("Location", ""))
        served_by = check_url(loc, allow_host)
        if served_by != host:
            headers.pop("Authorization", None)  # never forward a token to another host
        resp = session.get(loc, headers=headers, stream=True, timeout=timeout, allow_redirects=False)
        hops += 1
    return resp, served_by


def _check_status(code: int, url: str) -> None:
    if code in (401, 403):
        env = TOKEN_ENV.get((urlparse(url).hostname or "").lower())
        raise ArchiveError(
            f"Access denied ({code}) for {url}. The product may be proprietary; "
            f"set {env or 'the archive token'} if you are entitled to it. ACHIRD does not "
            "bypass access controls."
        )
    if code == 404:
        raise ArchiveError(f"Not found (404): {url}")
    if code not in (200, 206, 416):
        raise ArchiveError(f"HTTP {code} for {url}")


def _check_checksum(part: Path, name: str, expected: str, algorithm: str) -> None:
    algo = hashlib.new(algorithm)
    with open(part, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            algo.update(block)
    if algo.hexdigest().lower() != expected.lower():
        part.unlink()
        raise IntegrityError(f"{name}: {algorithm} mismatch; corrupted download removed.")


def _check_format(part: Path, name: str, allowed_formats: tuple[str, ...]) -> str:
    fmt = sniff_format(part)
    if fmt not in allowed_formats:
        part.unlink()
        raise IntegrityError(
            f"{name}: content looks like {fmt}, not one of {allowed_formats} "
            "(an HTML error page or login form is a common cause). File removed."
        )
    return fmt


def _hash(path: Path) -> tuple[str, int]:
    h = hashlib.sha256()
    n = 0
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
            n += len(block)
    return h.hexdigest(), n


def _redact(url: str) -> str:
    """Drop query parameters that look like credentials before recording a URL."""
    from urllib.parse import parse_qsl, urlencode, urlunparse

    u = urlparse(url)
    q = [
        (k, v)
        for k, v in parse_qsl(u.query)
        if not any(s in k.lower() for s in ("token", "key", "secret", "password", "auth", "macaroon"))
    ]
    return urlunparse(u._replace(query=urlencode(q)))


def verify_download(path: str | Path) -> dict[str, Any]:
    """Re-check a downloaded file against its acquisition sidecar."""
    path = Path(path)
    side = sidecar_path(path)
    if not path.is_file():
        return {"file": str(path), "status": "FILE_MISSING"}
    if not side.exists():
        return {"file": str(path), "status": "NO_ACQUISITION_RECORD"}
    rec = json.loads(side.read_text())
    sha, size = _hash(path)
    ok = sha == rec.get("sha256") and size == rec.get("nbytes")
    return {
        "file": str(path),
        "status": _status(rec) if ok else "MODIFIED_SINCE_DOWNLOAD",
        "archive": rec.get("archive"),
        "archive_id": rec.get("archive_id"),
        "sha256": sha,
        "recorded_sha256": rec.get("sha256"),
        **(
            {"operation": rec["operation"], "derived_from": rec["derived_from"]}
            if "derived_from" in rec
            else {}
        ),
    }


def _status(record: dict) -> str:
    """The status of a file that has not changed since its record was written."""
    parents = record.get("derived_from")
    if parents is None:
        return "VERIFIED"
    return "VERIFIED_DERIVED" if all(p.get("verified") for p in parents) else "DERIVED_FROM_UNVERIFIED"


def verify_directory(folder: str | Path) -> list[dict[str, Any]]:
    """Re-check every file in a folder, and the folders in it, that has an acquisition record.

    A record whose file is gone counts as ``FILE_MISSING``. Files without a record are left out.
    """
    folder = Path(folder)
    files = {
        side.with_name(side.name.removesuffix(suffix))
        for suffix in (SIDECAR_SUFFIX, OLD_SIDECAR_SUFFIX)
        for side in folder.rglob("*" + suffix)
    }
    return [
        verify_download(f) if f.is_file() else {"file": str(f), "status": "FILE_MISSING"}
        for f in sorted(files)
    ]

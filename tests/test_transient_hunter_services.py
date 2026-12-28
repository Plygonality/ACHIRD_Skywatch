"""Achird Transient Hunter: archive, known objects and command line, with fake services; no network."""

from __future__ import annotations

import importlib
import io
import json
import logging
import os
import re
import sys
import threading
import types
import webbrowser
import zipfile

import numpy as np
import pytest
from astropy.table import Table

from achird.core.services import Services

pytest.importorskip("pyarrow", reason="needs the transient-hunter extra")
requests = pytest.importorskip("requests", reason="needs the transient-hunter extra")

archive, catalog, cli, config, cycle, detect, known, report = (
    importlib.import_module(f"achird.transient_hunter.{name}")
    for name in ("archive", "catalog", "cli", "config", "cycle", "detect", "known", "report")
)
Store = importlib.import_module("achird.transient_hunter.store").Store

NOW = 1.9e9
T1_02 = 150.162047, 2.117035


@pytest.fixture(autouse=True)
def clock(monkeypatch):
    """A fixed time. Returns the list of the waits that the code asked for."""
    waits = []
    monkeypatch.setattr("time.time", lambda: NOW)
    monkeypatch.setattr("time.sleep", waits.append)
    return waits


def module(monkeypatch, name, **attributes):
    m = types.ModuleType(name)
    vars(m).update(attributes)
    monkeypatch.setitem(sys.modules, name, m)


def set_age(path, hours):
    os.utime(path, (NOW - hours * 3600,) * 2)


# ---------------------------------------------------------------- archive


def exposure(i, **changes):
    row = {
        "fileSetName": f"r{i:019d}_0001_wfi{i % 18 + 1:02d}_f062",
        "program": 1049,
        "detector": f"wfi{i % 18 + 1:02d}",
        "exposure_type": "WFI_IMAGE",
        "exposure_start_time": "2026-10-24T09:29:58.1100000",
    }
    return {**row, **changes}


@pytest.fixture
def missions(monkeypatch):
    """A stand-in for astroquery's MastMissions. ``answers`` maps (programme, detector) to a result, or to a
    list of errors that come first."""

    class Missions:
        answers, queries, requests, files = {}, [], [], {}

        def __init__(self, mission):
            assert mission == "roman_wfi"
            self._session = types.SimpleNamespace(request=lambda *a, **k: self.requests.append(k))

        def query_criteria(self, **k):
            self.queries.append(k)
            answer = self.answers.get((k.get("program"), k.get("detector")), [])
            if answer and isinstance(answer[0], Exception):
                raise answer.pop(0)
            return answer

        def download_file(self, name, local_path, **k):
            if name not in self.files:
                return "ERROR", "404", None
            with open(local_path, "wb") as f:
                f.write(self.files[name])
            return "COMPLETE", None, None

        def get_product(self, name):
            return f"image {name}"

    module(monkeypatch, "astroquery.mast", MastMissions=Missions)
    return Missions


def test_archive_search_by_programme(missions):
    missions.answers = {(1, None): [exposure(1), exposure(2)], (2, None): [exposure(2), exposure(3)]}
    rows = archive.Mast().exposures([1, 2])
    assert [r["name"] for r in rows] == [exposure(i)["fileSetName"] for i in (1, 2, 3)]
    assert rows[0] == {
        "name": exposure(1)["fileSetName"],
        "program": 1049,
        "detector": "WFI02",
        "filter": "F062",
        "mjd": pytest.approx(61337.395811),
    }
    assert len(missions.queries) == 2
    assert missions.queries[0] == {
        "product_type": "l2",
        "program": 1,
        "select_cols": archive.COLS,
        "limit": archive.ROW_CAP,
    }


class BigArchive:
    """Answers like MAST: sorted by programme, and cut off at the row cap without a warning."""

    def __init__(self, rows):
        self.rows, self.queries = rows, []

    def query_criteria(self, *, limit, select_cols, product_type, **criteria):
        self.queries.append(criteria)
        rows = sorted(self.rows, key=lambda r: r["program"])
        wanted = str(criteria.get("program", ">=0"))
        number = int(wanted.lstrip(">="))
        test = {">=": int.__ge__, ">": int.__gt__, "": int.__eq__}[wanted.rstrip("0123456789")]
        rows = [r for r in rows if test(r["program"], number)]
        for key in ("detector", "optical_element"):
            rows = [r for r in rows if criteria.get(key, r[key]) == r[key]]
        return Table(rows=rows[:limit]) if rows else None


def _row(n, program, detector="WFI03", name="F062"):
    row = {"fileSetName": f"r{n:019d}_0001_{detector.lower()}_{name.lower()}", "program": program}
    return row | {
        "detector": detector, "optical_element": name, "exposure_type": "WFI_IMAGE",
        "exposure_start_time": 61337.5,
    }  # fmt: skip


@pytest.mark.parametrize("programs", [[1, 2, 3, 4], []])
def test_large_searches_are_complete(missions, monkeypatch, caplog, programs):
    """A search without programmes stopped at the row cap of every detector, so programmes were missing."""
    monkeypatch.setattr(archive, "ROW_CAP", 4)
    counts = {1: 3, 2: 3, 3: 6, 4: 2}  # programme 3 does not fit in one answer
    rows = [
        _row(100 * program + i, program, name=("F062", "F158")[i % 2])
        for program, n in counts.items()
        for i in range(n)
    ]
    mast = archive.Mast()
    mast.m = BigArchive(rows)
    assert {e["name"] for e in mast.exposures(programs)} == {r["fileSetName"] for r in rows}
    assert not caplog.records
    assert {q.get("detector") for q in mast.m.queries} >= {f"WFI{d:02d}" for d in range(1, 19)}


def test_a_search_that_stays_too_large_is_reported(missions, monkeypatch, caplog):
    monkeypatch.setattr(archive, "ROW_CAP", 3)
    mast = archive.Mast()
    mast.m = BigArchive([_row(i, 1) for i in range(5)])
    assert len(mast.exposures([1])) == 3
    assert "programme 1 WFI03 F062 hit the 3 row cap: results incomplete" in caplog.text


def test_archive_search_is_repeated_twice(missions, clock, caplog):
    missions.answers = {(1, None): [TimeoutError(), ValueError(), exposure(1)]}
    assert len(archive.Mast().exposures([1])) == 1 and clock == [15, 30]
    assert "MAST query failed (TimeoutError), retrying" in caplog.text
    missions.answers = {(1, None): [TimeoutError(), TimeoutError(), TimeoutError("still down"), exposure(1)]}
    with pytest.raises(TimeoutError, match="still down"):
        archive.Mast().exposures([1])


def test_archive_requests_have_a_timeout(missions):
    session = archive.Mast(timeout=7).m._session
    session.request("GET", "url")
    session.request("GET", "url", timeout=None)
    session.request("GET", "url", timeout=3)
    assert missions.requests == [{"timeout": 7}, {"timeout": 7}, {"timeout": 3}]


def test_archive_files(missions, tmp_path):
    missions.files = {"a_cat.parquet": b"data", "empty_cat.parquet": b""}
    mast = archive.Mast()
    f = tmp_path / "f.parquet"
    assert mast.fetch("a", f) is True and f.read_bytes() == b"data"
    assert mast.fetch("empty", f) is False and mast.fetch("absent", f) is False
    assert mast.image("a") == "image a_cal.asdf"


@pytest.mark.parametrize(
    "changes",
    [
        {"exposure_type": "WFI_GRISM"},
        {"exposure_start_time": "not a date"},
        {"exposure_start_time": "nan"},
        {"fileSetName": "r0000000000000000001_0001_wfi01_grism"},
    ],
)
def test_archive_rows_that_are_left_out(changes):
    assert archive.parse_row(exposure(1)) and archive.parse_row(exposure(1, **changes)) is None


@pytest.mark.parametrize(
    "value", [61337.5, "61337.5", 2461338.0, "2026-10-24 12:00:00Z", "2026-10-24T12:00:00"]
)
def test_archive_dates(value):
    assert archive.to_mjd(value) == pytest.approx(61337.5, abs=1e-9)


# ---------------------------------------------------------------- known objects


def tns_file(*rows):
    z = io.BytesIO()
    with zipfile.ZipFile(z, "w") as f:
        head = '"2026-12-22 00:00:00 - 23:59:59"\n"objid","name_prefix","name","ra","declination"\n'
        lines = "".join(f'"{i}","AT","{name}","{ra}","{dec}"\n' for i, (name, ra, dec) in enumerate(rows))
        f.writestr("tns_public_objects.csv", head + lines)
    return z.getvalue()


@pytest.fixture
def tns(monkeypatch):
    """The TNS. ``content`` is its catalogue, or an error."""

    class Tns:
        content, calls = tns_file(("2026anlz", *T1_02)), []

        @classmethod
        def post(cls, url, **k):
            cls.calls.append((url, k))
            if isinstance(cls.content, Exception):
                raise cls.content
            return types.SimpleNamespace(content=cls.content, raise_for_status=lambda: None)

    monkeypatch.setattr(requests, "post", Tns.post)
    return Tns


USER = {"user_id": 5, "user_name": "someone"}


def test_tns_catalogue_is_refreshed_every_six_hours(tmp_path, tns):
    for incomplete in ({"user_id": 0, "user_name": "x"}, {"user_id": 5, "user_name": ""}):
        known.tns_refresh(tmp_path, incomplete)
    assert not tns.calls and not (tmp_path / "tns.npz").exists()
    known.tns_refresh(tmp_path, USER)
    ((url, request),) = tns.calls
    assert url == known.TNS_URL and request["timeout"] == 180
    agent = request["headers"]["User-Agent"]
    assert agent.startswith("tns_marker")
    assert json.loads(agent.removeprefix("tns_marker")) == {"tns_id": 5, "type": "user", "name": "someone"}
    for hours, calls in ((5, 1), (7, 2)):
        set_age(tmp_path / "tns.npz", hours)
        known.tns_refresh(tmp_path, USER)
        assert len(tns.calls) == calls


@pytest.mark.parametrize("content", [OSError("down"), b"<html>an error page</html>"])
def test_a_failed_refresh_keeps_the_old_catalogue(tmp_path, tns, caplog, content):
    known.tns_refresh(tmp_path, USER)
    set_age(tmp_path / "tns.npz", 7)
    tns.content = content
    known.tns_refresh(tmp_path, USER)
    assert "TNS catalogue not refreshed" in caplog.text
    assert known.tns_match(tmp_path, *T1_02) == ("AT 2026anlz at 0.00 arcsec", "AT 2026anlz")


def test_tns_match(tmp_path):
    assert known.tns_match(tmp_path, 1, 2) == ("not checked", None)
    known.save_tns(tns_file(("2026a", 359.99999, 60.0), ("nowhere", "", "")), tmp_path / "tns.npz")
    set_age(tmp_path / "tns.npz", 1)
    note, name = known.tns_match(tmp_path, 0.0004, 60.0)  # 0.74 arcsec, across the zero of RA
    assert name == "AT 2026a" and note == "AT 2026a at 0.74 arcsec"
    assert known.tns_match(tmp_path, 0.004, 60.0) == (
        "no match within 3 arcsec (nearest: AT 2026a at 7.2 arcsec, daily copy, 1 h old)",
        None,
    )
    assert known.tns_match(tmp_path, 0.004, 60.0, radius=10)[1] == "AT 2026a"
    set_age(tmp_path / "tns.npz", 49)
    assert known.tns_match(tmp_path, 0.0, 60.0) == ("not checked (local copy is 49 h old)", None)


@pytest.fixture
def star_catalogues(monkeypatch):
    """Sets what SIMBAD and Gaia answer: a table, or an error."""

    def answer(simbad, gaia):
        def query(result):
            def query_region(*a, **k):
                if isinstance(result, Exception):
                    raise result
                return result

            return query_region

        vizier = types.SimpleNamespace(query_region=query(gaia))
        module(monkeypatch, "astroquery.simbad", Simbad=types.SimpleNamespace(query_region=query(simbad)))
        module(monkeypatch, "astroquery.vizier", Vizier=lambda columns: vizier)

    return answer


def gaia(motion, motion_error, parallax=0.1, parallax_error=1.0):
    row = {"Source": [123], "Gmag": [20.123], "Plx": [parallax], "e_Plx": [parallax_error]}
    return [Table({**row, "PM": [motion], "e_pmRA": [motion_error]})]


def test_stars_nothing_there(star_catalogues):
    star_catalogues(None, [])
    nothing = {"SIMBAD": "no match within 2 arcsec", "Gaia DR3": "no match within 1 arcsec"}
    assert known.stars(*T1_02) == (nothing, False)


@pytest.mark.parametrize(
    "table, star",
    [
        (gaia(10.0, 1.0), True),
        (gaia(1.0, 1.0), False),
        (gaia(1.0, 1.0, 9.0, 1.0), True),
        (gaia(np.nan, np.nan, np.nan, np.nan), False),
    ],
)
def test_stars_move_or_have_a_parallax(star_catalogues, table, star):
    star_catalogues(Table({"main_id": ["NGC 1", "M 2"]}), table)
    notes, is_star = known.stars(*T1_02)
    assert notes["SIMBAD"] == "NGC 1, M 2" and is_star is star
    assert notes["Gaia DR3"] == "123, G=20.12" + (", moving: Milky Way star" if star else "")


def test_stars_a_check_that_failed_is_not_clean(star_catalogues):
    star_catalogues(OSError(), ValueError())
    failed = {"SIMBAD": "query failed (OSError)", "Gaia DR3": "query failed (ValueError)"}
    assert known.stars(*T1_02) == (failed, False)
    assert all(known.unfinished(note) and known.state(note) == "query failed" for note in failed.values())


# ---------------------------------------------------------------- command line


@pytest.fixture
def hunter(tmp_path):
    """Runs ``hunter`` in a folder of its own, with the log set up as in a new process."""
    root = logging.getLogger()
    home = tmp_path / "home"

    def run(*argv):
        before, root.handlers = root.handlers, []
        level = root.level
        try:
            return cli.main(["--home", str(home), *argv])
        finally:
            for h in root.handlers:
                h.close()
            root.handlers = before
            root.setLevel(level)

    run.home = home
    return run


def test_init_keeps_existing_settings(hunter, capsys):
    assert hunter("init") == 0
    out = capsys.readouterr().out
    topic = config.load(hunter.home)["alert"]["ntfy_topic"]
    assert str(hunter.home / "config.toml") in out and topic in out and topic.startswith("th-")
    assert hunter("init") == 0 and topic in capsys.readouterr().out


@pytest.mark.parametrize("text", ["[nonsense]\na = 1", "[tns]\nnonsense = 1"])
def test_settings_with_a_typing_error_are_refused(hunter, text):
    hunter.home.mkdir()
    (hunter.home / "config.toml").write_text(text)
    with pytest.raises(SystemExit, match="config.toml: unknown .*nonsense"):
        hunter("init")


def test_open_shows_the_dashboard(hunter, monkeypatch):
    opened = []
    monkeypatch.setattr(webbrowser, "open", opened.append)
    assert hunter("open") == 0 and opened == [(hunter.home / "dashboard.html").as_uri()]


def test_push(hunter, tns, capsys):
    assert hunter("test-push") == 0 and capsys.readouterr().out == "sent\n"
    ((url, request),) = tns.calls
    assert url == "https://ntfy.sh/" + config.load(hunter.home)["alert"]["ntfy_topic"]
    assert request["headers"] == {"Title": "Transient Hunter"} and request["timeout"] == 30
    tns.content = OSError("no network")
    assert hunter("test-push") == 0 and capsys.readouterr().out == "failed, see hunter.log\n"
    assert "WARNING notification failed: no network" in (hunter.home / "hunter.log").read_text("utf-8")


@pytest.fixture
def one_cycle(monkeypatch):
    """Replaces the cycle by a function that a test can change."""
    calls = []
    monkeypatch.setattr(archive, "Mast", lambda: "mast")
    monkeypatch.setattr(cycle, "run", lambda store, cfg, mast: calls.append((store.home, mast)))
    return calls


def test_run_and_its_lock(hunter, one_cycle):
    lock = hunter.home / "hunter.lock"
    assert hunter("run") == 0 and one_cycle == [(hunter.home, "mast")] and not lock.exists()
    lock.touch()
    set_age(lock, 1)
    assert hunter("run") == 0 and len(one_cycle) == 1 and lock.exists()  # another cycle is running
    assert "INFO another cycle is still running" in (hunter.home / "hunter.log").read_text("utf-8")
    set_age(lock, 7)
    assert hunter("run") == 0 and len(one_cycle) == 2 and not lock.exists()  # that one had crashed


def test_a_failed_run_is_logged(hunter, one_cycle, monkeypatch):
    def fail(*a):
        raise TimeoutError("MAST down")

    monkeypatch.setattr(cycle, "run", fail)
    assert hunter("run") == 1 and not (hunter.home / "hunter.lock").exists()
    lines = (hunter.home / "hunter.log").read_text("utf-8").splitlines()
    assert re.fullmatch(r"\d{4}-\d\d-\d\d \d\d:\d\d:\d\d,\d{3} ERROR cycle failed", lines[0])
    assert lines[1].startswith("Traceback") and lines[-1] == "TimeoutError: MAST down"


class DoctorMast:
    rows = [{"name": f"e{i}"} for i in range(9)]
    asked = []

    def exposures(self, programs):
        assert programs == [1049]
        return self.rows

    def fetch(self, name, path):
        self.asked.append(name)
        return False


def test_doctor_reports_every_service(hunter, monkeypatch, capsys):
    monkeypatch.setattr(archive, "Mast", DoctorMast)
    monkeypatch.setattr(known, "stars", lambda *a: ({"SIMBAD": "not checked (OSError)"}, False))
    assert hunter("doctor") == 1
    lines = capsys.readouterr().out.splitlines()
    assert lines[0] == "OK    MAST search: 9 detector exposures"
    assert lines[1] == "FAIL  MAST catalogue: RuntimeError: none of 5 exposures has a source catalogue"
    assert lines[2].startswith("FAIL  TNS, tested on T1-02: RuntimeError: set tns.user_id")
    assert lines[3].startswith("FAIL  SIMBAD and Gaia: RuntimeError") and len(lines) == 4
    monkeypatch.setattr(DoctorMast, "rows", [])
    assert hunter("doctor") == 1
    assert "FAIL  MAST search: RuntimeError: no imaging exposures found" in capsys.readouterr().out


@pytest.mark.parametrize("name, code", [("2026anlz", 0), ("2026other", 1)])
def test_doctor_checks_a_known_transient(hunter, tns, monkeypatch, capsys, name, code):
    monkeypatch.setattr(archive, "Mast", DoctorMast)
    monkeypatch.setattr(DoctorMast, "fetch", lambda self, name, path: path.write_bytes(b"x") and True)
    monkeypatch.setattr(
        importlib.import_module("achird.transient_hunter.catalog"), "slim", lambda a, b: (42,)
    )
    monkeypatch.setattr(known, "stars", lambda *a: ({"SIMBAD": "none"}, False))
    tns.content = tns_file((name, *T1_02))
    hunter("init")
    f = hunter.home / "config.toml"
    f.write_text(
        f.read_text("utf-8")
        .replace("user_id = 0", "user_id = 5")
        .replace('user_name = ""', 'user_name = "x"')
    )
    real = known.tns_refresh

    def refresh(home, cfg):
        real(home, cfg)
        set_age(home / "tns.npz", 0)

    monkeypatch.setattr(known, "tns_refresh", refresh)
    assert hunter("doctor") == code
    out = capsys.readouterr().out
    assert "OK    MAST catalogue: 42 sources in e0" in out
    assert (f"AT {name} at 0.00 arcsec" in out) and ("FAIL" in out) == bool(code)
    assert not (hunter.home / "doctor.parquet").exists()


# ---------------------------------------------------------------- dashboard


@pytest.mark.parametrize("n", [1, 6, 7, 8, 12])
def test_the_dashboard_shows_a_candidate_in_every_filter(tmp_path, n):
    """Roman has eight imaging filters. More of them must not break the dashboard either."""
    report = importlib.import_module("achird.transient_hunter.report")
    filters = ["F062", "F087", "F106", "F129", "F146", "F158", "F184", "F213", "X1", "X2", "X3", "X4"][:n]
    store = importlib.import_module("achird.transient_hunter.store").Store(tmp_path)
    for name in filters:
        cand = dict(
            ra=150.1, dec=2.1, filter=name, program=1049, kind="appeared", delta_mag=2.0, lower_limit=True,
            sigma=30.0, host_arcsec=None, flags=[], last_nondetection=None, score=5.0,
            lc=[
                dict(mjd=61000.0, name="a", mag=None, err=None, limit=26.0),
                dict(mjd=61010.0, name="b", mag=24.0, err=0.1, limit=26.0),
            ],
        )  # fmt: skip
        store.upsert(cand, "new")
    report.build(store, config.load(config.init(tmp_path)), tmp_path)
    page = (tmp_path / "dashboard.html").read_text("utf-8")
    assert page.count("<article") == 1
    legend = re.findall(r'<circle cx="582" cy="\d+" r="4" fill="(#\w+)"/><text [^>]*>(\w+)</text>', page)
    assert [name for _, name in legend] == sorted(filters)
    assert len({colour for colour, _ in legend}) == min(n, 8)


@pytest.fixture
def cycles(tmp_path, monkeypatch):
    """Run cycles in which the search or the dashboard fails on request, and collect the alerts."""
    cycle, report = (importlib.import_module(f"achird.transient_hunter.{m}") for m in ("cycle", "report"))
    store = importlib.import_module("achird.transient_hunter.store").Store(tmp_path)
    cfg, build, alerts = config.load(config.init(tmp_path)), report.build, []
    monkeypatch.setattr(cycle, "push", lambda cfg, title, body: alerts.append(title))
    monkeypatch.setattr(cycle.known, "tns_refresh", lambda *args: None)
    for name, result in (("analyse", set()), ("vet", []), ("share", None)):
        monkeypatch.setattr(cycle, name, lambda *args, result=result: result)

    def run(search=None, dashboard=None):
        def fail(error, otherwise):
            if error:
                raise error
            return otherwise()

        monkeypatch.setattr(cycle, "sync", lambda *args: fail(search, lambda: 0))
        monkeypatch.setattr(report, "build", lambda *args: fail(dashboard, lambda: build(*args)))
        try:
            cycle.run(store, cfg, None)
        except Exception as e:
            return e
        return None

    run.store, run.alerts, run.page = store, alerts, tmp_path / "dashboard.html"
    return run


def test_a_dashboard_that_keeps_failing_gives_one_alert(cycles):
    error = KeyError("F184")
    for fails, alerts in ((1, 0), (2, 0), (3, 1), (4, 1)):
        assert cycles(dashboard=error) is error
        assert (cycles.store.get("fails"), len(cycles.alerts)) == (fails, alerts)
    assert cycles.alerts == ["Transient Hunter is down"] and "F184" in cycles.store.get("last_error")

    assert cycles() is None  # one good cycle starts the count again
    assert cycles.store.get("fails") == 0 and cycles.store.get("last_error") is None
    assert "Last cycle failed" not in cycles.page.read_text("utf-8")
    cycles(dashboard=error)
    assert cycles.store.get("fails") == 1 and len(cycles.alerts) == 1


def test_a_failed_search_is_shown_on_the_dashboard_and_counted_once(cycles):
    error = OSError("MAST is away")
    for _ in range(3):
        assert cycles(search=error) is error
    assert cycles.store.get("fails") == 3 and cycles.alerts == ["Transient Hunter is down"]
    assert "Last cycle failed: OSError: MAST is away" in cycles.page.read_text("utf-8")
    # The first error is the one to report when the dashboard fails too
    assert cycles(search=error, dashboard=KeyError("F184")) is error
    assert "MAST" in cycles.store.get("last_error") and cycles.store.get("fails") == 4


# ---------------------------------------------------------------- choice of exposures


@pytest.mark.parametrize(
    "ra, dec", [(150.0, 2.0), (150.0, 70.0), (150.0, -70.0), (0.001, 2.0), (359.999, 2.0)]
)
def test_the_closest_exposures_are_used_anywhere_on_the_sky(ra, dec):
    """Degrees of right ascension get narrower towards the poles, and start again at 0."""
    cycle, catalog = (importlib.import_module(f"achird.transient_hunter.{m}") for m in ("cycle", "catalog"))
    anchor = dict(name="anchor", filter="F062", ra=ra, dec=dec, radius=0.09, mjd=61000.0)
    rows = []
    for epoch in (0, 10):
        for i in range(24):  # from 10 to 240 arcsec away, in all directions
            x, y = 10 * (i + 1) * np.cos(2.4 * i), 10 * (i + 1) * np.sin(2.4 * i)
            r, d = (float(v) for v in catalog.unproject(x, y, ra, dec))
            rows.append({**anchor, "name": f"{epoch}-{i:02d}", "ra": r, "dec": d, "mjd": 61000.0 + epoch})
    rows = rows[::-1]
    assert cycle._overlapping([*rows, anchor], anchor) == rows
    kept = cycle._closest_per_epoch(rows, anchor, 0.5)
    assert [r["name"] for r in kept] == [f"{epoch}-{i:02d}" for epoch in (0, 10) for i in range(8)]


# ---------------------------------------------------------------- catalogue services that are down


def test_a_service_that_hangs_is_asked_once_per_cycle(star_catalogues, monkeypatch):
    calls = []

    def hang(*a, **k):
        calls.append(1)
        threading.Event().wait(5)

    star_catalogues(None, [])
    module(monkeypatch, "astroquery.simbad", Simbad=types.SimpleNamespace(query_region=hang))
    services = Services(timeout_s=0.05, retries=1, backoff_s=0)
    first, _ = known.stars(*T1_02, services)
    second, _ = known.stars(*T1_02, services)
    assert first["SIMBAD"] == "query failed (TimeoutError)" and len(calls) == 4  # one retry, and the mirror
    assert second["SIMBAD"] == "not checked (SIMBAD is down)"
    assert first["Gaia DR3"] == second["Gaia DR3"] == "no match within 1 arcsec"  # the rest goes on


@pytest.mark.parametrize(
    "note, state, unfinished",
    [
        ("no match within 2 arcsec", "no match", False),
        ("NGC 1", "match", False),
        ("not checked (SIMBAD is down)", "not checked", True),
        ("query failed (TimeoutError)", "query failed", True),
        (None, "not checked", True),
    ],
)
def test_the_state_of_a_check(note, state, unfinished):
    assert known.state(note) == state and known.unfinished(note) is unfinished


def test_tns_object_just_outside_the_radius_is_named(tmp_path):
    known.save_tns(
        tns_file(("2026a", 150.0, 2.0), ("no position", 151.0, ""), ("bad", "x", "y")), tmp_path / "tns.npz"
    )
    set_age(tmp_path / "tns.npz", 1)
    note, name = known.tns_match(tmp_path, 150.0, 2.0 + 12 / 3600)
    assert name is None and note.startswith("no match") and "nearest: AT 2026a at 12.0 arcsec" in note
    assert "nearest" not in known.tns_match(tmp_path, 150.0, 2.1)[0]


# ---------------------------------------------------------------- what counts as checked, and known objects


def _candidate(store, k, status, score, checks, **changes):
    band = dict(
        ra=150.0 + k / 100, dec=2.0, filter="F062", kind="appeared", program=1, delta_mag=2.0, sigma=30.0,
        lower_limit=True, host_arcsec=None, flags=[], last_nondetection=None, score=score,
        lc=[dict(mjd=61337.0, name="a", mag=22.0, err=0.1, limit=25.0)],
    ) | changes  # fmt: skip
    cand_id = store.upsert(band, status)
    data = json.dumps({"bands": {"F062": band}, "checks": checks})
    store.x("UPDATE cands SET data=? WHERE id=?", data, cand_id)
    return cand_id


def test_the_dashboard_separates_known_objects_and_counts_checks(tmp_path):
    store, cfg = Store(tmp_path), config.load(config.init(tmp_path).parent)
    none = "no match within 2 arcsec"
    _candidate(store, 1, "new", 5.0, {"TNS": "not checked", "SIMBAD": none, "Gaia DR3": "query failed (X)"})
    _candidate(store, 2, "new", 5.0, {"TNS": "not checked", "SIMBAD": "M 51", "Gaia DR3": none})
    _candidate(store, 3, "known", 6.0, {"TNS": "AT 2026x at 0.1 arcsec"})
    _candidate(store, 4, "withdrawn", 7.0, {})
    report.build(store, cfg, tmp_path)
    page = (tmp_path / "dashboard.html").read_text("utf-8")
    assert page.index("To review (2)") < page.index("TH-0001:") < page.index("Known objects (1)")
    assert (
        page.index("Known objects (1)")
        < page.index("TH-0003:")
        < page.index("Set aside")
        < page.index("TH-0004:")
    )
    assert "<th>TNS</th><td>0</td><td>0</td><td>2</td><td>0</td>" in page
    assert "<th>SIMBAD</th><td>1</td><td>1</td><td>0</td><td>0</td>" in page
    assert "<th>Gaia DR3</th><td>0</td><td>1</td><td>0</td><td>1</td>" in page
    assert "TNS is not being checked" in page and "radius=60" in page


# ---------------------------------------------------------------- doubts about a candidate


def _catalogue(sources, filter_="F062", mjd=61337.0, name="a", star=0.3):
    """A grid of stars plus the given (x, y, magnitude, FWHM), in arcsec from RA 150, Dec 2."""
    grid = np.array(
        [(x, y, 22 + y / 90, star) for x in range(-90, 91, 20) for y in range(-90, 91, 20)], float
    )
    t = np.vstack([grid, *[np.array([s], float) for s in sources]])
    ra, dec = catalog.unproject(t[:, 0], t[:, 1], 150.0, 2.0)
    flux = 10 ** ((31.4 - t[:, 2]) / 2.5)
    n = len(t)
    columns = dict(
        ra=ra, dec=dec, flux=flux, err=np.full(n, 8.0), ext=np.zeros(n, bool), bad=np.zeros(n, bool)
    )
    return dict(name=name, mjd=mjd, filter=filter_, program=1), columns | {"fwhm": t[:, 3]}


def _doubts(*exposures):
    """Compare exposures of (mjd, sources) and return the flags of the candidate at (3, 5)."""
    made = [_catalogue(sources, mjd=mjd, name=str(k)) for k, (mjd, sources) in enumerate(exposures)]
    files = {meta["name"]: columns for meta, columns in made}
    cands, _ = detect.field(
        made[0][0], [m for m, _ in made[1:]], 150.0, 2.0, files.__getitem__, config.DEFAULTS["detect"]
    )
    ra, dec = catalog.unproject(3, 5, 150.0, 2.0)
    here = [c for c in cands if abs(c["ra"] - ra) + abs(c["dec"] - dec) < 0.5 / 3600] or cands
    assert len(here) == 1
    return " | ".join(here[0]["flags"]), detect.score(here[0])


T0, T1 = 61337.0, 61356.0


def test_a_clean_transient_has_no_doubts():
    star = [(3, 5, 22.0, 0.3)]
    flags, _ = _doubts((T0, []), (T0 + 0.01, []), (T1, star), (T1 + 0.05, star))
    assert flags == ""


def test_a_piece_of_a_galaxy_is_doubted():
    piece, galaxy = [(3, 5, 22.0, 0.8)], [(3.8, 5, 20.0, 0.9)]
    flags, low = _doubts((T0, galaxy), (T0 + 0.01, galaxy), (T1, piece), (T1 + 0.05, piece))
    assert "2.7x as wide as a star" in flags
    assert "inside a neighbouring source in 2 of 2 exposures without it" in flags
    star = [(3, 5, 22.0, 0.3)]
    assert low < _doubts((T0, []), (T0 + 0.01, []), (T1, star), (T1 + 0.05, star))[1] - 1


def test_inconsistent_magnitudes_minutes_apart_are_doubted():
    """TH-0114 had 24.4 and 22.4 within four minutes."""
    star, faint = [(3, 5, 22.0, 0.3)], [(3, 5, 22.6, 0.3)]
    flags, _ = _doubts(
        (T0, []),
        (T0 + 0.01, []),
        (T1, faint),
        *[(T1 + d, star) for d in (0.003, 0.01, 0.02, 0.03, 0.04, 0.05)],
    )
    assert "inconsistent photometry: 0.6 mag between exposures" in flags


def test_sources_at_the_detector_edge_are_doubted():
    star = [(87, 5, 22.0, 0.3)]
    flags, _ = _doubts((T0, []), (T0 + 0.01, []), (T1, star), (T1 + 0.05, star))
    assert "3 arcsec from the edge of the detector" in flags


def test_signs_of_a_divided_galaxy_count_once_and_not_against_the_images():
    """AT 2026ajoc, a new point source in a galaxy, has all four signs. It must still get an image check."""
    signs = [
        "displaced match in some exposures: blend or motion possible",
        "2.1x as wide as a star: part of a galaxy or an artefact",
        "inside a neighbouring source in 3 of 3 exposures without it: the catalogue may have joined the two",
        "inconsistent photometry: 2.1 mag between exposures 4 min apart",
    ]
    cand = dict(kind="appeared", lower_limit=True, delta_mag=4.3, sigma=33.0, host_arcsec=1.8, flags=signs)
    clean = detect.score(cand | {"flags": []})
    assert detect.score(cand | {"flags": signs[2:3]}) == clean  # as common among real changes
    assert detect.score(cand | {"flags": signs[:1]}) == detect.score(cand) == pytest.approx(clean - 1.2)
    assert detect.score(cand) >= config.DEFAULTS["alert"]["min_score"]
    assert detect.score(cand | {"confirmed": True}) == pytest.approx(clean + 1)
    other = "source more than 30x brighter 2 arcsec away: artefact or blending risk"
    assert detect.score(cand | {"confirmed": True, "flags": [other]}) == pytest.approx(clean - 0.2)


def test_the_order_follows_what_the_images_showed():
    """A change between two measurements comes first, then what appeared, then what vanished."""
    cand = dict(delta_mag=1.5, sigma=20.0, host_arcsec=None, flags=[])
    faded, appeared, vanished = (
        detect.score(cand | dict(kind=kind, lower_limit=limit))
        for kind, limit in (("faded", False), ("appeared", True), ("vanished", True))
    )
    assert faded > appeared > vanished


def test_compare_again_uses_the_catalogues_that_are_there(hunter, capsys):
    store = Store(hunter.home)
    for name, n in (("a", 100), ("small", 3)):
        store.x("INSERT INTO cats(name,state,n,analysed) VALUES(?,'done',?,1)", name, n)
    old, kept = (_candidate(store, k, "new", 5.0, {}) for k in (1, 2))
    store.x("UPDATE cands SET updated=1 WHERE id=?", old)
    assert hunter("compare-again") == 0
    assert "compares 1 catalogues again" in capsys.readouterr().out
    assert [r["name"] for r in store.q("SELECT name FROM cats WHERE analysed=0")] == ["a"]
    store.set("compare_again", 2.0)
    cycle._withdraw(store)
    assert {r["id"]: r["status"] for r in store.q("SELECT * FROM cands")} == {old: "withdrawn", kept: "new"}
    cycle._withdraw(store)  # and only once

"""Time limits, retries and outages of the external catalogue services (no network)."""

from __future__ import annotations

import time

import pandas as pd
import pytest

from achird.candidates.classification import _counterpart_not_excluded
from achird.core.errors import InvalidDataError, OptionalDependencyError
from achird.core.services import MIRRORS, QueryError, ServiceDown, Services, is_outage
from achird.crossmatch import crossmatch
from achird.crossmatch import services as catalogue_services


def quick(**kwargs) -> Services:
    return Services(**{"timeout_s": 0.05, "retries": 1, "backoff_s": 0, **kwargs})


def test_a_hanging_service_is_given_up_and_not_asked_again():
    services, calls = quick(), []

    def hang():
        calls.append(1)
        time.sleep(5)

    start = time.monotonic()
    with pytest.raises(QueryError, match="no answer within"):
        services.call("X", hang)
    with pytest.raises(ServiceDown, match="not asked"):
        services.call("X", hang)
    assert len(calls) == 2 and time.monotonic() - start < 2
    assert services.call("Y", lambda: 1) == 1
    services.reset()
    assert services.call("X", lambda: 2) == 2


def test_a_short_failure_is_retried():
    answers = [ConnectionError("reset"), "table"]

    def query():
        answer = answers.pop(0)
        if isinstance(answer, Exception):
            raise answer
        return answer

    assert quick().call("X", query) == "table"


def test_a_wrong_question_is_no_outage():
    services, calls = quick(), []

    def bad():
        calls.append(1)
        raise ValueError("no such column")

    with pytest.raises(QueryError, match="no such column"):
        services.call("X", bad)
    assert len(calls) == 1 and not services.down


def test_server_errors_are_outages_and_client_errors_are_not():
    def error(code):
        exc = RuntimeError("HTTP")
        exc.response = type("Response", (), {"status_code": code})()
        return exc

    assert is_outage(error(503)) and is_outage(error(429)) and not is_outage(error(400))
    wrapped = RuntimeError("query")
    wrapped.__cause__ = TimeoutError()
    assert is_outage(wrapped)


def test_a_missing_package_is_reported_as_such():
    def query():
        raise OptionalDependencyError("astroquery", "archives")

    with pytest.raises(OptionalDependencyError):
        quick().call("X", query)


def test_settings_from_the_environment(monkeypatch):
    monkeypatch.setenv("ACHIRD_QUERY_TIMEOUT", "7")
    monkeypatch.setenv("ACHIRD_QUERY_RETRIES", "0")
    services = Services()
    assert (services.timeout_s, services.retries) == (7, 0)
    monkeypatch.setenv("ACHIRD_QUERY_TIMEOUT", "soon")
    with pytest.raises(InvalidDataError, match="ACHIRD_QUERY_TIMEOUT"):
        Services()


def test_crossmatch_goes_on_without_a_service_that_is_down(candidates_frame):
    calls = []

    def fetch(spec, ra, dec, radius):
        calls.append(spec.key)
        if spec.key == "simbad":
            raise TimeoutError("down")

    xm = crossmatch(candidates_frame, ["simbad", "gaia_dr3"], fetcher=fetch, services=quick())
    status = xm["summary"].groupby("catalog")["status"].agg(list)
    assert set(status["simbad"]) == {"QUERY_FAILED", "NOT_QUERIED"}
    assert "NO_MATCH" not in status["simbad"]
    assert "QUERY_FAILED" not in status["gaia_dr3"] and "NOT_QUERIED" not in status["gaia_dr3"]
    assert calls.count("simbad") == 4  # two tries, and two more at the end


def test_crossmatch_asks_again_at_the_end(candidates_frame):
    calls = []

    def fetch(spec, ra, dec, radius):
        calls.append(spec.key)
        if spec.key == "simbad" and calls.count("simbad") <= 2:
            raise TimeoutError("down for a moment")

    xm = crossmatch(candidates_frame, ["simbad", "gaia_dr3"], fetcher=fetch, services=quick())
    assert not set(xm["summary"]["status"]) & {"QUERY_FAILED", "NOT_QUERIED"}


def test_only_unfinished_queries_are_repeated(candidates_frame, tmp_path, monkeypatch):
    monkeypatch.setenv("ACHIRD_CACHE_DIR", str(tmp_path))
    calls, down = [], [True]

    def live(spec, ra, dec, radius, server=None):
        calls.append(spec.key)
        if spec.key == "simbad" and down[0]:
            raise TimeoutError("down")

    monkeypatch.setattr(catalogue_services, "live_fetch", live)
    crossmatch(candidates_frame, ["simbad", "gaia_dr3"], services=quick())
    down[0] = False
    calls.clear()
    xm = crossmatch(candidates_frame, ["simbad", "gaia_dr3"], services=quick())
    assert set(calls) == {"simbad"}
    assert not set(xm["summary"]["status"]) & {"QUERY_FAILED", "NOT_QUERIED"}


@pytest.mark.parametrize("status", ["QUERY_FAILED", "NOT_QUERIED"])
def test_an_unfinished_check_never_makes_a_candidate_uncatalogued(status):
    rows = pd.DataFrame([{"status": "NO_MATCH"}, {"status": status}]).to_dict("records")
    assert _counterpart_not_excluded([{"kind": "crossmatch", "payload": {"summary": rows}}])


def test_the_mirror_answers_when_the_service_is_down(candidates_frame, tmp_path, monkeypatch):
    monkeypatch.setenv("ACHIRD_CACHE_DIR", str(tmp_path))
    servers = []

    def live(spec, ra, dec, radius, server=None):
        servers.append(server)
        if server is None:
            raise TimeoutError("down")

    monkeypatch.setattr(catalogue_services, "live_fetch", live)
    xm = crossmatch(candidates_frame, ["gaia_dr3"], services=quick())
    assert not set(xm["summary"]["status"]) & {"QUERY_FAILED", "NOT_QUERIED"}
    assert servers.count(None) == 2 and set(servers[2:]) == {MIRRORS["vizier"]}


def test_a_mirror_is_not_asked_a_wrong_question():
    def bad():
        raise ValueError("no such column")

    with pytest.raises(QueryError, match="no such column"):
        quick().first([("A", bad), ("B", lambda: 1)])

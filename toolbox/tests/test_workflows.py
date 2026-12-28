"""End-to-end runs on simulated data. Every workflow compares its results with the simulated truth and
lists the comparisons as checks.
"""

from __future__ import annotations

import pytest
import yaml

from achird_radio.core.errors import ExternalToolError, InvalidDataError
from achird_radio.workflows import common
from test_checks import live_report

pytest.importorskip("snakemake")

FAST = [
    "lotss_catalogue",
    "spectral_line_cube",
    "faraday_tomography",
    "radio_multiwavelength",
    "transient_timedomain",
]


def _run(name, path, **settings):
    report = common.run(name, path, settings=settings, cores=2)
    s = common.read_json(path / "summary.json")
    assert report.exists() and s["data_kind"] == "SYNTHETIC" and len(s["checks"]) >= 5
    assert s["passed"], [c for c in s["checks"] if not c["passed"]]
    assert "SYNTHETIC" in report.read_text(encoding="utf-8").upper()
    live = live_report(name, path)  # real data have no truth to compare with, but may never go unchecked
    assert live["data_kind"] == "OBSERVATION" and live["checks"]
    return s


@pytest.mark.slow
@pytest.mark.parametrize("name", FAST)
def test_workflow(name, tmp_path):
    if name == "lotss_catalogue":
        pytest.importorskip("spectral_cube")
    _run(name, tmp_path)


@pytest.mark.slow
def test_lofar_continuum_with_the_built_in_imager(tmp_path):
    """Without WSClean the workflow uses the built-in imager, on a smaller problem."""
    pytest.importorskip("casacore")
    _run("lofar_lta_continuum", tmp_path, imaging={"engine": "builtin"})


def test_restart_runs_only_what_changed(tmp_path):
    common.run("radio_multiwavelength", tmp_path, cores=2)
    before = {p.name: p.stat().st_mtime_ns for p in tmp_path.glob("*/*.run.json")}
    common.run("radio_multiwavelength", tmp_path, cores=2)
    assert before == {p.name: p.stat().st_mtime_ns for p in tmp_path.glob("*/*.run.json")}
    common.run("radio_multiwavelength", tmp_path, settings={"matching": {"radio_match_arcsec": 8.0}}, cores=2)
    changed = {n for n, t in before.items() if t != next(tmp_path.glob(f"*/{n}")).stat().st_mtime_ns}
    assert "acquire.run.json" not in changed and "spectra.run.json" in changed


def test_every_workflow_is_complete():
    names = common.available()
    assert len(names) == 6 and set(FAST) < set(names)
    for n, text in names.items():
        assert len(text) > 20
        cfg = common.default_config(n)
        assert cfg["mode"] == "synthetic" and "seed" in cfg


def test_configuration_errors(tmp_path):
    with pytest.raises(InvalidDataError, match="Unknown setting"):
        common.prepare("lotss_catalogue", tmp_path, settings={"typo": 1})
    with pytest.raises(InvalidDataError, match="Unknown workflow"):
        common.default_config("nothing")
    with pytest.raises(InvalidDataError, match="mode"):
        common.prepare("lotss_catalogue", tmp_path, settings={"mode": "fake"})
    p = common.prepare(
        "transient_timedomain", tmp_path / "a", settings=common.assignments(["pulses.dm_max=300", "seed=4"])
    )
    c = yaml.safe_load(p.read_text(encoding="utf-8"))
    assert c["pulses"]["dm_max"] == 300 and c["seed"] == 4


def test_paths_are_relative_to_where_the_user_is(tmp_path, monkeypatch):
    (tmp_path / "here").mkdir()
    (tmp_path / "here/a.fits").touch()
    (tmp_path / "here/c.yaml").write_text("data:\n  cube: a.fits\n", encoding="utf-8")
    monkeypatch.chdir(tmp_path / "here")
    want = str(tmp_path / "here/a.fits")
    c = yaml.safe_load(
        common.prepare(
            "transient_timedomain", tmp_path / "w1", settings={"data": {"images": ["a.fits", "missing.fits"]}}
        ).read_text(encoding="utf-8")
    )
    assert c["data"]["images"] == [want, "missing.fits"]
    monkeypatch.chdir(tmp_path)
    c = yaml.safe_load(
        common.prepare("spectral_line_cube", tmp_path / "w2", config="here/c.yaml").read_text(
            encoding="utf-8"
        )
    )
    assert c["data"]["cube"] == want


def test_apertif_target_needs_a_velocity(tmp_path):
    from achird_radio.core.errors import InvalidDataError
    from achird_radio.workflows.spectral_line_cube import steps

    cfg = yaml.safe_load(
        common.prepare(
            "spectral_line_cube",
            tmp_path,
            settings={"mode": "live", "data": {"apertif_target": [35.0, 42.3]}},
        ).read_text(encoding="utf-8")
    )
    with pytest.raises(InvalidDataError, match="apertif_velocity_km_s"):
        steps.acquire(cfg, tmp_path / "data/input.json")


def test_numbers_without_a_sign_in_the_exponent(tmp_path):
    assert common.assignments(["line.rest_freq_hz=230.538e9", "x=1e-3", "y=[1e3, abc]", "z=e12"]) == {
        "line": {"rest_freq_hz": 230.538e9},
        "x": 1e-3,
        "y": [1e3, "abc"],
        "z": "e12",
    }
    (tmp_path / "c.yaml").write_text("line:\n  rest_freq_hz: 115.271e9\n", encoding="utf-8")
    c = yaml.safe_load(
        common.prepare("spectral_line_cube", tmp_path / "w", config=tmp_path / "c.yaml").read_text(
            encoding="utf-8"
        )
    )
    assert c["line"]["rest_freq_hz"] == 115.271e9


def test_failed_step_names_the_log(tmp_path):
    with pytest.raises(ExternalToolError, match="snakemake.log"):
        common.run("transient_timedomain", tmp_path, settings={"mode": "live"}, cores=1)


def test_the_lofar_workflow_says_at_once_that_wsclean_is_missing(tmp_path, monkeypatch):
    pytest.importorskip("casacore")
    monkeypatch.setattr(common.ToolRunner, "available", lambda self, program: False)
    with pytest.raises(ExternalToolError, match="imaging.engine=builtin"):
        common.run("lofar_lta_continuum", tmp_path)
    assert not (tmp_path / "report.md").exists() and not (tmp_path / "data").exists()


def _comparison(tmp_path, freq, factor, keep):
    """Reports a synthetic field against a survey at ``freq`` MHz with ``factor`` times the LOFAR flux."""
    from astropy.table import Table

    from achird_radio.source_finding import catalog as cats
    from achird_radio.workflows.lotss_catalogue import steps

    cfg = common.default_config("lotss_catalogue")
    a, _ = steps.simulate(cfg["field"], 1)
    for folder in ("data", "spectra", "counts"):
        (tmp_path / folder).mkdir()
    cats.write_catalog(a, tmp_path / "data/lofar.ecsv")
    b = Table(
        {
            "ra": a["ra"],
            "dec": a["dec"],
            "total_flux": a["total_flux"] * factor,
            "e_total_flux": a["e_total_flux"],
            "freq": [float(freq)] * len(a),
        }
    )[a["total_flux"] * factor > keep]
    b.write(tmp_path / "data/comparison.ecsv")
    steps.counts(cfg, tmp_path / "data/lofar.ecsv", tmp_path / "counts/counts.run.json")
    steps.spectra(
        cfg,
        tmp_path / "data/lofar.ecsv",
        tmp_path / "data/comparison.ecsv",
        tmp_path / "spectra/spectra.run.json",
    )
    steps.report(cfg | {"mode": "live"}, tmp_path)
    return common.read_json(tmp_path / "spectra/spectra.run.json")["metrics"], (
        tmp_path / "report.md"
    ).read_text(encoding="utf-8")


def test_surveys_at_the_same_frequency_give_no_spectral_index(tmp_path):
    """TGSS at 147.5 MHz ended the report with a TypeError, because there was no median."""
    m, text = _comparison(tmp_path, 147.5, 1.0, 0.03)
    assert m["median_alpha"] is None and m["median_flux_ratio"] == pytest.approx(1.0)
    assert "too close for a spectral index" in text and "**NOT RUN**" in text


def test_a_survey_at_a_lower_frequency_gives_lower_limits(tmp_path):
    """A source that is missing at 54 MHz has a flatter spectrum than the limit, not a steeper one."""
    m, text = _comparison(tmp_path, 54.0, (54 / 144) ** -0.7, 0.03)
    assert m["limits"] == "lower" and m["n_limits"] > 20
    assert m["median_alpha"] == pytest.approx(-0.7, abs=0.02) and m["median_alpha_systematic"] > 0
    assert not m["comparison_limit_configured"] and 0.025 < m["comparison_limit_jy"] < 0.06
    assert "lower limits" in text

"""Multi-wavelength, time-domain and spectroscopy modules against synthetic truth."""

from __future__ import annotations

import sys
from dataclasses import replace

import numpy as np
import pandas as pd
import pytest

from achird.adapters.base import open_dataset
from achird.core.errors import InvalidDataError, OptionalDependencyError
from achird.pipeline import analyze


@pytest.fixture(scope="module")
def epoch2_result(demo_dir):
    return analyze(demo_dir / "synthetic_field_epoch2.fits")


@pytest.fixture(scope="module")
def ir_result(demo_dir):
    return analyze(demo_dir / "synthetic_field_ir.fits")


def test_epoch_comparison_finds_planted_changes(epoch1_result, epoch2_result, demo_dir):
    from achird.multiwavelength.compare import compare_epochs

    ch = compare_epochs(epoch1_result, epoch2_result)
    truth = pd.read_csv(demo_dir / "synthetic_field_epoch2_truth.csv").set_index("truth_id")

    def cls_at(tid):
        t = truth.loc[tid]
        d = ((ch["ra"] - t.ra) ** 2 + (ch["dec"] - t.dec) ** 2) ** 0.5 * 3600
        return ch.loc[d.idxmin(), "change_class"]

    assert cls_at("transient-new") == "NEW_IN_EPOCH2"
    assert cls_at("star-0010") == "VARIABLE"
    assert (ch["change_class"] == "STABLE").mean() > 0.9


def test_epoch_comparison_refuses_mixed_bands(epoch1_result, ir_result):
    from achird.multiwavelength.compare import compare_epochs

    with pytest.raises(InvalidDataError):
        compare_epochs(epoch1_result, ir_result)


def test_band_association_upper_limits(epoch1_result, ir_result, demo_dir):
    from achird.multiwavelength.compare import associate

    a = associate([epoch1_result, ir_result], ["opt", "ir"])
    t = pd.read_csv(demo_dir / "synthetic_field_ir_truth.csv").set_index("truth_id").loc["ir-only-source"]
    d = ((a["ra"] - t.ra) ** 2 + (a["dec"] - t.dec) ** 2) ** 0.5 * 3600
    row = a.loc[d.idxmin()]
    assert row["detected_in"] == "ir"
    assert row["opt:status"] == "UPPER_LIMIT" and row["opt:upper_limit"] > 0
    assert len(a.attrs["bands"]) == 2


def _bare(obs, science, wcs):
    return replace(
        obs, science=science, wcs=wcs, uncertainty=None, uncertainty_type=None, dq=None, dq_dictionary=None
    )


def test_difference_image_on_the_same_grid(small_fits):
    from achird.multiwavelength.compare import difference_image

    obs1 = open_dataset(small_fits)
    obs2 = _bare(obs1, np.asarray(obs1.science) + 7.0, obs1.wcs)
    diff, info = difference_image(obs1, obs2)
    np.testing.assert_array_equal(diff, np.asarray(obs2.science, float) - np.asarray(obs1.science, float))
    assert info == {"psf_matched": False, "scale": 1.0, "resampled": False}
    scaled, info = difference_image(obs1, obs2, scale=0.5)
    np.testing.assert_array_equal(
        scaled, np.asarray(obs2.science, float) - 0.5 * np.asarray(obs1.science, float)
    )
    assert info["scale"] == 0.5


def _shifted_grid(obs):
    """The same sky without the first 4 rows and 6 columns, so that the pixel grids differ by whole pixels."""
    return _bare(obs, np.asarray(obs.science)[4:, 6:], obs.wcs[4:, 6:])


def test_difference_image_resamples_a_different_grid(small_fits):
    pytest.importorskip("reproject")
    from achird.multiwavelength.compare import difference_image

    obs1 = open_dataset(small_fits)
    obs2 = _shifted_grid(obs1)
    diff, info = difference_image(obs1, obs2)
    assert info["resampled"] is True and info["psf_matched"] is False
    assert diff.shape == obs2.shape
    inside = diff[2:-2, 2:-2]
    assert np.nanmax(np.abs(inside)) < 1e-3 * np.nanmax(np.abs(obs2.science))


def test_difference_image_names_the_extra_it_needs(small_fits, monkeypatch):
    from achird.multiwavelength.compare import difference_image

    monkeypatch.setitem(sys.modules, "reproject", None)
    obs1 = open_dataset(small_fits)
    with pytest.raises(OptionalDependencyError, match="align"):
        difference_image(obs1, _shifted_grid(obs1))


def test_point_source_limit():
    from achird.multiwavelength.compare import point_source_limit

    assert point_source_limit(1.0, 2.5) == pytest.approx(
        5 * (4 * 3.14159265 * (2.5 / 2.3548) ** 2) ** 0.5, rel=1e-3
    )
    assert point_source_limit(1.0, None) is None


def test_lightcurve_recovers_planted_signals(demo_dir):
    from achird.time_domain.analysis import analyze_lightcurve

    ts = analyze_lightcurve(open_dataset(demo_dir / "synthetic_lightcurve.fits"))
    assert ts["lomb_scargle"]["best_period_d"] == pytest.approx(6.7, rel=0.05)
    assert ts["bls"]["period_d"] == pytest.approx(3.2, rel=0.01)
    assert ts["bls"]["depth"] == pytest.approx(0.004, rel=0.25)
    off = [e for e in ts["events"] if not e.get("on_bls_ephemeris")]
    assert (
        len(off) == 1
        and off[0]["type"] == "BRIGHTENING"
        and off[0]["t_peak"] == pytest.approx(3015.4, abs=0.05)
    )
    assert ts["cleaning"]["n_used"] < ts["cleaning"]["n_cadences"]  # quality-flagged cadences removed


def test_csv_lightcurve_is_unverified(tmp_path):
    import numpy as np

    from achird.time_domain.analysis import analyze_lightcurve, read_csv_lightcurve

    t = np.linspace(0, 20, 2000)
    pd.DataFrame({"time": t, "flux": 1 + 0.01 * np.sin(2 * np.pi * t / 2.5), "flux_err": 0.001}).to_csv(
        tmp_path / "lc.csv", index=False
    )
    lc = read_csv_lightcurve(tmp_path / "lc.csv")
    assert lc.data_kind.value == "UNVERIFIED"
    assert analyze_lightcurve(lc)["lomb_scargle"]["best_period_d"] == pytest.approx(2.5, rel=0.02)


def test_spectrum_lines(demo_dir):
    from achird.spectroscopy.analysis import analyze_spectrum

    sp = analyze_spectrum(open_dataset(demo_dir / "synthetic_spectrum.fits"))
    em = [ln for ln in sp["lines"] if ln["type"] == "EMISSION"]
    ab = [ln for ln in sp["lines"] if ln["type"] == "ABSORPTION"]
    assert em and em[0]["centre"] == pytest.approx(6563.0, abs=1.0)
    assert em[0]["fwhm"] == pytest.approx(3.0 * 2.3548, rel=0.15)
    assert em[0]["identifications"][0]["line"] == "Hα"
    assert ab and ab[0]["equivalent_width"] > 0  # absorption positive by convention


def test_spectrum_redshift_identification(eso_spectrum):
    from achird.spectroscopy.analysis import SpectrumConfig, analyze_spectrum

    sp = analyze_spectrum(open_dataset(eso_spectrum), SpectrumConfig(n_sigma=5))
    names = [i["line"] for ln in sp["lines"] for i in ln["identifications"]]
    assert "Hα" in names  # wavelength axis in nm converted correctly


def test_cube_moments(demo_dir):
    from achird.spectroscopy.analysis import cube_moments

    mom = cube_moments(open_dataset(demo_dir / "synthetic_cube.fits"))
    lo, hi = mom["velocity_range_kms"]
    assert lo < 0 < hi  # rotating disc: approaching and receding sides
    assert mom["n_pixels_with_signal"] > 100


# ---------------------------------------------------------------- the line list


def test_line_list_is_consistent():
    """Hydrogen follows from the Rydberg formula; air values are the well-known ones."""
    from achird.spectroscopy.lines import LINES, rest_wavelength

    lines = {line.name: line for line in LINES}
    assert len(lines) == len(LINES)
    rydberg = 10.96775834  # per µm, for hydrogen
    for name, lower, upper in [("Hα", 2, 3), ("Hβ", 2, 4), ("Hγ", 2, 5), ("Hδ", 2, 6), ("Paα", 3, 4)] + [
        ("Paβ", 3, 5), ("Brα", 4, 5), ("Brβ", 4, 6), ("Brγ", 4, 7), ("Pfα", 5, 6), ("Huα", 6, 7)
    ]:  # fmt: skip
        expected = 1 / (rydberg * (1 / lower**2 - 1 / upper**2))
        assert lines[name].vacuum_um == pytest.approx(expected, rel=2e-5), name
    for name, air in (("Hα", 6562.80), ("[O III] 5007", 5006.84), ("Na D2", 5889.95), ("Ca II K", 3933.66)):
        assert rest_wavelength(lines[name], None) == (pytest.approx(air, abs=0.02), "AIR")
    assert rest_wavelength(lines["Hα"], "VACUUM") == (pytest.approx(6564.61, abs=0.02), "VACUUM")
    assert rest_wavelength(lines["Brγ"], None)[0] == pytest.approx(21655.3, abs=0.2)  # was a vacuum value
    assert rest_wavelength(lines["[Ne V] 14.32"], None) == (pytest.approx(143217, abs=1), "VACUUM")


def _synthetic_mir(z, medium="VACUUM"):
    """A synthetic spectrum with [Ne V] and [Cl II], with the sampling of MIRI."""
    from achird.core.provenance import ProvenanceRecord
    from achird.models.spectrum import Spectrum1D

    x = np.arange(14.2, 15.0, 0.0025)
    rng = np.random.default_rng(1)
    flux = 1 + rng.normal(0, 0.01, x.size)
    for rest, peak in ((14.3217, 1.0), (14.3678, 0.4)):
        flux += peak * np.exp(-0.5 * ((x - rest * (1 + z)) / 0.005) ** 2)
    record = ProvenanceRecord("synthetic", "synthetic", "0", 0, "test", "1")
    return Spectrum1D(x, flux, "SYNTHETIC", "SYNTHETIC", record, "um", "WAVELENGTH", wavelength_medium=medium)


def test_mid_infrared_lines_are_tentative_matches():
    from achird.spectroscopy.analysis import SpectrumConfig, analyze_spectrum

    result = analyze_spectrum(_synthetic_mir(0.016), SpectrumConfig(redshift=0.016))
    found = {i["line"]: i["status"] for ln in result["lines"] for i in ln["identifications"]}
    assert found == {"[Ne V] 14.32": "TENTATIVE_MATCH", "[Cl II] 14.37": "TENTATIVE_MATCH"}
    assert "tentative" in result["identification_note"]
    wrong = analyze_spectrum(_synthetic_mir(0.016), SpectrumConfig())
    assert wrong["lines"] and "is the redshift right?" in wrong["identification_note"]


def test_a_failed_fit_is_not_identified():
    from achird.spectroscopy.analysis import SpectrumConfig, identify

    wide = {
        "centre": 14.5,
        "sigma": 3.0,
        "fit_status": "UNRELIABLE: centre or width outside the fitted range",
    }
    assert identify(_synthetic_mir(0.0), [wide], SpectrumConfig())[0]["identifications"] == []

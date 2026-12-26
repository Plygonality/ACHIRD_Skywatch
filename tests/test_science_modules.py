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

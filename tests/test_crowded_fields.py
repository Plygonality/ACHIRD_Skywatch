"""PSF, detection and injections on top of structure, as in the arm of a nearby galaxy (synthetic images)."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree

from achird.anomaly.ensemble import AnomalyConfig, _rules, score, select_candidates
from achird.core.provenance import ProvenanceRecord
from achird.core.vocabulary import DataKind
from achird.models.observation import Observation, SourcedValue
from achird.pipeline import AnalysisConfig, analyze
from achird.processing.psf import FALLBACK_FWHM_PX, choose_psf
from achird.validation.injection import CROWDING, OUTCOMES, InjectionConfig, _stamp, run_injection_recovery

SIZE = 400


def _pixels(fwhm: float = 2.0, seed: int = 5, n_stars: int = 250, arm: float = 40.0):
    """A diagonal arm with lumps of many sizes, stars all over it, and unit noise."""
    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[:SIZE, :SIZE]
    profile = np.exp(-0.5 * ((xx - yy) / 50.0) ** 2)
    lumps = sum(gaussian_filter(rng.normal(size=(SIZE, SIZE)), s) * s for s in (6, 12, 25))
    image = arm * profile * (1 + 0.6 * lumps / lumps.std() * 0.5) + rng.normal(size=(SIZE, SIZE))
    xy = rng.uniform(15, SIZE - 15, (n_stars, 2))
    for (x, y), flux in zip(xy, 10 ** rng.uniform(2.3, 4, n_stars)):
        _stamp(image, x, y, flux, fwhm)
    return image, xy


def _observation(image: np.ndarray, reference_px: float | None = 2.0) -> Observation:
    known = {"psf_fwhm_arcsec": SourcedValue(reference_px * 0.05, "test table")} if reference_px else {}
    return Observation(
        science=image,
        observatory="Synthetic",
        data_kind=DataKind.SYNTHETIC,
        provenance=ProvenanceRecord(None, "arm.fits", None, None, "test", "0"),
        unit="electron",
        pixel_scale_arcsec=SourcedValue(0.05, "test"),
        **known,
    )


@pytest.fixture(scope="module")
def arm():
    image, xy = _pixels()
    return analyze(_observation(image)), xy


def test_psf_in_a_spiral_arm_is_that_of_the_stars(arm):
    result, _ = arm
    psf = result.run_record["psf_measurement"]
    assert psf["status"] == "MEASURED" and psf["warning"] is None
    assert psf["used_fwhm_px"] == pytest.approx(2.0, rel=0.15)
    assert result.run_record["psf_fwhm_px_used"] == psf["used_fwhm_px"]


def test_stars_in_a_spiral_arm_are_found_one_by_one(arm):
    result, xy = arm
    found = result.catalog[["x_centroid", "y_centroid"]].to_numpy()
    on_arm = np.abs(xy[:, 0] - xy[:, 1]) < 60
    distance, _ = cKDTree(found).query(xy[on_arm])
    assert on_arm.sum() > 40
    assert (distance < 2.0).mean() > 0.75
    assert result.catalog["extended_region"].any()  # the arm itself is still there, and labelled


def test_extended_regions_are_no_point_source_candidates(arm):
    result, _ = arm
    catalog, candidates = result.catalog, result.candidates
    regions = catalog[catalog["extended_region"]]
    assert regions["anomaly_rank"].isna().all()
    assert regions["rank_status"].str.contains("extended region").all()
    assert not regions["rule_flags"].str.contains("SHARPER").any()
    category = candidates["candidate_category"].tolist()
    assert category == sorted(category, reverse=True)  # SOURCE first


@pytest.mark.parametrize("fwhm", [1.6, 2.5, 6.0, 9.0])
def test_psf_without_a_reference(fwhm):
    image, _ = _pixels(fwhm=fwhm, n_stars=30, arm=0.0)
    psf = choose_psf(image, np.zeros(image.shape, bool), None)
    assert psf.status == "MEASURED"
    assert psf.fwhm_px == pytest.approx(fwhm, rel=0.15)


def test_implausible_psf_falls_back_to_the_instrument(caplog):
    image, _ = _pixels(fwhm=8.0, arm=0.0, n_stars=80)  # no star is as narrow as this instrument makes them
    record = analyze(_observation(image, reference_px=2.0)).run_record
    psf = record["psf_measurement"]
    assert psf["status"] in ("IMPLAUSIBLE", "NOT_MEASURED")
    assert record["psf_fwhm_px_used"] == pytest.approx(2.0)
    assert record["detection"]["kernel_fwhm_px"] == pytest.approx(2.0)
    assert "test table" in psf["used_source"]
    assert "PSF:" in caplog.text and psf["warning"] in caplog.text


def test_no_stars_and_no_reference_uses_the_fallback_kernel():
    noise = np.random.default_rng(1).normal(size=(200, 200))
    psf = choose_psf(noise, np.zeros(noise.shape, bool), None)
    assert (psf.status, psf.used_fwhm_px) == ("NOT_MEASURED", FALLBACK_FWHM_PX)
    assert psf.warning


def test_saturated_elongated_edge_and_blended_sources_are_no_psf_stars():
    image, _ = _pixels(arm=0.0, n_stars=0)
    yy, xx = np.mgrid[:SIZE, :SIZE]
    for k in range(8):
        x, y = 40 + 40 * k, 60
        image += np.minimum(4000 * np.exp(-0.5 * ((xx - x) ** 2 + (yy - y) ** 2) / 2.0), 900)  # saturated
        image += 900 * np.exp(-0.5 * (((xx - x) / 0.9) ** 2 + ((yy - 160) / 2.7) ** 2))  # elongated
        _stamp(image, x, 260.0, 3000, 2.0)  # blended pair
        _stamp(image, x + 2.6, 261.0, 2500, 2.0)
        _stamp(image, x, 2.0, 3000, 2.0)  # at the edge
    psf = choose_psf(image, np.zeros(image.shape, bool), 2.0)
    assert psf.status == "NOT_MEASURED" and psf.n_fitted == 0


def test_user_kernel_stays_in_charge_of_detection():
    image, _ = _pixels()
    record = analyze(_observation(image), AnalysisConfig(kernel_fwhm_px=3.3)).run_record
    assert record["detection"]["kernel_fwhm_px"] == 3.3
    assert record["detection"]["kernel_source"] == "user"
    assert record["psf_measurement"]["fwhm_px"] == pytest.approx(2.0, rel=0.15)  # still reported


def test_report_shows_the_psf_warning(tmp_path):
    image, _ = _pixels(fwhm=8.0, arm=0.0, n_stars=80)
    analyze(_observation(image, reference_px=2.0), output_dir=tmp_path)
    report = (tmp_path / "report.md").read_text(encoding="utf-8")
    assert "PSF:" in report and "PSF FWHM measured" in report


@pytest.mark.parametrize("tile_size", [130, 200])
def test_tiles_do_not_change_the_catalogue(arm, tile_size):
    result, _ = arm
    tiled = analyze(result.observation, AnalysisConfig(tile_size=tile_size))
    assert len(tiled.catalog) == len(result.catalog)
    columns = ["x_centroid", "y_centroid"]
    distance, partner = cKDTree(result.catalog[columns]).query(tiled.catalog[columns])
    assert (distance < 0.02).mean() > 0.99  # a source at the threshold may have one pixel more or less
    assert len(set(partner)) == len(partner)  # and none is there twice


def test_tiles_report_progress(arm, caplog):
    caplog.set_level("INFO")
    analyze(arm[0].observation, AnalysisConfig(tile_size=200))
    assert "Smoothing: tile 1 of 4" in caplog.text and "Ranking." in caplog.text


@pytest.fixture(scope="module")
def injections(arm):
    config = InjectionConfig(n_per_trial=60, n_trials=2, seed=2, snr_max=80)
    return run_injection_recovery(arm[0].observation, config, baseline=arm[0])


def test_bright_injections_on_structure_are_recovered(injections):
    table = injections["table"]
    bright = table[table["snr_local"] >= 20]
    assert len(bright) > 15 and (bright["crowding"] == "ON_STRUCTURE").sum() >= 5
    assert bright["recovered"].mean() >= 0.8


def test_every_injection_has_an_outcome_and_a_place(injections):
    table = injections["table"]
    assert set(table["outcome"]) <= set(OUTCOMES) and set(table["crowding"]) <= set(CROWDING)
    assert ((table["outcome"] == "RECOVERED") == table["recovered"]).all()
    assert sum(injections["outcomes"].values()) == len(table)
    assert sum(b["eligible"] for b in injections["completeness_by_local_snr"]) == len(table)
    structure = table[table["crowding"] == "ON_STRUCTURE"]
    assert len(structure) and (table["local_noise"] > 0).all()


def test_an_existing_source_is_no_recovery():
    """An injection far below the noise, on top of a bright star, has not been found."""
    image, _ = _pixels(arm=0.0, n_stars=60)
    obs = _observation(image)
    config = InjectionConfig(
        n_per_trial=300, n_trials=1, flux_min=0.01, flux_max=0.02, min_separation_px=None
    )
    table = run_injection_recovery(obs, config)["table"]
    assert (table["nearest_source_px"] < 2.0).any()
    assert table["recovered"].sum() <= 1  # a fragment can still appear by chance


def test_sharp_flag_agrees_with_the_measured_size():
    frame = pd.DataFrame(
        {
            "fwhm_over_psf": [2.0, 0.9, 0.4, 3.0, 1.0],
            "peak_fraction_over_psf": [5.0, 3.0, 1.0, 0.1, 1.0],
            "snr": 50.0,
            "elongation": 1.0,
            "area": 10.0,
            "segment_flux": 100.0,
            "max_value": 10.0,
        }
    )
    flags = _rules(frame, AnomalyConfig())
    assert flags == ["", "SHARPER_THAN_PSF", "SHARPER_THAN_PSF", "BROADER_THAN_PSF", ""]


def test_large_catalogues_are_ranked_on_a_sample(arm, monkeypatch):
    monkeypatch.setattr("achird.anomaly.ensemble.MAX_COVARIANCE_ROWS", 100)
    scored, info = score(arm[0].catalog)
    assert "100 of" in info["mahalanobis_note"]
    assert scored["score_mahalanobis"].notna().sum() == info["n_scored"]
    assert len(select_candidates(scored))

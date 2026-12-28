"""False changes between epochs: footprint edges, and errors the noise does not contain. Synthetic data."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pandas as pd
import pytest

from achird.multiwavelength.compare import _significance, compare_epochs, distance_to_edge

FLAGS = ["VARIABLE", "NEW_IN_EPOCH2", "ABSENT_IN_EPOCH2"]


def _nan_beyond(result, column):
    """The same result with a footprint that ends at ``column``."""
    science, image = (np.array(a, dtype=float) for a in (result.observation.science, result.image))
    science[:, column:] = image[:, column:] = np.nan
    return replace(result, observation=replace(result.observation, science=science), image=image)


def test_distance_to_edge():
    valid = np.ones((50, 60), bool)
    valid[:, 40:] = False
    np.testing.assert_allclose(
        distance_to_edge(valid, [30, 5, 45, 200, np.nan], [25, 25, 25, 25, 3]), [10, 6, 0, 0, 0]
    )


def test_sources_at_the_footprint_edge_stay_in_the_table_with_a_reason(epoch1_result):
    x = epoch1_result.catalog["x_centroid"]
    edge = int(x.sort_values().iloc[len(x) // 2]) + 4  # a few pixels beside a real source
    changes = compare_epochs(epoch1_result, _nan_beyond(epoch1_result, edge))
    assert len(changes) >= len(epoch1_result.catalog) * 0.9
    assert not changes["change_class"].isin(FLAGS).any()
    affected = changes[changes["change_class"] == "EDGE_AFFECTED"]
    assert len(affected) and affected["reason"].str.contains("px from unusable pixels").all()
    assert (affected["edge_distance_px2"] < affected["edge_distance_px1"]).any()
    assert (changes["change_class"] == "NOT_COVERED_IN_OTHER").any()


def test_pixels_without_exposure_time_are_not_covered(epoch1_result):
    """Drizzled images can have values where the weight map says that nothing was observed."""
    weight = np.ones(epoch1_result.image.shape)
    weight[:, 200:] = 0
    planes = {**epoch1_result.observation.extra_planes, "wht": weight}
    second = replace(epoch1_result, observation=replace(epoch1_result.observation, extra_planes=planes))
    changes = compare_epochs(epoch1_result, second)
    x, _ = epoch1_result.observation.world_to_pixel(changes["ra"], changes["dec"])
    assert (changes.loc[x > 201, "change_class"] == "NOT_COVERED_IN_OTHER").all()


@pytest.fixture
def sources():
    """2,000 stable sources whose fluxes repeat to 3%, with Gaussian noise of 1, and one real variable."""
    rng = np.random.default_rng(4)
    flux = 10 ** rng.uniform(0.7, 3.5, 2000)
    second = flux * (1 + rng.normal(0, 0.03, flux.size))
    flux[0], second[0] = 500.0, 800.0
    table = pd.DataFrame(
        {"flux1": flux + rng.normal(0, 1, flux.size), "flux2": second + rng.normal(0, 1, flux.size)}
    )
    return table.assign(flux_err1=1.0, flux_err2=1.0)


def test_the_systematic_error_comes_from_the_stable_sources(sources):
    info = _significance(sources, pd.Series(True, index=sources.index))
    assert info["status"] == "ESTIMATED"
    assert info["systematic_fraction"] == pytest.approx(0.03, abs=0.004)
    assert info["noise_scale"] == pytest.approx(1.0, abs=0.12)
    assert (sources["delta_sigma_stat"].abs() >= 5).sum() > 300  # what the noise alone would flag
    assert list(np.flatnonzero(sources["delta_sigma"].abs() >= 5)) == [0]
    np.testing.assert_allclose(
        sources["delta_sigma"],
        sources["delta_flux"] / np.hypot(sources["delta_err_stat"], sources["delta_err_sys"]),
    )


def test_too_few_sources_for_an_estimate_are_reported(sources):
    few = sources.head(10).copy()
    info = _significance(few, pd.Series(True, index=few.index))
    assert info["status"] == "INCOMPLETE" and info["systematic_fraction"] == 0.0
    np.testing.assert_allclose(few["delta_sigma"], few["delta_sigma_stat"])

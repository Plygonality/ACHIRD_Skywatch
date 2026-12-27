"""The fit, on SIMULATED noise with a planted wave."""

import numpy as np
import pytest
from make_figures import ridge
from matching import DEFAULT, correlation
from waveform import chirp_mass, simulate

from conftest import PLANTED


def test_cleaner_has_zero_phase(synthetic):
    size = synthetic.cleaner.size
    pulse = np.zeros(size)
    pulse[size // 2] = 1
    out = synthetic.cleaner(pulse)
    assert np.argmax(np.abs(out)) == size // 2
    np.testing.assert_allclose(
        out[size // 2 + 1 :][:900], out[: size // 2][::-1][:900], atol=1e-9 * out.max()
    )


def test_planted_wave_is_recovered(synthetic):
    fit = synthetic.fit(simulate(*DEFAULT))
    assert fit.merger == pytest.approx(PLANTED["merger"], abs=0.001)
    assert fit.scale == pytest.approx(PLANTED["scale"], rel=0.1)
    assert fit.score > 0.85


def test_score_is_the_correlation_of_what_is_drawn(synthetic):
    fit = synthetic.fit(simulate(*DEFAULT))
    part = synthetic.window
    assert correlation(synthetic.cleaned[part], fit.prediction[part]) == pytest.approx(fit.score, abs=1e-6)


def test_ridge_on_simulated_noise(synthetic):
    result = ridge(synthetic, chirp_mass(*DEFAULT[:2]))
    assert result["along_max"] - result["along_min"] < 0.05
    assert result["along_min"] > result["across_max"] + 0.05


def test_window_follows_its_sliders(synthetic):
    import matplotlib

    matplotlib.use("Agg")
    from window import Window

    window = Window(synthetic)
    start, height = window.fit.score, np.abs(window.curve.get_ydata()).max()
    window.sliders[2].set_val(2.8)
    # Twice as far halves the wave; the extra redshift (1.09 to 1.17) wins some of it back.
    assert 0.5 < np.abs(window.curve.get_ydata()).max() / height < 0.62
    window.sliders[0].set_val(55)
    assert window.fit.score < start - 0.05
    assert f"{window.fit.score:.3f}" in window.score_text.get_text()

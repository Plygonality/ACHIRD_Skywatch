"""The ray tracer against the exact Schwarzschild answers for one hole."""

import numpy as np
import pytest
from scene import holes_at, render, trace
from scipy.integrate import quad
from scipy.optimize import brentq
from waveform import simulate

ONE = (np.zeros((2, 3)), np.array([1.2, 0.8]))  # two holes on one spot act as one with r_s = 2 (M = 1)


def shoot(impact: float) -> tuple[float, bool]:
    """Deflection angle of a ray, and whether it escaped."""
    p, v = np.array([-3000.0, impact, 0.0]), np.array([1.0, 0.0, 0.0])
    clear = trace(p, v, *ONE, 0.0, 0.0, np.zeros(3))
    return -np.arctan2(v[1], v[0]) % (2 * np.pi), clear > 0


@pytest.mark.parametrize("impact", [6.0, 8.0, 15.0])
def test_deflection_matches_the_exact_integral(impact):
    nearest = brentq(lambda r: r**3 - impact**2 * (r - 2), 3.0001, impact)

    # u = (1 - s^2) / nearest removes the singularity at the turning point.
    def rate(s):
        u = (1 - s * s) / nearest
        return 2 * s / nearest / np.sqrt(1 / impact**2 - u * u * (1 - 2 * u))

    exact = 2 * quad(rate, 1e-7, 1)[0] - np.pi
    bent, escaped = shoot(impact)
    assert escaped
    # The ray is followed to r = 60 only; what is left outside is about 2 M b / (2 r^2).
    assert bent == pytest.approx(exact, abs=0.01)


def test_shadow_has_the_exact_size():
    critical = np.sqrt(27)
    assert not shoot(critical * 0.995)[1]
    assert shoot(critical * 1.005)[1]


@pytest.mark.parametrize("when", [-0.2, -0.05, -0.002, 0.0, 0.002, 0.02])
def test_every_pixel_is_finite(when):
    wave = simulate(35.6, 30.6, 1.4)
    with np.errstate(all="raise", under="ignore"):
        picture = render(holes_at(wave, when), 320, 108, 17.0)
    assert picture.max() > 150

"""The simulated wave: physics that must hold whatever the recording says."""

import numpy as np
import pytest
from make_video import END_S, START_S, playback
from matching import DEFAULT
from scipy.integrate import quad
from waveform import SUN_S, redshift, remnant, simulate, x_rate


@pytest.fixture(scope="module")
def wave():
    return simulate(*DEFAULT)


def test_separation_shrinks_from_about_900_km_to_below_400(wave):
    shown = (wave.time >= START_S) & (wave.time <= 0)
    separation = wave.separation_km[shown]
    assert (np.diff(separation) < 0).all()
    assert 700 < separation[0] < 1200
    assert separation[-1] < 400


def test_separation_is_kepler(wave):
    # Independent SI calculation, G M_sun from the IAU.
    orbit = np.pi * wave.wave_frequency * (1 + wave.z)
    expected = (1.32712440018e20 * sum(DEFAULT[:2]) / orbit**2) ** (1 / 3) / 1000
    np.testing.assert_allclose(wave.separation_km, expected, rtol=1e-6)


def test_wave_has_twice_the_orbital_frequency(wave):
    """Count the wave's zero crossings and compare them with the turns of the drawn holes."""
    from scene import holes_at

    rate = 16384
    strain = wave.quadratures(4 * rate, rate)[0]
    when = (np.arange(4 * rate) - 2 * rate) / rate
    inside = (when > -0.2) & (when < -0.001)
    crossings = np.count_nonzero(np.diff(np.sign(strain[inside])))
    first = np.array([holes_at(wave, t).positions[0] for t in when[inside]])
    turns = np.ptp(np.unwrap(np.arctan2(first[:, 1], first[:, 0]))) / (2 * np.pi)
    assert crossings / 2 == pytest.approx(2 * turns, abs=0.51)


def test_inspiral_time_matches_direct_integration(wave):
    """RK4 against the integral of dx / (dx/dt)."""
    eta = wave.mass1 * wave.mass2 / (wave.mass1 + wave.mass2) ** 2
    unit = wave.total_s * (1 + wave.z)
    start = float((wave.at(wave.omega, -0.2) * wave.total_s) ** (2 / 3))
    elapsed = quad(lambda x: 1 / x_rate(x, eta), start, 0.26)[0] * unit
    assert elapsed == pytest.approx(wave.attach_time + 0.2, rel=1e-5)


def test_plunge_joins_smoothly(wave):
    join = int(np.searchsorted(wave.time, wave.attach_time))
    slope = np.gradient(wave.omega, wave.time)
    # Extrapolate the slope to the join from each side.
    before = 2 * slope[join - 2] - slope[join - 4]
    after = 2 * slope[join + 2] - slope[join + 4]
    assert after == pytest.approx(before, rel=0.02)
    assert wave.amplitude[join + 1] == pytest.approx(wave.amplitude[join], rel=0.02)


def test_ringdown_has_the_fitted_frequency_and_damping(wave):
    late = (wave.time > 0.03) & (wave.time < 0.05)
    unit = wave.total_s * (1 + wave.z)
    assert wave.wave_frequency[late][-1] == pytest.approx(wave.remnant.omega / (2 * np.pi * unit), rel=1e-3)
    decay = np.polyfit(wave.time[late], np.log(wave.amplitude[late]), 1)[0]
    assert -1 / decay == pytest.approx(wave.remnant.damping_time * unit, rel=0.01)


def test_remnant_agrees_with_numerical_relativity():
    # Equal masses, no spin: M_f = 0.9516 M, spin 0.6864 (Scheel et al. 2009, arXiv:0810.1767).
    final = remnant(0.25)
    assert final.mass == pytest.approx(0.9516, abs=0.002)
    assert final.spin == pytest.approx(0.6864, abs=0.003)
    # Berti et al. 2006: a hole with spin 0.6864 rings at about 0.53 / M_f.
    assert final.omega * final.mass == pytest.approx(0.529, abs=0.005)


def test_redshift_and_units():
    assert redshift(1.4) == pytest.approx(0.09, abs=0.003)  # LIGO: 0.09 at 410-440 Mpc
    assert SUN_S == pytest.approx(1.32712440018e20 / 299792458**3, rel=1e-6)


def test_clip_never_runs_backwards_and_slows_down(wave):
    times = playback(wave)
    assert times[0] >= START_S and times[-1] <= END_S
    steps = np.diff(times)
    assert (steps >= 0).all()
    assert (np.diff(steps[steps > 1e-9]) < 1e-6).all()
    assert np.count_nonzero(times == 0) == 1

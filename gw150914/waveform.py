"""Phase 2: the gravitational wave of two circling, non-spinning black holes.

Inspiral
    ``x = (G M w / c^3)^(2/3) = (v/c)^2`` loses energy at second post-Newtonian order
    (TaylorT4: Buonanno et al. 2009, arXiv:0907.0700), integrated with RK4 backwards
    from x = 0.26. The amplitude is the leading-order quadrupole formula.
Plunge and ringdown
    The Backwards-One-Body curve in its "news" form (McWilliams 2019, arXiv:1810.00040;
    Kankani & McWilliams 2025, arXiv:2510.25012). It leaves x = 0.26 with the frequency and
    its rate of change continuous and ends as the damped quasi-normal ringing.
Remnant
    Final spin: Barausse & Rezzolla 2009, arXiv:0904.2577. Final mass: Barausse, Morozova &
    Rezzolla 2012, arXiv:1206.3803. Frequency and damping of the ringing: Berti, Cardoso &
    Will 2006, arXiv:gr-qc/0512160, Table VIII (l = m = 2, n = 0).
Redshift
    Flat LCDM, Planck 2015 (arXiv:1502.01589): H0 = 67.74 km/s/Mpc, Omega_m = 0.3089.

Times are detector seconds with zero at the peak of the strain amplitude: "the merger".
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numba import njit

SUN_S = 4.925490947e-6  # G M_sun / c^3
C_KM_S = 299792.458
MPC_PER_GLY = 306.601394
H0, OMEGA_M = 67.74, 0.3089
X_ATTACH = 0.26
F_LOW_HZ = 20.0  # detector-frame start of the simulated wave, below the 35 Hz edge of the filter
MAX_DURATION_S = 10.0
RATE = 16384.0
RINGDOWN_S = 0.12

_Z = np.linspace(0, 1.5, 3001)
_INVERSE_E = 1 / np.sqrt(OMEGA_M * (1 + _Z) ** 3 + 1 - OMEGA_M)
_COMOVING = np.concatenate([[0], np.cumsum((_INVERSE_E[1:] + _INVERSE_E[:-1]) / 2 * np.diff(_Z))])
_LUMINOSITY_MPC = (1 + _Z) * _COMOVING * C_KM_S / H0


def redshift(distance_gly: float) -> float:
    """Redshift at a luminosity distance in billions of light years."""
    return float(np.interp(distance_gly * MPC_PER_GLY, _LUMINOSITY_MPC, _Z))


def chirp_mass(mass1: float, mass2: float) -> float:
    """Chirp mass, in the unit of the masses."""
    return (mass1 * mass2) ** 0.6 / (mass1 + mass2) ** 0.2


@dataclass(frozen=True)
class Remnant:
    """The final hole: mass and radiated energy as a fraction of M, spin, ringing in units of M."""

    mass: float
    spin: float
    omega: float
    damping_time: float


def remnant(eta: float) -> Remnant:
    """Final hole of a non-spinning pair with symmetric mass ratio ``eta``."""
    spin = eta * (2 * np.sqrt(3) - 3.5171 * eta + 2.5763 * eta**2)
    energy_isco = np.sqrt(8 / 9)  # test particle, non-spinning hole
    radiated = (1 - energy_isco) * eta + 4 * eta**2 * (4 * 0.04827 + energy_isco - 1)
    mass = 1 - radiated
    omega = (1.5251 - 1.1568 * (1 - spin) ** 0.1292) / mass
    quality = 0.7000 + 1.4187 * (1 - spin) ** -0.4990
    return Remnant(mass, spin, omega, 2 * quality / omega)


@njit(cache=True)
def x_rate(x: float, eta: float) -> float:
    """dx/dt, with t in units of G M / c^3, at second post-Newtonian order."""
    series = (
        1
        - (743 / 336 + 11 / 4 * eta) * x
        + 4 * np.pi * x**1.5
        + (34103 / 18144 + 13661 / 2016 * eta + 59 / 18 * eta**2) * x**2
    )
    return 64 / 5 * eta * x**5 * series


@njit(cache=True)
def _inspiral(eta: float, step: float, x_stop: float, max_steps: int) -> tuple[np.ndarray, np.ndarray]:
    """x and orbital phase from the attachment point backwards in time (RK4)."""
    xs, phases = np.empty(max_steps + 1), np.empty(max_steps + 1)
    x, phase = X_ATTACH, 0.0
    xs[0], phases[0] = x, phase
    count = 1
    while x > x_stop and count <= max_steps:
        k1 = x_rate(x, eta)
        x2 = x - step / 2 * k1
        k2 = x_rate(x2, eta)
        x3 = x - step / 2 * k2
        k3 = x_rate(x3, eta)
        x4 = x - step * k3
        k4 = x_rate(x4, eta)
        phase -= step / 6 * (x**1.5 + 2 * x2**1.5 + 2 * x3**1.5 + x4**1.5)
        x -= step / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        xs[count], phases[count] = x, phase
        count += 1
    return xs[:count], phases[:count]


@dataclass(frozen=True)
class Waveform:
    """A simulated wave on an even time grid (detector seconds, merger at zero)."""

    mass1: float
    mass2: float
    distance_gly: float
    z: float
    time: np.ndarray
    phase: np.ndarray  # orbital phase in radians; the wave has twice this phase
    omega: np.ndarray  # source-frame orbital angular speed in rad/s
    amplitude: np.ndarray  # strain for a face-on pair straight above the detector
    attach_time: float
    remnant: Remnant

    @property
    def total_s(self) -> float:
        """Source-frame total mass as a time, G M / c^3 in seconds."""
        return (self.mass1 + self.mass2) * SUN_S

    @property
    def separation_km(self) -> np.ndarray:
        """Kepler separation r = (G M / w^2)^(1/3), with the source-frame orbital speed w."""
        return (self.total_s / self.omega**2) ** (1 / 3) * C_KM_S

    @property
    def wave_frequency(self) -> np.ndarray:
        """Frequency of the wave in the detector, in Hz: twice the redshifted orbital frequency."""
        return self.omega / np.pi / (1 + self.z)

    def at(self, values: np.ndarray, when: np.ndarray | float) -> np.ndarray:
        """One of the arrays above, interpolated at detector times ``when``."""
        return np.interp(when, self.time, values)

    def quadratures(self, size: int, rate: float) -> np.ndarray:
        """The wave at phase 0 and 90 degrees, shape (2, size), merger at sample ``size // 2``."""
        when = (np.arange(size) - size // 2) / rate
        ramp = np.clip((self.time - self.time[0]) / 0.1, 0, 1)
        fade = np.sin(np.pi / 2 * ramp) ** 2
        amplitude = np.interp(when, self.time, self.amplitude * fade, left=0, right=0)
        phase = 2 * np.interp(when, self.time, self.phase)
        return amplitude * np.array([np.cos(phase), np.sin(phase)])


def simulate(mass1: float, mass2: float, distance_gly: float) -> Waveform:
    """Wave of two non-spinning holes (source-frame solar masses, luminosity distance in Gly)."""
    total = mass1 + mass2
    eta = mass1 * mass2 / total**2
    z = redshift(distance_gly)
    unit = total * SUN_S * (1 + z)  # one G M / c^3 as seen by the detector, in seconds
    step = 1 / (RATE * unit)

    x_stop = (np.pi * F_LOW_HZ * unit) ** (2 / 3)
    x, phase = _inspiral(eta, step, x_stop, int(MAX_DURATION_S * RATE))
    x, phase = x[::-1], phase[::-1]
    omega = x**1.5

    final = remnant(eta)
    omega0, omega_end, tau = X_ATTACH**1.5, final.omega / 2, final.damping_time
    slope0 = 1.5 * np.sqrt(X_ATTACH) * x_rate(X_ATTACH, eta)
    # News form: w^2 = w0^2 + k [tanh u - tanh u0], u = (t - tp) / tau; continuity of w' fixes u0.
    tanh0 = 2 * omega0 * slope0 * tau / (omega_end**2 - omega0**2) - 1
    u0 = np.arctanh(tanh0)
    k = (omega_end**2 - omega0**2) / (1 - tanh0)

    since_attach = np.arange(1, int(RINGDOWN_S * RATE)) * step
    u = u0 + since_attach / tau
    omega_ring = np.sqrt(omega0**2 + k * (np.tanh(u) - tanh0))
    joined = np.concatenate([[omega0], omega_ring])
    phase_ring = np.cumsum((joined[1:] + joined[:-1]) / 2) * step
    relative = np.cosh(u0) / np.cosh(u) * omega0 / omega_ring  # |h| = |news| / frequency

    omega = np.concatenate([omega, omega_ring])
    phase = np.concatenate([phase, phase_ring])
    size = 4 * eta * unit * C_KM_S / (distance_gly * MPC_PER_GLY * 3.0856775815e19)
    amplitude = size * np.concatenate([x, X_ATTACH * relative])

    index = int(np.argmax(amplitude))
    before, top, after = amplitude[index - 1 : index + 2]
    peak = index + (before - after) / (2 * (before - 2 * top + after))
    time = (np.arange(len(omega)) - peak) / RATE
    return Waveform(
        mass1, mass2, distance_gly, z, time, phase, omega / (total * SUN_S), amplitude,
        float(time[len(x) - 1]), final,
    )  # fmt: skip

"""Shared fixtures. `synthetic` is SIMULATED noise with a planted wave; `real` is the LIGO recording."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from fetch_data import STRAIN, data_file  # noqa: E402
from matching import DEFAULT, Matcher  # noqa: E402
from strain import LIGO_CLOCK_GPS, Recording, load_recording  # noqa: E402
from waveform import simulate  # noqa: E402

PLANTED = {"merger": 0.9, "phase": 1.1, "scale": 0.7}


def synthetic_recording(seed: int = 1) -> Recording:
    """SIMULATED: 32 s of coloured Gaussian noise plus the default wave."""
    rate, size, start = 4096.0, 32 * 4096, LIGO_CLOCK_GPS - 15
    freq = np.fft.rfftfreq(size, 1 / rate)
    f = np.maximum(freq, 10)
    asd = 8e-24 * np.sqrt((45 / f) ** 8 + 1 + (f / 200) ** 2)
    white = np.fft.rfft(np.random.default_rng(seed).normal(size=size))
    noise = np.fft.irfft(white * asd * np.sqrt(rate / 2), size)
    cos_wave, sin_wave = simulate(*DEFAULT).quadratures(size, rate)
    wave = np.cos(PLANTED["phase"]) * cos_wave - np.sin(PLANTED["phase"]) * sin_wave
    offset = round((PLANTED["merger"] + 15) * rate) - size // 2
    return Recording(noise + PLANTED["scale"] * np.roll(wave, offset), start, rate)


@pytest.fixture(scope="session")
def synthetic() -> Matcher:
    return Matcher(synthetic_recording())


@pytest.fixture(scope="session")
def real() -> Matcher:
    try:
        data_file(STRAIN)
    except OSError as error:
        pytest.skip(f"cannot download the LIGO recording: {error}")
    return Matcher(load_recording())

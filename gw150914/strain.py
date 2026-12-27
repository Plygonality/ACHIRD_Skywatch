"""Phase 1: turn the raw Hanford recording into a clean one.

The cleaning is one zero-phase filter, applied in the frequency domain::

    cleaned = irfft( rfft(strain * edge_window) * |bandpass|^2 / ASD )

``|bandpass|^2`` of a Butterworth filter is what running it forwards and then
backwards does (zero phase), without the start-up transients. The same `Cleaner`
object is applied to the recording and to every simulated wave.
"""

from __future__ import annotations

from dataclasses import dataclass

import h5py
import numpy as np
from fetch_data import LIGO_OBSERVED, LIGO_PREDICTION, STRAIN, data_file
from scipy import signal

LIGO_CLOCK_GPS = 1126259462.0  # zero of the time column in LIGO's figure files
BAND_HZ = (35.0, 350.0)
SEGMENT_S = 4.0


@dataclass(frozen=True)
class Recording:
    """Strain (dimensionless) sampled at ``rate`` Hz from GPS time ``start``."""

    strain: np.ndarray
    start: float
    rate: float

    @property
    def time(self) -> np.ndarray:
        """Seconds on LIGO's figure clock (zero at GPS 1126259462)."""
        return self.start - LIGO_CLOCK_GPS + np.arange(len(self.strain)) / self.rate


def load_recording() -> Recording:
    """The 32 s Hanford recording."""
    with h5py.File(data_file(STRAIN), "r") as file:
        dataset = file["strain/Strain"]
        strain = dataset[()].astype(float)
        rate = 1.0 / float(dataset.attrs["Xspacing"])
        start = float(file["meta/GPSstart"][()])
    if not np.isfinite(strain).all():
        raise ValueError("the recording has gaps")
    return Recording(strain, start, rate)


def load_ligo_figure(name: str) -> tuple[np.ndarray, np.ndarray]:
    """Time (s, LIGO's clock) and strain (units of 1) of a published trace. VALIDATION ONLY."""
    if name not in (LIGO_OBSERVED, LIGO_PREDICTION):
        raise ValueError(name)
    time, strain = np.loadtxt(data_file(name), skiprows=1, unpack=True)
    return time, strain * 1e-21


class Cleaner:
    """Whitening and 35-350 Hz bandpass, with the noise level measured from ``recording``."""

    def __init__(self, recording: Recording):
        self.rate, self.size = recording.rate, len(recording.strain)
        segment = int(SEGMENT_S * self.rate)
        # Median over the segments: neither a glitch nor the event itself can move the noise level.
        self.psd_freq, self.psd = signal.welch(
            recording.strain, self.rate, "hann", segment, segment // 2, average="median"
        )
        self.freq = np.fft.rfftfreq(self.size, 1 / self.rate)
        asd = np.sqrt(np.interp(self.freq, self.psd_freq, self.psd))
        sos = signal.butter(4, BAND_HZ, "bandpass", fs=self.rate, output="sos")
        _, response = signal.sosfreqz(sos, self.freq, fs=self.rate)
        self.bandpass = np.abs(response) ** 2
        self.whitening = 1 / (asd * np.sqrt(self.rate / 2))
        self.edge_window = signal.windows.tukey(self.size, 2 * 0.5 * self.rate / self.size)

    def __call__(self, strain: np.ndarray) -> np.ndarray:
        """Cleaned strain, in standard deviations of the (unfiltered) whitened noise."""
        spectrum = np.fft.rfft(strain * self.edge_window) * self.whitening * self.bandpass
        return np.fft.irfft(spectrum, self.size)

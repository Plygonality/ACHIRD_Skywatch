"""Phase 3: slide the simulated wave over the cleaned recording, in time and phase."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from strain import BAND_HZ, Cleaner, Recording
from waveform import Waveform, simulate

DEFAULT = (35.6, 30.6, 1.4)  # solar masses, solar masses, billion light years
WINDOW_S = (-0.17, 0.04)  # part of the recording that is scored, around the detected merger
SEARCH_S = 0.03  # how far another wave may slide from the detected merger


@dataclass(frozen=True)
class Fit:
    """The best position of a wave on the recording."""

    score: float  # normalised correlation over the scored window, 0 to 1
    merger: float  # s on LIGO's clock
    phase: float  # rad, added to the phase of the wave
    scale: float  # fitted amplitude over that of a face-on pair straight above the detector
    prediction: np.ndarray  # cleaned and fitted wave on the samples of the recording


def correlation(a: np.ndarray, b: np.ndarray) -> float:
    """Normalised correlation of two zero-mean traces."""
    return float(a @ b / np.sqrt((a @ a) * (b @ b)))


class Matcher:
    """Finds the event with the default wave, then scores any wave against it."""

    def __init__(self, recording: Recording):
        self.recording = recording
        self.time = recording.time
        self.cleaner = Cleaner(recording)
        self.cleaned = self.cleaner(recording.strain)
        self.snr = self._snr(simulate(*DEFAULT))
        inside = slice(int(recording.rate), -int(recording.rate))  # the edges are faded out
        self.detected = float(self.time[inside][np.argmax(self.snr[inside])])
        first, last = np.searchsorted(self.time, self.detected + np.array(WINDOW_S))
        self.window = slice(int(first), int(last))

    def _snr(self, wave: Waveform) -> np.ndarray:
        """Matched-filter signal-to-noise ratio for a merger at each sample, over all 32 s."""
        cleaner, size = self.cleaner, self.cleaner.size
        band = (cleaner.freq >= BAND_HZ[0]) & (cleaner.freq <= BAND_HZ[1])
        data = np.fft.rfft(self.recording.strain * cleaner.edge_window) * cleaner.whitening * band
        waves = np.fft.rfft(wave.quadratures(size, cleaner.rate)) * cleaner.whitening
        filtered = np.fft.irfft(data * np.conj(waves), size)
        norm = np.sum(np.fft.irfft(waves[0] * band, size) ** 2)
        return np.roll(np.hypot(*filtered), size // 2) / np.sqrt(norm)

    def fit(self, wave: Waveform) -> Fit:
        """Slide ``wave`` in time and phase to its highest correlation with the recording."""
        rate, size = self.cleaner.rate, self.cleaner.size
        spectra = np.fft.rfft(wave.quadratures(size, rate) * self.cleaner.edge_window)
        spectra *= self.cleaner.whitening * self.cleaner.bandpass
        waves = np.fft.irfft(spectra, size)

        data = self.cleaned[self.window]
        reach = int(SEARCH_S * rate)
        # Row j of `slid` is the wave with its merger at sample first_merger + j.
        first_merger = int(np.searchsorted(self.time, self.detected)) - reach
        start = self.window.start - first_merger + size // 2
        rows = start - np.arange(2 * reach + 1)
        slid = np.lib.stride_tricks.sliding_window_view(waves, len(data), axis=1)[:, rows]
        power = _best_phase(slid, data)[0]
        best = int(np.clip(np.argmax(power), 1, 2 * reach - 1))
        left, top, right = power[best - 1 : best + 2]
        curve = left - 2 * top + right
        fraction = float(np.clip((left - right) / (2 * curve), -1, 1)) if curve < 0 else 0.0

        shift = (first_merger + best + fraction - size // 2) / rate
        moved = np.fft.irfft(spectra * np.exp(-2j * np.pi * self.cleaner.freq * shift), size)
        power, weights = _best_phase(moved[:, None, self.window], data)
        cos_weight, sin_weight = weights[:, 0]
        return Fit(
            score=float(np.sqrt(power[0] / (data @ data))),
            merger=float(self.time[0] + size // 2 / rate + shift),
            phase=float(np.arctan2(-sin_weight, cos_weight)),
            scale=float(np.hypot(cos_weight, sin_weight)),
            prediction=cos_weight * moved[0] + sin_weight * moved[1],
        )


def _best_phase(waves: np.ndarray, data: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Least-squares weights of the two quadratures, and the power of ``data`` they explain."""
    cos_data, sin_data = waves @ data
    cos_cos, sin_sin = np.einsum("qij,qij->qi", waves, waves)
    cos_sin = np.einsum("ij,ij->i", waves[0], waves[1])
    determinant = cos_cos * sin_sin - cos_sin**2
    weights = np.array([sin_sin * cos_data - cos_sin * sin_data, cos_cos * sin_data - cos_sin * cos_data])
    weights /= determinant
    return weights[0] * cos_data + weights[1] * sin_data, weights

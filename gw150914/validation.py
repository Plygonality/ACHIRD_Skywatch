"""Comparison with LIGO's own published traces. Nothing here feeds back into the pipeline."""

from __future__ import annotations

import numpy as np
from fetch_data import LIGO_PREDICTION
from matching import Matcher, correlation
from scipy.signal import windows
from strain import load_ligo_figure


def against_ligo(matcher: Matcher, name: str) -> float:
    """Correlation of the cleaned recording with one of LIGO's figure traces, at LIGO's own times.

    The published observed trace is clean already and is compared as it is. The published prediction
    is raw strain, so it goes through the same cleaning as the recording first.
    """
    time, strain = load_ligo_figure(name)
    covered = (matcher.time >= time[0]) & (matcher.time <= time[-1])
    trace = np.interp(matcher.time[covered], time, strain)
    if name == LIGO_PREDICTION:
        padded = np.zeros(matcher.cleaner.size)
        padded[covered] = trace * windows.tukey(len(trace), 0.05)  # 5 ms fades: no jump at the ends
        trace = matcher.cleaner(padded)[covered]
    return correlation(trace, matcher.cleaned[covered])

"""The LIGO recording (downloaded on first use)."""

import numpy as np
import pytest
from fetch_data import LIGO_OBSERVED, LIGO_PREDICTION
from make_figures import ridge, scan
from make_video import make_movie
from matching import DEFAULT
from scene import MERGE_S
from validation import against_ligo
from waveform import chirp_mass, simulate


def test_recording_is_the_one_asked_for(real):
    assert real.recording.start == 1126259447
    assert real.recording.rate == 4096
    assert len(real.recording.strain) == 32 * 4096


def test_cleaned_strain_agrees_with_ligo(real):
    assert against_ligo(real, LIGO_OBSERVED) > 0.95


def test_ligo_prediction_matches_cleaned_strain(real):
    assert against_ligo(real, LIGO_PREDICTION) > 0.8


def test_event_is_found_in_the_whole_recording(real):
    # Published: 14 September 2015, 09:50:45 UTC = GPS 1126259462.4 (arXiv:1602.03837).
    assert real.detected == pytest.approx(0.42, abs=0.01)
    quiet = np.abs(real.time - real.detected) > 0.5
    assert real.snr.max() > 2.5 * real.snr[quiet].max()


def test_simulated_wave_matches(real):
    fit = real.fit(simulate(*DEFAULT))
    assert fit.score > 0.75
    assert 0 < fit.scale <= 1  # a detector never sees more than the face-on wave


def test_masses_form_a_ridge(real):
    result = scan(real, 22, 52, 16)
    masses, scores = result["masses"], result["scores"]
    i, j = np.unravel_index(np.argmax(scores), scores.shape)
    heavy, light = np.meshgrid(masses, masses, indexing="ij")
    good = scores > scores.max() - 0.02
    chirp = chirp_mass(heavy, light)[good]
    difference = np.abs(heavy - light)[good]
    assert np.count_nonzero(good) > 5
    assert np.ptp(difference) > 3 * np.ptp(chirp)
    spread = ridge(real, chirp_mass(masses[i], masses[j]))
    assert spread["along_min"] > spread["across_max"] + 0.05


def test_video_shows_the_merger_at_the_peak_of_the_wave(real):
    movie = make_movie(real, 360)
    # One frame shows t = 0 exactly: there the simulated wave is strongest.
    assert np.count_nonzero(movie.times == 0) == 1
    assert movie.wave.at(movie.wave.amplitude, 0.0) == pytest.approx(movie.wave.amplitude.max(), rel=1e-4)
    # The red curve is that wave after cleaning. At t = 0 it is within 0.5 ms of a swing that is
    # as tall as its tallest, give or take 5%.
    curve = np.abs(movie.fit.prediction)
    near = np.abs(movie.trace_time) < 0.0005
    assert curve[near].max() > 0.95 * curve.max()
    # Cleaning moves the envelope a little; it still peaks while the two drawn holes become one.
    cleaner = real.cleaner
    envelope = np.hypot(*[cleaner(q) for q in movie.wave.quadratures(cleaner.size, cleaner.rate)])
    assert 0 <= (np.argmax(envelope) - cleaner.size // 2) / cleaner.rate < MERGE_S


def test_red_curve_ends_at_the_cursor(real):
    movie = make_movie(real, 360)
    index = int(np.argmin(np.abs(movie.times + 0.05)))
    bottom = movie.frame(index, smooth=False)[movie.top :].astype(int)
    red = (bottom[..., 0] > 150) & (bottom[..., 1] < 110)
    x0, y0, _, y1 = movie.layers[2]
    columns = np.flatnonzero(red[int(y0) : int(y1)].any(axis=0))
    assert columns.min() < x0 + 3
    assert abs(columns.max() - movie.cursor(movie.times[index])) < 5

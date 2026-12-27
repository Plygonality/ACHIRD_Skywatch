"""Figures and numbers of phases 1 and 3, and the mass scan. Writes ``results/``."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from fetch_data import CREDIT, LIGO_OBSERVED, LIGO_PREDICTION
from matching import DEFAULT, WINDOW_S, Fit, Matcher
from matplotlib.colors import LinearSegmentedColormap
from strain import load_recording
from validation import against_ligo
from waveform import Waveform, chirp_mass, simulate

OUT = Path(__file__).resolve().parent / "results"
SURFACE, INK, MUTED, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e1e0d9"
GREY, RED, BLUE = "#a3a29b", "#d03b3b", "#2a78d6"
BLUES = LinearSegmentedColormap.from_list("blues", ["#cde2fb", "#6da7ec", "#2a78d6", "#184f95", "#0d366b"])
STYLE = {
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "axes.edgecolor": GRID, "axes.labelcolor": MUTED, "axes.titlecolor": INK, "axes.titlelocation": "left",
    "axes.titlesize": 11, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.8,
    "xtick.color": MUTED, "ytick.color": MUTED, "xtick.major.size": 0, "ytick.major.size": 0,
    "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False, "legend.frameon": False,
    "axes.axisbelow": True, "savefig.dpi": 160,
}  # fmt: skip


def _save(figure: plt.Figure, name: str) -> None:
    figure.text(0.01, 0.006, CREDIT, fontsize=7, color=MUTED)
    figure.savefig(OUT / name)
    plt.close(figure)


def before_after(matcher: Matcher) -> None:
    """The recording before and after cleaning, and the noise level used."""
    figure, (raw, clean, noise) = plt.subplots(3, 1, figsize=(9, 9), layout="constrained")
    figure.get_layout_engine().set(rect=(0, 0.02, 1, 0.98), hspace=0.06)
    when = matcher.time - matcher.detected
    near = np.abs(when) < 0.5
    raw.plot(when[near], matcher.recording.strain[near] * 1e19, color=GREY, lw=1.2)
    raw.set(title="Before: raw strain. Slow seismic drifts hide the wave", ylabel="strain (10$^{-19}$)")
    clean.plot(when[near], matcher.cleaned[near], color=BLUE, lw=1.2)
    clean.set(title="After: whitened, 35-350 Hz, zero phase", ylabel="strain / noise level")
    clean.set_xlabel("time from the detected merger (s)")
    freq, asd = matcher.cleaner.psd_freq, np.sqrt(matcher.cleaner.psd)
    keep = (freq >= 10) & (freq <= 1700)
    noise.axvspan(35, 350, color="#cde2fb", alpha=0.6, lw=0)
    noise.loglog(freq[keep], asd[keep], color=INK, lw=1.0)
    noise.text(37, asd[keep].max() * 0.4, "band kept", color=MUTED, fontsize=9)
    noise.set(title="Noise level used for whitening (Welch, 4 s segments, median)", xlabel="frequency (Hz)")
    noise.set_ylabel("strain / $\\sqrt{Hz}$")
    _save(figure, "1_before_after.png")


def match_figure(matcher: Matcher, wave: Waveform, fit: Fit) -> None:
    """The simulated wave on the recording, what is left over, and the time-frequency path."""
    figure, (top, rest, path) = plt.subplots(
        3, 1, figsize=(9, 9), sharex=True, layout="constrained", height_ratios=(2, 1.2, 1.2)
    )
    figure.get_layout_engine().set(rect=(0, 0.02, 1, 0.98))
    when = 1000 * (matcher.time - fit.merger)
    near = (when > -200) & (when < 50)
    top.plot(when[near], matcher.cleaned[near], color=GREY, lw=1.6, label="Hanford recording, cleaned")
    top.plot(when[near], fit.prediction[near], color=RED, lw=2, label="simulated wave, same cleaning")
    top.legend(loc="upper left")
    top.set(title=f"Match {fit.score:.3f} (normalised correlation)", ylabel="strain / noise level")
    rest.plot(when[near], (matcher.cleaned - fit.prediction)[near], color=GREY, lw=1.4)
    rest.set(title="Recording minus simulation", ylabel="strain / noise level", ylim=top.get_ylim())
    inside = (wave.time > -0.2) & (wave.time < 0.03)
    path.plot(1000 * wave.time[inside], wave.wave_frequency[inside], color=INK, lw=2)
    path.set(title="Frequency of the simulated wave", ylabel="Hz", xlabel="time from the merger (ms)")
    _save(figure, "2_match.png")


def scan(matcher: Matcher, low: float = 12, high: float = 60, count: int = 49) -> dict:
    """Match for every pair of masses. Expect a ridge along constant chirp mass."""
    masses = np.linspace(low, high, count)
    scores = np.empty((count, count))
    for i, mass1 in enumerate(masses):
        for j in range(i + 1):  # the wave does not change when the masses swap
            fit = matcher.fit(simulate(mass1, masses[j], DEFAULT[2]))
            scores[i, j] = scores[j, i] = fit.score
    return {"masses": masses, "scores": scores}


def ridge(matcher: Matcher, best_chirp: float) -> dict[str, float]:
    """How much the match falls along, and across, the line of constant chirp mass."""
    along = []
    for ratio in np.linspace(0.6, 1.0, 9):
        mass1 = best_chirp * (1 + ratio) ** 0.2 / ratio**0.6
        along.append(matcher.fit(simulate(mass1, ratio * mass1, DEFAULT[2])).score)
    across = []
    for factor in (0.8, 1.25):
        equal = best_chirp * factor * 2**0.2
        across.append(matcher.fit(simulate(equal, equal, DEFAULT[2])).score)
    return {"along_min": min(along), "along_max": max(along), "across_max": max(across)}


def scan_figure(result: dict) -> None:
    """The scan as a map, with lines of constant chirp mass."""
    masses, scores = result["masses"], result["scores"]
    figure, axes = plt.subplots(figsize=(8, 7.2), layout="constrained")
    figure.get_layout_engine().set(rect=(0, 0.02, 1, 0.98))
    axes.grid(False)
    top = scores.max()
    levels = np.linspace(top - 0.30, top, 13)
    filled = axes.contourf(masses, masses, scores, levels, cmap=BLUES, extend="min")
    bar = figure.colorbar(filled, ax=axes, shrink=0.8, format="%.2f")
    bar.set_label("match", color=MUTED)
    bar.outline.set_visible(False)
    grid1, grid2 = np.meshgrid(masses, masses)
    lines = axes.contour(
        masses, masses, chirp_mass(grid1, grid2), [20, 24, 28, 32, 36, 40, 44], colors=INK, linewidths=0.9,
        linestyles="dashed",
    )  # fmt: skip
    axes.clabel(lines, fmt="%d", fontsize=9)
    i, j = np.unravel_index(np.argmax(np.tril(scores)), scores.shape)
    points = ((*DEFAULT[:2], "o", "default masses"), (masses[i], masses[j], "D", "best in this scan"))
    for x, y, marker, label in points:
        axes.plot(x, y, marker, color=RED, ms=10, mec=SURFACE, mew=2, label=label, ls="none")
    axes.legend(loc="upper right", frameon=True, facecolor=SURFACE, edgecolor=GRID, framealpha=1)
    axes.set(xlabel="mass 1 (solar masses)", ylabel="mass 2 (solar masses)", aspect="equal")
    axes.set_title("A ridge, not a point: many pairs match equally well\ndashed: constant chirp mass")
    _save(figure, "3_mass_scan.png")


def main() -> None:
    OUT.mkdir(exist_ok=True)
    plt.rcParams.update(STYLE)
    matcher = Matcher(load_recording())
    wave = simulate(*DEFAULT)
    fit = matcher.fit(wave)
    before_after(matcher)
    match_figure(matcher, wave, fit)
    result = scan(matcher)
    scan_figure(result)
    best = result["scores"].max()
    i, j = np.unravel_index(np.argmax(np.tril(result["scores"])), result["scores"].shape)
    best_chirp = chirp_mass(result["masses"][i], result["masses"][j])
    numbers = {
        "match_default": fit.score,
        "scored_window_s": WINDOW_S,
        "merger_gps": 1126259462 + fit.merger,
        "matched_filter_snr": float(matcher.snr.max()),
        "fitted_amplitude_over_face_on": fit.scale,
        "remnant_solar_masses": float(wave.remnant.mass * sum(DEFAULT[:2])),
        "remnant_spin": float(wave.remnant.spin),
        "redshift": wave.z,
        "scan_best": {"mass1": result["masses"][i], "mass2": result["masses"][j], "match": best},
        "ridge": ridge(matcher, best_chirp),
        "ligo_observed_correlation": against_ligo(matcher, LIGO_OBSERVED),
        "ligo_prediction_correlation": against_ligo(matcher, LIGO_PREDICTION),
    }
    text = json.dumps(numbers, indent=2, default=float)
    (OUT / "numbers.json").write_text(text + "\n")
    print(text)


if __name__ == "__main__":
    main()

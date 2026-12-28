"""Injection and recovery on a real (or synthetic) observation.

Artificial sources are added to a **copy** of the observation's pixels, the
same ACHIRD pipeline is run on the original and on the injected copy, and the
injections are matched one-to-one (``validation.matching``) to detections.

Observatory awareness
---------------------
* The injected profile uses the PSF FWHM measured in the image (or the
  observation's PSF/beam), never a Roman default. A user-supplied PSF image
  (e.g. from STPSF/WebbPSF) can replace the Gaussian.
* Fluxes are in the image's own unit (total flux summed over pixels), the same
  unit the catalogue measures in, so photometric recovery is a like-for-like
  ratio. This fixes RomanRecover finding B-04 for ACHIRD's engine.
* Positions avoid masked pixels, the border and each other. They do not avoid
  existing sources: in a crowded image only the emptiest gaps would be left,
  which is not where the sources of interest are. Every injection is labelled
  with its surroundings instead (``crowding``) and completeness is given per
  class. ``min_separation_px`` keeps a distance from existing sources as well.
* No extra shot noise is added for the injected flux unless ``add_poisson``
  is set and the image unit is a count unit (electron/DN/counts) — rates
  would need the exposure time and gain. Without it, bright-end completeness
  and photometric scatter are slightly optimistic; the report states this.

Two signal-to-noise ratios are given for a perfect PSF fit: ``snr_proxy`` with the
median noise of the whole image, and ``snr_local`` with the noise around the
injection, which includes the structure it lies on. In the arm of a galaxy the
two differ by a factor of ten or more.

A detection only counts as a recovery if it was not there before, or became
brighter by about the injected flux. ``outcome`` says what happened to every
injection.

False positives are estimated by baseline subtraction (RomanRecover policy):
a detection in the injected run that matches neither an injection nor a
baseline detection is a *candidate* false positive under that assumption.
"""

from __future__ import annotations

import dataclasses
import logging
from dataclasses import dataclass, field
from typing import Any

import numpy as np
import pandas as pd

from achird.core.errors import InvalidDataError
from achird.core.provenance import utc_now
from achird.models.observation import Observation
from achird.pipeline import AnalysisConfig, AnalysisResult, analyze
from achird.processing.background import local_background
from achird.validation.matching import match_positions
from achird.validation.statistics import completeness

logger = logging.getLogger(__name__)
GAUSS_FWHM = 2.0 * np.sqrt(2.0 * np.log(2.0))
N_STAMPS = 12  # injections shown before, after and as a difference
OUTCOMES = {
    "RECOVERED": "found within the matching radius",
    "BELOW_THRESHOLD": "no pixel of a detection at the injected position",
    "MERGED_WITH_SOURCE": "part of the detection of a source that was already there",
    "IN_EXTENDED_REGION": "part of a large extended region, not separated from it",
    "CENTROID_OFFSET": "a new detection covers the position, but its centre lies outside the radius",
}
CROWDING = {
    "OPEN": "no detection at the position, and none within 4 × FWHM",
    "CROWDED": "an existing source within 4 × FWHM",
    "ON_SOURCE": "on the pixels of an existing source",
    "ON_STRUCTURE": "on an extended region, such as a spiral arm",
}
COUNT_UNITS = {"electron", "electrons", "e-", "dn", "adu", "count", "counts"}


@dataclass
class InjectionConfig:
    n_per_trial: int = 40
    n_trials: int = 3
    flux_min: float | None = None  # image units; default from noise
    flux_max: float | None = None
    snr_min: float = 2.0  # used only when flux_min/max are None
    snr_max: float = 50.0
    fwhm_px: float | None = None
    match_radius_px: float | None = None
    min_separation_px: float | None = None
    edge_margin_px: float = 10.0
    add_poisson: bool = False
    seed: int = 1234
    n_bins: int = 8
    psf_image: Any = field(default=None, repr=False)


def with_science(obs: Observation, science: np.ndarray, note: str) -> Observation:
    """New Observation with replaced pixels and an explicit provenance note."""
    prov = dataclasses.replace(obs.provenance, notes=[*obs.provenance.notes, note])
    new = dataclasses.replace(
        obs,
        science=np.array(science, copy=True),
        provenance=prov,
        product_type=f"{obs.product_type or 'IMAGE'}+INJECTED",
        metadata={**obs.metadata, "injection": note},
    )
    return new


def _stamp(image, x, y, flux, fwhm, psf_image=None):
    if psf_image is not None:
        psf = np.asarray(psf_image, float)
        psf = psf / psf.sum()
        from scipy.ndimage import shift as nd_shift

        h, w = psf.shape
        x0, y0 = int(np.floor(x)) - w // 2, int(np.floor(y)) - h // 2
        shifted = nd_shift(psf, (y - np.floor(y), x - np.floor(x)), order=3, mode="constant")
        ys, xs = (
            slice(max(0, y0), min(image.shape[0], y0 + h)),
            slice(max(0, x0), min(image.shape[1], x0 + w)),
        )
        image[ys, xs] += flux * shifted[ys.start - y0 : ys.stop - y0, xs.start - x0 : xs.stop - x0]
        return
    sigma = fwhm / GAUSS_FWHM
    r = int(np.ceil(5 * sigma)) + 1
    x0, x1 = max(0, int(x) - r), min(image.shape[1], int(x) + r + 1)
    y0, y1 = max(0, int(y) - r), min(image.shape[0], int(y) + r + 1)
    yy, xx = np.mgrid[y0:y1, x0:x1]
    # pixel-integrated Gaussian (error functions) so total flux is exact for small sigma
    from scipy.special import erf

    s2 = np.sqrt(2) * sigma
    fx = 0.5 * (erf((xx + 0.5 - x) / s2) - erf((xx - 0.5 - x) / s2))
    fy = 0.5 * (erf((yy + 0.5 - y) / s2) - erf((yy - 0.5 - y) / s2))
    image[y0:y1, x0:x1] += flux * fx * fy


def _positions(rng, n, shape, mask, avoid_xy, margin, min_sep, avoid_sep):
    ny, nx = shape
    from scipy.spatial import cKDTree

    tree = cKDTree(avoid_xy) if len(avoid_xy) and avoid_sep else None
    chosen: list[tuple[float, float]] = []
    attempts = 0
    while len(chosen) < n and attempts < n * 200:
        attempts += 1
        x, y = rng.uniform(margin, nx - 1 - margin), rng.uniform(margin, ny - 1 - margin)
        if mask[int(round(y)), int(round(x))]:
            continue
        if tree is not None and tree.query([x, y])[0] < avoid_sep:
            continue
        if any(np.hypot(x - a, y - b) < min_sep for a, b in chosen):
            continue
        chosen.append((x, y))
    return np.array(chosen, dtype=float).reshape(-1, 2)


def run_injection_recovery(
    obs: Observation,
    config: InjectionConfig | None = None,
    analysis: AnalysisConfig | None = None,
    baseline: AnalysisResult | None = None,
) -> dict[str, Any]:
    config = config or InjectionConfig()
    analysis = analysis or AnalysisConfig()
    baseline = baseline or analyze(obs, analysis)
    fwhm = config.fwhm_px or baseline.run_record.get("psf_fwhm_px_used")
    if not fwhm:
        raise InvalidDataError("No PSF FWHM known or measurable; pass fwhm_px.")
    fwhm = float(fwhm)
    radius = config.match_radius_px or max(1.5, fwhm)
    min_sep = config.min_separation_px or 4 * fwhm
    rms = baseline.background.median_rms
    # flux at which a PSF-fitted point source reaches SNR s: s * rms * sqrt(4 pi sigma^2)
    nea = 4 * np.pi * (fwhm / GAUSS_FWHM) ** 2
    fmin = config.flux_min or config.snr_min * rms * np.sqrt(nea)
    fmax = config.flux_max or config.snr_max * rms * np.sqrt(nea)
    if not (np.isfinite(fmin) and np.isfinite(fmax) and 0 < fmin < fmax):
        raise InvalidDataError(f"Invalid injection flux range ({fmin}, {fmax}).")
    count_unit = (obs.unit or "").strip().lower() in COUNT_UNITS
    poisson = config.add_poisson and count_unit
    rng = np.random.default_rng(config.seed)
    existing = (
        baseline.catalog[["x_centroid", "y_centroid"]].to_numpy(float)
        if len(baseline.catalog)
        else np.empty((0, 2))
    )
    surroundings = _Surroundings(baseline, fwhm)
    # The injected stars must not change the kernel: a slightly different one shifts sources everywhere.
    kernel = baseline.run_record.get("detection", {}).get("kernel_fwhm_px")
    analysis = dataclasses.replace(analysis, kernel_fwhm_px=kernel or analysis.kernel_fwhm_px)
    rows = []
    false_pos = []
    stamps: list[dict[str, Any]] = []
    for trial in range(config.n_trials):
        xy = _positions(
            rng,
            config.n_per_trial,
            obs.shape,
            baseline.mask,
            existing,
            config.edge_margin_px,
            min_sep,
            config.min_separation_px,
        )
        logger.info("Injection trial %d of %d: %d sources.", trial + 1, config.n_trials, len(xy))
        fluxes = 10 ** rng.uniform(np.log10(fmin), np.log10(fmax), len(xy))
        added = np.zeros(obs.shape, dtype=np.float64)
        for (x, y), f in zip(xy, fluxes):
            _stamp(added, x, y, f, fwhm, config.psf_image)
        if poisson:
            added = rng.poisson(np.clip(added, 0, None)).astype(float)
        injected = with_science(
            obs,
            obs.science + added,
            (
                f"INJECTION TRIAL {trial}: {len(xy)} artificial point sources added by ACHIRD (seed "
                f"{config.seed})."
            ),
        )
        result = analyze(injected, analysis)
        trial_rows, n_false = _match_trial(xy, fluxes, result, baseline, surroundings, radius, fwhm)
        for rec in trial_rows:
            rec.update(trial=trial, snr_proxy=rec["flux_injected"] / (rms * np.sqrt(nea)))
            rec["snr_local"] = rec["flux_injected"] / (rec["local_noise"] * np.sqrt(nea))
        rows += trial_rows
        false_pos.append(n_false)
        if trial == 0:
            stamps = _stamps(trial_rows, baseline, result, int(np.ceil(6 * fwhm)))
    table = pd.DataFrame(rows)
    report = summarise(table, obs, config, fwhm, radius, fmin, fmax, poisson, count_unit, false_pos, baseline)
    report["stamps"] = stamps
    return report


class _Surroundings:
    """What the image looks like at the place of an injection, before the injection."""

    def __init__(self, baseline: AnalysisResult, fwhm: float) -> None:
        from scipy.spatial import cKDTree

        cat = baseline.catalog
        self.fwhm = fwhm
        self.labels = None if baseline.segmentation is None else np.asarray(baseline.segmentation.data)
        self.extended = set(_extended_labels(cat))
        xy = cat[["x_centroid", "y_centroid"]].to_numpy(float) if len(cat) else np.empty((0, 2))
        xy = xy[np.isfinite(xy).all(axis=1)]
        self.tree = cKDTree(xy) if len(xy) else None
        box = max(8, int(round(6 * fwhm)))
        _, self.noise = local_background(baseline.image, baseline.mask, box)

    def at(self, x: float, y: float) -> dict[str, Any]:
        column, row = int(round(x)), int(round(y))
        label = 0 if self.labels is None else int(self.labels[row, column])
        nearest = float(self.tree.query([x, y])[0]) if self.tree is not None else np.inf
        if label in self.extended:
            crowding = "ON_STRUCTURE"
        elif label:
            crowding = "ON_SOURCE"
        else:
            crowding = "CROWDED" if nearest < 4 * self.fwhm else "OPEN"
        return {
            "crowding": crowding,
            "nearest_source_px": nearest if np.isfinite(nearest) else np.nan,
            "local_noise": float(self.noise[row, column]),
        }


def _extended_labels(catalog: pd.DataFrame) -> list[int]:
    if "extended_region" not in catalog:
        return []
    return catalog.loc[catalog["extended_region"].astype(bool), "label"].astype(int).tolist()


def _match_trial(
    xy: np.ndarray,
    fluxes: np.ndarray,
    result: AnalysisResult,
    baseline: AnalysisResult,
    surroundings: _Surroundings,
    radius: float,
    fwhm: float,
) -> tuple[list[dict[str, Any]], int]:
    """One row per injection, and the number of detections that nothing explains."""
    cat, before = result.catalog, baseline.catalog
    columns = ["x_centroid", "y_centroid"]
    det_xy = cat[columns].to_numpy(float) if len(cat) else np.empty((0, 2))
    old_xy = before[columns].to_numpy(float) if len(before) else np.empty((0, 2))
    same = match_positions(det_xy, old_xy, radius)
    old_flux = np.zeros(len(det_xy))
    if same.n_matched:
        old_flux[same.truth_index] = before["aper_flux"].to_numpy(float)[same.detection_index]
    was_there = np.zeros(len(det_xy), bool)
    was_there[same.truth_index] = True
    m = match_positions(xy, det_xy, radius)
    lookup = {int(t): (int(d), float(s)) for t, d, s in zip(m.truth_index, m.detection_index, m.separation)}
    enclosed = 1 - 2 ** (-4 * (cat["aper_radius_px"].iloc[0] / fwhm) ** 2) if len(cat) else np.nan
    aperture = cat["aper_flux"].to_numpy(float) if len(cat) else np.empty(0)
    error = np.nan_to_num(cat["aper_flux_err"].to_numpy(float)) if len(cat) else np.empty(0)
    labels = None if result.segmentation is None else np.asarray(result.segmentation.data)
    extended = set(_extended_labels(cat))
    rows = []
    for i, ((x, y), flux) in enumerate(zip(xy, fluxes)):
        rec = {"x": x, "y": y, "flux_injected": flux, "recovered": False}
        rec["ambiguous"] = bool(m.n_candidate_detections[i] > 1)
        rec.update(surroundings.at(x, y))
        found, separation = lookup.get(i, (None, np.nan))
        gain = np.nan if found is None else aperture[found] - old_flux[found]
        if found is not None and (
            not was_there[found] or gain > max(0.5 * enclosed * flux, 2 * error[found])
        ):
            row = cat.iloc[found]
            rec.update(
                recovered=True,
                outcome="RECOVERED",
                dx=row["x_centroid"] - x,
                dy=row["y_centroid"] - y,
                separation=separation,
                segment_flux=row["segment_flux"],
                aper_flux=row["aper_flux"],
                aper_flux_corrected=row["aper_flux"] / enclosed if enclosed else np.nan,
                snr=row["snr"],
                x_err_px=row["x_err_px"],
            )
        else:
            label = 0 if labels is None else int(labels[int(round(y)), int(round(x))])
            rec["outcome"] = _why_lost(label, extended, rec["crowding"], found is not None)
        rows.append(rec)
    explained = set(m.detection_index.tolist()) | set(same.truth_index.tolist())
    return rows, len(det_xy) - len(explained)


def _why_lost(label: int, extended: set[int], crowding: str, near_old_source: bool) -> str:
    if not label:
        return "BELOW_THRESHOLD"
    if label in extended:
        return "IN_EXTENDED_REGION"
    return "MERGED_WITH_SOURCE" if near_old_source or crowding == "ON_SOURCE" else "CENTROID_OFFSET"


def _stamps(rows: list[dict[str, Any]], before: AnalysisResult, after: AnalysisResult, half: int) -> list:
    """Small images before, after and the difference; the brightest lost injections come first."""
    order = sorted(rows, key=lambda rec: (rec["recovered"], -rec["flux_injected"]))
    lost = [rec for rec in order if not rec["recovered"]]
    found = [rec for rec in order if rec["recovered"]]
    n_lost = max(N_STAMPS // 2, N_STAMPS - len(found))
    chosen = (lost[:n_lost] + found)[:N_STAMPS]
    out = []
    for rec in chosen:
        cx, cy = int(round(rec["x"])), int(round(rec["y"]))
        cut = (slice(max(0, cy - half), cy + half + 1), slice(max(0, cx - half), cx + half + 1))
        out.append(
            {
                **rec,
                "before": before.image[cut],
                "after": after.image[cut],
                "x0": cut[1].start,
                "y0": cut[0].start,
            }
        )
    return out


def _by_class(table: pd.DataFrame, column: str, names) -> list[dict[str, Any]]:
    groups = []
    for name in names:
        rows = table[table[column] == name]
        groups.append({column: name, **completeness(int(rows["recovered"].sum()), len(rows))})
    return groups


def _by_local_snr(table: pd.DataFrame) -> list[dict[str, Any]]:
    """Completeness against the local SNR, for the whole image and per crowding class."""
    edges = (0.0, 3.0, 5.0, 10.0, 20.0, 50.0, np.inf)
    out = []
    for low, high in zip(edges[:-1], edges[1:]):
        rows = table[(table["snr_local"] >= low) & (table["snr_local"] < high)]
        entry = {"snr_lo": low, "snr_hi": high if np.isfinite(high) else None}
        entry.update(completeness(int(rows["recovered"].sum()), len(rows)))
        for name in CROWDING:
            part = rows[rows["crowding"] == name]
            entry[name.lower()] = f"{int(part['recovered'].sum())}/{len(part)}"
        out.append(entry)
    return out


def summarise(
    table, obs, config, fwhm, radius, fmin, fmax, poisson, count_unit, false_pos, baseline
) -> dict[str, Any]:
    k, n = int(table["recovered"].sum()), int(len(table))
    norm = float((table["flux_injected"] / table["snr_proxy"]).median()) if n else np.nan
    edges = np.logspace(np.log10(fmin), np.log10(fmax), config.n_bins + 1)
    bins = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = (
            table[(table["flux_injected"] >= lo) & (table["flux_injected"] < hi)]
            if hi < edges[-1]
            else table[table["flux_injected"] >= lo]
        )
        c = completeness(int(sel["recovered"].sum()), int(len(sel)))
        c.update(flux_lo=float(lo), flux_hi=float(hi), snr_proxy_mid=float(np.sqrt(lo * hi) / norm))
        bins.append(c)
    f50 = _interp_level(bins, 0.5)
    rec = table[table["recovered"]]
    pos = {}
    phot = {}
    if len(rec):
        pos = {
            "median_dx_px": float(rec["dx"].median()),
            "median_dy_px": float(rec["dy"].median()),
            "rms_separation_px": float(np.sqrt(np.mean(rec["separation"] ** 2))),
            "median_separation_px": float(rec["separation"].median()),
            "rms_separation_px_snr_ge_10": float(
                np.sqrt(np.mean(rec.loc[rec["snr_proxy"] >= 10, "separation"] ** 2))
            )
            if (rec["snr_proxy"] >= 10).any()
            else None,
            "median_reported_err_px": float(rec["x_err_px"].median()),
        }
        bright = rec[rec["snr_proxy"] >= 10]

        def stats(col):
            ratio = (bright[col] / bright["flux_injected"]).replace([np.inf, -np.inf], np.nan).dropna()
            return (
                None
                if ratio.empty
                else {
                    "median_ratio": float(ratio.median()),
                    "p16": float(ratio.quantile(0.16)),
                    "p84": float(ratio.quantile(0.84)),
                    "n": int(ratio.size),
                }
            )

        phot = {
            "subset": "recovered injections with snr_proxy >= 10",
            "segment_flux_over_injected": stats("segment_flux"),
            "aperture_flux_corrected_over_injected": stats("aper_flux_corrected"),
            "definition": (
                "Both quantities in the image unit; aperture flux divided by the analytic Gaussian "
                "enclosed fraction."
            ),
            "status": "DEFINED",
        }
    return {
        "schema": "achird.injection_recovery/1",
        "utc": utc_now(),
        "observation": {
            "file": obs.provenance.filename,
            "observatory": obs.observatory,
            "instrument": obs.instrument,
            "filter": obs.filter_name,
            "data_kind": obs.data_kind.value,
            "unit": obs.unit,
        },
        "settings": {
            "fwhm_px": fwhm,
            "match_radius_px": radius,
            "flux_range": [float(fmin), float(fmax)],
            "n_per_trial": config.n_per_trial,
            "n_trials": config.n_trials,
            "seed": config.seed,
            "profile": "user PSF image"
            if config.psf_image is not None
            else "pixel-integrated Gaussian at measured FWHM",
            "poisson_noise_added": poisson,
            "noise_note": (
                "Poisson noise added to injected flux."
                if poisson
                else "No shot noise added for injected flux"
                + ("" if count_unit else " (image unit is not a count unit)")
                + "; completeness and photometric scatter are slightly optimistic at the bright end."
            ),
        },
        "overall": completeness(k, n),
        "completeness_by_flux": bins,
        "flux_at_50pct_completeness": f50,
        "completeness_by_local_snr": _by_local_snr(table),
        "completeness_by_crowding": _by_class(table, "crowding", CROWDING),
        "outcomes": {name: int((table["outcome"] == name).sum()) for name in OUTCOMES},
        "outcome_definitions": OUTCOMES,
        "crowding_definitions": CROWDING,
        "positional_accuracy": pos,
        "photometric_accuracy": phot,
        "false_positives": {
            "per_trial": false_pos,
            "assumption": (
                "Baseline subtraction: detections matching neither an injection nor a baseline detection."
            ),
            "note": "Candidate false positives under that assumption, not proven spurious detections.",
        },
        "baseline_n_sources": int(len(baseline.catalog)),
        "limitations": [
            "Completeness applies to point sources with this PSF; extended sources are less complete.",
            "Overall completeness depends on where the injections fall; compare per crowding class.",
            "Intervals assume independent Bernoulli trials.",
            "snr_proxy and snr_local are ideal PSF-fit SNRs from the background noise, not measured SNRs.",
        ],
        "table": table,
    }


def _interp_level(bins, level):
    x = [np.sqrt(b["flux_lo"] * b["flux_hi"]) for b in bins if b["completeness"] is not None]
    y = [b["completeness"] for b in bins if b["completeness"] is not None]
    for i in range(1, len(x)):
        if (y[i - 1] - level) * (y[i] - level) <= 0 and y[i] != y[i - 1]:
            lx = np.log10(x[i - 1]) + (level - y[i - 1]) * (np.log10(x[i]) - np.log10(x[i - 1])) / (
                y[i] - y[i - 1]
            )
            return float(10**lx)
    return None

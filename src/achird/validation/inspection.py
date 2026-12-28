"""Evidence-based candidate inspection (artefact screening).

Extracted and generalised from RomanArtifactLens (Plygonality, MIT). Each
check yields an ``Evidence`` item with a stable code, a severity, the measured
value, and the threshold. The overall review status is a *triage* aid:

* ``REVIEW_RECOMMENDED`` with ``artefact_evidence="STRONG"`` — e.g. an
  EXCLUSION DQ bit at the candidate centre, flat-topped saturated core,
  non-finite core.
* ``REVIEW_RECOMMENDED`` with ``artefact_evidence="MODERATE"`` — sharper than
  the PSF, DQ in aperture, edge proximity, noisy background, etc.
* ``NO_FLAGGED_CONCERNS_IN_AVAILABLE_CHECKS`` — no check fired. This is **not**
  evidence that the candidate is astrophysical.
* ``INSUFFICIENT_EVIDENCE`` — the position cannot be inspected.

DETECTOR_REFERENCE, GEOMETRIC and INFORMATIONAL DQ bits are reported as
context and do not count as artefact evidence on their own (ArtifactLens
finding C-05); a reference flag exactly at the centre of a source that is also
sharper than the PSF does (e.g. a documented hot pixel).
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any

import numpy as np

from achird.core import dq as dqmod
from achird.core.vocabulary import ReviewStatus
from achird.models.observation import Observation

STRONG, MODERATE, INFO = "STRONG", "MODERATE", "INFO"
GAUSS_FWHM = 2.0 * np.sqrt(2.0 * np.log(2.0))


@dataclass
class Evidence:
    code: str
    severity: str
    message: str
    value: Any = None
    threshold: Any = None


@dataclass
class InspectionResult:
    x: float
    y: float
    status: ReviewStatus
    artefact_evidence: str = "NONE"
    evidence: list[Evidence] = field(default_factory=list)
    measurements: dict[str, Any] = field(default_factory=dict)

    @property
    def codes(self) -> list[str]:
        return [e.code for e in self.evidence if e.severity != INFO]

    def to_dict(self) -> dict[str, Any]:
        return {
            "x": self.x,
            "y": self.y,
            "status": self.status.value,
            "artefact_evidence": self.artefact_evidence,
            "evidence": [asdict(e) for e in self.evidence],
            "measurements": self.measurements,
            "note": "Triage of instrumental-artefact indicators only; not an astrophysical classification.",
        }


def _cut(a, x, y, r):
    ny, nx = a.shape
    xi, yi = int(round(x)), int(round(y))
    y0, y1, x0, x1 = max(0, yi - r), min(ny, yi + r + 1), max(0, xi - r), min(nx, xi + r + 1)
    return a[y0:y1, x0:x1], (x0, y0)


def _gauss_fit(stamp, fwhm):
    """Fit amplitude+offset of a fixed-width Gaussian at the stamp peak; return residual fraction."""
    finite = np.isfinite(stamp)
    if finite.sum() < 9:
        return None
    yy, xx = np.indices(stamp.shape)
    py, px = np.unravel_index(np.nanargmax(np.where(finite, stamp, -np.inf)), stamp.shape)
    s = fwhm / GAUSS_FWHM
    g = np.exp(-((xx - px) ** 2 + (yy - py) ** 2) / (2 * s * s))
    A = np.c_[g[finite], np.ones(finite.sum())]
    coef, *_ = np.linalg.lstsq(A, stamp[finite], rcond=None)
    model = A @ coef
    resid = stamp[finite] - model
    signal = np.sum(np.abs(model - coef[1]))
    return float(np.sum(np.abs(resid)) / signal) if signal > 0 else None


def inspect_position(
    obs: Observation,
    x: float,
    y: float,
    image: np.ndarray | None = None,
    psf_fwhm_px: float | None = None,
    rms: float | None = None,
    row: dict | None = None,
) -> InspectionResult:
    """Run every check at one pixel position. ``row`` is the catalogue entry of the source, if any."""
    pixels = np.asarray(obs.science if image is None else image, float)
    fwhm = psf_fwhm_px or obs.resolution_fwhm_px() or 2.5
    r_ap = max(2, int(np.ceil(fwhm)))
    ny, nx = pixels.shape
    if not (0 <= int(round(x)) < nx and 0 <= int(round(y)) < ny):
        return InspectionResult(
            x,
            y,
            ReviewStatus.INSUFFICIENT_EVIDENCE,
            "UNKNOWN",
            [Evidence("AST-OUTSIDE", STRONG, "Position outside the image.")],
        )
    meas: dict[str, Any] = {}
    ev = _check_data_quality(obs, x, y, r_ap, meas)
    ev += _check_pixels(pixels, x, y, r_ap, fwhm, meas)
    ev += _check_uncertainty(obs, x, y, r_ap, meas)
    ev += _check_background(pixels, x, y, r_ap, rms, meas)
    if row is not None:
        ev += _check_shape(row, meas)
    ev += _check_reference_flag_at_sharp_source(obs, ev, meas)
    ev += _check_flat_top(pixels, x, y, rms, meas)
    ev += _check_psf_residual(pixels, x, y, r_ap, fwhm, row, meas)

    sev = {e.severity for e in ev}
    strength = STRONG if STRONG in sev else MODERATE if MODERATE in sev else "NONE"
    status = (
        ReviewStatus.REVIEW_RECOMMENDED
        if strength != "NONE"
        else ReviewStatus.NO_FLAGGED_CONCERNS_IN_AVAILABLE_CHECKS
    )
    return InspectionResult(float(x), float(y), status, strength, ev, meas)


# Each check returns its evidence and writes what it measured into ``meas``.


def _check_data_quality(obs: Observation, x, y, r_ap: int, meas: dict) -> list[Evidence]:
    if obs.dq is None:
        return [Evidence("AST-DQ-ABSENT", INFO, "No data-quality plane; DQ checks not possible.")]
    centre = int(obs.dq[int(round(y)), int(round(x))])
    ap, _ = _cut(obs.dq, x, y, r_ap)
    ap_bits = int(np.bitwise_or.reduce(ap.ravel().astype(np.int64))) if ap.size else 0
    meas["dq_centre"] = centre
    meas["dq_aperture_or"] = ap_bits
    if obs.dq_dictionary is None:
        if not centre:
            return []
        message = "Non-zero DQ at centre; no dictionary to interpret it."
        return [Evidence("AST-DQ-CENTRE-UNDOCUMENTED", MODERATE, message, centre)]
    ev = _check_dq_centre(obs.dq_dictionary, centre, meas)
    return ev + _check_dq_aperture(obs.dq_dictionary, ap_bits, meas["dq_centre_flags"])


def _check_dq_centre(d: dqmod.DQDictionary, centre: int, meas: dict) -> list[Evidence]:
    ev = []
    flags = d.decompose(centre)
    names = meas["dq_centre_flags"] = flags["named"]
    if flags["unknown_bit_values"]:
        message = f"Undocumented DQ bit(s) at centre: {flags['unknown_bit_values']}."
        ev.append(Evidence("AST-DQ-CENTRE-UNDOCUMENTED", MODERATE, message, centre))
    categories = {d.category_of(n) for n in names}
    if dqmod.EXCLUSION in categories:
        message = f"Exclusion-class DQ flag(s) at centre: {', '.join(names)}."
        ev.append(Evidence("AST-DQ-CENTRE-EXCLUSION", STRONG, message, centre))
    elif dqmod.EXPOSURE_CONDITION in categories or dqmod.RELIABILITY in categories:
        message = f"Condition/reliability DQ flag(s) at centre: {', '.join(names)}."
        ev.append(Evidence("AST-DQ-CENTRE-CONDITION", MODERATE, message, centre))
    return ev


def _check_dq_aperture(d: dqmod.DQDictionary, ap_bits: int, centre_names: list[str]) -> list[Evidence]:
    """Flags near the centre, and the flags anywhere that are no artefact evidence."""
    ev = []
    names = [n for n in d.decompose(ap_bits)["named"] if n not in centre_names]
    categories = {n: d.category_of(n) for n in names}
    significant = (dqmod.EXCLUSION, dqmod.EXPOSURE_CONDITION, dqmod.RELIABILITY)
    sig = [n for n, c in categories.items() if c in significant]
    if sig:
        message = f"DQ flag(s) inside the aperture: {', '.join(sig)}."
        ev.append(Evidence("AST-DQ-APERTURE", MODERATE, message, ap_bits))
    categories.update({n: d.category_of(n) for n in centre_names})
    context = (dqmod.DETECTOR_REFERENCE, dqmod.INFORMATIONAL, dqmod.GEOMETRIC)
    ref = [n for n, c in categories.items() if c in context]
    if ref:
        message = f"Reference/informational flags present (not artefact evidence): {', '.join(ref)}."
        ev.append(Evidence("AST-DQ-REFERENCE-ONLY", INFO, message))
    return ev


def _check_pixels(pixels: np.ndarray, x, y, r_ap: int, fwhm: float, meas: dict) -> list[Evidence]:
    """Missing pixel values, and the distance to the edge."""
    ev = []
    stamp, _ = _cut(pixels, x, y, r_ap)
    nonfinite = int((~np.isfinite(stamp)).sum())
    meas["nonfinite_in_aperture"] = nonfinite
    if nonfinite:
        core, _ = _cut(pixels, x, y, 1)
        sev = STRONG if (~np.isfinite(core)).any() else MODERATE
        ev.append(
            Evidence("AST-NONFINITE", sev, f"{nonfinite} non-finite pixel(s) near the candidate.", nonfinite)
        )
    ny, nx = pixels.shape
    xi, yi = int(round(x)), int(round(y))
    margin = min(xi, yi, nx - 1 - xi, ny - 1 - yi)
    meas["edge_distance_px"] = margin
    if margin < 3 * fwhm:
        ev.append(Evidence("AST-EDGE", MODERATE, "Within 3 PSF FWHM of the image edge.", margin, 3 * fwhm))
    return ev


def _check_uncertainty(obs: Observation, x, y, r_ap: int, meas: dict) -> list[Evidence]:
    sd = obs.stddev()
    if sd is None:
        return []
    su, _ = _cut(sd, x, y, r_ap)
    bad = ~np.isfinite(su) | (su <= 0)
    meas["uncertainty_bad_pixels"] = int(bad.sum())
    if bad.any():
        message = "Invalid (non-finite or non-positive) uncertainty in aperture."
        return [Evidence("AST-UNCERTAINTY", MODERATE, message, int(bad.sum()))]
    local = float(np.nanmedian(su))
    glob = float(np.nanmedian(sd))
    meas["uncertainty_local_over_global"] = local / glob if glob > 0 else None
    if glob > 0 and local / glob > 3:
        message = "Local uncertainty > 3× image median."
        return [Evidence("AST-UNCERTAINTY-HIGH", MODERATE, message, local / glob, 3)]
    return []


def _check_background(pixels: np.ndarray, x, y, r_ap: int, rms: float | None, meas: dict) -> list[Evidence]:
    ring, _ = _cut(pixels, x, y, 6 * r_ap)
    yy, xx = np.indices(ring.shape)
    cy, cx = (ring.shape[0] - 1) / 2, (ring.shape[1] - 1) / 2
    rr = np.hypot(xx - cx, yy - cy)
    ann = ring[(rr > 3 * r_ap) & (rr <= 6 * r_ap) & np.isfinite(ring)]
    if ann.size <= 20 or not rms:
        return []
    bkg_med = float(np.median(ann))
    bkg_std = float(1.4826 * np.median(np.abs(ann - bkg_med)))
    meas["local_background"] = bkg_med
    meas["local_background_scatter_over_rms"] = bkg_std / rms
    if bkg_std / rms > 2:
        message = "Local background scatter > 2× global RMS (crowding, halo or structure)."
        return [Evidence("AST-BACKGROUND", MODERATE, message, bkg_std / rms, 2)]
    return []


def _check_shape(row: dict, meas: dict) -> list[Evidence]:
    """The catalogue's size and elongation, against the PSF and the detector axes."""
    ev = []
    pf = row.get("peak_fraction_over_psf")
    fr = row.get("fwhm_over_psf")
    meas.update(peak_fraction_over_psf=pf, fwhm_over_psf=fr)
    wide = fr is not None and np.isfinite(fr) and fr > 1  # a star on a wide spiral arm also peaks like this
    if pf is not None and np.isfinite(pf) and pf > 2 and not wide:
        message = "Peak pixel holds > 2× the flux fraction a PSF would: cosmic ray / hot pixel signature."
        ev.append(Evidence("AST-SHARPER-THAN-PSF", MODERATE, message, pf, 2))
    elif fr is not None and np.isfinite(fr) and fr < 0.6:
        ev.append(Evidence("AST-SHARPER-THAN-PSF", MODERATE, "Profile narrower than 0.6× PSF FWHM.", fr, 0.6))
    elong, theta = row.get("elongation"), row.get("orientation")
    if elong is not None and theta is not None and np.isfinite(elong) and elong > 3:
        t = abs(((float(theta) + 90) % 180) - 90)
        if min(t, abs(90 - t)) < 5:
            message = (
                "Strongly elongated along a detector axis (bad column/row, bleed trail, diffraction spike)."
            )
            value = {"elongation": elong, "orientation_deg": float(theta)}
            ev.append(Evidence("AST-AXIS-ALIGNED-ELONGATION", MODERATE, message, value, 3))
    return ev


def _check_reference_flag_at_sharp_source(
    obs: Observation, found: list[Evidence], meas: dict
) -> list[Evidence]:
    """A reference flag counts when it coincides with a source that is sharper than the PSF."""
    d = obs.dq_dictionary
    centre_ref = [
        n
        for n in meas.get("dq_centre_flags", [])
        if d is not None and d.category_of(n) == dqmod.DETECTOR_REFERENCE
    ]
    if not centre_ref or not any(e.code == "AST-SHARPER-THAN-PSF" for e in found):
        return []
    message = (
        f"Detector-reference flag(s) {', '.join(centre_ref)} at the centre of a sharper-than-PSF source."
    )
    return [Evidence("AST-DQ-REFERENCE-COINCIDENT", MODERATE, message, centre_ref)]


def _check_flat_top(pixels: np.ndarray, x, y, rms: float | None, meas: dict) -> list[Evidence]:
    core, _ = _cut(pixels, x, y, 1)
    if not np.isfinite(core).all() or core.size != 9 or not core.max() > 0:
        return []
    pk = core.max()
    plateau = int((core >= 0.98 * pk).sum())
    meas["core_plateau_pixels"] = plateau
    if plateau >= 4 and (rms is None or pk > 20 * rms):
        message = "Flat-topped bright core (saturation or clipping)."
        return [Evidence("AST-FLAT-TOP", STRONG, message, plateau, 4)]
    return []


def _check_psf_residual(
    pixels: np.ndarray, x, y, r_ap: int, fwhm: float, row: dict | None, meas: dict
) -> list[Evidence]:
    stamp, _ = _cut(pixels, x, y, r_ap)
    resid = _gauss_fit(stamp, fwhm)
    meas["psf_residual_fraction"] = resid
    if resid is not None and resid > 0.6 and (row is None or (row.get("snr") or 0) >= 10):
        message = (
            "Large residual after a fixed-width PSF fit: resolved, blended, or non-stellar (not "
            "artefact evidence by itself)."
        )
        return [Evidence("AST-PSF-RESIDUAL", INFO, message, resid, 0.6)]
    return []


def inspect_candidates(result, max_candidates: int | None = None) -> list[InspectionResult]:
    """Inspect each candidate row of an ``AnalysisResult``."""
    rows = result.candidates if max_candidates is None else result.candidates.head(max_candidates)
    fwhm = result.run_record.get("psf_fwhm_px_used")
    rms = result.background.median_rms if result.background is not None else None
    out = []
    for _, r in rows.iterrows():
        out.append(
            inspect_position(
                result.observation,
                r["x_centroid"],
                r["y_centroid"],
                image=result.image,
                psf_fwhm_px=fwhm,
                rms=rms,
                row=r.to_dict(),
            )
        )
    return out

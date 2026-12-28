"""Width of the point-spread function (PSF), measured from stars in the image.

Instrument reference values (``achird.adapters.reference``) are approximate and
do not depend on position. Where an image contains enough bright, isolated
stars, their width is a better guide for the detection kernel, the apertures
and the artefact tests.

Method, on the background-subtracted pixels (not on detection segments, which
merge into large pieces in the arm of a spiral galaxy):

1. Local maxima that stand out ``MIN_PEAK_SNR`` times above the scatter of a
   ring around them, away from the edge and from masked pixels.
2. Without a second maximum of more than ``MAX_NEIGHBOUR`` of the peak nearby.
3. An elliptical Gaussian plus a constant, fitted to the core. Saturated (flat)
   and elongated sources and bad fits are left out.
4. The widths of stars are all the same and those of galaxies, clusters and
   knots are not. So the PSF is the densest group of widths (half-sample mode),
   which has to contain at least ``MIN_STARS`` sources.

The result is only used if it is plausible: within a factor of the reference
value of the instrument or, without one, narrow and consistent enough. Otherwise
the reference value is used, or the fallback kernel, and a warning says so.

Limitations: one width for the whole image, and a Gaussian core does not
describe the wings. It sizes kernels and apertures; it is no PSF model.
"""

from __future__ import annotations

import logging
from dataclasses import asdict, dataclass

import numpy as np
from scipy.ndimage import binary_dilation, gaussian_filter, maximum_filter
from scipy.optimize import least_squares

logger = logging.getLogger(__name__)
GAUSS_FWHM = 2.0 * np.sqrt(2.0 * np.log(2.0))
FALLBACK_FWHM_PX = 1.2 * GAUSS_FWHM

MIN_STARS = 5
MAX_FITS = 400  # the brightest ones; enough for a median
MIN_PEAK_SNR = 10.0
MAX_NEIGHBOUR = 0.3
MAX_ELONGATION = 1.4
MAX_RESIDUAL = 0.12  # rms of the fit residuals over the fitted peak
GROUP_WIDTH = 0.15  # stars are within 15% of the mode
PLAUSIBLE = (0.6, 1.7)  # of the reference value
# without a reference value
GENERIC_GUESSES_PX = (2.5, 5.0, 10.0)
GENERIC_RANGE_PX = (1.0, 20.0)
GENERIC_MIN_STARS = 8
GENERIC_MAX_SCATTER = 0.12


@dataclass
class PsfEstimate:
    """The measured width, the width that is used, and why."""

    status: str  # MEASURED | NOT_MEASURED | IMPLAUSIBLE | NOT_ATTEMPTED
    used_fwhm_px: float
    used_source: str
    reason: str
    fwhm_px: float | None = None  # measured
    scatter_px: float | None = None
    n_stars: int = 0
    n_fitted: int = 0
    reference_fwhm_px: float | None = None
    method: str = "densest group of Gaussian core widths of bright isolated sources"

    @property
    def warning(self) -> str | None:
        """What a reader has to know, or None when the PSF was measured or chosen by the user."""
        if self.status in ("NOT_MEASURED", "IMPLAUSIBLE"):
            return f"PSF: {self.reason} Used {self.used_fwhm_px:.2f} px ({self.used_source})."
        return None

    def to_dict(self) -> dict:
        return {**asdict(self), "warning": self.warning}


def choose_psf(
    image: np.ndarray, mask: np.ndarray, reference_px: float | None, reference_source: str = "reference value"
) -> PsfEstimate:
    """Measure the PSF and decide which width to use."""
    fallback = (reference_px, reference_source) if reference_px else (FALLBACK_FWHM_PX, "fallback kernel")
    guesses = (reference_px,) if reference_px else GENERIC_GUESSES_PX
    best: tuple[float, float, int, int] | None = None
    n_fitted = 0
    for guess in guesses:
        widths = star_widths(image, mask, guess)
        n_fitted = max(n_fitted, len(widths))
        group = densest_group(widths)
        # with a guess that is far too small, only the tops of the stars are fitted
        if len(group) >= MIN_STARS and (reference_px or np.median(group) <= 2.0 * guess):
            width = float(np.median(group))
            scatter = float(1.4826 * np.median(np.abs(group - width)))
            best = width, scatter, len(group), len(widths)
            break
    if best is None:
        reason = f"only {n_fitted} suitable stars, or their widths do not agree."
        return _report(PsfEstimate("NOT_MEASURED", *fallback, reason, None, None, 0, n_fitted, reference_px))
    width, scatter, n_stars, n_fitted = best
    problem = implausible(width, scatter, n_stars, reference_px)
    if problem:
        estimate = PsfEstimate(
            "IMPLAUSIBLE", *fallback, problem, width, scatter, n_stars, n_fitted, reference_px
        )
        return _report(estimate)
    reason = "agrees with the reference value" if reference_px else "consistent between stars"
    return PsfEstimate(
        "MEASURED",
        width,
        f"measured from {n_stars} stars",
        reason,
        width,
        scatter,
        n_stars,
        n_fitted,
        reference_px,
    )


def _report(estimate: PsfEstimate) -> PsfEstimate:
    logger.warning(estimate.warning)
    return estimate


def implausible(width: float, scatter: float, n_stars: int, reference_px: float | None) -> str | None:
    """Why this measurement cannot be the PSF, or None."""
    if reference_px:
        low, high = (factor * reference_px for factor in PLAUSIBLE)
        if not low <= width <= high:
            return f"measured {width:.2f} px, outside {low:.2f} to {high:.2f} px for this instrument."
        return None
    if not GENERIC_RANGE_PX[0] <= width <= GENERIC_RANGE_PX[1]:
        return f"measured {width:.2f} px, which is no usual PSF width."
    if n_stars < GENERIC_MIN_STARS or scatter > GENERIC_MAX_SCATTER * width:
        return f"measured {width:.2f} px from {n_stars} sources with a scatter of {scatter:.2f} px."
    return None


def densest_group(widths: np.ndarray) -> np.ndarray:
    """The widths around the half-sample mode of their logarithms."""
    if len(widths) < MIN_STARS:
        return np.empty(0)
    logs = np.sort(np.log(widths))
    part = logs
    while len(part) > max(3, MIN_STARS - 1):
        half = (len(part) + 1) // 2
        spans = part[half - 1 :] - part[: len(part) - half + 1]
        start = int(np.argmin(spans))
        part = part[start : start + half]
    centre = np.median(part)
    return np.exp(logs[np.abs(logs - centre) <= np.log1p(GROUP_WIDTH)])


def star_widths(image: np.ndarray, mask: np.ndarray, guess_px: float) -> np.ndarray:
    """FWHM in pixels of every bright, isolated, round source, from a fit to its core."""
    radius = max(3, int(np.ceil(1.5 * guess_px)))
    ring = max(radius + 3, int(np.ceil(4 * guess_px)))
    bad = np.asarray(mask, bool) | ~np.isfinite(image)
    pixels = np.where(bad, 0.0, image).astype(float)
    smooth = gaussian_filter(pixels, 0.5 * guess_px / GAUSS_FWHM)
    peaks = (smooth == maximum_filter(smooth, size=2 * max(1, round(guess_px / 2)) + 1)) & (smooth > 0)
    blocked = binary_dilation(bad, iterations=radius)
    blocked[:ring] = blocked[-ring:] = True
    blocked[:, :ring] = blocked[:, -ring:] = True
    y, x = np.nonzero(peaks)
    free = ~blocked[y, x]
    all_xy = np.c_[x, y]
    all_height = smooth[y, x]
    order = np.flatnonzero(free)[np.argsort(-all_height[free], kind="stable")]

    from scipy.spatial import cKDTree

    tree = cKDTree(all_xy) if len(all_xy) else None
    yy, xx = np.mgrid[-ring : ring + 1, -ring : ring + 1]
    distance = np.hypot(xx, yy)
    annulus, core = distance > 0.7 * ring, distance <= radius
    widths: list[float] = []
    tried = 0
    for i in order:
        if len(widths) >= MAX_FITS or tried >= 10 * MAX_FITS:
            break
        cx, cy = all_xy[i]
        stamp = pixels[cy - ring : cy + ring + 1, cx - ring : cx + ring + 1]
        sky = np.median(stamp[annulus])
        noise = 1.4826 * np.median(np.abs(stamp[annulus] - sky))
        height = stamp[ring, ring] - sky
        if not height > MIN_PEAK_SNR * noise:
            continue
        tried += 1
        near = [j for j in tree.query_ball_point(all_xy[i], ring) if j != i]
        if len(near) and (all_height[near] - sky).max() > MAX_NEIGHBOUR * (all_height[i] - sky):
            continue
        # a saturated star has a flat top: several pixels as bright as the peak
        if (stamp[core] - sky >= 0.98 * height).sum() >= 4:
            continue
        width = _fit_core(stamp[core] - sky, xx[core], yy[core], height, guess_px)
        if width:
            widths.append(width)
    return np.array(widths)


def _fit_core(values, x, y, height: float, guess_px: float) -> float | None:
    """The geometric mean FWHM of an elliptical Gaussian, or None for anything that is no star."""

    def model(p):
        a, x0, y0, cxx, cyy, cxy, sky = p
        u, v = x - x0, y - y0
        return a * np.exp(-0.5 * (cxx * u * u + 2 * cxy * u * v + cyy * v * v)) + sky

    inverse = (GAUSS_FWHM / guess_px) ** 2
    start = [1.0, 0.0, 0.0, inverse, inverse, 0.0, 0.0]
    try:
        fit = least_squares(lambda p: model(p) - values / height, start, method="lm", max_nfev=200)
    except ValueError:
        return None
    a, x0, y0, cxx, cyy, cxy, _ = fit.x
    eigen = np.linalg.eigvalsh([[cxx, cxy], [cxy, cyy]])
    if not (a > 0 and eigen[0] > 0) or np.hypot(x0, y0) > 1.0:
        return None
    if np.sqrt(eigen[1] / eigen[0]) > MAX_ELONGATION or np.sqrt(np.mean(fit.fun**2)) > MAX_RESIDUAL * a:
        return None
    return float(GAUSS_FWHM / (eigen[0] * eigen[1]) ** 0.25)

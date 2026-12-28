"""Threshold segmentation with deblending.

Ported from NGRST-Discovery-Toolkit ``ngrst/detect.py``: the image is
optionally convolved with a normalised Gaussian kernel and the per-pixel
threshold is ``threshold_sigma × RMS × ||kernel||₂``, which keeps the
threshold at ``threshold_sigma`` times the *filtered* noise for white noise.
The catalogue is measured on the unsmoothed image.

Kernel choice (fixes audit A-09): the kernel FWHM equals the resolution of
the observation (measured PSF → file/reference PSF → synthesised beam), in
pixels. If none is known the legacy 1.2 px sigma (≈2.8 px FWHM) is used and
the run record says ``kernel_source = 'fallback'``.

Interferometric images (an observation with a beam) are already convolved
with the beam and their noise is correlated, so no extra kernel is applied
and ``n_pixels`` is raised to half a beam area. The white-noise threshold
scaling does not hold for correlated noise; thresholds on radio images are
therefore approximate, and this is written into the run record.

Two scales: in the arm of a nearby galaxy the threshold is exceeded over tens of
thousands of connected pixels. Deblending such a piece takes very long, and it
only separates sources with more than ``deblend_contrast`` of the light of the
whole piece, so even bright stars in it are lost. Segments of more than
``LARGE_AREA`` times FWHM² are therefore searched again, at the same threshold
but above the local background and noise in boxes of ``FINE_BOX`` × FWHM. What
is found there becomes a source of its own. What is left of the segment stays
in the catalogue as an extended region.

Tiles: with ``tile_size`` the smoothed image and the local background are
computed in overlapping tiles, which needs less memory and reports progress.
Only the inside of a tile is used, where its edge has no influence. Labelling
and deblending see the whole image, so no source is cut at the edge of a tile
or counted twice.
"""

from __future__ import annotations

import inspect
import logging
import warnings
from dataclasses import dataclass

import numpy as np
from astropy.convolution import Gaussian2DKernel, convolve
from photutils.segmentation import SegmentationImage, deblend_sources, detect_sources
from photutils.utils.exceptions import NoDetectionsWarning

from achird.models.observation import Observation
from achird.processing.background import local_background

logger = logging.getLogger(__name__)
_DEBLEND_PARAMS = set(inspect.signature(deblend_sources).parameters)
GAUSS_FWHM = 2.0 * np.sqrt(2.0 * np.log(2.0))
FALLBACK_KERNEL_SIGMA = 1.2
LARGE_AREA = 125.0  # segments above this × FWHM² are searched on a fine scale
FINE_BOX = 6.0  # × FWHM, box of the local background
TILE_MARGIN_BOXES = 20  # further from the edge of a tile it has no measurable influence


@dataclass
class DetectionSettings:
    threshold_sigma: float = 3.0
    n_pixels: int = 5
    kernel_fwhm_px: float | None = None
    kernel_source: str = "fallback"
    deblend: bool = True
    deblend_contrast: float = 0.005
    noise_note: str = "white-noise threshold scaling"
    tile_size: int | None = None  # pixels; None = the whole image at once

    def to_dict(self) -> dict:
        return dict(self.__dict__)


def settings_for(
    obs: Observation,
    threshold_sigma: float = 3.0,
    n_pixels: int | None = None,
    kernel_fwhm_px: float | None = None,
    psf_fwhm_px: float | None = None,
    psf_source: str = "PSF",
) -> DetectionSettings:
    """Choose kernel and minimum area from what is known about the observation."""
    if obs.beam is not None and obs.pixel_scale_or_none():
        scale = obs.pixel_scale_or_none()
        beam_area_px = np.pi * obs.beam.major_arcsec * obs.beam.minor_arcsec / (4 * np.log(2)) / scale**2
        return DetectionSettings(
            threshold_sigma=threshold_sigma,
            n_pixels=n_pixels or max(3, int(np.ceil(0.5 * beam_area_px))),
            kernel_fwhm_px=None,
            kernel_source="none (image already beam-convolved)",
            noise_note="correlated noise over the beam; threshold scaling is approximate",
        )
    if kernel_fwhm_px is not None:
        fwhm, source = kernel_fwhm_px, "user"
    elif psf_fwhm_px is not None:
        fwhm, source = psf_fwhm_px, f"PSF, {psf_source}"
    elif obs.resolution_fwhm_px() is not None:
        fwhm, source = obs.resolution_fwhm_px(), f"observation PSF ({obs.psf_fwhm_arcsec.source})"
    else:
        fwhm, source = FALLBACK_KERNEL_SIGMA * GAUSS_FWHM, "fallback (no PSF information)"
    fwhm = max(float(fwhm), 1.0)
    default_npix = max(3, int(np.ceil(0.5 * np.pi * (fwhm / 2.0) ** 2)))
    return DetectionSettings(
        threshold_sigma=threshold_sigma,
        n_pixels=n_pixels or default_npix,
        kernel_fwhm_px=fwhm,
        kernel_source=source,
    )


def detection_image(
    image: np.ndarray, mask: np.ndarray, rms: np.ndarray, settings: DetectionSettings
) -> tuple[np.ndarray, np.ndarray]:
    if not settings.kernel_fwhm_px:
        return np.asarray(image, dtype=np.float64), settings.threshold_sigma * rms
    sigma = settings.kernel_fwhm_px / GAUSS_FWHM
    kernel = Gaussian2DKernel(x_stddev=sigma)
    kernel.normalize()
    scale = float(np.sqrt(np.sum(np.asarray(kernel.array) ** 2)))
    working = np.array(image, dtype=np.float64, copy=True)
    bad = np.asarray(mask, dtype=bool) | ~np.isfinite(working)
    working[bad] = np.nan  # interpolated by convolve, not treated as zero-valued sky
    smoothed = convolve(
        working,
        kernel,
        boundary="extend",
        nan_treatment="interpolate",
        normalize_kernel=True,
        preserve_nan=False,
    )
    return np.asarray(smoothed, dtype=np.float64), settings.threshold_sigma * rms * scale


def in_tiles(
    function, planes: tuple[np.ndarray, ...], tile_size: int | None, step: int, margin: int, what: str
):
    """``function(*planes)``, which returns two images, computed in overlapping tiles.

    Tiles start at multiples of ``step`` and overlap by ``margin`` on every side.
    """
    ny, nx = planes[0].shape
    if not tile_size or tile_size >= max(ny, nx):
        return function(*planes)
    size = max(step, tile_size // step * step)
    margin = -(-margin // step) * step
    out = np.empty((ny, nx)), np.empty((ny, nx))
    corners = [(y, x) for y in _starts(ny, size) for x in _starts(nx, size)]
    for number, (y, x) in enumerate(corners, 1):
        logger.info("%s: tile %d of %d", what, number, len(corners))
        y1 = ny if y == corners[-1][0] else y + size
        x1 = nx if x == corners[-1][1] else x + size
        y0, x0 = max(0, y - margin), max(0, x - margin)
        outer = slice(y0, min(ny, y1 + margin)), slice(x0, min(nx, x1 + margin))
        inner = slice(y - y0, y1 - y0), slice(x - x0, x1 - x0)
        for whole, part in zip(out, function(*(plane[outer] for plane in planes))):
            whole[y:y1, x:x1] = part[inner]
    return out


def _starts(length: int, size: int) -> list[int]:
    """Where the tiles begin. A remainder of less than half a tile joins the last one."""
    starts = list(range(0, length, size))
    if len(starts) > 1 and length - starts[-1] < size / 2:
        starts.pop()
    return starts


@dataclass
class Detection:
    """The segments, and which of them are the remains of a large region."""

    segmentation: SegmentationImage
    extended_labels: np.ndarray


def detect(
    image: np.ndarray, mask: np.ndarray, rms: np.ndarray, settings: DetectionSettings
) -> SegmentationImage | None:
    """Segment sources. Returns ``None`` when nothing is above threshold."""
    found = detect_two_scales(image, mask, rms, settings)
    return found.segmentation if found else None


def detect_two_scales(
    image: np.ndarray, mask: np.ndarray, rms: np.ndarray, settings: DetectionSettings
) -> Detection | None:
    """Segment sources, and search the large segments again on the scale of the PSF."""
    mask = np.asarray(mask, dtype=bool)
    det, segm = _above_threshold(image, mask, rms, settings)
    if segm is None:
        return None
    none = np.empty(0, dtype=int)
    if not settings.deblend:
        return Detection(segm, none)
    large = none
    if settings.kernel_fwhm_px:  # an image with a beam has no scale on which its noise is independent
        large = segm.labels[segm.areas > LARGE_AREA * settings.kernel_fwhm_px**2]
    if not len(large):
        return Detection(_deblend(det, segm, settings), none)

    first = np.asarray(segm.data)
    in_large = np.isin(first, large)
    labels = np.zeros(first.shape, dtype=np.int32)
    ordinary = np.where(in_large, 0, first)
    if ordinary.any():
        labels = np.array(_deblend(det, SegmentationImage(ordinary), settings).data, dtype=np.int32)

    box = max(8, int(round(FINE_BOX * settings.kernel_fwhm_px)))
    logger.info("Searching %d large regions on the scale of the PSF.", len(large))
    level, noise = in_tiles(
        lambda *planes: local_background(*planes, box),
        (image, mask),
        settings.tile_size,
        box,
        TILE_MARGIN_BOXES * box,
        "Local background",
    )
    fine_det, fine = _above_threshold(image - level, mask, noise, settings, skip=~in_large)
    small = np.zeros_like(labels)
    if fine is not None:
        small = np.array(_deblend(fine_det, fine, settings).data, dtype=np.int32)
        small = _merge_single_cores(small, first)
    labels = np.where(small > 0, small + labels.max(), labels)
    rest = np.where(small > 0, 0, np.where(in_large, first, 0))
    _, rest = np.unique(rest, return_inverse=True)
    rest = rest.reshape(first.shape)
    start = int(labels.max())
    combined = SegmentationImage(np.where(rest > 0, rest + start, labels).astype(np.int32))
    extended = np.unique(rest[rest > 0]) + start
    old = combined.labels
    combined.relabel_consecutive()
    return Detection(combined, np.searchsorted(old, extended) + 1)


def _merge_single_cores(small: np.ndarray, first: np.ndarray) -> np.ndarray:
    """Drop a fine source that is the only one in its segment: that is the core of one large galaxy."""
    labels, position = np.unique(small, return_index=True)
    parents = first.ravel()[position]
    parents, labels = parents[labels > 0], labels[labels > 0]
    values, counts = np.unique(parents, return_counts=True)
    single = labels[np.isin(parents, values[counts == 1])]
    return np.where(np.isin(small, single), 0, small)


def _above_threshold(
    image: np.ndarray,
    mask: np.ndarray,
    rms: np.ndarray,
    settings: DetectionSettings,
    skip: np.ndarray | None = None,
) -> tuple[np.ndarray, SegmentationImage | None]:
    margin = int(np.ceil(6 * (settings.kernel_fwhm_px or 0))) + 2
    det, threshold = in_tiles(
        lambda *planes: detection_image(*planes, settings),
        (image, mask, rms),
        settings.tile_size,
        1,
        margin,
        "Smoothing",
    )
    det = np.where(np.isfinite(det), det, 0.0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", NoDetectionsWarning)
        blocked = mask if skip is None else mask | skip
        return det, detect_sources(det, threshold, n_pixels=int(settings.n_pixels), mask=blocked)


def _deblend(det: np.ndarray, segm: SegmentationImage, settings: DetectionSettings) -> SegmentationImage:
    kwargs = {} if "n_threads" in _DEBLEND_PARAMS else {"progress_bar": False}
    return deblend_sources(
        det, segm, n_pixels=int(settings.n_pixels), contrast=settings.deblend_contrast, **kwargs
    )

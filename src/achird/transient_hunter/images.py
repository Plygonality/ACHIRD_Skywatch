"""Look at the best candidates in the calibrated images of both dates. About 200 MB per image."""

from __future__ import annotations

from pathlib import Path

import numpy as np

SPIKE = 0.55  # real Roman images: diffraction spikes 0.71 to 1.04, point sources up to 0.40


def pick(cand: dict, gap: float = 0.5) -> tuple[dict, dict]:
    """The brightest detection, and the deepest exposure of a date without any. If every date has one: the
    faintest detection.
    """
    points = sorted(cand["lc"], key=lambda p: p["mjd"])
    epoch = np.r_[0, np.cumsum(np.diff([p["mjd"] for p in points]) > gap)]
    detections = [p for p in points if p["mag"] is not None]
    seen = {e for e, p in zip(epoch, points) if p["mag"] is not None}
    without = [p for e, p in zip(epoch, points) if e not in seen]
    bright = min(detections, key=lambda p: p["mag"])
    faint = max(without, key=lambda p: p["limit"]) if without else max(detections, key=lambda p: p["mag"])
    return bright, faint


def _get(node, key: str):
    """An image consists of objects with attributes or of dictionaries, depending on what reads it."""
    return getattr(node, key) if hasattr(node, key) else node[key]


def stamp(model, ra: float, dec: float, half: int = 30) -> np.ndarray:
    """The surroundings of a position in nJy per pixel. Pixels that the pipeline calls unusable are NaN."""
    roman = getattr(model, "tree", {}).get("roman", model) if hasattr(model, "tree") else model
    meta = _get(roman, "meta")
    data, dq = (np.asarray(getattr(v, "value", v)) for v in (_get(roman, "data"), _get(roman, "dq")))
    photometry = _get(meta, "photometry")
    njy = float(_get(photometry, "conversion_megajanskys")) * float(_get(photometry, "pixel_area")) * 1e15
    x, y = (int(round(float(v))) for v in _get(meta, "wcs").invert(ra, dec))
    out = np.full((2 * half + 1,) * 2, np.nan)
    ys, xs = np.mgrid[y - half : y + half + 1, x - half : x + half + 1]
    ok = (ys >= 0) & (xs >= 0) & (ys < data.shape[0]) & (xs < data.shape[1])
    out[ok] = np.where(dq[ys[ok], xs[ok]] & 1, np.nan, data[ys[ok], xs[ok]].astype(float) * njy)
    return out


def measure(pixels: np.ndarray) -> tuple[float, float, float]:
    """Flux and error (nJy) of what is in the middle of a stamp, and how much it looks like a line: 0 for a
    point, 1 for a diffraction spike.
    """
    half = pixels.shape[0] // 2
    y, x = np.mgrid[-half : half + 1, -half : half + 1]
    r = np.hypot(x, y)
    aperture, ring = r <= 2.5, pixels[(r >= 5) & (r <= 9)]
    if np.isfinite(pixels[aperture]).mean() < 0.8 or np.isfinite(ring).mean() < 0.5:
        raise ValueError("too few usable pixels")
    sky = np.nanmedian(ring)
    flux = np.nansum(pixels[aperture] - sky)
    err = 1.4826 * np.nanmedian(np.abs(ring - sky)) * np.sqrt(aperture.sum())
    above_sky = np.nan_to_num(pixels - np.nanmedian(pixels[(r >= 10) & (r <= 20)]))
    core = above_sky[r <= 1.5].mean()
    return float(flux), float(err), float(_line(above_sky) / core) if core > 0 else 0.0


def _line(above_sky: np.ndarray) -> float:
    """The level of the brightest line through the middle, in any direction."""
    from scipy.ndimage import map_coordinates

    half = above_sky.shape[0] // 2
    distance, line = np.arange(4, 9), 0.0
    for angle in np.linspace(0, np.pi, 36, endpoint=False):
        dy, dx = np.sin(angle), np.cos(angle)
        sides = [
            np.median(
                map_coordinates(
                    above_sky, [half + side * distance * dy, half + side * distance * dx], order=1
                )
            )
            for side in (1, -1)
        ]
        line = max(line, min(sides))  # a line goes on at both sides
    return line


def compare(bright: np.ndarray, faint: np.ndarray, min_delta_mag: float) -> dict:
    """What two stamps say about a change: ``artefact``, ``note``, and ``delta_mag`` if the source is
    visible on both dates.
    """
    flux1, err1, line = measure(bright)
    flux0, err0, _ = measure(faint)
    text = f"{flux1:.0f} +/- {err1:.0f} nJy and {flux0:.0f} +/- {err0:.0f} nJy"
    if line > SPIKE:
        note = f"a line, such as the diffraction spike of a bright star, and not a point source ({text})"
        return dict(artefact=True, delta_mag=None, note=note)
    if flux1 < 5 * err1:
        note = f"not checked (too faint in the image to measure: {text})"
        return dict(artefact=False, delta_mag=None, note=note)
    delta_mag = 2.5 * np.log10(flux1 / flux0) if flux0 > 3 * err0 else None
    if flux1 - flux0 < 3 * np.hypot(err1, err0) or delta_mag is not None and delta_mag < min_delta_mag:
        note = f"no change: the source is there on both dates, but the catalogue misses it on one ({text})"
        return dict(artefact=True, delta_mag=delta_mag, note=note)
    note = (
        f"visible on one date only ({text})"
        if delta_mag is None
        else f"changed by {delta_mag:.2f} mag ({text})"
    )
    return dict(artefact=False, delta_mag=delta_mag, note=note)


def make(mast, cand: dict, path: Path, settings: dict) -> dict:
    """Save the picture of both dates, and return what :func:`compare` says."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 2, figsize=(7, 3.8), facecolor="#0b0b0b")
    stamps = []
    try:
        points = pick(cand, settings["epoch_gap_days"])
        for ax, point, label in zip(axes, points, ("bright", "faint or absent")):
            model = mast.image(point["name"])
            stamps.append(stamp(model, cand["ra"], cand["dec"]))
            if hasattr(model, "close"):
                model.close()
            _panel(ax, stamps[-1], point, label)
        fig.savefig(path, dpi=110, bbox_inches="tight", facecolor="#0b0b0b")
    finally:
        plt.close(fig)
    return compare(*stamps, settings["min_delta_mag"])


def _panel(ax, pixels: np.ndarray, point: dict, label: str) -> None:
    lo, hi = np.nanpercentile(pixels, [5, 99.5])
    ax.imshow(pixels, origin="lower", cmap="gray", vmin=lo, vmax=hi)
    for x0, y0, x1, y1 in ((30, 36, 30, 42), (36, 30, 42, 30)):
        ax.plot([x0, x1], [y0, y1], color="w", lw=1)
    brightness = f"{point['mag']:.2f}" if point["mag"] is not None else f"> {point['limit']:.2f}"
    ax.set_title(f"{label}: MJD {point['mjd']:.2f}\n{brightness} AB in the catalogue", color="w", fontsize=9)
    ax.axis("off")

"""Multi-wavelength and multi-epoch comparison of image observations.

Three operations:

``forced_photometry`` / ``associate``
    For every source detected in any band, measure aperture flux at the same
    sky position in every other band. Where the flux is below
    ``n_sigma_limit`` × its uncertainty, an **upper limit** is reported
    instead of a measurement. A non-detection in a shallower or lower-resolution
    image is not evidence of absence; each row records the depth that applies.

``compare_epochs``
    Two observations of the same field in the same band: sources are matched
    on the sky; for each one forced photometry in both epochs gives a flux
    change and its significance. Classes are ``NEW_IN_EPOCH2``,
    ``ABSENT_IN_EPOCH2``, ``VARIABLE``, ``STABLE``, ``NOT_COVERED_IN_OTHER``
    and ``EDGE_AFFECTED``: covered, but so close to the footprint edge or to
    unusable pixels of one epoch that the flux cannot be trusted. Its
    ``photometric_class`` still says what the fluxes alone would give, and
    ``reason`` explains every class.

    The significance contains a systematic error, estimated from the sources
    themselves: most do not vary, so the scatter of the bright ones beyond their
    noise is a fraction of the flux that this comparison cannot resolve
    (``delta_err_sys``). ``delta_err_stat`` is the noise alone, scaled up when the
    faint sources scatter more than it says.
    They are *photometric* labels on a 2-epoch comparison, not astrophysical
    classifications (a "new" source may be a moving object, a cosmic ray or a
    PSF difference). Different bands or instruments are refused unless
    ``allow_mixed=True`` (then labels carry ``CROSS_INSTRUMENT``).

``difference_image``
    One observation minus another, on the grid of the second. The PSFs are not
    matched.

Depth: the 5σ point-source limit in the image unit is
``5 × RMS × sqrt(4π σ_psf²)`` (optimal PSF-weighted noise-equivalent area).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import pandas as pd

from achird.core.errors import InvalidDataError
from achird.models.observation import Observation

GAUSS_FWHM = 2.0 * np.sqrt(2.0 * np.log(2.0))
EDGE_FWHM = 3.0  # sources closer than this × the PSF FWHM to unusable pixels are not trusted
MAX_SIZE_PX = 50.0  # an extended region is not one source, so its size is no reason to widen the margin
MIN_REFERENCES = 20  # sources needed to estimate a scatter


def point_source_limit(rms: float, fwhm_px: float | None, n_sigma: float = 5.0) -> float | None:
    if not fwhm_px or not np.isfinite(rms):
        return None
    nea = 4 * np.pi * (fwhm_px / GAUSS_FWHM) ** 2
    return float(n_sigma * rms * np.sqrt(nea))


@dataclass
class BandInfo:
    label: str
    observation: Observation
    rms: float
    fwhm_px: float | None
    image: np.ndarray | None = None  # background-subtracted image, when available
    mask: np.ndarray | None = None  # pixels that the analysis did not use

    @classmethod
    def from_result(cls, result, label: str | None = None) -> BandInfo:
        obs = result.observation
        return cls(
            label or _label(obs),
            obs,
            result.background.median_rms,
            result.run_record.get("psf_fwhm_px_used"),
            result.image,
            result.mask,
        )

    def valid(self) -> np.ndarray:
        """The pixels with a measurement: finite, not masked, and with exposure time in a drizzled image."""
        ok = np.isfinite(np.asarray(self.observation.science, dtype=float))
        if self.image is not None:
            ok &= np.isfinite(self.image)
        if self.mask is not None:
            ok &= ~np.asarray(self.mask, bool)
        weight = self.observation.extra_planes.get("wht")
        if weight is not None and np.shape(weight) == ok.shape:
            ok &= np.nan_to_num(np.asarray(weight, dtype=float)) > 0
        return ok

    def describe(self) -> dict[str, Any]:
        o = self.observation
        return {
            "band": self.label,
            "observatory": o.observatory,
            "instrument": o.instrument,
            "filter": o.filter_name,
            "wavelength_um": o.wavelength_um.value if o.wavelength_um.known else None,
            "pixel_scale_arcsec": o.pixel_scale_or_none(),
            "fwhm_px": self.fwhm_px,
            "fwhm_arcsec": (self.fwhm_px * o.pixel_scale_or_none())
            if self.fwhm_px and o.pixel_scale_or_none()
            else None,
            "unit": o.unit,
            "data_kind": o.data_kind.value,
            "limit_5sigma_point": point_source_limit(self.rms, self.fwhm_px),
        }


def _label(obs: Observation) -> str:
    return (
        "/".join(str(p) for p in (obs.observatory, obs.instrument, obs.filter_name) if p)
        or obs.provenance.filename
    )


def forced_photometry(
    band: BandInfo,
    ra: np.ndarray,
    dec: np.ndarray,
    radius_arcsec: float | None = None,
    n_sigma_limit: float = 3.0,
) -> pd.DataFrame:
    """Aperture flux at sky positions; upper limits where not significant."""
    from photutils.aperture import CircularAnnulus, CircularAperture, aperture_photometry

    o = band.observation
    ra, dec = np.atleast_1d(ra).astype(float), np.atleast_1d(dec).astype(float)
    rows = pd.DataFrame({"ra": ra, "dec": dec, "band": band.label})
    if not o.has_celestial_wcs:
        rows["status"] = "NO_WCS"
        return rows
    x, y = o.world_to_pixel(ra, dec)
    scale = o.pixel_scale_or_none()
    r = (radius_arcsec / scale) if (radius_arcsec and scale) else max(1.5, band.fwhm_px or 2.0)
    data = np.array(band.image if band.image is not None else o.science, dtype=float)
    finite = band.valid()
    ny, nx = data.shape
    inside = (x >= r) & (x < nx - r) & (y >= r) & (y < ny - r)
    rows["x"], rows["y"], rows["aper_radius_px"] = x, y, r
    flux = np.full(len(ra), np.nan)
    err = np.full(len(ra), np.nan)
    if inside.any():
        pos = np.c_[x[inside], y[inside]]
        ap = CircularAperture(pos, r)
        ann = CircularAnnulus(pos, 4 * r, 6 * r)
        work = np.where(finite, data, 0.0)
        phot = aperture_photometry(work, ap, mask=~finite)
        bkg = []
        for m in ann.to_mask(method="center"):
            vals = m.get_values(data, mask=~finite)
            bkg.append(np.median(vals) if vals.size > 5 else 0.0)
        bkg = np.asarray(bkg)
        flux[inside] = np.asarray(phot["aperture_sum"], float) - bkg * ap.area
        sd = o.stddev()
        if sd is not None:
            var = np.where(np.isfinite(sd), sd**2, 0.0)
            err[inside] = np.sqrt(np.asarray(aperture_photometry(var, ap)["aperture_sum"], float))
        else:
            err[inside] = band.rms * np.sqrt(ap.area)
    on_finite = np.zeros(len(ra), bool)
    for i in np.flatnonzero(inside):
        on_finite[i] = finite[int(round(y[i])), int(round(x[i]))]
    rows["flux"], rows["flux_err"] = flux, err
    sig = flux / err
    rows["significance"] = sig
    rows["status"] = np.select(
        [~inside | ~on_finite, sig >= n_sigma_limit], ["NOT_COVERED", "MEASURED"], "UPPER_LIMIT"
    )
    rows["upper_limit"] = np.where(
        rows["status"] == "UPPER_LIMIT", np.maximum(flux, 0) + n_sigma_limit * err, np.nan
    )
    rows["unit"] = o.unit
    return rows


def associate(
    results: list,
    labels: list[str] | None = None,
    radius_arcsec: float | None = None,
    n_sigma_limit: float = 3.0,
) -> pd.DataFrame:
    """Merge detections from several bands; forced photometry in every band."""
    bands = [BandInfo.from_result(r, (labels or [None] * len(results))[i]) for i, r in enumerate(results)]
    positions = []
    for b, r in zip(bands, results):
        c = r.catalog
        if len(c) and "ra" in c:
            positions.append(pd.DataFrame({"ra": c["ra"], "dec": c["dec"], "detected_in": b.label}).dropna())
    if not positions:
        raise InvalidDataError("No detections with celestial coordinates to associate.")
    allpos = pd.concat(positions, ignore_index=True)
    # merge positions closer than the largest resolution element among bands
    res = [b.describe()["fwhm_arcsec"] for b in bands]
    link = radius_arcsec or max([v for v in res if v] or [1.0])
    import astropy.units as u
    from astropy.coordinates import SkyCoord

    coords = SkyCoord(allpos["ra"].to_numpy() * u.deg, allpos["dec"].to_numpy() * u.deg)
    group = -np.ones(len(allpos), int)
    gid = 0
    idx1, idx2, _, _ = coords.search_around_sky(coords, link * u.arcsec)
    neighbours: dict[int, list[int]] = {}
    for a, b2 in zip(idx1, idx2):
        neighbours.setdefault(int(a), []).append(int(b2))
    for i in range(len(allpos)):
        if group[i] >= 0:
            continue
        stack = [i]
        while stack:
            k = stack.pop()
            if group[k] >= 0:
                continue
            group[k] = gid
            stack.extend(j for j in neighbours.get(k, []) if group[j] < 0)
        gid += 1
    allpos["group"] = group
    merged = (
        allpos.groupby("group")
        .agg(
            ra=("ra", "mean"),
            dec=("dec", "mean"),
            detected_in=("detected_in", lambda s: ",".join(sorted(set(s)))),
            n_members=("ra", "size"),
        )
        .reset_index()
    )
    for b in bands:
        fp = forced_photometry(
            b, merged["ra"].to_numpy(), merged["dec"].to_numpy(), n_sigma_limit=n_sigma_limit
        )
        for col in ("flux", "flux_err", "status", "upper_limit"):
            merged[f"{b.label}:{col}"] = fp[col].to_numpy()
    merged["link_radius_arcsec"] = link
    merged.attrs["bands"] = [b.describe() for b in bands]
    merged.attrs["note"] = (
        "Upper limits are 3σ at the position in that band's depth and resolution. A source "
        "seen in only one band is not thereby unusual: depth and wavelength differ."
    )
    return merged


def distance_to_edge(valid: np.ndarray, x, y) -> np.ndarray:
    """Pixels between each position and the nearest unusable pixel or the border. 0 outside the image."""
    from scipy.ndimage import distance_transform_edt

    distance = distance_transform_edt(np.pad(valid, 1))[1:-1, 1:-1]
    column, row = (np.nan_to_num(np.asarray(v, float), nan=-1).round().astype(int) for v in (x, y))
    inside = (column >= 0) & (row >= 0) & (column < valid.shape[1]) & (row < valid.shape[0])
    out = np.zeros(len(column))
    out[inside] = distance[row[inside], column[inside]]
    return out


def _robust_scatter(values: np.ndarray) -> tuple[float, float]:
    centre = float(np.median(values))
    return centre, float(1.4826 * np.median(np.abs(values - centre)))


def _significance(out: pd.DataFrame, usable: pd.Series) -> dict[str, Any]:
    """Add the change with its errors to ``out``. Returns how the systematic error was estimated.

    Faint sources tell how far the noise is underestimated, bright ones which fraction of the flux never
    repeats. Both use the median and the median deviation, so real variables hardly count.
    """
    flux1, flux2 = out["flux1"].to_numpy(float), out["flux2"].to_numpy(float)
    stat = np.hypot(out["flux_err1"], out["flux_err2"]).to_numpy(float)
    level = np.fmax(np.fmax(flux1, flux2), 0.0)
    with np.errstate(divide="ignore", invalid="ignore"):
        snr = np.sqrt(2) * level / stat
        change = (flux2 - flux1) / stat
        fraction = (flux2 - flux1) / level
    good = usable.to_numpy(bool) & np.isfinite(snr) & np.isfinite(change)
    faint, bright = good & (snr > 3) & (snr < 10), good & (snr >= 20)
    info: dict[str, Any] = {"n_faint": int(faint.sum()), "n_bright": int(bright.sum())}
    scale, relative = 1.0, 0.0
    if faint.sum() >= MIN_REFERENCES:
        scale = max(1.0, _robust_scatter(change[faint])[1])
    if bright.sum() >= MIN_REFERENCES:
        offset, spread = _robust_scatter(fraction[bright])
        noise = float(np.median(scale * stat[bright] / level[bright]))
        relative = float(np.sqrt(max(0.0, spread**2 - noise**2) + offset**2))
        info["median_fractional_change"] = offset
    info["status"] = "ESTIMATED" if min(info["n_faint"], info["n_bright"]) >= MIN_REFERENCES else "INCOMPLETE"
    info.update(noise_scale=scale, systematic_fraction=relative, min_references=MIN_REFERENCES)
    out["delta_flux"] = flux2 - flux1
    out["delta_err_stat"], out["delta_err_sys"] = scale * stat, relative * level
    total = np.hypot(out["delta_err_stat"], out["delta_err_sys"])
    out["delta_sigma_stat"], out["delta_sigma"] = change, out["delta_flux"] / total
    out["ratio"] = out["flux2"] / out["flux1"]
    return info


def _photometric_class(out: pd.DataFrame, n_sigma: float) -> np.ndarray:
    sig1, sig2 = out["flux1"] / out["flux_err1"], out["flux2"] / out["flux_err2"]
    return np.select(
        [
            (sig1 < 3) & (sig2 >= n_sigma) & (out["delta_sigma"] >= n_sigma),
            (sig2 < 3) & (sig1 >= n_sigma) & (out["delta_sigma"] <= -n_sigma),
            out["delta_sigma"].abs() >= n_sigma,
        ],
        ["NEW_IN_EPOCH2", "ABSENT_IN_EPOCH2", "VARIABLE"],
        "STABLE",
    )


def _reasons(out: pd.DataFrame, n_sigma: float) -> list[str]:
    """One sentence per source: why it has its class."""
    texts = []
    for row in out.itertuples():
        change = f"{row.delta_sigma:+.1f} sigma, {row.delta_sigma_stat:+.1f} without the systematic error"
        edge = min(row.edge_distance_px1, row.edge_distance_px2)
        if row.change_class == "NOT_COVERED_IN_OTHER":
            texts.append("outside the usable pixels of one epoch")
        elif row.change_class == "EDGE_AFFECTED":
            texts.append(f"{edge:.0f} px from unusable pixels in one epoch; by flux {row.photometric_class}")
        elif row.change_class == "STABLE" and abs(row.delta_sigma_stat) >= n_sigma:
            texts.append(f"change within the systematic error ({change})")
        elif row.change_class == "STABLE":
            texts.append("no significant change")
        else:
            texts.append(change)
    return texts


def compare_epochs(
    result1,
    result2,
    *,
    n_sigma: float = 5.0,
    match_radius_arcsec: float | None = None,
    allow_mixed: bool = False,
) -> pd.DataFrame:
    """Two-epoch comparison with forced photometry in both epochs."""
    o1, o2 = result1.observation, result2.observation
    same = (o1.observatory, o1.instrument, o1.filter_name) == (o2.observatory, o2.instrument, o2.filter_name)
    if not same and not allow_mixed:
        raise InvalidDataError(
            "Epochs differ in observatory/instrument/filter "
            f"({_label(o1)} vs {_label(o2)}); pass allow_mixed=True to compare anyway."
        )
    if o1.unit != o2.unit:
        raise InvalidDataError(
            f"Image units differ ({o1.unit} vs {o2.unit}); calibrate to a common unit first."
        )
    b1, b2 = BandInfo.from_result(result1, "epoch1"), BandInfo.from_result(result2, "epoch2")
    pos = pd.concat(
        [
            result1.catalog.reindex(columns=["ra", "dec", "fwhm"]).assign(origin="epoch1"),
            result2.catalog.reindex(columns=["ra", "dec", "fwhm"]).assign(origin="epoch2"),
        ],
        ignore_index=True,
    ).dropna(subset=["ra", "dec"])
    scale = o1.pixel_scale_or_none() or 0.1
    link = match_radius_arcsec or max(1.0, (b1.fwhm_px or 2.0)) * scale
    import astropy.units as u
    from astropy.coordinates import SkyCoord

    c = SkyCoord(pos["ra"].to_numpy() * u.deg, pos["dec"].to_numpy() * u.deg)
    keep = np.ones(len(pos), bool)
    e1 = (pos["origin"] == "epoch1").to_numpy()
    if e1.any() and (~e1).any():
        _, sep, _ = c[~e1].match_to_catalog_sky(c[e1])
        dup = np.flatnonzero(~e1)[sep.arcsec < link]
        keep[dup] = False
    src = pos[keep].reset_index(drop=True)
    out = src.copy()
    margin = np.full(len(src), np.inf)
    for tag, band in (("1", b1), ("2", b2)):
        f = forced_photometry(band, src["ra"].to_numpy(), src["dec"].to_numpy())
        out[f"flux{tag}"], out[f"flux_err{tag}"], out[f"status{tag}"] = f["flux"], f["flux_err"], f["status"]
        near = distance_to_edge(band.valid(), f["x"], f["y"])
        out[f"edge_distance_px{tag}"] = near
        margin = np.minimum(margin, near - EDGE_FWHM * (band.fwhm_px or 2.0))
    # a wide source reaches further, so half its size counts too
    margin -= 0.5 * out.pop("fwhm").fillna(0.0).clip(upper=MAX_SIZE_PX).to_numpy()
    covered = (out["status1"] != "NOT_COVERED") & (out["status2"] != "NOT_COVERED")
    systematics = _significance(out, covered & (margin >= 0))
    out["photometric_class"] = _photometric_class(out, n_sigma)
    out["change_class"] = np.select(
        [~covered, margin < 0], ["NOT_COVERED_IN_OTHER", "EDGE_AFFECTED"], out["photometric_class"]
    )
    out.loc[~covered, "photometric_class"] = "NOT_COVERED_IN_OTHER"
    out["reason"] = _reasons(out, n_sigma)
    if not same:
        out["change_class"] = out["change_class"] + ":CROSS_INSTRUMENT"
    out.attrs["systematics"] = systematics
    out.attrs["note"] = (
        "Two-epoch photometric labels at the stated significance. Systematics (PSF change, "
        "astrometric offset, calibration drift, cosmic rays) are not removed; inspect every case."
    )
    out.attrs["dates"] = [o1.observation_date, o2.observation_date]
    return out.sort_values("delta_sigma", key=np.abs, ascending=False).reset_index(drop=True)


def difference_image(
    obs1: Observation, obs2: Observation, scale: float = 1.0
) -> tuple[np.ndarray, dict[str, Any]]:
    """``obs2 − scale × obs1`` on obs2's grid (reprojected with ``reproject`` if grids differ).

    No PSF matching is performed; residuals around bright sources are expected.
    """
    info: dict[str, Any] = {"psf_matched": False, "scale": scale}
    if obs1.shape == obs2.shape and obs1.has_celestial_wcs and obs2.has_celestial_wcs:
        x, y = obs1.world_to_pixel(*obs2.pixel_to_world([0, obs2.shape[1] - 1], [0, obs2.shape[0] - 1]))
        if np.allclose([x[0], y[0], x[1], y[1]], [0, 0, obs2.shape[1] - 1, obs2.shape[0] - 1], atol=0.05):
            info["resampled"] = False
            return np.asarray(obs2.science, float) - scale * np.asarray(obs1.science, float), info
    try:
        from reproject import reproject_interp
    except ImportError as exc:
        from achird.core.errors import OptionalDependencyError

        raise OptionalDependencyError("reproject", "align", "resampling one epoch onto another") from exc
    arr, _ = reproject_interp((np.asarray(obs1.science, float), obs1.wcs), obs2.wcs, shape_out=obs2.shape)
    info["resampled"] = True
    info["method"] = (
        "reproject_interp (bilinear); flux per pixel assumed (surface-brightness units preserve, "
        "counts do not)"
    )
    return np.asarray(obs2.science, float) - scale * arr, info

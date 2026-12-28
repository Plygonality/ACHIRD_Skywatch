"""Island detection with elliptical Gaussian fits.

Errors are propagated through the least-squares fit with noise that is correlated like the synthesised beam
(:func:`propagate_errors`), over the pixels that were really fitted. The usual formulas of Condon (1997, PASP
109, 166), which NVSS, FIRST and PyBDSF use, are in :func:`condon_errors`. In simulated beam-correlated noise
they came out up to 30 % too small for positions, because least squares with equal weights is not the optimal
estimator there. Neither includes calibration, clean bias or the flux scale.
"""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from dataclasses import dataclass
from typing import NamedTuple

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.table import Table

from achird_radio.core.contracts import SOURCE_SCHEMA
from achird_radio.core.errors import InvalidDataError
from achird_radio.core.image import Beam, RadioImage
from achird_radio.core.units import FWHM_TO_SIGMA
from achird_radio.source_finding.background import rms_map
from achird_radio.source_finding.catalog import QualityFlag


@dataclass(frozen=True)
class FinderConfig:
    peak_sigma: float = 5.0  # an island needs one pixel above this
    island_sigma: float = 3.0  # islands extend down to this
    rms_box: int | None = None  # pixels; default 30 beams, at most a third of the image
    max_gauss: int = 5  # per island
    fix_shape: bool = False  # fit point sources only
    min_pixels_per_beam: float = 6.0

    def __post_init__(self) -> None:
        if not self.peak_sigma >= self.island_sigma > 0:
            raise InvalidDataError("peak_sigma must be at least island_sigma, and both positive.")


def condon_errors(peak: float, maj: float, mnr: float, pa: float, rms: float, beam: Beam) -> dict[str, float]:
    """1σ errors of a fitted Gaussian. Sizes are fitted (convolved) FWHM in arcsec; ``peak`` and ``rms``
    have the same unit.
    """
    tn2 = beam.maj * beam.min  # the noise correlation area is that of the beam
    base = maj * mnr / (4 * tn2) * (abs(peak) / rms) ** 2

    def inv_rho(am: float, an: float) -> float:
        return 1 / np.sqrt(base * (1 + tn2 / maj**2) ** am * (1 + tn2 / mnr**2) ** an)

    r_amp, r_maj, r_min = inv_rho(1.5, 1.5), inv_rho(2.5, 0.5), inv_rho(0.5, 2.5)
    f_maj, f_min, f_amp = np.sqrt(2) * r_maj, np.sqrt(2) * r_min, np.sqrt(2) * r_amp
    s_maj, s_min = f_maj * maj * FWHM_TO_SIGMA, f_min * mnr * FWHM_TO_SIGMA  # position errors along the axes
    p = np.radians(pa)
    diff = maj**2 - mnr**2
    e_pa = np.degrees(2 * r_min * maj * mnr / diff) if diff > 0 else 180.0
    return {
        "e_peak": f_amp * abs(peak),
        "e_maj": f_maj * maj,
        "e_min": f_min * mnr,
        "e_pa": float(min(e_pa, 180.0)),
        "f_total": float(np.sqrt(f_amp**2 + tn2 / (maj * mnr) * (f_maj**2 + f_min**2))),
        "e_ra": float(np.hypot(s_maj * np.sin(p), s_min * np.cos(p))),
        "e_dec": float(np.hypot(s_maj * np.cos(p), s_min * np.sin(p))),
    }


MAX_COVARIANCE_PIXELS = (
    3000  # the noise matrix of a larger island takes too much memory; those get Condon's errors
)


def _derived(p: np.ndarray, beam: Beam) -> np.ndarray:
    """(peak, east, north, maj, min, pa, total) of every component."""
    out = []
    for a, e0, n0, l11, l21, l22 in p.reshape(-1, 6):
        L = np.array([[l11, 0.0], [l21, l22]])
        b = Beam.from_covariance(np.linalg.inv(L @ L.T))
        out.append((a, e0, n0, b.maj, b.min, b.pa, a * b.maj * b.min / (beam.maj * beam.min)))
    return np.array(out)


def propagate_errors(
    p: np.ndarray, e: np.ndarray, n: np.ndarray, rms: float, beam: Beam, fix_shape: bool = False
) -> np.ndarray:
    """1σ errors of (peak, east, north, maj, min, pa, total) per component of an unweighted least-squares fit.

    With J the Jacobian and C the noise covariance, the parameter covariance is ``J⁺ C J⁺ᵀ``. The
    autocorrelation of the noise in an interferometer image is the dirty beam, which is approximated by the
    Gaussian beam. Blended components are treated together, so their errors include the blending.
    """
    free = np.tile([True, True, True] + [not fix_shape] * 3, len(p) // 6)
    step = np.where(np.abs(p) > 1e-9, np.abs(p), 1.0) * 1e-5
    step[1::6] = step[2::6] = 1e-4 * beam.min
    D = np.diag(step)[free]
    J = np.array([(_model(p + d, e, n) - _model(p - d, e, n)) / (2 * d.sum()) for d in D]).T
    ci = np.linalg.inv(beam.covariance())
    dx, dy = e[:, None] - e, n[:, None] - n
    C = np.exp(-0.5 * (ci[0, 0] * dx**2 + 2 * ci[0, 1] * dx * dy + ci[1, 1] * dy**2))
    H = np.linalg.pinv(J)
    V = H @ C @ H.T * rms**2
    G = []
    for d in D:
        q = _derived(p + d, beam) - _derived(p - d, beam)
        q[:, 5] = (q[:, 5] + 90) % 180 - 90  # position angles wrap
        G.append(q.ravel() / (2 * d.sum()))
    G = np.array(G).T
    out = np.sqrt(np.maximum(np.einsum("ij,jk,ik->i", G, V, G), 0)).reshape(-1, 7)
    out[:, 5] = np.minimum(out[:, 5], 180.0)
    return out


def _model(p: np.ndarray, e: np.ndarray, n: np.ndarray) -> np.ndarray:
    """Sum of Gaussians. Per component: amplitude, east, north, and the lower triangle of the Cholesky
    factor of the inverse covariance.
    """
    out = np.zeros(e.shape)
    for a, e0, n0, l11, l21, l22 in p.reshape(-1, 6):
        x, y = e - e0, n - n0
        out += a * np.exp(-0.5 * ((l11 * x + l21 * y) ** 2 + (l22 * y) ** 2))
    return out


def _chol(beam: Beam) -> tuple[float, float, float]:
    L = np.linalg.cholesky(np.linalg.inv(beam.covariance()))
    return L[0, 0], L[1, 0], L[1, 1]


def fit_island(
    z: np.ndarray,
    e: np.ndarray,
    n: np.ndarray,
    rms: float,
    beam: Beam,
    max_gauss: int,
    fix_shape: bool,
    ppb: float,
) -> tuple[np.ndarray, float, bool]:
    """Fit 1 to ``max_gauss`` Gaussians, adding one while that improves the BIC. Returns parameters,
    reduced χ² and convergence.
    """
    from scipy.optimize import least_squares

    lb = _chol(beam)
    best: tuple[float, np.ndarray, float, bool] | None = None
    p = np.empty(0)
    n_ind = max(1.0, len(z) / ppb)  # independent samples; neighbouring pixels are correlated
    for k in range(1, max_gauss + 1):
        res = z - _model(p, e, n) if len(p) else z
        i = int(np.argmax(res))
        if res[i] <= (0 if k == 1 else 3 * rms):
            break
        p0 = np.concatenate([p, [res[i], e[i], n[i], *lb]])
        free = np.tile([True, True, True] + [not fix_shape] * 3, k)

        def fun(q, p0=p0, free=free):
            f = p0.copy()
            f[free] = q
            return (_model(f, e, n) - z) / rms

        s = least_squares(
            fun, p0[free], x_scale=np.where(np.abs(p0[free]) > 1e-12, np.abs(p0[free]), 1.0), max_nfev=400
        )
        f = p0.copy()
        f[free] = s.x
        npar = int(free.sum())
        chi2 = 2 * s.cost / len(z) * n_ind
        bic = chi2 + npar * np.log(n_ind + 1)
        ok = bool(s.success)
        if np.any(f[::6] <= 0):  # a negative component is a symptom of too many components
            break
        red = 2 * s.cost / max(1, len(z) - npar)
        if best is None or bic < best[0]:
            best, p = (bic, f, red, ok), f
        else:
            break
    if best is None:
        raise InvalidDataError("The island has no positive peak.")
    return best[1], best[2], best[3]


class _Island(NamedTuple):
    """The pixels of one island and its surroundings, as offsets in arcsec from the peak pixel."""

    x0: int
    y0: int
    flux: np.ndarray
    east: np.ndarray
    north: np.ndarray
    rms: float  # at the peak
    at_edge: bool


def _islands(
    z: np.ndarray, rms: np.ndarray, cfg: FinderConfig, img: RadioImage, m: np.ndarray
) -> Iterator[tuple[int, _Island]]:
    """The islands with a peak above the detection threshold, with their labels. ``m`` is the pixel matrix."""
    from scipy.ndimage import find_objects, label

    with np.errstate(invalid="ignore"):
        above = z > cfg.island_sigma * rms
    lab, _ = label(above, np.ones((3, 3)))
    ny, nx = z.shape
    # The fit also uses the pixels within half a beam around the island. Without them the model could grow
    # outside it.
    pad = int(np.ceil(0.6 * img.require_beam().maj / np.sqrt(img.pixel_area)))
    for k, sl in enumerate(find_objects(lab), 1):
        core = lab[sl] == k
        peak = np.where(core, z[sl], -np.inf)
        j = np.unravel_index(int(np.argmax(peak)), core.shape)
        y0, x0 = j[0] + sl[0].start, j[1] + sl[1].start
        local = float(rms[y0, x0])
        if not peak[j] > cfg.peak_sigma * local:
            continue
        (y1, y2), (x1, x2) = ((s.start, s.stop) for s in sl)  # the island touches all four sides
        ys, xs = slice(max(0, y1 - pad), min(ny, y2 + pad)), slice(max(0, x1 - pad), min(nx, x2 + pad))
        gy, gx = np.mgrid[ys, xs]
        use = np.isfinite(z[ys, xs]) & ((lab[ys, xs] == 0) | (lab[ys, xs] == k))
        dx, dy = gx[use] - x0, gy[use] - y0
        e, n = m[0, 0] * dx + m[0, 1] * dy, m[1, 0] * dx + m[1, 1] * dy
        edge = y1 == 0 or x1 == 0 or y2 == ny or x2 == nx or not np.isfinite(img.data[ys, xs]).all()
        yield k, _Island(x0, y0, z[ys, xs][use], e, n, local, edge)


def _component_errors(
    peak: float, total: float, fit: Beam, propagated: np.ndarray | None, rms: float, beam: Beam, fixed: bool
) -> dict[str, float]:
    """Errors of one component: those of :func:`propagate_errors` where they exist, otherwise Condon's."""
    er = condon_errors(peak, fit.maj, fit.min, fit.pa, rms, beam)
    if fixed:
        er.update(e_peak=rms, f_total=rms / peak, e_maj=0.0, e_min=0.0, e_pa=0.0)
    if propagated is not None and np.isfinite(propagated).all():
        q = propagated
        er.update(e_peak=q[0], e_ra=q[1], e_dec=q[2], e_maj=q[3], e_min=q[4], e_pa=q[5])
        er["f_total"] = q[0] / peak if fixed else q[6] / total
    return er


def _size_flag(fit: Beam, beam: Beam, er: dict[str, float], deconvolved: Beam | None) -> QualityFlag:
    """Whether the size differs from the beam by more than the noise allows."""
    area, tolerance = fit.maj * fit.min, 3 * np.hypot(er["e_maj"] / fit.maj, er["e_min"] / fit.min)
    if area < beam.maj * beam.min * (1 - tolerance):  # a noise peak or an artefact
        return QualityFlag.SMALLER_THAN_BEAM
    if deconvolved and area > beam.maj * beam.min * (1 + tolerance):
        return QualityFlag.RESOLVED
    return QualityFlag(0)


def _fit_components(
    k: int, isl: _Island, cfg: FinderConfig, img: RadioImage, m: np.ndarray
) -> Iterator[tuple]:
    """Rows of the source table, without the name, for the Gaussians fitted to one island."""
    beam, freq = img.require_beam(), img.require_freq()
    ny, nx = img.data.shape
    par, red, ok = fit_island(
        isl.flux, isl.east, isl.north, isl.rms, beam, cfg.max_gauss, cfg.fix_shape, img.pixels_per_beam
    )
    comps = par.reshape(-1, 6)
    errs = None
    if len(isl.east) <= MAX_COVARIANCE_PIXELS:
        try:
            errs = propagate_errors(par, isl.east, isl.north, isl.rms, beam, cfg.fix_shape)
        except (InvalidDataError, np.linalg.LinAlgError):
            errs = None  # a degenerate component; it is dropped or flagged below
    shared = QualityFlag.EDGE if isl.at_edge else QualityFlag(0)
    shared |= QualityFlag.COMPLEX if len(comps) > 1 else QualityFlag(0)
    shared |= QualityFlag.BAD_FIT if (not ok or red > 5) else QualityFlag(0)
    inv = np.linalg.inv(m)
    for ic, (a, e0, n0, l11, l21, l22) in enumerate(comps):
        L = np.array([[l11, 0.0], [l21, l22]])
        try:
            fit = Beam.from_covariance(np.linalg.inv(L @ L.T))
        except (InvalidDataError, np.linalg.LinAlgError):
            continue
        px, py = inv @ [e0, n0]
        px, py = px + isl.x0, py + isl.y0
        if not (-0.5 <= px <= nx - 0.5 and -0.5 <= py <= ny - 0.5) or fit.maj > 20 * beam.maj or a <= 0:
            continue
        ra, dec = (float(v) for v in img.wcs.pixel_to_world_values(px, py))
        if cfg.fix_shape:
            total, fit, dc = a, beam, None
        else:
            total, dc = a * fit.maj * fit.min / (beam.maj * beam.min), fit.deconvolve(beam)
        er = _component_errors(
            a, total, fit, None if errs is None else errs[ic], isl.rms, beam, cfg.fix_shape
        )
        flags = shared | (QualityFlag.LOW_SNR if a < 5 * isl.rms else QualityFlag(0))
        flags |= _size_flag(fit, beam, er, dc)
        yield (
            *(ra % 360, dec, er["e_ra"], er["e_dec"]),
            *(a, er["e_peak"], total, er["f_total"] * total),
            *(fit.maj, fit.min, fit.pa, isl.rms, freq / 1e6),
            *(er["e_maj"], er["e_min"], er["e_pa"]),
            *((dc.maj, dc.min, dc.pa) if dc else (0.0, 0.0, 0.0)),
            *(k, len(comps), int(flags), red),
        )


def find_sources(
    img: RadioImage,
    config: FinderConfig | None = None,
    rms: np.ndarray | None = None,
    background: np.ndarray | None = None,
) -> Table:
    """Detect sources in an image in Jy/beam and fit Gaussians. Returns a table in the standard source
    schema, with one row per Gaussian: a bright or extended source can take several. Use
    :func:`group_components` for the flux of whole sources.
    """
    cfg = config or FinderConfig()
    if img.is_cube:
        raise InvalidDataError("find_sources works on one plane.")
    if img.unit.lower().replace(" ", "") != "jy/beam":
        raise InvalidDataError(f"The image is in {img.unit!r}; convert it to Jy/beam first.")
    beam = img.require_beam()
    img.require_freq()  # fail before the noise map, which takes longest
    ppb = img.pixels_per_beam
    if ppb < cfg.min_pixels_per_beam:
        raise InvalidDataError(
            f"The beam covers only {ppb:.1f} pixels, too few for a reliable fit. Image again with a "
            "smaller cell."
        )
    data = np.asarray(img.data, float)
    if rms is None:
        box = cfg.rms_box or int(np.clip(30 * np.sqrt(ppb), 16, max(16, min(data.shape) // 3)))
        bg, rms = rms_map(data, box)
        background = bg if background is None else background
    z = data - (0 if background is None else background)
    m = img.wcs.pixel_scale_matrix * 3600
    rows = [row for k, isl in _islands(z, rms, cfg, img, m) for row in _fit_components(k, isl, cfg, img, m)]
    rows = [(f"src{i:05d}", *row) for i, row in enumerate(rows, 1)]
    names = [*(c.name for c in SOURCE_SCHEMA.columns), "fit_chi2"]
    units = [*(c.unit for c in SOURCE_SCHEMA.columns), None]
    t = Table(rows=rows or None, names=names, dtype=["U16"] + ["f8"] * 19 + ["i8", "i8", "i8", "f8"])
    for c, un in zip(names, units):
        if un:
            t[c].unit = u.Unit(un)
    t.meta.update(
        finder="achird_radio.gaussfit",
        beam=(beam.maj, beam.min, beam.pa),
        synthetic=img.synthetic,
        image=str(img.path or ""),
        config={k: getattr(cfg, k) for k in cfg.__dataclass_fields__},
    )
    return SOURCE_SCHEMA.validate(t)


def _one_source(a: Table.Row, b: Table.Row, east: float, north: float, comps: list[tuple]) -> bool:
    """Whether two Gaussians belong together by the rule of PyBDSF: they overlap, and the brightness between
    them does not fall more than the noise below the fainter peak. ``b`` lies at (east, north) from ``a``.
    """
    apart = np.hypot(east, north)
    if apart == 0:
        return True
    along = np.array([east, north]) / apart

    def half_width(r) -> float:
        c = np.linalg.inv(Beam(float(r["maj"]), float(r["min"]), float(r["pa"])).covariance())
        return np.sqrt(2 * np.log(2) / (along @ c @ along))

    if apart > half_width(a) + half_width(b):
        return False
    line = np.linspace(0, 1, 25)[:, None] * [east, north]
    values = np.zeros(len(line))
    for peak, inverse, centre in comps:
        d = line - centre
        values += peak * np.exp(-0.5 * np.einsum("ij,jk,ik->i", d, inverse, d))
    return values.min() >= min(values[0], values[-1]) - float(a["rms"])


def group_components(t: Table, beam: Beam) -> Table:
    """Join the Gaussians of :func:`find_sources` that describe one source, as PyBDSF and the LoTSS catalogues
    do.

    A bright or extended source takes several Gaussians, so a single one of them holds only a part of its
    flux. The total flux of a source is their sum, the position is the centroid, the size follows from the
    second moments, and ``n_gauss`` counts them. Errors add in quadrature. PyBDSF remains the better choice
    for extended sources, because it also finds faint emission on larger scales.
    """
    drop, out = [], t.copy()
    island = np.asarray(t["island_id"])
    for k in np.unique(island):
        rows = np.flatnonzero(island == k)
        if len(rows) < 2:
            continue
        pos = SkyCoord(np.asarray(t["ra"], float)[rows], np.asarray(t["dec"], float)[rows], unit="deg")
        xy = np.array([v.arcsec for v in pos[0].spherical_offsets_to(pos)]).T
        cov = [Beam(*(float(t[c][i]) for c in ("maj", "min", "pa"))).covariance() for i in rows]
        peaks = np.asarray(t["peak_flux"], float)[rows]
        label = np.arange(len(rows))
        for i in range(len(rows)):
            comps = [(p, np.linalg.inv(c), q - xy[i]) for p, c, q in zip(peaks, cov, xy)]
            for j in range(i):
                if label[i] != label[j] and _one_source(t[rows[i]], t[rows[j]], *(xy[j] - xy[i]), comps):
                    label[label == label[i]] = label[j]
        for g in np.unique(label):
            m = np.flatnonzero(label == g)
            first = rows[m[np.argmax(peaks[m])]]  # the source takes the place of its brightest Gaussian
            out["n_gauss"][first] = len(m)
            if len(m) == 1:
                continue
            f = np.asarray(t["total_flux"], float)[rows[m]]
            w = f / f.sum()
            centre = w @ xy[m]
            d = xy[m] - centre
            size = Beam.from_covariance(np.einsum("i,ijk->jk", w, np.array(cov)[m]) + (d.T * w) @ d)
            dc = size.deconvolve(beam)
            c = pos[0].spherical_offsets_by(centre[0] * u.arcsec, centre[1] * u.arcsec)
            e = {n: np.asarray(t[n], float)[rows[m]] for n in ("e_total_flux", "e_ra", "e_dec")}
            new = {
                "ra": c.ra.deg % 360,
                "dec": c.dec.deg,
                "total_flux": f.sum(),
                "e_total_flux": np.sqrt((e["e_total_flux"] ** 2).sum()),
                "e_ra": np.sqrt(((w * e["e_ra"]) ** 2).sum()),
                "e_dec": np.sqrt(((w * e["e_dec"]) ** 2).sum()),
                **dict(zip(("maj", "min", "pa"), (size.maj, size.min, size.pa))),
                **dict(zip(("dc_maj", "dc_min", "dc_pa"), (dc.maj, dc.min, dc.pa) if dc else (0.0,) * 3)),
                "flag": int(np.bitwise_or.reduce(np.asarray(t["flag"], int)[rows[m]])),
            }
            for name, value in new.items():
                out[name][first] = value
            drop += [r for r in rows[m] if r != first]
    out.remove_rows(sorted(drop))
    out["source_id"] = [f"src{i:05d}" for i in range(1, len(out) + 1)]
    out.meta["grouped"] = True
    return SOURCE_SCHEMA.validate(out)


def model_image(cat: Table, img: RadioImage, only: Sequence[int] | None = None) -> np.ndarray:
    """Image (Jy/beam) of the fitted Gaussians, to subtract from the data or to look at the residuals."""
    out = np.zeros(img.data.shape[-2:])
    m = img.wcs.pixel_scale_matrix * 3600
    for i in range(len(cat)) if only is None else only:
        r = cat[i]
        b = Beam(float(r["maj"]), float(r["min"]), float(r["pa"]))
        px, py = (float(v) for v in img.wcs.world_to_pixel_values(float(r["ra"]), float(r["dec"])))
        h = int(np.ceil(5 * b.maj * FWHM_TO_SIGMA / np.sqrt(img.pixel_area))) + 1
        ys = slice(max(0, int(py) - h), min(out.shape[0], int(py) + h + 2))
        xs = slice(max(0, int(px) - h), min(out.shape[1], int(px) + h + 2))
        if ys.start >= ys.stop or xs.start >= xs.stop:
            continue
        y, x = np.mgrid[ys, xs]
        e, n = m[0, 0] * (x - px) + m[0, 1] * (y - py), m[1, 0] * (x - px) + m[1, 1] * (y - py)
        c = np.linalg.inv(b.covariance())
        out[ys, xs] += float(r["peak_flux"]) * np.exp(
            -0.5 * (c[0, 0] * e * e + 2 * c[0, 1] * e * n + c[1, 1] * n * n)
        )
    return out

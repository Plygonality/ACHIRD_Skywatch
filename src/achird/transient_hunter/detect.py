"""Build light curves from overlapping catalogues of one filter, then pick sources that changed.

Every catalogue is tied to the newest one (the anchor): astrometric shift, flux ratio and
error inflation all come from the common sources, so calibration differences between
exposures do not turn into candidates."""

from typing import NamedTuple

import numpy as np
from scipy.spatial import ConvexHull, QhullError, cKDTree
from .catalog import project, unproject

MATCH, LOOSE = 0.15, 0.40  # arcsec
# In Roman's catalogues, pieces of diffraction spikes are 1.4 to 2 arcsec wide and point sources 0.3 to 0.6
WIDE = 1.2  # arcsec


def mag(f):
    return 31.4 - 2.5 * np.log10(f)  # nJy to AB


class Cat:
    def __init__(self, meta, arr, ra0, dec0):
        self.meta, self.mjd = meta, meta["mjd"]
        self.x, self.y = project(arr["ra"], arr["dec"], ra0, dec0)
        self.f, self.e = arr["flux"].astype(float), arr["err"].astype(float)
        self.shift = np.zeros(2)
        self.ext, self.bad = arr["ext"], arr["bad"]
        self.fwhm = arr.get("fwhm", np.zeros(len(self.f)))  # catalogues that an older version read lack it
        # depth: what a source needs to reach SNR 5 given the typical faint-source error
        faint = self.f < np.median(self.f)
        self.limit = 5 * float(np.median(self.e[faint])) if faint.any() else np.inf

    def finish(self):
        self.xy = np.c_[self.x, self.y]
        self.tree = cKDTree(self.xy)
        self.hull = ConvexHull(self.xy).equations

    def inside(self, xy, edge):
        return (xy @ self.hull[:, :2].T + self.hull[:, 2] < -edge).all(1)


def calibrate(c, a):
    """Tie catalogue c to anchor a. Returns False when they cannot be compared."""
    t = cKDTree(np.c_[a.x, a.y])
    good = np.flatnonzero((c.f > 20 * c.e) & ~c.bad)
    if len(good) < 15:
        return False
    # 2D histogram peak first, so a shift bigger than the source spacing is still found
    pairs = t.query_ball_point(np.c_[c.x, c.y][good], 1.5)
    d = np.array([(a.x[j] - c.x[i], a.y[j] - c.y[i]) for i, js in zip(good, pairs) for j in js])
    if len(d) < 10:
        return False
    h, ex, ey = np.histogram2d(d[:, 0], d[:, 1], bins=30, range=[[-1.5, 1.5]] * 2)
    ix, iy = np.unravel_index(h.argmax(), h.shape)
    s = np.array([ex[ix] + 0.05, ey[iy] + 0.05])
    for r in (0.2, 0.1):
        s = np.median(d[np.hypot(*(d - s).T) < r], axis=0)
    c.x, c.y, c.shift = c.x + s[0], c.y + s[1], s
    dist, j = t.query(np.c_[c.x, c.y][good], distance_upper_bound=MATCH)
    m = np.isfinite(dist)
    m[m] &= (a.f[j[m]] > 20 * a.e[j[m]]) & ~a.bad[j[m]]
    if m.sum() < 10:
        return False
    k = float(np.median(a.f[j[m]] / c.f[good][m]))
    if not 0.2 < k < 5:
        return False
    c.f, c.e, c.limit = c.f * k, c.e * k, c.limit * k
    return True


class Measurements(NamedTuple):
    """What every catalogue says about every source: arrays of (sources, catalogues)."""

    flux: np.ndarray  # nan without a usable measurement
    err: np.ndarray
    covered: np.ndarray  # the source lies in the footprint of the catalogue
    displaced: np.ndarray  # no match, but something else is close
    bad: np.ndarray  # flagged: neither a detection nor a non-detection
    ext: np.ndarray
    fwhm: np.ndarray

    @property
    def detected(self):
        return np.isfinite(self.flux)

    @property
    def missed(self):
        return self.covered & ~self.detected & ~self.displaced & ~self.bad


class Epochs(NamedTuple):
    """The measurements per epoch: arrays of (sources, epochs), and the depth of each epoch."""

    mean: np.ndarray
    err: np.ndarray
    n_detected: np.ndarray
    n_missed: np.ndarray
    limit: np.ndarray


class Change(NamedTuple):
    kind: str
    brightest: int  # epoch
    delta_mag: float
    sigma: float
    lower_limit: bool


def field(anchor, others, ra0, dec0, load, P):
    """Return (candidates, number of sources tested) inside the anchor footprint."""
    a = Cat(anchor, load(anchor["name"]), ra0, dec0)
    cats = comparable(a, others, ra0, dec0, load)
    if not cats:
        return [], 0
    t = np.array([c.mjd for c in cats])
    epoch = np.r_[0, np.cumsum(np.diff(t) > P["epoch_gap_days"])]
    if epoch[-1] == 0:
        return [], 0
    positions = master_list(a, cats, P["edge_arcsec"])
    m = measure(cats, positions, P["edge_arcsec"])
    ep = epoch_means(m, epoch, np.array([c.limit for c in cats]), P["mag_floor"])
    inflate_errors(ep)
    # report positions in the average frame of all exposures, not the anchor's own pointing
    frame = np.median([c.shift for c in cats], axis=0)
    out = []
    for i in range(len(positions)):
        change = find_change(i, m, ep, P)
        if not change:
            continue
        # position from detections only
        found = [cats[q].xy[cats[q].tree.query(positions[i])[1]] for q in np.flatnonzero(m.detected[i])]
        pos = np.median(np.array(found), axis=0)
        ra, dec = unproject(*(pos - frame), ra0, dec0)
        host, blend = neighbours(a, pos, ep.mean[i, change.brightest])
        times = t[(epoch == change.brightest) & m.detected[i]]
        out.append(
            dict(
                ra=float(ra),
                dec=float(dec),
                filter=anchor["filter"],
                program=anchor["program"],
                kind=change.kind,
                delta_mag=round(change.delta_mag, 3),
                lower_limit=change.lower_limit,
                sigma=round(change.sigma, 1),
                host_arcsec=host,
                flags=cautions(i, m, ep, times, blend),
                lc=light_curve(i, m, cats),
                last_nondetection=last_nondetection(i, m, cats),
            )
        )
    return out, len(positions)


def comparable(a, others, ra0, dec0, load):
    """The anchor and the catalogues that can be tied to it, by date. Empty when nothing can be compared."""
    if len(a.x) < 20:
        return []
    cats = [a]
    for o in others:
        arr = load(o["name"])
        if len(arr["ra"]) < 20:
            continue
        c = Cat(o, arr, ra0, dec0)
        if calibrate(c, a):
            cats.append(c)
    try:
        for c in cats:
            c.finish()
    except QhullError:
        return []
    return sorted(cats, key=lambda c: c.mjd)


def master_list(a, cats, edge):
    """Positions of the anchor's sources plus everything seen elsewhere that the anchor lacks."""
    M = a.xy
    for c in cats:
        if c is not a:
            M = np.vstack([M, c.xy[~np.isfinite(cKDTree(M).query(c.xy, distance_upper_bound=MATCH)[0])]])
    return M[a.inside(M, edge)]


def measure(cats, positions, edge):
    shape = len(positions), len(cats)
    flux, err, fwhm = (np.full(shape, np.nan) for _ in range(3))
    covered, displaced, bad, ext = (np.zeros(shape, bool) for _ in range(4))
    for i, c in enumerate(cats):
        covered[:, i] = c.inside(positions, edge)
        d, j = c.tree.query(positions, distance_upper_bound=LOOSE)
        hit = d <= MATCH
        displaced[:, i] = np.isfinite(d) & ~hit
        jj = j[hit]
        flux[hit, i], err[hit, i] = c.f[jj], c.e[jj]
        bad[hit, i], ext[hit, i], fwhm[hit, i] = c.bad[jj], c.ext[jj], c.fwhm[jj]
    flux[bad] = err[bad] = np.nan
    return Measurements(flux, err, covered, displaced, bad, ext, fwhm)


def epoch_means(m, epoch, limits, mag_floor):
    """Weighted mean flux per epoch. The error contains the scatter between exposures and a floor."""
    shape = len(m.flux), epoch[-1] + 1
    mean, err = np.full(shape, np.nan), np.full(shape, np.nan)
    nd, nmiss, limit = np.zeros(shape, int), np.zeros(shape, int), np.full(shape[1], np.nan)
    det, missed = m.detected, m.missed
    for e in range(shape[1]):
        s = epoch == e
        F = m.flux[:, s]
        w = np.where(det[:, s], 1 / m.err[:, s] ** 2, 0)
        W = w.sum(1)
        nd[:, e] = det[:, s].sum(1)
        nmiss[:, e] = missed[:, s].sum(1)
        with np.errstate(all="ignore"):
            mean[:, e] = np.where(W > 0, (w * np.nan_to_num(F)).sum(1) / W, np.nan)
            scat = np.sqrt(
                (w * (np.nan_to_num(F) - mean[:, [e]]) ** 2).sum(1) / W / np.maximum(nd[:, e] - 1, 1)
            )
            err[:, e] = np.sqrt(1 / W + scat**2 + (mag_floor / 1.0857 * mean[:, e]) ** 2)
        limit[e] = np.median(limits[s])
    return Epochs(mean, err, nd, nmiss, limit)


def inflate_errors(ep):
    """Scale the errors in place until ordinary bright sources agree between epochs."""
    mean, err, nd = ep.mean, ep.err, ep.n_detected
    for e in range(mean.shape[1] - 1):
        q = (nd[:, e] > 0) & (nd[:, -1] > 0) & (mean[:, e] > 20 * err[:, e])
        if q.sum() > 30:
            z = (mean[q, e] - mean[q, -1]) / np.hypot(err[q, e], err[q, -1])
            err[:, e] *= max(1.0, float(1.4826 * np.median(np.abs(z - np.median(z)))))


def find_change(i, m, ep, P):
    """How source i changed between epochs, or None."""
    mean, err, nd = ep.mean[i], ep.err[i], ep.n_detected[i]
    epochs = range(len(mean))
    detected = [e for e in epochs if nd[e] >= P["min_exposures"] and mean[e] > 0]
    if not detected:
        return None
    hi = max(detected, key=lambda e: mean[e])
    if mean[hi] / err[hi] < P["min_snr"]:
        return None
    gone = epochs_without(i, hi, m, ep, P["min_exposures"])
    if gone:
        lo = min(gone, key=lambda e: ep.limit[e])
        dm = float(mag(ep.limit[lo]) - mag(mean[hi]))
        return Change("appeared" if lo < hi else "vanished", hi, dm, float(mean[hi] / err[hi]), True)
    if len(detected) > 1:
        lo = min(detected, key=lambda e: mean[e])
        dm = float(mag(mean[lo]) - mag(mean[hi]))
        sig = float((mean[hi] - mean[lo]) / np.hypot(err[hi], err[lo]))
        if dm >= P["min_delta_mag"] and sig >= P["min_sigma"]:
            return Change("brightened" if lo < hi else "faded", hi, dm, sig, False)
    return None


def epochs_without(i, hi, m, ep, min_exposures):
    """The epochs that show that source i was absent, given that it is brightest in epoch hi."""
    mean, nd, nmiss = ep.mean[i], ep.n_detected[i], ep.n_missed[i]
    # Roman's catalogues miss about 1 in 100 bright sources, mostly where the diffraction spike of a star
    # crosses them. A source that is also missed while it is bright did not vanish: there the catalogue is
    # no evidence of absence.
    if any(nd[e] and nmiss[e] and mean[e] > 2 * ep.limit[e] for e in range(len(mean))):
        return []
    # something new that wide is a piece of a spike, not a point source
    if np.median(m.fwhm[i, m.detected[i]]) > WIDE:
        return []
    return [
        e for e in range(len(mean)) if nd[e] == 0 and nmiss[e] >= min_exposures and mean[hi] > 2 * ep.limit[e]
    ]


def neighbours(a, pos, flux):
    """Distances to the nearest extended source (a possible host) and much brighter one (an artefact risk)."""
    host = blend = None
    dn, jn = a.tree.query(pos, k=min(12, len(a.x)), distance_upper_bound=8)
    for d, j in zip(np.atleast_1d(dn), np.atleast_1d(jn)):
        if not np.isfinite(d) or d <= MATCH:
            continue
        if a.ext[j] and host is None:
            host = round(float(d), 2)
        if blend is None and a.f[j] > 30 * flux and d < 3:
            blend = round(float(d), 2)
    return host, blend


def cautions(i, m, ep, times, blend):
    """Reasons to doubt the candidate. ``times`` are the dates of the detections in its bright epoch."""
    flags = []
    # what stays in place for days is no Solar System object
    if (ep.n_detected[i] > 0).sum() == 1 and (times.max() - times.min()) * 24 < 0.5:
        flags.append("short time span in the bright epoch: a slow Solar System object is possible")
    if blend is not None:
        flags.append(f"source more than 30x brighter {blend} arcsec away: artefact or blending risk")
    if m.ext[i].sum() > m.detected[i].sum() / 2:
        flags.append("measured as extended: galaxy nucleus or bad deblend possible")
    if (m.displaced[i] & m.covered[i]).any():
        flags.append("displaced match in some exposures: blend or motion possible")
    return flags


def light_curve(i, m, cats):
    rows = []
    for q in np.flatnonzero(m.detected[i] | m.missed[i]):
        f, e = m.flux[i, q], m.err[i, q]
        positive = m.detected[i, q] and f > 0
        rows.append(
            dict(
                mjd=cats[q].mjd,
                name=cats[q].meta["name"],
                mag=round(float(mag(f)), 3) if positive else None,
                err=round(float(1.0857 * e / f), 3) if positive else None,
                limit=round(float(mag(cats[q].limit)), 2),
            )
        )
    return rows


def last_nondetection(i, m, cats):
    """The last exposure before the first detection that should have shown the source."""
    first = int(np.flatnonzero(m.detected[i])[0])
    before = np.flatnonzero(m.missed[i, :first])
    if not len(before):
        return None
    c = cats[before[-1]]
    return dict(mjd=c.mjd, limit=round(float(mag(c.limit)), 2))


def score(c, n_filters=1):
    """Order of looking, not a probability. Two thirds of all sources in Roman's catalogues are called
    extended, so that flag costs nothing.
    """
    s = 1 + min(c["delta_mag"], 3) + min(np.log10(max(c["sigma"], 1)), 2)
    s += 1 if c["host_arcsec"] is not None and c["host_arcsec"] < 4 else 0
    s += 1.5 * (n_filters - 1)
    return round(float(s - 1.2 * sum(not f.startswith("measured as extended") for f in c["flags"])), 2)

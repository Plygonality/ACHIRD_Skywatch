"""Build light curves from overlapping catalogues of one filter, then pick sources that changed.

Every catalogue is tied to the newest one (the anchor): astrometric shift, flux ratio and
error inflation all come from the common sources, so calibration differences between
exposures do not turn into candidates.
"""

from __future__ import annotations

from collections.abc import Callable
from typing import NamedTuple

import numpy as np
from scipy.spatial import ConvexHull, QhullError, cKDTree

from .catalog import project, unproject

MATCH, LOOSE = 0.15, 0.40  # arcsec
# In Roman's catalogues, pieces of diffraction spikes are 1.4 to 2 arcsec wide and point sources 0.3 to 0.6
WIDE = 1.2  # arcsec
# Of the sources that "vanished" in the COSMOS field, 78% are wider than this many stars and 83% lie in a
# neighbour in the exposures without them: the catalogue divides a galaxy into other pieces each time
WIDER_THAN_STAR = 1.6
INSIDE = 1.5  # times the FWHM of the neighbour
AT_ONCE = 2 / 24  # days: a source does not change much between exposures this close
EDGE_ARCSEC = 5.0
# flags with one cause: the catalogue divided a galaxy in another way. That happens to many galaxies, but also
# around a supernova in one, such as AT 2026ajoc, which has all of them. Only the images can tell.
DIVIDED = ("displaced match", "inconsistent photometry", "as wide as a star")
NO_COST = ("measured as extended", "inside a neighbouring")  # as common among real changes as among others


def mag(flux):
    """AB magnitude of a flux in nJy."""
    return 31.4 - 2.5 * np.log10(flux)


class Cat:
    """One catalogue, with positions in arcsec from a point that all catalogues of a field share."""

    def __init__(self, meta: dict, columns: dict[str, np.ndarray], ra0: float, dec0: float) -> None:
        self.meta, self.mjd = meta, meta["mjd"]
        self.x, self.y = project(columns["ra"], columns["dec"], ra0, dec0)
        self.flux, self.err = columns["flux"].astype(float), columns["err"].astype(float)
        self.shift = np.zeros(2)
        self.ext, self.bad = columns["ext"], columns["bad"]
        # catalogues that an older version read lack it
        self.fwhm = columns.get("fwhm", np.zeros(len(self.flux)))
        # the width of a star in this catalogue; 0 when there are too few to tell
        stars = (self.fwhm > 0) & ~self.ext & ~self.bad & (self.flux > 20 * self.err)
        self.star = float(np.median(self.fwhm[stars])) if stars.sum() >= 10 else 0.0
        # depth: what a source needs to reach SNR 5 given the typical faint-source error
        faint = self.flux < np.median(self.flux)
        self.limit = 5 * float(np.median(self.err[faint])) if faint.any() else np.inf

    def finish(self) -> None:
        """Prepare for searches, once the positions are final."""
        self.xy = np.c_[self.x, self.y]
        self.tree = cKDTree(self.xy)
        self.hull = ConvexHull(self.xy).equations

    def inside(self, xy: np.ndarray, edge: float) -> np.ndarray:
        """Which positions lie in the footprint, at least ``edge`` arcsec from its border."""
        return self.edge_distance(xy) > edge

    def edge_distance(self, xy: np.ndarray) -> np.ndarray:
        """Arcsec to the border of the footprint, negative outside it."""
        return -(xy @ self.hull[:, :2].T + self.hull[:, 2]).max(1)

    def inside_neighbour(self, position: np.ndarray) -> bool:
        """Whether a source that this catalogue does list covers a position where it has nothing."""
        near = self.tree.query_ball_point(position, WIDE * INSIDE)
        distance = np.hypot(*(self.xy[near] - position).T)
        return bool((distance < INSIDE * self.fwhm[near]).any())


def calibrate(cat: Cat, anchor: Cat) -> bool:
    """Tie a catalogue to the anchor. Returns False when they cannot be compared."""
    tree = cKDTree(np.c_[anchor.x, anchor.y])
    good = np.flatnonzero((cat.flux > 20 * cat.err) & ~cat.bad)
    if len(good) < 15:
        return False
    # 2D histogram peak first, so a shift bigger than the source spacing is still found
    pairs = tree.query_ball_point(np.c_[cat.x, cat.y][good], 1.5)
    offsets = np.array(
        [(anchor.x[j] - cat.x[i], anchor.y[j] - cat.y[i]) for i, near in zip(good, pairs) for j in near]
    )
    if len(offsets) < 10:
        return False
    counts, x_edges, y_edges = np.histogram2d(offsets[:, 0], offsets[:, 1], bins=30, range=[[-1.5, 1.5]] * 2)
    ix, iy = np.unravel_index(counts.argmax(), counts.shape)
    shift = np.array([x_edges[ix] + 0.05, y_edges[iy] + 0.05])
    for radius in (0.2, 0.1):
        shift = np.median(offsets[np.hypot(*(offsets - shift).T) < radius], axis=0)
    cat.x, cat.y, cat.shift = cat.x + shift[0], cat.y + shift[1], shift
    distance, j = tree.query(np.c_[cat.x, cat.y][good], distance_upper_bound=MATCH)
    common = np.isfinite(distance)
    common[common] &= (anchor.flux[j[common]] > 20 * anchor.err[j[common]]) & ~anchor.bad[j[common]]
    if common.sum() < 10:
        return False
    ratio = float(np.median(anchor.flux[j[common]] / cat.flux[good][common]))
    if not 0.2 < ratio < 5:
        return False
    cat.flux, cat.err, cat.limit = cat.flux * ratio, cat.err * ratio, cat.limit * ratio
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
    def detected(self) -> np.ndarray:
        return np.isfinite(self.flux)

    @property
    def missed(self) -> np.ndarray:
        """The catalogue should have listed the source and did not."""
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


Load = Callable[[str], dict[str, np.ndarray]]


def field(
    anchor: dict, others: list[dict], ra0: float, dec0: float, load: Load, settings: dict
) -> tuple[list[dict], int]:
    """Return (candidates, number of sources tested) inside the anchor footprint."""
    a = Cat(anchor, load(anchor["name"]), ra0, dec0)
    cats = comparable(a, others, ra0, dec0, load)
    if not cats:
        return [], 0
    mjd = np.array([c.mjd for c in cats])
    epoch = np.r_[0, np.cumsum(np.diff(mjd) > settings["epoch_gap_days"])]
    if epoch[-1] == 0:
        return [], 0
    positions = master_list(a, cats, settings["edge_arcsec"])
    m = measure(cats, positions, settings["edge_arcsec"])
    ep = epoch_means(m, epoch, np.array([c.limit for c in cats]), settings["mag_floor"])
    inflate_errors(ep)
    # report positions in the average frame of all exposures, not the anchor's own pointing
    frame = np.median([c.shift for c in cats], axis=0)
    candidates = []
    for i in range(len(positions)):
        change = find_change(i, m, ep, settings)
        if not change:
            continue
        # position from detections only
        found = [cats[q].xy[cats[q].tree.query(positions[i])[1]] for q in np.flatnonzero(m.detected[i])]
        position = np.median(np.array(found), axis=0)
        ra, dec = unproject(*(position - frame), ra0, dec0)
        host, blend = neighbours(a, position, ep.mean[i, change.brightest])
        times = mjd[(epoch == change.brightest) & m.detected[i]]
        candidates.append(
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
                flags=cautions(i, m, ep, times, blend)
                + catalogue_doubts(i, m, cats, position, epoch == change.brightest),
                lc=light_curve(i, m, cats),
                last_nondetection=last_nondetection(i, m, cats),
            )
        )
    return candidates, len(positions)


def comparable(anchor: Cat, others: list[dict], ra0: float, dec0: float, load: Load) -> list[Cat]:
    """The anchor and the catalogues that can be tied to it, by date. Empty when nothing can be compared."""
    if len(anchor.x) < 20:
        return []
    cats = [anchor]
    for meta in others:
        columns = load(meta["name"])
        if len(columns["ra"]) < 20:
            continue
        cat = Cat(meta, columns, ra0, dec0)
        if calibrate(cat, anchor):
            cats.append(cat)
    try:
        for cat in cats:
            cat.finish()
    except QhullError:
        return []
    return sorted(cats, key=lambda c: c.mjd)


def master_list(anchor: Cat, cats: list[Cat], edge: float) -> np.ndarray:
    """Positions of the anchor's sources plus everything seen elsewhere that the anchor lacks."""
    positions = anchor.xy
    for cat in cats:
        if cat is not anchor:
            distance, _ = cKDTree(positions).query(cat.xy, distance_upper_bound=MATCH)
            positions = np.vstack([positions, cat.xy[~np.isfinite(distance)]])
    return positions[anchor.inside(positions, edge)]


def measure(cats: list[Cat], positions: np.ndarray, edge: float) -> Measurements:
    """Look up every position in every catalogue."""
    shape = len(positions), len(cats)
    flux, err, fwhm = (np.full(shape, np.nan) for _ in range(3))
    covered, displaced, bad, ext = (np.zeros(shape, bool) for _ in range(4))
    for i, cat in enumerate(cats):
        covered[:, i] = cat.inside(positions, edge)
        distance, nearest = cat.tree.query(positions, distance_upper_bound=LOOSE)
        hit = distance <= MATCH
        displaced[:, i] = np.isfinite(distance) & ~hit
        j = nearest[hit]
        flux[hit, i], err[hit, i] = cat.flux[j], cat.err[j]
        bad[hit, i], ext[hit, i], fwhm[hit, i] = cat.bad[j], cat.ext[j], cat.fwhm[j]
    flux[bad] = err[bad] = np.nan
    return Measurements(flux, err, covered, displaced, bad, ext, fwhm)


def epoch_means(m: Measurements, epoch: np.ndarray, limits: np.ndarray, mag_floor: float) -> Epochs:
    """Weighted mean flux per epoch. The error contains the scatter between exposures and a floor."""
    shape = len(m.flux), epoch[-1] + 1
    mean, err = np.full(shape, np.nan), np.full(shape, np.nan)
    n_detected, n_missed = np.zeros(shape, int), np.zeros(shape, int)
    limit = np.full(shape[1], np.nan)
    detected, missed = m.detected, m.missed
    for e in range(shape[1]):
        now = epoch == e
        flux = np.nan_to_num(m.flux[:, now])
        w = np.where(detected[:, now], 1 / m.err[:, now] ** 2, 0)
        total = w.sum(1)
        n_detected[:, e] = detected[:, now].sum(1)
        n_missed[:, e] = missed[:, now].sum(1)
        with np.errstate(all="ignore"):
            mean[:, e] = np.where(total > 0, (w * flux).sum(1) / total, np.nan)
            scatter = np.sqrt(
                (w * (flux - mean[:, [e]]) ** 2).sum(1) / total / np.maximum(n_detected[:, e] - 1, 1)
            )
            err[:, e] = np.sqrt(1 / total + scatter**2 + (mag_floor / 1.0857 * mean[:, e]) ** 2)
        limit[e] = np.median(limits[now])
    return Epochs(mean, err, n_detected, n_missed, limit)


def inflate_errors(ep: Epochs) -> None:
    """Scale the errors in place until ordinary bright sources agree between epochs."""
    mean, err, detected = ep.mean, ep.err, ep.n_detected > 0
    for e in range(mean.shape[1] - 1):
        bright = detected[:, e] & detected[:, -1] & (mean[:, e] > 20 * err[:, e])
        if bright.sum() > 30:
            z = (mean[bright, e] - mean[bright, -1]) / np.hypot(err[bright, e], err[bright, -1])
            err[:, e] *= max(1.0, float(1.4826 * np.median(np.abs(z - np.median(z)))))


def find_change(i: int, m: Measurements, ep: Epochs, settings: dict) -> Change | None:
    """How source i changed between epochs, or None."""
    mean, err = ep.mean[i], ep.err[i]
    enough = ep.n_detected[i] >= settings["min_exposures"]
    detected = [e for e in range(len(mean)) if enough[e] and mean[e] > 0]
    if not detected:
        return None
    hi = max(detected, key=lambda e: mean[e])
    if mean[hi] / err[hi] < settings["min_snr"]:
        return None
    gone = epochs_without(i, hi, m, ep, settings["min_exposures"])
    if gone:
        lo = min(gone, key=lambda e: ep.limit[e])
        delta_mag = float(mag(ep.limit[lo]) - mag(mean[hi]))
        return Change("appeared" if lo < hi else "vanished", hi, delta_mag, float(mean[hi] / err[hi]), True)
    if len(detected) > 1:
        lo = min(detected, key=lambda e: mean[e])
        delta_mag = float(mag(mean[lo]) - mag(mean[hi]))
        sigma = float((mean[hi] - mean[lo]) / np.hypot(err[hi], err[lo]))
        if delta_mag >= settings["min_delta_mag"] and sigma >= settings["min_sigma"]:
            return Change("brightened" if lo < hi else "faded", hi, delta_mag, sigma, False)
    return None


def epochs_without(i: int, hi: int, m: Measurements, ep: Epochs, min_exposures: int) -> list[int]:
    """The epochs that show that source i was absent, given that it is brightest in epoch hi."""
    mean, n_detected, n_missed = ep.mean[i], ep.n_detected[i], ep.n_missed[i]
    # Roman's catalogues miss about 1 in 100 bright sources, mostly where the diffraction spike of a star
    # crosses them. A source that is also missed while it is bright did not vanish: there the catalogue is
    # no evidence of absence.
    if any(n_detected[e] and n_missed[e] and mean[e] > 2 * ep.limit[e] for e in range(len(mean))):
        return []
    # something new that wide is a piece of a spike, not a point source
    if np.median(m.fwhm[i, m.detected[i]]) > WIDE:
        return []
    return [
        e
        for e in range(len(mean))
        if n_detected[e] == 0 and n_missed[e] >= min_exposures and mean[hi] > 2 * ep.limit[e]
    ]


def neighbours(anchor: Cat, position: np.ndarray, flux: float) -> tuple[float | None, float | None]:
    """Distances to the nearest extended source (a possible host) and much brighter one (an artefact risk)."""
    host = blend = None
    distances, indices = anchor.tree.query(position, k=min(12, len(anchor.x)), distance_upper_bound=8)
    for d, j in zip(np.atleast_1d(distances), np.atleast_1d(indices)):
        if not np.isfinite(d) or d <= MATCH:
            continue
        if anchor.ext[j] and host is None:
            host = round(float(d), 2)
        if blend is None and anchor.flux[j] > 30 * flux and d < 3:
            blend = round(float(d), 2)
    return host, blend


def cautions(i: int, m: Measurements, ep: Epochs, times: np.ndarray, blend: float | None) -> list[str]:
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


def catalogue_doubts(
    i: int, m: Measurements, cats: list[Cat], position: np.ndarray, bright: np.ndarray
) -> list[str]:
    """Reasons to think that the catalogues changed and not the sky. ``bright`` marks the exposures of the
    bright epoch.
    """
    flags = []
    widths = [m.fwhm[i, q] / cats[q].star for q in np.flatnonzero(m.detected[i]) if cats[q].star]
    if widths and np.median(widths) > WIDER_THAN_STAR:
        flags.append(f"{np.median(widths):.1f}x as wide as a star: part of a galaxy or an artefact")
    without = np.flatnonzero(m.covered[i] & ~m.detected[i] & ~m.bad[i])
    joined = sum(cats[q].inside_neighbour(position) for q in without)
    if joined > len(without) / 2:
        flags.append(
            f"inside a neighbouring source in {joined} of {len(without)} exposures without it: "
            "the catalogue may have joined the two"
        )
    worst = _worst_pair(i, m, cats)
    if worst:
        flags.append("inconsistent photometry: {:.1f} mag between exposures {:.0f} min apart".format(*worst))
    edges = [cats[q].edge_distance(position[None])[0] for q in np.flatnonzero(m.detected[i] & bright)]
    if edges and np.median(edges) < EDGE_ARCSEC:
        flags.append(f"{np.median(edges):.0f} arcsec from the edge of the detector")
    return flags


def _worst_pair(i: int, m: Measurements, cats: list[Cat]) -> tuple[float, float] | None:
    """The largest significant difference (mag) between two exposures taken at once, and their minutes."""
    worst = None
    points = [q for q in np.flatnonzero(m.detected[i]) if m.flux[i, q] > 0]
    for a, p in enumerate(points):
        for q in points[a + 1 :]:
            days = abs(cats[p].mjd - cats[q].mjd)
            difference = abs(m.flux[i, p] - m.flux[i, q]) / np.hypot(m.err[i, p], m.err[i, q])
            change = abs(float(mag(m.flux[i, p]) - mag(m.flux[i, q])))
            if days < AT_ONCE and difference > 5 and change > 0.5 and (not worst or change > worst[0]):
                worst = change, days * 1440
    return worst


def light_curve(i: int, m: Measurements, cats: list[Cat]) -> list[dict]:
    """The exposures that say something about source i, with a magnitude or with only a limit."""
    points = []
    for q in np.flatnonzero(m.detected[i] | m.missed[i]):
        flux, err = m.flux[i, q], m.err[i, q]
        positive = m.detected[i, q] and flux > 0
        points.append(
            dict(
                mjd=cats[q].mjd,
                name=cats[q].meta["name"],
                mag=round(float(mag(flux)), 3) if positive else None,
                err=round(float(1.0857 * err / flux), 3) if positive else None,
                limit=round(float(mag(cats[q].limit)), 2),
            )
        )
    return points


def last_nondetection(i: int, m: Measurements, cats: list[Cat]) -> dict | None:
    """The last exposure before the first detection that should have shown the source."""
    first = int(np.flatnonzero(m.detected[i])[0])
    before = np.flatnonzero(m.missed[i, :first])
    if not len(before):
        return None
    cat = cats[before[-1]]
    return dict(mjd=cat.mjd, limit=round(float(mag(cat.limit)), 2))


def score(cand: dict, n_filters: int = 1) -> float:
    """Order of looking, not a probability.

    The weights follow from 57 candidates in the COSMOS field that were looked at in the images. A change
    between two measurements was real in 3 of 4, a source that appeared in 5 of 18, and one that vanished in
    2 of 35. Signs of a divided galaxy count once, and not at all when the images show the change.
    """
    s = 1 + min(cand["delta_mag"], 3) + min(np.log10(max(cand["sigma"], 1)), 2)
    s += 1 if cand["host_arcsec"] is not None and cand["host_arcsec"] < 4 else 0
    s += 1.5 * (n_filters - 1)
    confirmed = bool(cand.get("confirmed"))
    s += 1 if confirmed or not cand["lower_limit"] else 0
    s -= 0.5 if cand["kind"] == "vanished" and not confirmed else 0
    costs = [f for f in cand["flags"] if not any(sign in f for sign in NO_COST)]
    divided = [f for f in costs if any(sign in f for sign in DIVIDED)]
    s -= 1.2 * (len(costs) - len(divided) + bool(divided and not confirmed))
    return round(float(s), 2)

"""One cycle: read new catalogues, find sources that changed, check them, tell the user, share the results."""

from __future__ import annotations

import json
import logging
import time
from pathlib import Path

import numpy as np
import requests

from achird.core.services import Services

from . import catalog, detect, images, known, report
from .store import Store

log = logging.getLogger("hunter")
WAITING = "waiting for a later cycle"
STAR_CATALOGUES = ("SIMBAD", "Gaia DR3")
BELOW_SCORE = "not checked (score below alert.min_score)"
TOO_MANY = 200


def run(store: Store, cfg: dict, mast) -> list[tuple]:
    """One cycle. Returns the candidates to look at as (id, score, TNS note)."""
    try:
        known.tns_refresh(store.home, cfg["tns"])
        n = sync(store, mast, cfg)
        fresh = vet(store, cfg, mast, analyse(store, cfg))
        try:
            share(store, cfg)
        except Exception:  # the candidates are still on the dashboard, and the next cycle tries again
            log.exception("the candidates could not be copied to the shared database")
        store.set("last_ok", time.time())
        store.set("last_error", None)
        report.build(store, cfg, store.home)
        store.set("fails", 0)  # only now: a dashboard that is not updated is also a failed cycle
        log.info("cycle done: %d catalogues read, %d candidates to look at", n, len(fresh))
        return fresh
    except Exception as e:
        fails = store.get("fails", 0) + 1
        store.set("fails", fails)
        store.set("last_error", f"{type(e).__name__}: {e}")
        if fails == 3:  # silence must never look like an empty sky
            push(cfg, "Transient Hunter is down", "Three cycles in a row failed. Check hunter.log.")
        try:
            report.build(store, cfg, store.home)  # shows what went wrong
        except Exception:
            log.exception("the dashboard could not be updated")
        raise


def push(cfg: dict, title: str, body: str) -> bool:
    """Send an alert to the phone. Returns whether that worked."""
    a = cfg["alert"]
    if not a["ntfy_topic"]:
        return False
    try:
        message = {"data": body.encode(), "headers": {"Title": title}, "timeout": 30}
        # test_never_submits_to_tns compares the text of every request in this package, so the quotes stay
        r = requests.post(f'{a["ntfy_server"].rstrip("/")}/{a["ntfy_topic"]}', **message)  # fmt: skip
        r.raise_for_status()
        return True
    except Exception as e:
        log.warning("notification failed: %s", e)
        return False


# ---------------------------------------------------------------- catalogues


def sync(store: Store, mast, cfg: dict) -> int:
    """Look for new exposures and read the catalogues of a number of them. Returns how many were read."""
    search = cfg["search"]
    filters = [f.upper() for f in search["filters"]]
    for exposure in mast.exposures(search["programs"]):
        if not filters or exposure["filter"] in filters:
            store.db.execute(
                "INSERT OR IGNORE INTO cats(name,program,detector,filter,mjd,state) "
                "VALUES(?,?,?,?,?,'queued')",
                tuple(exposure[key] for key in ("name", "program", "detector", "filter", "mjd")),
            )
    store.db.commit()
    raw = store.home / "catalogs" / "download.parquet"
    n = failed_in_a_row = 0
    for row in _queue(store, search["backfill"])[: search["max_catalogs_per_cycle"]]:
        raw.unlink(missing_ok=True)
        try:
            _read_catalogue(store, mast, row["name"], raw)
            n, failed_in_a_row = n + 1, 0
        except Exception as e:
            failed_in_a_row += 1
            log.warning("%s: %s", row["name"], e)
            store.x(
                "UPDATE cats SET tries=tries+1, state=CASE WHEN tries>=9 THEN 'missing' ELSE 'queued' "
                "END WHERE name=?",
                row["name"],
            )
            if failed_in_a_row >= 10:
                raise RuntimeError(f"10 catalogue downloads failed in a row, last: {e}") from e
        finally:
            raw.unlink(missing_ok=True)
    return n


def _queue(store: Store, backfill: bool) -> list:
    """The catalogues to read: those of the last three days first, then older ones for the baseline."""
    newest = store.q("SELECT max(mjd) m FROM cats")[0]["m"]
    if newest is None:
        return []
    rows = store.q("SELECT * FROM cats WHERE state='queued' AND mjd>=? ORDER BY mjd DESC", newest - 3)
    if backfill:
        rows += store.q(
            "SELECT * FROM cats WHERE state='queued' AND mjd<? ORDER BY tries, mjd DESC", newest - 3
        )
    return rows


def _read_catalogue(store: Store, mast, name: str, raw: Path) -> None:
    """Download one catalogue to ``raw``, keep a slim copy, and note its field."""
    if not mast.fetch(name, raw):
        raise FileNotFoundError("no catalogue product")
    n, ra, dec, radius = catalog.slim(raw, store.home / "catalogs" / f"{name}.npz")
    store.x("UPDATE cats SET state='done', n=?, ra=?, dec=?, radius=? WHERE name=?", n, ra, dec, radius, name)


# ---------------------------------------------------------------- search


def analyse(store: Store, cfg: dict) -> set[int]:
    """Compare every new catalogue with those that overlap it. Returns the candidates it found or changed."""
    load = _catalogue_loader(store.home)
    touched = set()
    done = store.q("SELECT * FROM cats WHERE state='done' AND n>=20")
    new = [r for r in done if not r["analysed"]]
    for anchor in sorted(new, key=lambda r: (r["filter"], r["ra"], r["mjd"])):
        others = _closest_per_epoch(_overlapping(done, anchor), anchor, cfg["detect"]["epoch_gap_days"])
        cands, tested = detect.field(
            dict(anchor), others[-80:], anchor["ra"], anchor["dec"], load, cfg["detect"]
        )
        if tested and len(cands) > max(10, 0.02 * tested):
            log.warning(
                "%s: %d of %d sources changed, so the exposure is suspect. Field skipped",
                anchor["name"],
                len(cands),
                tested,
            )
            cands = []
        for cand in cands:
            cand["score"] = detect.score(cand)
            touched.add(store.upsert(cand, "new"))
        store.x("UPDATE cats SET analysed=1 WHERE name=?", anchor["name"])
    _withdraw(store)
    return touched


def compare_again(store: Store) -> int:
    """Mark all catalogues as not compared, so that the next cycle uses the current rules on them. Returns
    how many there are.
    """
    n = store.x("UPDATE cats SET analysed=0 WHERE state='done' AND n>=20").rowcount
    store.set("compare_again", time.time())
    return n


def _withdraw(store: Store) -> None:
    """After a new comparison of everything: set candidates aside that were not found again."""
    since = store.get("compare_again")
    if since is None:
        return
    n = store.x("UPDATE cands SET status='withdrawn' WHERE status='new' AND updated<?", since).rowcount
    store.set("compare_again", None)
    log.info("compared everything again: %d candidates were not found this time", n)


def _catalogue_loader(home: Path) -> detect.Load:
    """A function that reads the slim copy of a catalogue and remembers the last ones."""
    cache = {}

    def load(name):
        if name not in cache:
            if len(cache) > 60:
                cache.pop(next(iter(cache)))
            with np.load(home / "catalogs" / f"{name}.npz") as z:
                cache[name] = {key: z[key] for key in z.files}
        return cache[name]

    return load


def _distance(r, anchor) -> float:
    """Degrees between the centres of two catalogues."""
    dra = (r["ra"] - anchor["ra"] + 180) % 360 - 180
    return np.hypot(dra * np.cos(np.radians(anchor["dec"])), r["dec"] - anchor["dec"])


def _overlapping(rows: list, anchor) -> list:
    return [
        r
        for r in rows
        if r["filter"] == anchor["filter"]
        and r["name"] != anchor["name"]
        and _distance(r, anchor) < r["radius"] + anchor["radius"]
    ]


def _closest_per_epoch(rows: list, anchor, epoch_gap: float) -> list[dict]:
    """The 8 closest pointings per epoch, so that memory stays bounded when there are many exposures."""

    def epoch(r):
        return round(r["mjd"] / epoch_gap)

    def order(r):
        return epoch(r), _distance(r, anchor)

    count, keep = {}, []
    for r in sorted(rows, key=order):
        count[epoch(r)] = count.get(epoch(r), 0) + 1
        if count[epoch(r)] <= 8:
            keep.append(dict(r))
    return keep


# ---------------------------------------------------------------- checks


def vet(store: Store, cfg: dict, mast, touched: set[int]) -> list[tuple]:
    """Check the candidates that changed or still wait, the best ones first, and send an alert about the new
    ones. Returns those as (id, score, TNS note).
    """
    alert = cfg["alert"]
    services = Services(cfg["network"]["timeout"], cfg["network"]["retries"])
    # also those with an alert: a catalogue that was down has to be asked, and the TNS learns new objects
    pending = {r["id"] for r in store.q("SELECT id FROM cands WHERE status='new'")}
    rows = [store.q("SELECT * FROM cands WHERE id=?", i)[0] for i in touched | pending]
    looked_at = 0
    fresh = []
    # the score in the row is from an earlier cycle, and the images go to the best ones first
    current = [(_score(data["bands"]), row, data) for row in rows for data in [json.loads(row["data"])]]
    for _, row, data in sorted(current, key=lambda c: -c[0]):
        bands = data["bands"]
        checks = data["checks"] = dict(data.get("checks", {}))
        score = _score(bands)
        status = _check_known(store.home, row, checks, services if score >= alert["min_score"] else None)
        if status == "new" and score >= alert["min_score"]:
            best = max(bands.values(), key=lambda b: b["score"])
            pair = [p["name"] for p in images.pick(best, cfg["detect"]["epoch_gap_days"])]
            if checks.get("_images") != pair:  # not looked at already
                room = looked_at < alert["cutouts_per_cycle"]
                looked_at += _check_images(store, cfg, mast, row["id"], best, checks, pair, room)
            if checks.get("_images") == pair:
                status = _apply_images(best, checks)
                score = _score(bands)
        store.x(
            "UPDATE cands SET score=?, status=?, data=? WHERE id=?",
            score,
            status,
            json.dumps(data),
            row["id"],
        )
        ready = not row["pushed"] and checks.get("Images") != WAITING
        if status == "new" and score >= alert["min_score"] and ready:
            fresh.append((row["id"], score, checks["TNS"]))
    if fresh and _announce(cfg, fresh):
        for cand_id, *_ in fresh:
            store.x("UPDATE cands SET pushed=1 WHERE id=?", cand_id)
    return fresh


def _score(bands: dict[str, dict]) -> float:
    return max(detect.score(band, len(bands)) for band in bands.values())


def _check_known(home: Path, row, checks: dict, services: Services | None) -> str:
    """Look the position up, write the answers into ``checks``, and return the status that follows. Without
    ``services`` SIMBAD and Gaia are not asked.
    """
    checks["TNS"], name = known.tns_match(home, row["ra"], row["dec"])
    star = checks.get("_star", False)
    if services and any(known.unfinished(checks.get(c)) for c in STAR_CATALOGUES):
        notes, found = known.stars(row["ra"], row["dec"], services)
        # an answer from an earlier cycle is not replaced by a failure
        notes = {k: v for k, v in notes.items() if known.unfinished(checks.get(k)) or not known.unfinished(v)}
        star = star or found
        checks.update(notes, _star=star)
    for catalogue in STAR_CATALOGUES:
        checks.setdefault(catalogue, BELOW_SCORE)
    return "known" if name else "star" if star else "new"


def _check_images(
    store: Store, cfg: dict, mast, cand_id: int, best: dict, checks: dict, pair: list[str], room: bool
) -> bool:
    """Compare the images of both dates and write the result into ``checks``. Returns whether it tried."""
    if not cfg["alert"]["cutouts_per_cycle"]:
        checks["Images"] = "not checked (switched off in config.toml)"
        return False
    if not room:
        checks["Images"] = WAITING
        return False
    folder, name = store.home / "cutouts", f"TH-{cand_id:04d}.png"
    try:
        folder.mkdir(exist_ok=True)
        seen = images.make(mast, best, folder / name, cfg["detect"])
        store.x("UPDATE cands SET cutout=? WHERE id=?", name, cand_id)
        checks.update(Images=seen["note"], _images=pair, _artefact=seen["artefact"], _delta=seen["delta_mag"])
    except Exception as e:
        log.warning("images of TH-%04d failed: %s", cand_id, e)
        checks["_tries"] = checks.get("_tries", 0) + 1
        # the archive may be back next time, a missing package is not
        retry = checks["_tries"] < 3 and not isinstance(e, ImportError)
        checks["Images"] = WAITING if retry else f"not checked ({type(e).__name__})"
    return True


def _apply_images(best: dict, checks: dict) -> str:
    """The status that follows from the images. A measured change replaces the limit from the catalogue."""
    if checks["_artefact"]:
        return "artefact"
    if checks["_delta"] is not None and best["lower_limit"]:
        # the images show it on both dates, so the limit is not the change
        best.update(
            delta_mag=round(checks["_delta"], 3),
            lower_limit=False,
            kind={"appeared": "brightened", "vanished": "faded"}[best["kind"]],
        )
    best["confirmed"] = not str(checks["Images"]).startswith("not checked")
    best["score"] = detect.score(best)
    return "new"


def _announce(cfg: dict, fresh: list[tuple]) -> bool:
    cand_id, score, tns = fresh[0]
    body = (
        f"Best: TH-{cand_id:04d}, score {score:.1f}. "
        + ("TNS was NOT checked. " if known.unfinished(tns) else "")
        + "Open the dashboard."
    )
    return push(cfg, f"{len(fresh)} new transient candidate(s)", body)


# ---------------------------------------------------------------- shared database


def share(store: Store, cfg: dict) -> None:
    """Copy the candidates to the database that all ACHIRD tools share. One that turns out to be known gets
    that as evidence.
    """
    from achird.candidates import CandidateStore, shared_db

    db = CandidateStore(Path(cfg["candidates"]["db"] or shared_db()).expanduser())
    there = set(db.list()["candidate_id"])
    finds = []
    for row in store.q("SELECT * FROM cands"):
        find = _as_find(row)
        images_note = json.loads(row["data"]).get("checks", {}).get("Images")
        good = row["status"] == "new" and row["score"] >= cfg["alert"]["min_score"]
        if find.candidate_id in there or good and images_note != WAITING:
            finds.append((find, f"hunter:{row['status']}:{row['updated']}"))
    new = sum(find.candidate_id not in there for find, _ in finds)
    if new > TOO_MANY:  # nothing can be deleted there
        log.warning(
            "%d new candidates at once point to bad data, so they are only on the dashboard. "
            "Raise alert.min_score to put the best of them in the shared list",
            new,
        )
        finds = [(find, run_id) for find, run_id in finds if find.candidate_id in there]
    for find, run_id in finds:
        db.add([find], "Achird Transient Hunter", run_id)


def _as_find(row):
    """A candidate in the form of the shared database, with the checks as evidence."""
    from achird.candidates import Find

    data = json.loads(row["data"])
    best = max(data["bands"].values(), key=lambda b: b["score"])
    names = ("TNS", "SIMBAD", "Gaia DR3", "Images")
    checks = {k: v for k, v in data.get("checks", {}).items() if k in names}
    catalogues = [v for k, v in checks.items() if k != "Images"]
    complete = len(catalogues) == 3 and not any(known.unfinished(v) for v in catalogues)
    summary = "; ".join(f"{k}: {v}" for k, v in checks.items())
    return Find(
        key=f"hunter:{row['ra']:.5f}:{row['dec']:.5f}",
        source_sha256="NO-CHECKSUM",
        source_file=best["lc"][-1]["name"],
        data_kind="UNVERIFIED",  # the catalogues come from MAST, but no checksum of them is kept
        reason=(
            f"Source {best['kind']}: {'at least ' if best['lower_limit'] else ''}{best['delta_mag']:.2f} mag "
            f"in {best['filter']}, {best['sigma']:.1f} sigma. "
            f"Achird Transient Hunter score {row['score']:.1f}"
        ),
        ra=row["ra"],
        dec=row["dec"],
        snr=best["sigma"],
        observatory="Nancy Grace Roman Space Telescope",
        instrument="WFI",
        filter=", ".join(sorted(data["bands"])),
        flags="; ".join(best["flags"]),
        row={
            "hunter_id": f"TH-{row['id']:04d}",
            "hunter_status": row["status"],
            "score": row["score"],
            "bands": data["bands"],
        },
        evidence=[("crossmatch" if complete else "other", summary, checks)] if checks else [],
    )

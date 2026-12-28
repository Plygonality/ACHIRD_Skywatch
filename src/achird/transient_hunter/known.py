"""Known-object checks.

A check that was not done says "not checked", one that went wrong "query failed", and both are repeated in a
later cycle. Only "no match" means that a catalogue was asked and had nothing.
"""

from __future__ import annotations

import copy
import csv
import io
import json
import logging
import time
import zipfile
from pathlib import Path

import numpy as np
import requests

from achird.core.services import MIRRORS, ServiceDown, Services

log = logging.getLogger("hunter")
NEARBY = 60.0  # arcsec: a TNS object that close is mentioned
TNS_URL = "https://www.wis-tns.org/system/files/tns_public_objects/tns_public_objects.csv.zip"


def tns_refresh(home: Path, cfg: dict) -> None:
    """Daily public TNS catalogue. Needs only the user ID and name, no API key."""
    path = home / "tns.npz"
    if path.exists() and time.time() - path.stat().st_mtime < 6 * 3600:
        return
    if not cfg["user_id"] or not cfg["user_name"]:
        return
    agent = "tns_marker" + json.dumps({"tns_id": cfg["user_id"], "type": "user", "name": cfg["user_name"]})
    try:
        r = requests.post(TNS_URL, headers={"User-Agent": agent}, timeout=180)
        r.raise_for_status()
        save_tns(r.content, path)
    except Exception as e:
        log.warning("TNS catalogue not refreshed: %s", e)


def save_tns(content: bytes, path: Path) -> None:
    """Keep the positions and names from the zipped CSV file of the TNS."""
    archive = zipfile.ZipFile(io.BytesIO(content))
    lines = archive.read(archive.namelist()[0]).decode("utf-8", "replace").splitlines()
    # line 1 is a date range
    start = next(i for i, line in enumerate(lines[:5]) if "declination" in line)
    rows = []
    for r in csv.DictReader(lines[start:]):
        try:
            place = float(r["ra"]), float(r["declination"])
        except (TypeError, ValueError):
            continue  # an object without a position
        if np.isfinite(place).all():
            rows.append((*place, f"{r['name_prefix']} {r['name']}"))
    if not rows:
        raise ValueError("no positions in the TNS catalogue")
    np.savez_compressed(path, ra=[r[0] for r in rows], dec=[r[1] for r in rows], name=[r[2] for r in rows])


def tns_match(home: Path, ra: float, dec: float, radius: float = 3.0) -> tuple[str, str | None]:
    """A note, and the name of the nearest TNS object within ``radius`` (arcsec) if there is one.

    An object just outside the radius is named in the note: positions in the TNS come from many telescopes.
    """
    path = home / "tns.npz"
    if not path.exists():
        return "not checked", None
    age = (time.time() - path.stat().st_mtime) / 3600
    if age > 48:
        return f"not checked (local copy is {age:.0f} h old)", None
    tns = np.load(path)
    if not len(tns["ra"]):
        return "not checked (the local copy is empty)", None
    dra = (tns["ra"] - ra + 180) % 360 - 180
    distance = np.hypot(dra * np.cos(np.radians(dec)), tns["dec"] - dec) * 3600
    i = int(np.nanargmin(distance))
    if distance[i] <= radius:
        return f"{tns['name'][i]} at {distance[i]:.2f} arcsec", str(tns["name"][i])
    near = f"nearest: {tns['name'][i]} at {distance[i]:.1f} arcsec, " if distance[i] <= NEARBY else ""
    return f"no match within {radius:g} arcsec ({near}daily copy, {age:.0f} h old)", None


def unfinished(note) -> bool:
    """Whether a check still has to be done, because it was not asked or failed. Neither means "nothing"."""
    return not note or str(note).startswith(("not checked", "query failed"))


def state(note) -> str:
    """The outcome of a check in one word: match, no match, not checked or query failed."""
    text = str(note or "not checked")
    return next((s for s in ("no match", "not checked", "query failed") if text.startswith(s)), "match")


def stars(ra: float, dec: float, services: Services | None = None) -> tuple[dict[str, str], bool]:
    """SIMBAD and Gaia DR3. Returns (notes, is_star)."""
    from astropy.coordinates import SkyCoord

    services = services or Services()
    position = SkyCoord(ra, dec, unit="deg")
    notes, star = {}, False
    notes["SIMBAD"], answer = _ask(services, "SIMBAD", _simbad, position)
    notes["SIMBAD"] = answer or notes["SIMBAD"]
    notes["Gaia DR3"], answer = _ask(services, "VizieR", _gaia, position)
    if answer:
        notes["Gaia DR3"], star = answer
    return notes, star


def _ask(services: Services, service: str, query, position):
    """Ask a service, or its mirror. A note for when it did not work, and the answer or None."""
    mirror = MIRRORS[service.lower()]
    try:
        options = [(service, lambda: query(position)), (mirror, lambda: query(position, mirror))]
        return "", services.first(options)
    except ServiceDown:
        return f"not checked ({service} is down)", None
    except Exception as e:
        cause = e.__cause__ or e
        return f"query failed ({type(cause).__name__})", None


def _simbad(position, server: str | None = None) -> str:
    import astropy.units as u
    from astroquery.simbad import Simbad

    simbad = Simbad
    if server:
        simbad = copy.copy(Simbad)  # the original is shared by everything that uses astroquery
        simbad.server = server
    table = simbad.query_region(position, radius=2 * u.arcsec)
    if table is None or not len(table):
        return "no match within 2 arcsec"
    return ", ".join(str(name) for name in table["main_id"])


def _gaia(position, server: str | None = None) -> tuple[str, bool]:
    """The nearest source, and whether it moves or has a parallax: then it is a star in the Milky Way."""
    import astropy.units as u
    from astroquery.vizier import Vizier

    vizier = Vizier(columns=["Source", "Gmag", "Plx", "e_Plx", "PM", "e_pmRA"])
    if server:
        vizier.VIZIER_SERVER = server
    tables = vizier.query_region(position, radius=1 * u.arcsec, catalog="I/355/gaiadr3")
    if not len(tables) or not len(tables[0]):
        return "no match within 1 arcsec", False
    source = tables[0][0]

    def value(column):
        return float(np.ma.filled(np.ma.asarray(source[column], float), np.nan))

    star = bool(value("PM") > 5 * value("e_pmRA") or value("Plx") > 5 * value("e_Plx"))
    note = f"{source['Source']}, G={value('Gmag'):.2f}" + (", moving: Milky Way star" if star else "")
    return note, star

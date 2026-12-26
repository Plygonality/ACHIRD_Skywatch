"""Known-object checks. A check that could not run is reported as 'not checked', never as clean."""

from __future__ import annotations

import csv
import io
import json
import logging
import time
import zipfile
from pathlib import Path

import numpy as np
import requests

log = logging.getLogger("hunter")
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
    rows = [
        (float(r["ra"]), float(r["declination"]), f"{r['name_prefix']} {r['name']}")
        for r in csv.DictReader(lines[start:])
        if r.get("ra")
    ]
    np.savez_compressed(path, ra=[r[0] for r in rows], dec=[r[1] for r in rows], name=[r[2] for r in rows])


def tns_match(home: Path, ra: float, dec: float, radius: float = 3.0) -> tuple[str, str | None]:
    """A note, and the name of the nearest TNS object within ``radius`` (arcsec) if there is one."""
    path = home / "tns.npz"
    if not path.exists():
        return "not checked", None
    age = (time.time() - path.stat().st_mtime) / 3600
    if age > 48:
        return f"not checked (local copy is {age:.0f} h old)", None
    tns = np.load(path)
    dra = (tns["ra"] - ra + 180) % 360 - 180
    distance = np.hypot(dra * np.cos(np.radians(dec)), tns["dec"] - dec) * 3600
    i = int(distance.argmin())
    if distance[i] <= radius:
        return f"{tns['name'][i]} at {distance[i]:.2f} arcsec", str(tns["name"][i])
    return f"no match within {radius:g} arcsec (daily copy, {age:.0f} h old)", None


def stars(ra: float, dec: float) -> tuple[dict[str, str], bool]:
    """SIMBAD and Gaia DR3. Returns (notes, is_star)."""
    from astropy.coordinates import SkyCoord

    position = SkyCoord(ra, dec, unit="deg")
    notes, star = {}, False
    try:
        notes["SIMBAD"] = _simbad(position)
    except Exception as e:
        notes["SIMBAD"] = f"not checked ({type(e).__name__})"
    try:
        notes["Gaia DR3"], star = _gaia(position)
    except Exception as e:
        notes["Gaia DR3"] = f"not checked ({type(e).__name__})"
    return notes, star


def _simbad(position) -> str:
    import astropy.units as u
    from astroquery.simbad import Simbad

    table = Simbad.query_region(position, radius=2 * u.arcsec)
    if table is None or not len(table):
        return "no match within 2 arcsec"
    return ", ".join(str(name) for name in table["main_id"])


def _gaia(position) -> tuple[str, bool]:
    """The nearest source, and whether it moves or has a parallax: then it is a star in the Milky Way."""
    import astropy.units as u
    from astroquery.vizier import Vizier

    tables = Vizier(columns=["Source", "Gmag", "Plx", "e_Plx", "PM", "e_pmRA"]).query_region(
        position, radius=1 * u.arcsec, catalog="I/355/gaiadr3"
    )
    if not len(tables) or not len(tables[0]):
        return "no match within 1 arcsec", False
    source = tables[0][0]

    def value(column):
        return float(np.ma.filled(np.ma.asarray(source[column], float), np.nan))

    star = bool(value("PM") > 5 * value("e_pmRA") or value("Plx") > 5 * value("e_Plx"))
    note = f"{source['Source']}, G={value('Gmag'):.2f}" + (", moving: Milky Way star" if star else "")
    return note, star

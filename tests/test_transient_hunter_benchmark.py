"""Benchmark of Achird Transient Hunter on public Roman data of the COSMOS field (programmes 1049 and 1095).

``roman_known_transients.npz`` holds what the F062 source catalogues list within 30 arcsec of two transients
that Roman discovered and the TNS names, with the bright stars around them. ``roman_checked_candidates.json``
holds the 57 candidates whose images were looked at in December 2026, with the outcome. Both come from
calibrated products and are not simulations.
"""

import json
from pathlib import Path

import numpy as np
import pytest

from achird.transient_hunter import catalog, config, detect

DATA = Path(__file__).parent / "data"
KNOWN = {"AT 2026anlz": (150.162047, 2.117035), "AT 2026ajoc": (150.289242, 2.473573)}
BUDGET = config.DEFAULTS["alert"]["cutouts_per_cycle"]


@pytest.mark.parametrize("name", KNOWN)
def test_known_transients_are_recovered(name):
    with np.load(DATA / "roman_known_transients.npz") as z:
        metas = [m | {"key": str(i)} for i, m in enumerate(json.loads(str(z["meta"])))]
        files = {
            m["name"]: {c: z[f"{m['key']}_{c}"] for c in ("ra", "dec", "flux", "err", "ext", "bad", "fwhm")}
            for m in metas
        }
    metas = [m for m in metas if m["transient"] == name]
    ra, dec = KNOWN[name]
    best = 0.0
    for anchor in metas:
        others = [m for m in metas if m is not anchor]
        found, _ = detect.field(anchor, others, ra, dec, files.__getitem__, config.DEFAULTS["detect"])
        for c in found:
            x, y = catalog.project(np.array([c["ra"]]), np.array([c["dec"]]), ra, dec)
            if np.hypot(x[0], y[0]) < 1:
                best = max(best, detect.score(c))
    assert best >= config.DEFAULTS["alert"]["min_score"]


def test_the_images_of_real_changes_are_looked_at_first(record_property):
    rows = json.loads((DATA / "roman_checked_candidates.json").read_text(encoding="utf-8"))
    rows.sort(key=lambda r: -detect.score(r))
    looked_at = [r for r in rows if detect.score(r) >= config.DEFAULTS["alert"]["min_score"]]
    numbers = {
        "candidates looked at": len(looked_at),
        "false among them": sum(not r["real"] for r in looked_at),
        "real among them": sum(r["real"] for r in looked_at),
        "real in the first cycle": sum(r["real"] for r in rows[:BUDGET]),
        "known transients": sum(r["known"] is not None for r in looked_at),
    }
    for name, value in numbers.items():
        record_property(name, value)
        print(f"{name}: {value}")
    # 0.1.2 looked at 57, 47 of them false
    assert numbers["known transients"] == 2
    assert numbers["candidates looked at"] <= 36 and numbers["real among them"] >= 8
    assert numbers["false among them"] <= 28

"""The dashboard, ``dashboard.html``, and the drafts of TNS reports."""

from __future__ import annotations

import html
import json
import time
from itertools import cycle
from pathlib import Path
from urllib.parse import urlencode

from astropy.coordinates import Angle
from astropy.time import Time

CSS = """:root{color-scheme:dark}*{box-sizing:border-box}body{margin:0 auto;max-width:980px;\
padding:24px 16px;background:#080808;color:#e8e8e8;
font:15px/1.5 system-ui,sans-serif}h1{font-size:26px;font-weight:600;margin:0}h2{font-size:18px;margin:0}\
small,.m{font:11px ui-monospace,Consolas,monospace;color:#a0a0a0}
article{background:#121212;border-radius:18px;padding:18px;margin:18px 0}a{color:#fff}img,svg{width:100%;\
max-width:640px;height:auto;display:block;margin:12px 0}
li{margin:2px 0}pre{white-space:pre-wrap;overflow-wrap:anywhere;background:#0b0b0b;padding:12px;\
border-radius:10px;font-size:12px}.w{border:1px solid #777;border-radius:12px;padding:10px 14px}
.s{margin:32px 0 0}table{border-collapse:collapse;margin:18px 0}caption{text-align:left;color:#a0a0a0}
td,th{text-align:left;font-weight:400;padding:4px 14px 4px 0;border-bottom:1px solid #333}"""


# one per imaging filter of Roman; two more greys would look like the others
COLOURS = ("#fff", "#aaa", "#777", "#ccc", "#999", "#666", "#e8a33d", "#5aa9e6")


# heading, statuses and how many are shown; the best ones come first
SECTIONS = (
    ("To review", ("new",), 100),
    ("Known objects", ("known", "star"), 50),
    (
        "Set aside: artefacts, and candidates that a new comparison did not find",
        ("artefact", "withdrawn"),
        50,
    ),
)
SERVICES = ("TNS", "SIMBAD", "Gaia DR3", "Images")


def build(store, cfg: dict, home: Path) -> None:
    """Write the dashboard and one draft per candidate."""
    everything = store.q("SELECT * FROM cands ORDER BY score DESC")
    parts = [head(), summary(store, len(everything))]
    parts += notices(store.get("last_error"), cfg, bool(everything))
    parts.append(check_table(everything, cfg["alert"]["min_score"]))
    (home / "drafts").mkdir(exist_ok=True)
    for title, statuses, limit in SECTIONS:
        rows = [r for r in everything if r["status"] in statuses]
        if not rows:
            continue
        shown = f", the best {limit} shown" if len(rows) > limit else ""
        parts.append(f'<h2 class="s">{title} ({len(rows)}{shown})</h2>')
        for row in rows[:limit]:
            data = json.loads(row["data"])
            bands, checks = data["bands"], data.get("checks", {})
            text = draft(row["id"], bands, cfg, checks)
            (home / "drafts" / f"TH-{row['id']:04d}.txt").write_text(text, "utf-8")
            parts.append(article(row, bands, checks, text))
    tmp = home / "dashboard.tmp"
    tmp.write_text("\n".join(parts), "utf-8")
    tmp.replace(home / "dashboard.html")


# ---------------------------------------------------------------- parts of the dashboard


def head() -> str:
    return (
        '<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" '
        'content="width=device-width,initial-scale=1"><meta http-equiv="refresh" '
        f'content="300"><title>Transient Hunter</title><style>{CSS}</style>\n'
        "<h1>Transient Hunter</h1>"
    )


def summary(store, n_candidates: int) -> str:
    """When the last cycle succeeded, and how many catalogues are in which state."""
    states = {r["state"]: r["c"] for r in store.q("SELECT state, count(*) c FROM cats GROUP BY state")}
    last = store.get("last_ok")
    return (
        '<p class="m">LAST GOOD CYCLE '
        f"{time.strftime('%Y-%m-%d %H:%M', time.localtime(last)) if last else 'NEVER'} / "
        f"{states.get('done', 0)} CATALOGUES READ / {states.get('queued', 0)} QUEUED / "
        f"{states.get('missing', 0)} UNAVAILABLE / {n_candidates} CANDIDATES</p>"
    )


def check_table(rows: list, min_score: float) -> str:
    """How many of the candidates to review were checked where, so that a gap cannot be missed."""
    from .known import state

    rows = [r for r in rows if r["status"] == "new" and r["score"] >= min_score]
    if not rows:
        return ""
    states = ("match", "no match", "not checked", "query failed")
    lines = []
    for service in SERVICES:
        notes = [json.loads(r["data"]).get("checks", {}).get(service) for r in rows]
        if service == "Images":
            done = sum(not str(n or "not checked").startswith(("not checked", "waiting")) for n in notes)
            cells = f"<td colspan=2>{done} looked at</td><td>{len(notes) - done}</td><td></td>"
        else:
            found = [state(n) for n in notes]
            cells = "".join(f"<td>{found.count(s)}</td>" for s in states)
        lines.append(f"<tr><th>{service}</th>{cells}</tr>")
    heads = "".join(f"<th>{s}</th>" for s in states)
    return (
        f"<table><caption>Checks of the {len(rows)} candidates to review with a score of {min_score:g} or "
        f"more. Not checked and query failed do not mean unknown.</caption>"
        f"<tr><th></th>{heads}</tr>{''.join(lines)}</table>"
    )


def notices(error: str | None, cfg: dict, any_candidates: bool) -> list[str]:
    """What the reader has to know before looking at the candidates."""
    out = []
    if error:
        out.append(f'<p class="w">Last cycle failed: {html.escape(error)}</p>')
    if not cfg["tns"]["user_id"] or not cfg["tns"]["user_name"]:
        out.append(
            '<p class="w">TNS is not being checked. Set tns.user_id and tns.user_name in config.toml.</p>'
        )
    if not any_candidates:
        out.append(
            "<p>No candidates yet. A result needs at least two epochs of the same field in the same "
            "filter.</p>"
        )
    return out


def article(row, bands: dict[str, dict], checks: dict, draft_text: str) -> str:
    """One candidate: its change, light curve, pictures, checks and draft."""
    e = html.escape
    best = max(bands.values(), key=lambda b: b["score"])
    at_least = "at least " if best["lower_limit"] else ""
    host = best["host_arcsec"]
    curve_and_text = (
        f'<article id="c{row["id"]}"><small>{e(row["status"].upper())} / SCORE {row["score"]:.1f} / '
        f"{e(' '.join(sorted(bands)))}</small>"
        f"<h2>TH-{row['id']:04d}: {best['kind']} by {at_least}{best['delta_mag']:.2f} mag</h2>"
        f"<p>{best['ra']:.6f} {best['dec']:+.6f}, {best['sigma']:.0f} sigma"
        + (f", extended source {host} arcsec away" if host is not None else "")
        + f"</p>{curve(bands)}"
    )
    pictures = (
        [f'<img src="cutouts/{e(row["cutout"])}" alt="Bright and faint epoch cutouts">']
        if row["cutout"]
        else []
    )
    flags = sorted({flag for band in bands.values() for flag in band["flags"]})
    items = [f"{e(k)}: {e(str(v))}" for k, v in checks.items() if k[0] != "_"]
    items += [f"Caution: {e(flag)}" for flag in flags]
    checks_and_draft = (
        f"<ul>{''.join(f'<li>{item}</li>' for item in items)}</ul>"
        f'<p>Live TNS check, right before submitting: <a href="{e(tns_link(best))}">within 5 arcsec</a>, '
        f'and <a href="{e(tns_link(best, 60))}">within 60 arcsec</a> in case the first finds nothing</p>'
        "<details><summary>TNS report draft</summary>"
        f"<pre>{e(draft_text)}</pre></details></article>"
    )
    return "\n".join([curve_and_text, *pictures, checks_and_draft])


def curve(bands: dict[str, dict]) -> str:
    """The light curve as SVG: circles for detections, triangles for limits."""
    points = [
        (p["mjd"], p["mag"] if p["mag"] is not None else p["limit"], p["mag"] is None, name)
        for name, band in sorted(bands.items())
        for p in band["lc"]
    ]
    t0, t1 = min(p[0] for p in points), max(p[0] for p in points)
    m0, m1 = min(p[1] for p in points) - 0.3, max(p[1] for p in points) + 0.3

    def to_x(t):
        return 60 + 500 * (t - t0) / ((t1 - t0) or 1)

    def to_y(m):
        return 20 + 170 * (m - m0) / (m1 - m0)

    colour = dict(zip(sorted(bands), cycle(COLOURS)))
    out = ['<svg viewBox="0 0 640 230" role="img" aria-label="Light curve">']
    for m in (m0 + 0.3, m1 - 0.3):
        out.append(f'<text x="4" y="{to_y(m) + 4:.0f}" fill="#aaa" font-size="12">{m:.2f}</text>')
    out.append(
        f'<text x="60" y="222" fill="#aaa" font-size="12">MJD {t0:.1f}</text><text x="560" y="222" '
        f'text-anchor="end" fill="#aaa" font-size="12">{t1:.1f}</text>'
    )
    for t, m, is_limit, name in points:
        x, y = to_x(t), to_y(m)
        out.append(
            f'<path d="M{x - 4:.1f} {y - 3:.1f}h8l-4 7z" fill="none" stroke="{colour[name]}"/>'
            if is_limit
            else f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="{colour[name]}"/>'
        )
    for i, name in enumerate(sorted(bands)):
        out.append(
            f'<circle cx="582" cy="{26 + 18 * i}" r="4" fill="{colour[name]}"/><text x="592" '
            f'y="{30 + 18 * i}" fill="#ccc" font-size="12">{name}</text>'
        )
    return "".join(out) + "</svg>"


# ---------------------------------------------------------------- TNS


def tns_link(cand: dict, radius: int = 5) -> str:
    """The search page of the TNS for this position, for a person to open."""
    return "https://www.wis-tns.org/search?" + urlencode(
        dict(ra=f"{cand['ra']:.6f}", decl=f"{cand['dec']:.6f}", radius=radius, coords_unit="arcsec")
    )


def _last_nondetection(before: dict | None) -> str:
    if not before:
        return "none: already visible in the first exposure. TNS needs archival non-detection info"
    return (
        f"{Time(before['mjd'], format='mjd').iso} UTC, limit about {before['limit']} AB "
        "(estimated from the catalogue)"
    )


def draft(cand_id: int, bands: dict[str, dict], cfg: dict, checks: dict) -> str:
    """The text of a report that a person can check and submit."""

    def first_detection(band):
        return next(p for p in band["lc"] if p["mag"] is not None)

    cand = min(bands.values(), key=lambda b: first_detection(b)["mjd"])
    first = first_detection(cand)
    ra = Angle(cand["ra"], "deg").to_string("hourangle", sep=":", precision=3, pad=True)
    dec = Angle(cand["dec"], "deg").to_string("deg", sep=":", precision=2, pad=True, alwayssign=True)
    lines = [
        f"TNS AT REPORT DRAFT for TH-{cand_id:04d}. Review it, then submit it yourself.",
        "",
        f"RA            {cand['ra']:.6f} deg   {ra}",
        f"Dec           {cand['dec']:+.6f} deg   {dec}",
        "AT type       PSN (check: use AGN or NUC if it sits on a galaxy nucleus)",
        f"Reporter      {cfg['tns']['reporter']}",
        f"Internal name TH-{cand_id:04d}",
        f"Discovery     {Time(first['mjd'], format='mjd').iso} UTC (first detection)",
        f"Photometry    {first['mag']} +/- {first['err']} AB, {cand['filter']}, Roman WFI, "
        f"exposure {first['name']}",
        f"Last non-det. {_last_nondetection(cand['last_nondetection'])}",
        "Remarks       Found by automated comparison of public Roman WFI source catalogues. "
        "Preliminary calibration. Unclassified candidate.",
        "",
        "ALL PHOTOMETRY (MJD, filter, AB mag, error or limit, exposure)",
    ]
    for name, band in sorted(bands.items()):
        for p in band["lc"]:
            value = f"{p['mag']:.3f}  {p['err']:.3f}" if p["mag"] is not None else f">{p['limit']:.2f}  limit"
            lines.append(f"{p['mjd']:.5f}  {name}  {value}  {p['name']}")
    return "\n".join(lines + ["", "CHECKS"] + [f"{k}: {v}" for k, v in checks.items() if k[0] != "_"])

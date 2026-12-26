"""Read Roman's source catalogues, and project positions on a plane."""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

# our name: patterns for the column, the best one first
COLUMNS = {
    "ra": ("ra",),
    "dec": ("dec",),
    "flux": ("psf_flux", r"psf_f\d{3}_flux"),
    "err": ("psf_flux_err", r"psf_f\d{3}_flux_err"),
    "ext": ("is_extended", r"is_extended_f\d{3}"),
    "fwhm": ("fwhm", r"fwhm_f\d{3}"),
    "wflag": ("warning_flags",),
    "iflag": ("image_flags",),
    "pflag": ("psf_flags", r"psf_flags_f\d{3}"),
}


def _column(names: list[str], patterns: tuple[str, ...]) -> str | None:
    return next((n for p in patterns for n in names if re.fullmatch(p, n, re.I)), None)


def slim(src: Path, dst: Path) -> tuple[int, float, float, float]:
    """Keep the few columns we need. The full files are far larger.

    Returns the number of sources, the centre (deg) and the radius of the field (deg).
    """
    file = pq.ParquetFile(src)
    names = file.schema_arrow.names
    columns = {key: _column(names, patterns) for key, patterns in COLUMNS.items()}
    missing = [key for key in ("ra", "dec", "flux", "err") if not columns[key]]
    if missing:
        raise ValueError(f"catalogue lacks {missing}; columns start {names[:12]}")
    table = file.read(columns=[c for c in columns.values() if c])
    data = {
        key: np.asarray(table[c].to_numpy(zero_copy_only=False), float)
        if c
        else np.zeros(table.num_rows, float)
        for key, c in columns.items()
    }
    ok = np.isfinite(data["ra"]) & np.isfinite(data["dec"]) & np.isfinite(data["flux"]) & (data["err"] > 0)
    # a flag without a value counts as set
    bad = sum(np.nan_to_num(data[key], nan=1) for key in ("wflag", "iflag", "pflag")) != 0
    ra, dec = data["ra"][ok], data["dec"][ok]
    np.savez_compressed(
        dst,
        ra=ra,
        dec=dec,
        flux=data["flux"][ok].astype("f4"),
        err=data["err"][ok].astype("f4"),
        ext=np.nan_to_num(data["ext"][ok]) > 0,
        bad=bad[ok],
        fwhm=np.nan_to_num(data["fwhm"][ok]).astype("f4"),
    )
    if len(ra) < 20:
        return len(ra), 0.0, 0.0, 0.0
    ra0 = float(ra[0] + np.median((ra - ra[0] + 180) % 360 - 180)) % 360
    dec0 = float(np.median(dec))
    x, y = project(ra, dec, ra0, dec0)
    return len(ra), ra0, dec0, float(np.hypot(x, y).max() / 3600)


def project(ra, dec, ra0: float, dec0: float):
    """Gnomonic projection, arcsec."""
    r, d, r0, d0 = map(np.radians, (ra, dec, ra0, dec0))
    c = np.sin(d0) * np.sin(d) + np.cos(d0) * np.cos(d) * np.cos(r - r0)
    s = np.degrees(1) * 3600
    return (
        np.cos(d) * np.sin(r - r0) / c * s,
        (np.cos(d0) * np.sin(d) - np.sin(d0) * np.cos(d) * np.cos(r - r0)) / c * s,
    )


def unproject(x, y, ra0: float, dec0: float):
    """RA and Dec (deg) of positions from :func:`project`."""
    s = np.degrees(1) * 3600
    x, y, d0 = np.asarray(x) / s, np.asarray(y) / s, np.radians(dec0)
    den = np.cos(d0) - y * np.sin(d0)
    ra = np.radians(ra0) + np.arctan2(x, den)
    dec = np.arctan2(np.sin(d0) + y * np.cos(d0), np.hypot(x, den))
    return np.degrees(ra) % 360, np.degrees(dec)

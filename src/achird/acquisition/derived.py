"""Products made from other files, with a record of where their pixels come from.

A cutout of a verified download is no archive product, but it is not a file of
unknown origin either. Its record, ``<file>.achird.json``, has the checksum of
the new file, what was done, and for every parent its name, checksum and
acquisition. The adapters read it: pixels cut from a verified observation count
as an observation, and the note says that they are derived.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np

from achird.core.errors import InvalidDataError
from achird.core.provenance import SIDECAR_SUFFIX, sha256_file, sidecar_path, utc_now
from achird.version import __version__

PARENT_FIELDS = ("archive", "archive_id", "url", "utc")


def _parent(path: Path) -> dict[str, Any]:
    """Name, checksum and acquisition of a file that something is made from."""
    sha, _ = sha256_file(path)
    parent: dict[str, Any] = {"file": path.name, "sha256": sha, "verified": False}
    record_path = sidecar_path(path)
    if record_path.is_file():
        record = json.loads(record_path.read_text(encoding="utf-8"))
        if record.get("sha256") == sha:
            grandparents = record.get("derived_from")
            verified = all(p.get("verified") for p in grandparents) if grandparents else True
            parent.update({k: record.get(k) for k in PARENT_FIELDS}, verified=verified)
            if grandparents:
                parent["derived_from"] = grandparents
    return parent


def record_derived(path: str | Path, parents: list[str | Path], operation: str) -> Path:
    """Write the record of a file that ACHIRD made from ``parents``. Returns its path."""
    path = Path(path)
    sources = [_parent(Path(p)) for p in parents]
    archives = sorted({p["archive"] for p in sources if p["verified"] and p.get("archive")})
    sha, nbytes = sha256_file(path)
    record = {
        "sha256": sha,
        "nbytes": nbytes,
        "path": str(path.resolve()),
        "operation": operation,
        "derived_from": sources,
        "archive": ", ".join(archives) or None,
        "utc": utc_now(),
        "achird_version": __version__,
    }
    target = path.with_name(path.name + SIDECAR_SUFFIX)
    target.write_text(json.dumps(record, indent=2), encoding="utf-8")
    return target


def cutout(source: str | Path, out: str | Path, x: float, y: float, size: int) -> Path:
    """Save ``size`` × ``size`` pixels around a 0-based pixel position, from every image plane of a FITS file.

    All planes with the shape of the first image are cut, and the WCS is moved along, so the result opens
    with the same adapter. Tables are left out. At the border of the image the cutout is smaller.
    """
    from astropy.io import fits

    source, out = Path(source), Path(out)
    if source.resolve() == out.resolve():
        raise InvalidDataError("A cutout cannot replace the file it is made from.")
    with fits.open(source) as hdul:
        planes = [
            h for h in hdul if getattr(h, "is_image", False) and h.data is not None and h.data.ndim == 2
        ]
        if not planes:
            raise InvalidDataError(f"{source.name} has no 2-D image.")
        ny, nx = planes[0].data.shape
        x0, y0 = (max(0, int(round(c)) - size // 2) for c in (x, y))
        x1, y1 = min(nx, x0 + size), min(ny, y0 + size)
        if size < 1 or x1 <= x0 or y1 <= y0:
            raise InvalidDataError(f"The cutout lies outside the image of {nx} x {ny} pixels.")
        made = []
        for number, hdu in enumerate(hdul):
            whole = hdu in planes and hdu.data.shape == (ny, nx)
            if number and not whole:
                continue
            data = np.array(hdu.data[y0:y1, x0:x1]) if whole else None
            made.append(_cut_hdu(fits, hdu, data, x0, y0, primary=not number))
        out.parent.mkdir(parents=True, exist_ok=True)
        fits.HDUList(made).writeto(out, overwrite=True)
    record_derived(out, [source], f"cutout x={x0}:{x1} y={y0}:{y1} (0-based pixels)")
    return out


def _cut_hdu(fits, hdu, data, x0: int, y0: int, *, primary: bool):
    header = hdu.header.copy()
    if any(str(key).startswith(("CPDIS", "D2IMDIS")) for key in header):
        raise InvalidDataError(
            "The WCS uses distortion tables, which a cutout would lose. Use a drizzled or resampled image."
        )
    if data is not None:
        for key, shift in (("CRPIX1", x0), ("CRPIX2", y0)):
            if key in header:
                header[key] -= shift
    if primary:
        return fits.PrimaryHDU(data, header)
    return fits.ImageHDU(data, header, name=hdu.name, ver=hdu.ver)

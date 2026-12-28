"""MAST access. Behaviour follows the archive notes in RomanSpaceTelescope/roman-mast-tools:
searches are slow, capped at 5000 rows and sometimes rejected for no good reason, so split,
retry, and do time cuts here rather than on the server.
"""

from __future__ import annotations

import logging
import re
import time
from collections.abc import Iterable, Iterator
from pathlib import Path

import numpy as np
from astropy.time import Time

log = logging.getLogger("hunter")
COLS = ["fileSetName", "program", "detector", "optical_element", "exposure_type", "exposure_start_time"]
ROW_CAP = 5000
FILTERS = ("F062", "F087", "F106", "F129", "F146", "F158", "F184", "F213")


class Mast:
    """The Roman WFI products on MAST."""

    def __init__(self, timeout: float = 180) -> None:
        from astroquery.mast import MastMissions

        self.m = MastMissions(mission="roman_wfi")
        session = getattr(self.m, "_session", None)
        if session is not None:  # astroquery itself sets no timeout
            send = session.request

            def request(*args, **kwargs):
                return send(*args, **{**kwargs, "timeout": kwargs.get("timeout") or timeout})

            session.request = request

    def _query(self, **criteria):
        for attempt in range(3):
            try:
                return self.m.query_criteria(**criteria, select_cols=COLS, limit=ROW_CAP)
            except Exception as e:
                if attempt == 2:
                    raise
                log.warning("MAST query failed (%s), retrying", type(e).__name__)
                time.sleep(15 * 2**attempt)

    def _tables(self, program: int | None) -> Iterator:
        """The rows of one programme, or of all: in one table if they fit, otherwise per detector."""
        if program:
            table = self._query(product_type="l2", program=program)
            if table is not None and len(table) < ROW_CAP:
                yield table
                return
        for number in range(1, 19):
            detector = f"WFI{number:02d}"
            if program:
                yield from self._one_programme(program, detector)
            else:
                yield from self._all_programmes(detector)

    def _all_programmes(self, detector: str) -> Iterator:
        """All rows of a detector. The answers are sorted by programme, so after a full one the search goes on
        with the last programme in it, which may be cut off.
        """
        criteria: dict = {}
        while True:
            table = self._query(product_type="l2", detector=detector, **criteria)
            if table is None or len(table) < ROW_CAP:
                yield table if table is not None else []
                return
            programmes = [int(p) for p in table["program"]]
            last = programmes[-1]
            if programmes != sorted(programmes):
                log.warning("%s: the answer of MAST is not sorted, so exposures can be missing", detector)
            yield table
            if programmes[0] == last:  # nothing but this programme fits in one answer
                yield from self._one_programme(last, detector)
                criteria = {"program": f">{last}"}
            else:
                criteria = {"program": f">={last}"}

    def _one_programme(self, program: int, detector: str) -> Iterator:
        """All rows of a detector and programme: in one table if they fit, otherwise per filter."""
        table = self._query(product_type="l2", detector=detector, program=program)
        if table is None or len(table) < ROW_CAP:
            yield table if table is not None else []
            return
        for name in FILTERS:
            table = self._query(product_type="l2", detector=detector, program=program, optical_element=name)
            if table is not None and len(table) >= ROW_CAP:
                log.warning(
                    "programme %s %s %s hit the %d row cap: results incomplete",
                    program, detector, name, ROW_CAP,
                )  # fmt: skip
            yield table if table is not None else []

    def exposures(self, programs: Iterable[int]) -> list[dict]:
        """Every imaging exposure of these programmes, one entry per detector. No programmes means all."""
        found = {}
        for program in programs or [None]:
            for table in self._tables(program):
                for row in table:
                    exposure = parse_row(row)
                    if exposure:
                        found[exposure["name"]] = exposure
        return list(found.values())

    def fetch(self, name: str, path: Path) -> bool:
        """Download one per-detector source catalogue. False = not there (yet)."""
        answer = self.m.download_file(f"{name}_cat.parquet", local_path=str(path), cache=False, verbose=False)
        return answer[0] == "COMPLETE" and path.exists() and path.stat().st_size > 0

    def image(self, name: str):
        """The calibrated image of one exposure and detector."""
        return self.m.get_product(f"{name}_cal.asdf")


def parse_row(row) -> dict | None:
    """What the search needs of a row from MAST, or None if it is no image that can be used."""
    name = str(row["fileSetName"])
    if not re.match(r"r\d{19}_\d{4}_wfi\d{2}_f\d{3}", name, re.I):  # imaging filters only
        return None
    if str(row["exposure_type"]) not in ("WFI_IMAGE", "--", "None", ""):
        return None
    try:
        mjd = to_mjd(row["exposure_start_time"])
    except Exception:
        return None
    if not np.isfinite(mjd):
        return None
    return dict(
        name=name,
        program=int(row["program"]),
        detector=str(row["detector"]).upper(),
        filter=re.search(r"_(f\d{3})", name, re.I)[1].upper(),
        mjd=mjd,
    )


def to_mjd(value) -> float:
    """MAST gives times as MJD, as JD or as text."""
    try:
        value = float(value)
        return value - 2400000.5 if value > 2400000 else value
    except ValueError:
        text = re.sub(r"(\.\d{1,6})\d*", r"\1", str(value).replace(" ", "T")).rstrip("Z")
        return Time(text, scale="utc").mjd

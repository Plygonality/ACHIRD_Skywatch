"""TAP client with safe query building, caching, retries and truncation checks.

Queries are written in ADQL. Values from the user go through :func:`adql_string` or :func:`adql_number`, and
names through
:func:`adql_name`, so a target name can never change the structure of a query.
"""

from __future__ import annotations

import logging
import re
import time
from typing import Any

import numpy as np
from achird.core.services import _number, is_outage, with_deadline
from astropy.table import Table

from achird_radio.core.cache import TableCache, key_for
from achird_radio.core.errors import ArchiveError, InvalidDataError, ServiceUnavailable, need
from achird_radio.data_access import registry

logger = logging.getLogger(__name__)
TIMEOUT_S = 120.0  # for one answer; a catalogue of a large field takes longer than a cross-match
# ESO answers like this when the parameters of a request did not arrive, and not to a wrong query
LOST = "must not be null"
PAUSE_S = 600.0  # a service that did not answer is left alone for this long
_down: dict[str, tuple[float, str]] = {}  # service address: when it stopped answering, and how
_NAME = re.compile(r'^(?:[A-Za-z_][A-Za-z0-9_]*|"[^"\x00]+")(?:\.(?:[A-Za-z_][A-Za-z0-9_]*|"[^"\x00]+"))*$')


def adql_name(name: str) -> str:
    """Check a table or column name. Names such as ``"II/246/out"`` must be quoted already."""
    if not _NAME.match(name):
        raise InvalidDataError(
            f"{name!r} is not a valid ADQL name. Put double quotes around names with special characters."
        )
    return name


def adql_string(value: str) -> str:
    return "'" + str(value).replace("'", "''") + "'"


def adql_number(value: Any) -> str:
    v = float(value)
    if not np.isfinite(v):
        raise InvalidDataError(f"{value!r} is not a finite number.")
    return repr(v)


def cone(ra: float, dec: float, radius_deg: float, ra_col: str = "ra", dec_col: str = "dec") -> str:
    """ADQL condition for a circle. ``ra_col`` and ``dec_col`` are column names."""
    if not (-90 <= float(dec) <= 90):
        raise InvalidDataError(f"The declination {dec} is outside -90 to 90 degrees.")
    if not 0 < float(radius_deg) <= 180:
        raise InvalidDataError(f"The radius must be between 0 and 180 degrees, not {radius_deg}.")
    return (
        f"1 = CONTAINS(POINT('ICRS', {adql_name(ra_col)}, {adql_name(dec_col)}), "
        f"CIRCLE('ICRS', {adql_number(float(ra) % 360)}, {adql_number(dec)}, {adql_number(radius_deg)}))"
    )


def cone_without_geometry(
    ra: float, dec: float, radius_deg: float, ra_col: str = "ra", dec_col: str = "dec"
) -> str:
    """The same circle as :func:`cone`, for services that do not know the geometry functions of ADQL."""
    cone(ra, dec, radius_deg, ra_col, dec_col)  # checks the values
    ra, dec, r = float(ra) % 360, float(dec), float(radius_deg)
    lo, hi = adql_number(max(-90.0, dec - r)), adql_number(min(90.0, dec + r))
    return (
        f"{dec_col} BETWEEN {lo} AND {hi} AND "
        f"SIN(RADIANS({dec_col})) * {adql_number(np.sin(np.radians(dec)))} + "
        f"COS(RADIANS({dec_col})) * {adql_number(np.cos(np.radians(dec)))} * "
        f"COS(RADIANS({ra_col} - {adql_number(ra)})) >= {adql_number(np.cos(np.radians(r)))}"
    )


def select(
    table: str,
    columns: list[str] | None = None,
    where: list[str] | None = None,
    top: int | None = None,
    order_by: str | None = None,
) -> str:
    """Build a SELECT statement. The entries of ``where`` are complete conditions, joined with AND."""
    cols = ", ".join(adql_name(c) for c in columns) if columns else "*"
    q = f"SELECT {f'TOP {int(top)} ' if top else ''}{cols} FROM {adql_name(table)}"
    if where:
        q += " WHERE " + " AND ".join(f"({w})" for w in where)
    if order_by:
        col, _, direction = order_by.partition(" ")
        if direction.upper() not in ("", "ASC", "DESC"):
            raise InvalidDataError(f"Invalid ORDER BY {order_by!r}.")
        q += f" ORDER BY {adql_name(col)}" + (f" {direction.upper()}" if direction else "")
    return q


def unavailable(exc: BaseException) -> bool:
    """Whether the service is the problem and not the query. pyvo keeps the original error in ``cause``."""
    cause = getattr(exc, "cause", None)
    return is_outage(exc) or (isinstance(cause, BaseException) and is_outage(cause))


class TapClient:
    """Client for one service. ``service`` replaces the network service in tests.

    A query has a time limit, ``timeout_s`` or the environment variable ``ACHIRD_QUERY_TIMEOUT``. A service
    that does not answer after the retries is not asked again for ten minutes.
    """

    def __init__(
        self,
        archive: str | registry.Archive,
        *,
        url: str | None = None,
        service: Any = None,
        cache: TableCache | None = None,
        retries: int = 3,
        use_cache: bool = True,
        timeout_s: float | None = None,
    ) -> None:
        a = registry.get(archive) if isinstance(archive, str) else archive
        self.archive = a
        self.url = url or a.tap
        if not self.url:
            raise ArchiveError(f"{a.name} has no TAP service. {a.note}")
        self._service = service
        self.cache = (cache or TableCache(f"tap/{a.key}")) if use_cache else None
        self.retries = retries
        self.timeout_s = (
            _number("ACHIRD_QUERY_TIMEOUT", a.timeout_s or TIMEOUT_S) if timeout_s is None else timeout_s
        )
        if not self.timeout_s > 0:
            raise InvalidDataError("The time limit of a query must be above 0 seconds.")

    @property
    def service(self) -> Any:
        if self._service is None:
            self._service = need("pyvo", purpose="TAP queries").dal.TAPService(self.url)
        return self._service

    def query(
        self,
        adql: str,
        *,
        maxrec: int | None = None,
        mode: str = "sync",
        refresh: bool = False,
        allow_truncated: bool = False,
        uploads: dict[str, Table] | None = None,
        timeout_s: float = 3600,
    ) -> Table:
        """Run a query and return a table with units.

        A result cut off by the service's row limit raises an error, because a silently truncated catalogue
        gives wrong statistics. Pass ``allow_truncated=True`` to accept it; ``table.meta["truncated"]`` is
        then true.
        """
        key = key_for(url=self.url, adql=adql, maxrec=maxrec) if self.cache and not uploads else None
        if key and not refresh and (hit := self.cache.get(key)) is not None:
            trunc = bool(hit.meta["cache"].get("truncated"))
            if not trunc or allow_truncated:
                hit.meta.update(query=adql, service=self.url, truncated=trunc)
                return hit
        res = self._run(adql, maxrec, mode, uploads, timeout_s)
        t = res.to_table() if hasattr(res, "to_table") else Table(res)
        trunc = _overflow(res) or (maxrec is not None and len(t) >= maxrec)
        for c in t.colnames:  # object columns of strings cannot be cached reliably
            if t[c].dtype == object:
                t[c] = [
                    "" if v is None or v is np.ma.masked else v.decode() if isinstance(v, bytes) else str(v)
                    for v in t[c]
                ]
        if key:
            self.cache.put(key, t, query=adql, service=self.url, truncated=trunc)
        t.meta.update(query=adql, service=self.url, truncated=trunc)
        if trunc and not allow_truncated:
            raise ArchiveError(
                f"{self.archive.name} returned {len(t)} rows and cut the result off at its row limit. "
                "Raise maxrec, use mode='async', "
                "narrow the query, or pass allow_truncated=True."
            )
        return t

    def _run(self, adql: str, maxrec, mode, uploads, timeout_s):
        kw: dict[str, Any] = {k: v for k, v in (("maxrec", maxrec), ("uploads", uploads)) if v is not None}
        since, reason = _down.get(self.url, (-np.inf, ""))
        if time.monotonic() - since < PAUSE_S:
            raise ServiceUnavailable(
                f"{self.archive.name} was not asked, because it did not answer: {reason}"
            )
        service = self.service

        def sync():
            return service.search(adql, **kw)

        def asynchronous():
            job = service.submit_job(adql, **kw)
            try:
                job.run()
                job.wait(phases=["COMPLETED", "ERROR", "ABORTED"], timeout=timeout_s)
                job.raise_if_error()
                return job.fetch_result()
            finally:
                try:
                    job.delete()
                except Exception:  # noqa: BLE001 - cleaning up on the server is a courtesy
                    logger.debug("could not delete the TAP job on %s", self.url)

        call, limit = (sync, self.timeout_s) if mode == "sync" else (asynchronous, timeout_s + self.timeout_s)
        err: Exception | None = None
        for attempt in range(self.retries):
            try:
                return with_deadline(call, limit)
            except Exception as exc:  # noqa: BLE001 - pyvo raises many types
                err = exc
                if type(exc).__name__ == "DALQueryError" and LOST not in str(exc):
                    break  # the service rejected the query; trying again will not help
                if attempt < self.retries - 1:
                    time.sleep(2.0**attempt)
        text = f"{type(err).__name__}: {err}"
        if err is not None and type(err).__name__ != "DALQueryError" and unavailable(err):
            _down[self.url] = (time.monotonic(), text)
            raise ServiceUnavailable(
                f"{self.archive.name} ({self.url}) did not answer in {self.retries} tries: {text}\nThis is a "
                f"problem of the service or the connection. Try again later.\nQuery: {adql}"
            ) from err
        raise ArchiveError(
            f"The query to {self.archive.name} ({self.url}) failed: {text}\nQuery: {adql}"
        ) from err

    def tables(self, pattern: str | None = None) -> Table:
        """Names and descriptions of the service's tables. ``pattern`` is a case-insensitive substring of
        either.
        """
        t = self.query("SELECT table_name, description FROM tap_schema.tables", allow_truncated=False)
        if pattern:
            p = pattern.lower()
            t = t[[p in str(r["table_name"]).lower() or p in str(r["description"]).lower() for r in t]]
        return t

    def columns(self, table: str) -> Table:
        name = table.replace('"', "")
        t = self.query(
            "SELECT column_name, unit, ucd, datatype, description FROM tap_schema.columns WHERE "
            f"table_name = {adql_string(name)}"
        )
        if len(t) == 0:
            raise ArchiveError(f"{self.archive.name} has no table {table}. Use tables() to list them.")
        return t

    def cone(
        self,
        table: str,
        ra: float,
        dec: float,
        radius_deg: float,
        *,
        ra_col: str = "ra",
        dec_col: str = "dec",
        columns: list[str] | None = None,
        where: list[str] | None = None,
        **kw: Any,
    ) -> Table:
        return self.query(
            select(table, columns, [cone(ra, dec, radius_deg, ra_col, dec_col), *(where or [])]), **kw
        )


def _overflow(res: Any) -> bool:
    """True when the VOTable reports QUERY_STATUS=OVERFLOW."""
    vot = getattr(res, "votable", None)
    if vot is None:
        return False
    infos = [i for r in vot.resources for i in r.infos] + list(getattr(vot, "infos", []))
    return any(i.name == "QUERY_STATUS" and str(i.value).upper() == "OVERFLOW" for i in infos)


def obscore_query(
    archive: registry.Archive,
    ra: float,
    dec: float,
    radius_deg: float,
    *,
    product: str | None = None,
    instrument: str | None = None,
    collection: str | None = None,
    min_calib: int | None = None,
    freq_range_hz: tuple[float, float] | None = None,
    public_only: bool = False,
    top: int | None = None,
) -> str:
    """ADQL for an ObsCore search. ``product`` is an ObsCore type such as image, cube, spectrum, visibility
    or timeseries.
    """
    if not archive.obscore:
        raise ArchiveError(f"{archive.name} has no ObsCore table. {archive.note}")
    circle = cone if archive.geometry else cone_without_geometry
    w = [circle(ra, dec, radius_deg, "s_ra", "s_dec")]
    if product:
        w.append(f"dataproduct_type = {adql_string(product)}")
    if instrument:
        w.append(f"instrument_name = {adql_string(instrument)}")
    if collection:
        w.append(f"obs_collection = {adql_string(collection)}")
    if min_calib is not None:
        w.append(f"calib_level >= {int(min_calib)}")
    if freq_range_hz:  # em_min and em_max are vacuum wavelengths in metres
        lo, hi = sorted(freq_range_hz)
        w.append(f"em_min <= {adql_number(299792458.0 / lo)} AND em_max >= {adql_number(299792458.0 / hi)}")
    if public_only and archive.key == "alma":
        w.append("data_rights = 'Public'")
    return select(archive.obscore, None, w, top)

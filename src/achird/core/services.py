"""Calls to external catalogue services: a time limit, a few retries, and an end when a service is down.

The libraries behind the catalogue queries set no time limit, or only one between
two pieces of an answer, so a service that hangs could stop a whole run. Here
every call has a deadline. A service that does not answer after the retries counts
as down, and is not asked again until :meth:`Services.reset`. What was not asked
is reported as such: it is not the same as a query that failed, and neither says
that there is no object.

``ACHIRD_QUERY_TIMEOUT`` (seconds) and ``ACHIRD_QUERY_RETRIES`` change the defaults.
"""

from __future__ import annotations

import logging
import os
import threading
import time
from collections.abc import Callable
from typing import Any

from achird.core.errors import ArchiveError, InvalidDataError, OptionalDependencyError

logger = logging.getLogger(__name__)
TIMEOUT_S = 45.0
RETRIES = 2
# the same catalogues at the Center for Astrophysics (Harvard and Smithsonian)
MIRRORS = {"vizier": "vizier.cfa.harvard.edu", "simbad": "simbad.harvard.edu"}
BACKOFF_S = 2.0
OUTAGE_NAMES = (
    "timeout",
    "connection",
    "remotedisconnected",
    "maxretry",
    "chunkedencoding",
    "incompleteread",
    "sslerror",
    "dalservice",
    "remoteservice",
)


class QueryError(ArchiveError):
    """A query was sent and failed."""


class ServiceDown(ArchiveError):
    """The query was not sent, because the service did not answer earlier."""


def is_outage(error: BaseException) -> bool:
    """Whether the service is the problem (no answer, a server error) and not the question."""
    status = getattr(getattr(error, "response", None), "status_code", None)
    if status is not None:
        return status >= 500 or status in (404, 429)  # 404: these addresses are fixed, so the service moved
    if isinstance(error, (TimeoutError, ConnectionError)):
        return True
    if any(name in type(error).__name__.lower() for name in OUTAGE_NAMES):
        return True
    return error.__cause__ is not None and is_outage(error.__cause__)


def with_deadline(function: Callable[[], Any], timeout_s: float) -> Any:
    """The result of ``function``, or TimeoutError. A call that hangs is left behind in its own thread."""
    result: dict[str, Any] = {}

    def target() -> None:
        try:
            result["value"] = function()
        except BaseException as exc:  # noqa: BLE001 - raised again in the calling thread
            result["error"] = exc

    thread = threading.Thread(target=target, daemon=True, name="achird-query")
    thread.start()
    thread.join(timeout_s)
    if thread.is_alive():
        raise TimeoutError(f"no answer within {timeout_s:g} s")
    if "error" in result:
        raise result["error"]
    return result["value"]


class Services:
    """The external services of one run or cycle, and which of them are down."""

    def __init__(
        self, timeout_s: float | None = None, retries: int | None = None, backoff_s: float = BACKOFF_S
    ) -> None:
        self.timeout_s = _number("ACHIRD_QUERY_TIMEOUT", TIMEOUT_S) if timeout_s is None else timeout_s
        self.retries = int(_number("ACHIRD_QUERY_RETRIES", RETRIES)) if retries is None else retries
        if not self.timeout_s > 0 or self.retries < 0:
            raise InvalidDataError("A query timeout must be above 0 and the number of retries at least 0.")
        self.backoff_s = backoff_s
        self.down: dict[str, str] = {}

    def reset(self) -> None:
        """Ask every service again."""
        self.down.clear()

    def call(self, service: str, function: Callable[[], Any]) -> Any:
        """The answer of ``function``. Raises ServiceDown without a call, or QueryError after the last try."""
        if service in self.down:
            raise ServiceDown(f"{service} was not asked: {self.down[service]}")
        for attempt in range(self.retries + 1):
            try:
                return with_deadline(function, self.timeout_s)
            except OptionalDependencyError:
                raise
            except Exception as exc:
                outage = is_outage(exc)
                text = f"{type(exc).__name__}: {exc}".split("\n", 1)[0][:200]
                if not outage:
                    raise QueryError(f"{service}: {text}") from exc
                if attempt == self.retries:
                    self.down[service] = f"no usable answer in {attempt + 1} tries, last {text}"
                    logger.warning("%s is down (%s). It is not asked again in this run.", service, text)
                    raise QueryError(f"{service}: {self.down[service]}") from exc
                wait = self.backoff_s * 2**attempt
                logger.warning("%s: %s. Trying again in %g s.", service, text, wait)
                time.sleep(wait)
        raise AssertionError("unreachable")

    def first(self, options: list[tuple[str, Callable[[], Any]]]) -> Any:
        """The answer of the first service that gives one: a service and its mirrors."""
        failed: QueryError | None = None
        for service, function in options:
            try:
                return self.call(service, function)
            except ServiceDown:
                continue
            except QueryError as exc:
                failed = exc
                if service not in self.down:
                    break  # the question is wrong, and a mirror will not like it either
        if failed:
            raise failed
        raise ServiceDown("; ".join(f"{service} is down" for service, _ in options))


def _number(name: str, default: float) -> float:
    text = os.environ.get(name)
    if not text:
        return default
    try:
        return float(text)
    except ValueError:
        raise InvalidDataError(f"{name} must be a number, got {text!r}.") from None

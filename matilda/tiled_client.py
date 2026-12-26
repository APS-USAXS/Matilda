"""
tiled_client.py
===============
Small, auth-ready client for the Tiled REST API, as used by the scan viewer
(and later the daemon and matilda-mcp; PLAN-scan-viewer.md §3-§4, §7).

Every request goes through one place, ``TiledClient._get()``, which applies
the authentication, the timeout and a throttle (a minimum interval between
requests, so a staff member browsing a day of tunes cannot load the beamline
server), and turns failures into typed errors:

* ``TiledUnavailable`` — no connection, DNS failure, timeout.
* ``TiledAuthError`` — HTTP 401/403 that a credential refresh did not fix.
* ``TiledBadResponse`` — any other HTTP error or a body that is not the JSON
  we expect; ``TiledNoSuchField`` (a subclass) when a requested column does
  not exist, which Tiled reports by failing the whole request with HTTP 400.

Authentication is a pluggable ``AuthProvider``.  Only ``NoAuth`` exists today
(the beamline server requires no login); API-key and token providers slot in
later without changing callers.

Query details verified against the beamline server (Tiled 0.2.3, 2026-12-17):
percent-encoded parameters are accepted; ``filter[in]`` on ``plan_name``
selects several plans in one search; filters on stop-document fields
(``exit_status``) are silently ignored, so failed runs are found client-side
from ``select_metadata``; ``field=`` selects columns of a stream.

Core module: requests + numpy only; no Qt, no matplotlib (headless daemon
path, CLAUDE.md invariant 3).  One client per thread: the throttle state and
the ``requests.Session`` are not shared safely between threads.
"""

from __future__ import annotations

import json
import logging
import time
from collections.abc import Callable, Iterable, Iterator
from dataclasses import dataclass
from typing import Any, Protocol

import numpy as np
import requests

logger = logging.getLogger(__name__)

API_PREFIX = "/api/v1"

# Metadata returned for each run by search(); keys of RunSummary.  Tiled's
# select_metadata takes a JMESPath-like {name: path} map.
SELECT_METADATA = (
    "{plan_name:start.plan_name,time:start.time,scan_id:start.scan_id,"
    "uid:start.uid,motors:start.motors,detectors:start.detectors,"
    "hints:start.hints,num_points:start.num_points,"
    "exit_status:stop.exit_status,stream_names:summary.stream_names}"
)

# Largest page this client asks for in one request: run searches and column
# listings alike.  The beamline server answered 300 when the fixtures were
# recorded; staying below that keeps every request within what it is known to
# accept (code review 2026-12, S5).
MAX_PAGE = 250
# Safety stop for list_columns pagination (MAX_PAGE * this many columns).
_MAX_COLUMN_PAGES = 40


# ---------------------------------------------------------------------------
# Errors
# ---------------------------------------------------------------------------

class TiledError(Exception):
    """Base class of all errors raised by this module."""


class TiledUnavailable(TiledError):
    """The server could not be reached (connection refused, DNS, timeout)."""


class TiledAuthError(TiledError):
    """The server refused the request for lack of (valid) credentials."""


class TiledBadResponse(TiledError):
    """HTTP error other than auth, or a response body we cannot use.

    Attributes:
        status: HTTP status code, or None when the problem is the body.
        detail: Server-provided detail message, if any.
    """

    def __init__(self, message: str, status: int | None = None, detail: str | None = None):
        super().__init__(message)
        self.status = status
        self.detail = detail


class TiledNoSuchField(TiledBadResponse):
    """A requested column does not exist in the stream (HTTP 400).

    Attributes:
        field: Name of the missing column, parsed from the server message.
    """

    def __init__(self, message: str, field: str, status: int | None = 400,
                 detail: str | None = None):
        super().__init__(message, status, detail)
        self.field = field


_NO_SUCH_FIELD = "No such field "


# ---------------------------------------------------------------------------
# Authentication
# ---------------------------------------------------------------------------

class AuthProvider(Protocol):
    """How a TiledClient authenticates.  Implementations must be cheap to call.

    ``apply`` is called before every request; ``refresh`` once after a 401/403
    and must return True only if retrying can succeed.
    """

    def apply(self, session: requests.Session) -> None: ...
    def refresh(self) -> bool: ...
    def describe(self) -> str: ...


class NoAuth:
    """No authentication (the beamline Tiled server as of 2026-12)."""

    def apply(self, session: requests.Session) -> None:
        pass

    def refresh(self) -> bool:
        return False

    def describe(self) -> str:
        return "none"


def auth_from_config(cfg: dict) -> AuthProvider:
    """Return the AuthProvider selected by the ``tiled_auth`` config key.

    Raises:
        NotImplementedError: for schemes reserved but not implemented yet.
    """
    scheme = cfg.get("tiled_auth", "none")
    if scheme == "none":
        return NoAuth()
    raise NotImplementedError(
        f"tiled_auth={scheme!r} is not implemented yet (PLAN-scan-viewer.md §7); "
        "set it to 'none' in ~/.matilda/config.json.")


# ---------------------------------------------------------------------------
# Search results
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class RunSummary:
    """Metadata of one Bluesky run as returned by a search.

    Attributes:
        uid: Run uid (also the Tiled node id).
        plan_name: Bluesky plan name, e.g. 'tune_ar'.
        scan_id: Bluesky scan_id (resets with the RunEngine), or None.
        time: Run start, POSIX seconds, or None.
        motors: Motor names from the start document.
        detectors: Detector names from the start document.
        hints: Start-document ``hints`` (plot axes), or None.
        num_points: Planned number of points, or None.
        exit_status: 'success', 'fail', 'abort', ... ; None while running.
        stream_names: Streams of the run (``summary.stream_names``), e.g.
            ('baseline', 'primary'); empty when the server did not say.
    """

    uid: str
    plan_name: str | None
    scan_id: int | None
    time: float | None
    motors: tuple[str, ...] = ()
    detectors: tuple[str, ...] = ()
    hints: dict | None = None
    num_points: int | None = None
    exit_status: str | None = None
    stream_names: tuple[str, ...] = ()

    @property
    def finished(self) -> bool:
        """True once the run has a stop document (it can no longer change)."""
        return self.exit_status is not None

    @property
    def succeeded(self) -> bool:
        return self.exit_status == "success"

    @classmethod
    def from_search_entry(cls, entry: dict) -> RunSummary:
        """Build from one item of a search response's ``data`` list.

        Accepts the metadata both plain and wrapped in ``"selected"`` (the
        beamline server wraps select_metadata results; other installations
        did not).

        Raises:
            TiledBadResponse: if the entry has no id.
        """
        try:
            uid = entry["id"]
            md = (entry.get("attributes") or {}).get("metadata") or {}
        except (KeyError, AttributeError, TypeError) as exc:
            raise TiledBadResponse(f"Unexpected search entry: {entry!r:.200}") from exc
        if isinstance(md.get("selected"), dict):
            md = md["selected"]
        return cls(
            uid=md.get("uid") or uid,
            plan_name=md.get("plan_name"),
            scan_id=md.get("scan_id"),
            time=md.get("time"),
            motors=tuple(md.get("motors") or ()),
            detectors=tuple(md.get("detectors") or ()),
            hints=md.get("hints"),
            num_points=md.get("num_points"),
            exit_status=md.get("exit_status"),
            stream_names=tuple(md.get("stream_names") or ()),
        )


@dataclass(frozen=True)
class SearchPage:
    """One page of search results.

    Attributes:
        runs: Runs on this page, in server order (newest first by default).
        total: Total number of matching runs on the server.
    """

    runs: list[RunSummary]
    total: int


# ---------------------------------------------------------------------------
# Client
# ---------------------------------------------------------------------------

class TiledClient:
    """Read-only access to one catalog of a Tiled server.

    Args:
        base_url: Server URL without ``/api/v1``, e.g. 'http://host:8000'.
        catalog: Catalog name, e.g. 'usaxs_MongoDB'.
        auth: AuthProvider; default NoAuth.
        timeout: Timeout of one request, seconds.
        min_interval_s: Minimum time between the starts of two requests.
        timezone: Sent with time_range filters (the beamline's local zone).
        session: Optional requests.Session (tests pass a fake).
        clock, sleep: Injectable for tests of the throttle.
    """

    def __init__(self, base_url: str, catalog: str, auth: AuthProvider | None = None,
                 timeout: float = 10.0, min_interval_s: float = 0.05,
                 timezone: str = "US/Central", session: Any = None,
                 clock: Callable[[], float] = time.monotonic,
                 sleep: Callable[[float], None] = time.sleep):
        self.base_url = base_url.rstrip("/")
        self.catalog = catalog
        self.auth = auth or NoAuth()
        self.timeout = timeout
        self.min_interval_s = min_interval_s
        self.timezone = timezone
        self.session = session if session is not None else requests.Session()
        self._clock = clock
        self._sleep = sleep
        self._last_request: float | None = None

    @classmethod
    def from_config(cls, cfg: dict | None = None, **kwargs) -> TiledClient:
        """Client for the server and catalog in the site config (matilda.config)."""
        from .config import SITE_CONFIG, resolve_tiled_base_url
        cfg = SITE_CONFIG if cfg is None else cfg
        return cls(resolve_tiled_base_url(cfg), cfg["tiled_catalog"],
                   auth=auth_from_config(cfg), timeout=cfg["tiled_timeout_s"],
                   min_interval_s=cfg["tiled_min_interval_s"], **kwargs)

    def __repr__(self) -> str:
        return (f"TiledClient({self.base_url!r}, {self.catalog!r}, "
                f"auth={self.auth.describe()})")

    # --- transport ---------------------------------------------------------

    def _throttle(self) -> None:
        if self._last_request is not None and self.min_interval_s > 0:
            wait = self.min_interval_s - (self._clock() - self._last_request)
            if wait > 0:
                self._sleep(wait)
        self._last_request = self._clock()

    def _get(self, path: str, params: Any = None) -> requests.Response:
        """GET ``<base_url>/api/v1/<path>`` with auth, throttle and error mapping."""
        url = f"{self.base_url}{API_PREFIX}/{path}"
        for attempt in (1, 2):
            self._throttle()
            self.auth.apply(self.session)
            try:
                response = self.session.get(url, params=params, timeout=self.timeout)
            except requests.RequestException as exc:
                raise TiledUnavailable(f"Tiled server {self.base_url} not reachable: {exc}") \
                    from exc
            if response.status_code in (401, 403):
                if attempt == 1 and self.auth.refresh():
                    continue
                raise TiledAuthError(
                    f"Tiled refused access (HTTP {response.status_code}) with "
                    f"auth={self.auth.describe()}: {_detail(response)}")
            if response.status_code >= 400:
                detail = _detail(response)
                message = f"Tiled HTTP {response.status_code} for {path}: {detail}"
                if response.status_code == 400 and detail and detail.startswith(_NO_SUCH_FIELD):
                    field = detail[len(_NO_SUCH_FIELD):].rstrip(".")
                    raise TiledNoSuchField(message, field, 400, detail)
                raise TiledBadResponse(message, response.status_code, detail)
            return response
        raise AssertionError("unreachable")       # pragma: no cover

    def _get_json(self, path: str, params: Any = None) -> Any:
        response = self._get(path, params)
        try:
            return response.json()
        except ValueError as exc:
            raise TiledBadResponse(f"Tiled returned non-JSON for {path}",
                                   response.status_code) from exc

    # --- server ------------------------------------------------------------

    def server_info(self) -> dict:
        """The server root document (``GET /api/v1/``): versions, queries, auth."""
        info = self._get_json("")
        if not isinstance(info, dict):
            raise TiledBadResponse("Tiled server info is not a JSON object")
        return info

    def auth_required(self) -> bool:
        """Whether the server reports that authentication is required."""
        return bool((self.server_info().get("authentication") or {}).get("required"))

    # --- search ------------------------------------------------------------

    def search_params(self, plan_names: Iterable[str] | None = None,
                      since: float | None = None, until: float | None = None,
                      limit: int = MAX_PAGE, offset: int = 0, sort: str = "-time",
                      select_metadata: str = SELECT_METADATA) -> dict:
        """Query parameters for a run search (exposed for tests and debugging).

        Args:
            plan_names: Restrict to these plans (one ``filter[in]``); None = all.
            since, until: Run start window, POSIX seconds; None = open.
            limit: Page size, at most MAX_PAGE.
            offset: Index of the first run returned.
            sort: Tiled sort key; '-time' = newest first.
            select_metadata: Which start/stop fields to return.
        """
        params: dict[str, Any] = {
            "page[offset]": int(offset),
            "page[limit]": max(1, min(int(limit), MAX_PAGE)),
            "sort": sort,
            "fields": "metadata",
            "omit_links": "true",
            "select_metadata": select_metadata,
        }
        if plan_names is not None:
            params["filter[in][condition][key]"] = "plan_name"
            params["filter[in][condition][value]"] = json.dumps(list(plan_names))
        if since is not None or until is not None:
            if since is not None:
                params["filter[time_range][condition][since]"] = float(since)
            if until is not None:
                params["filter[time_range][condition][until]"] = float(until)
            params["filter[time_range][condition][timezone]"] = self.timezone
        return params

    def search(self, plan_names: Iterable[str] | None = None, since: float | None = None,
               until: float | None = None, limit: int = MAX_PAGE, offset: int = 0,
               sort: str = "-time", select_metadata: str = SELECT_METADATA) -> SearchPage:
        """One page of runs matching the filters.  See search_params for args."""
        plan_names = None if plan_names is None else list(plan_names)
        data = self._get_json(f"search/{self.catalog}", self.search_params(
            plan_names, since, until, limit, offset, sort, select_metadata))
        try:
            entries = data["data"]
            total = int((data.get("meta") or {}).get("count", len(entries)))
        except (KeyError, TypeError, ValueError) as exc:
            raise TiledBadResponse("Unexpected Tiled search response") from exc
        return SearchPage([RunSummary.from_search_entry(e) for e in entries], total)

    def iter_search(self, plan_names: Iterable[str] | None = None,
                    since: float | None = None, until: float | None = None,
                    max_runs: int = 1000, page_size: int = MAX_PAGE,
                    sort: str = "-time") -> Iterator[RunSummary]:
        """Yield up to ``max_runs`` matching runs, fetching pages as needed.

        Each run is yielded once.  A run that starts between two page
        requests shifts the newest-first listing by one, so the next page
        repeats the last run of the previous one; such repeats are dropped
        (code review 2026-12, S6).  ``max_runs`` counts server entries, so
        slightly fewer runs may be yielded then.
        """
        plan_names = None if plan_names is None else list(plan_names)
        page_size = max(1, min(page_size, MAX_PAGE))
        offset = 0
        seen: set[str] = set()
        while offset < max_runs:
            limit = min(page_size, max_runs - offset)
            page = self.search(plan_names, since, until, limit, offset, sort)
            runs = page.runs[:limit]           # never trust the server to cap the page
            for run in runs:
                if run.uid not in seen:
                    seen.add(run.uid)
                    yield run
            offset += len(runs)
            if len(runs) < limit or offset >= page.total:
                return

    # --- stream data -------------------------------------------------------

    def stream_columns(self, uid: str, stream: str, fields: Iterable[str],
                       dtype: Any = float) -> dict[str, np.ndarray]:
        """Columns of one stream ('primary', 'baseline', ...) of one run.

        Only the requested fields are transferred (~1 kB for a tune instead of
        ~24 kB for all 85 columns).

        Args:
            uid: Run uid.
            stream: Stream name.
            fields: Column names; must not be empty.
            dtype: numpy dtype for the arrays; None keeps what JSON gives.

        Raises:
            TiledNoSuchField: a requested column does not exist.
            TiledBadResponse: the response is not a mapping of the fields.
        """
        fields = list(fields)
        if not fields:
            raise ValueError("stream_columns needs at least one field")
        params = [("format", "json")] + [("field", f) for f in fields]
        data = self._get_json(f"node/full/{self.catalog}/{uid}/{stream}/data", params)
        if not isinstance(data, dict):
            raise TiledBadResponse(f"{stream} data of {uid} is not a JSON object")
        out = {}
        for name in fields:
            if name not in data:
                raise TiledBadResponse(f"{stream} data of {uid} lacks requested field {name}")
            try:
                out[name] = np.asarray(data[name], dtype=dtype)
            except (TypeError, ValueError) as exc:
                raise TiledBadResponse(
                    f"{stream} field {name} of {uid} is not numeric") from exc
        return out

    def list_columns(self, uid: str, stream: str) -> list[str]:
        """Names of all columns of one stream (one extra request, ~33 kB for 85).

        Used to recover when a configured field does not exist.  Pages of
        ``MAX_PAGE`` columns, like searches, so the request stays within the
        page size the server is known to accept; a stream with more columns
        takes further requests.
        """
        columns: list[str] = []
        offset = 0
        for _ in range(_MAX_COLUMN_PAGES):
            data = self._get_json(f"search/{self.catalog}/{uid}/{stream}/data",
                                  {"fields": "", "omit_links": "true",
                                   "page[offset]": offset, "page[limit]": MAX_PAGE})
            try:
                page = [entry["id"] for entry in data["data"]]
                total = (data.get("meta") or {}).get("count")
                total = None if total is None else int(total)
            except (AttributeError, KeyError, TypeError, ValueError) as exc:
                raise TiledBadResponse(
                    f"Unexpected column listing for {uid}/{stream}") from exc
            columns.extend(page)
            offset += len(page)
            if len(page) < MAX_PAGE or (total is not None and offset >= total):
                break
        return columns


def _detail(response: requests.Response) -> str | None:
    """The ``detail`` message of a Tiled error response, else a short body."""
    try:
        body = response.json()
    except ValueError:
        return (response.text or "")[:200] or None
    if isinstance(body, dict) and "detail" in body:
        return str(body["detail"])
    return str(body)[:200]

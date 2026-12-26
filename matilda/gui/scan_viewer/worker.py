"""
matilda.gui.scan_viewer.worker
==============================
Background Tiled access for the scan viewer: one short-lived ``QThread`` per
job (a refresh, a download of extra runs, a server check).

Each job builds its own ``TiledClient``: the client's session and throttle
are not thread-safe, and a fresh client per job keeps the GUI thread free of
network calls entirely.  Requests are sequential and throttled by the client
(``tiled_min_interval_s``), so the beamline server sees at most one request
from a viewer at a time.  ``cancel()`` is honoured between requests.

All data work is in ``matilda.scan_data``; this module only moves it off the
GUI thread and reports through signals.
"""

from __future__ import annotations

import logging
from collections.abc import Callable, Sequence

from matilda import scan_data as sd
from matilda.scan_analysis import VerdictThresholds
from matilda.tiled_client import (
    RunSummary,
    TiledAuthError,
    TiledClient,
    TiledError,
    TiledUnavailable,
)

from .._qt import QThread, Signal

logger = logging.getLogger(__name__)

ClientFactory = Callable[[], TiledClient]


def describe_error(exc: Exception) -> str:
    """Short, user-facing text for a failed job."""
    if isinstance(exc, TiledUnavailable):
        return ("Tiled server not reachable. Are you on the beamline network?\n"
                f"({exc})")
    if isinstance(exc, TiledAuthError):
        return f"Tiled refused access: {exc}"
    if isinstance(exc, TiledError):
        return f"Tiled error: {exc}"
    return f"Unexpected error: {exc!r}"


class ScanJob(QThread):
    """Search for runs and/or download scans in a background thread.

    Args:
        client_factory: Builds the TiledClient (called in the worker thread).
        registry: Scan-plan registry.
        query: Search to run first, or None to only download ``runs``.
            Keys: plan_names, since, until, max_runs.
        runs: Runs to download (used when ``query`` is None).
        select: With a query, which found runs to download:
            callable(list[RunSummary]) -> list[uid].
        skip_uids: uids already cached in the GUI; not downloaded again.
        thresholds: Verdict thresholds; every downloaded scan is analysed
            (``Scan.analyse``) here, off the GUI thread.

    Signals:
        runs_found(list, bool): runs from the search (newest first), and
            whether the list was cut at max_runs.
        scan_ready(object): one downloaded, analysed ``scan_data.Scan``.
        no_data(str): uid of a run that was requested but gave no usable
            data (``fetch_scan`` returned None).
        progress(int, int): downloads done, downloads planned.
        failed(str): the job stopped with this message.
        done(bool): finished; True if it ran to the end (not cancelled/failed).
    """

    runs_found = Signal(object, bool)
    scan_ready = Signal(object)
    no_data = Signal(str)
    progress = Signal(int, int)
    failed = Signal(str)
    done = Signal(bool)

    def __init__(self, client_factory: ClientFactory, registry: sd.ScanRegistry,
                 query: dict | None = None, runs: Sequence[RunSummary] = (),
                 select: Callable[[list[RunSummary]], list[str]] | None = None,
                 skip_uids: frozenset[str] = frozenset(),
                 thresholds: VerdictThresholds | None = None, parent=None):
        super().__init__(parent)
        self._client_factory = client_factory
        self._registry = registry
        self._query = query
        self._runs = list(runs)
        self._select = select
        self._skip = set(skip_uids)
        self._thresholds = thresholds
        self._cancelled = False

    def cancel(self) -> None:
        self._cancelled = True

    def run(self) -> None:          # executed in the worker thread
        try:
            client = self._client_factory()
            to_fetch = self._runs
            if self._query is not None:
                q = self._query
                max_runs = q.get("max_runs", 1000)
                runs = sd.find_runs(client, q["plan_names"], q.get("since"), q.get("until"),
                                    max_runs=max_runs)
                if self._cancelled:
                    self.done.emit(False)
                    return
                self.runs_found.emit(runs, len(runs) >= max_runs)
                wanted = set(self._select(runs)) if self._select else set()
                to_fetch = [r for r in runs if r.uid in wanted]
            to_fetch = [r for r in to_fetch if r.uid not in self._skip]
            n = len(to_fetch)
            self.progress.emit(0, n)
            for i, run in enumerate(to_fetch, 1):
                if self._cancelled:
                    self.done.emit(False)
                    return
                scan = sd.fetch_scan(client, run, self._registry.get(run.plan_name))
                if scan is not None:
                    scan.analyse(self._thresholds)
                    self.scan_ready.emit(scan)
                else:
                    self.no_data.emit(run.uid)
                self.progress.emit(i, n)
        except Exception as exc:      # report every failure; never kill the GUI
            logger.warning("Scan viewer job failed", exc_info=True)
            self.failed.emit(describe_error(exc))
            self.done.emit(False)
            return
        self.done.emit(True)


class ServerCheckJob(QThread):
    """Ask the server for its root document (versions, authentication).

    Signals:
        checked(dict): server info.
        failed(str): could not reach or read the server.
    """

    checked = Signal(object)
    failed = Signal(str)

    def __init__(self, client_factory: ClientFactory, parent=None):
        super().__init__(parent)
        self._client_factory = client_factory

    def run(self) -> None:
        try:
            self.checked.emit(self._client_factory().server_info())
        except Exception as exc:
            self.failed.emit(describe_error(exc))

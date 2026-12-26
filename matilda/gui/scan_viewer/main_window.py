"""
matilda.gui.scan_viewer.main_window
===================================
Top-level window of the Matilda Scan Viewer (``matilda-scans``).

Layout (horizontal splitter):
  Left   — QueryPanel   (plans, time window, max curves, refresh)
  Centre — RunTable     (runs found, checkbox = plotted)
  Right  — PlotPanel    (one tab per plot group)
Status bar: message, download progress, Cancel.

Network work runs in ``worker.ScanJob`` threads, one at a time.  Downloaded
scans of finished runs are kept in a ``scan_data.ScanCache`` for the session,
so changing the selection or refreshing never downloads a run twice.
"""

from __future__ import annotations

import json
import logging
import os
import time
import webbrowser

from matilda import scan_data as sd
from matilda.config import SITE_CONFIG
from matilda.scan_analysis import VerdictThresholds
from matilda.tiled_client import TiledClient

from .. import raised_buttons
from .._qt import (
    QLabel,
    QMainWindow,
    QMessageBox,
    QProgressBar,
    QPushButton,
    QSizePolicy,
    QSplitter,
    Qt,
    QTimer,
    QWidget,
)
from .plot_panel import PlotPanel, curve_description
from .query_panel import QueryPanel
from .run_table import RunTable
from .worker import ScanJob, ServerCheckJob

logger = logging.getLogger(__name__)

WINDOW_TITLE = "Matilda — Scan Viewer"
SESSION_FILE = os.path.expanduser("~/.matilda_scans_session.json")
HELP_URL = "https://github.com/APS-USAXS/Matilda/blob/main/docs/scan-viewer.md"
# Ask before downloading more than this many runs in one go.
CONFIRM_DOWNLOADS = 200
# Extra time, beyond one request's timeout and throttle, that closing the window
# waits for a running job to return (code review 2026-12, S1).
CLOSE_MARGIN_S = 2.0


class ScanViewerWindow(QMainWindow):
    """Main window.

    Args:
        cfg: Site configuration (default: matilda.config.SITE_CONFIG).
        client_factory: Builds a TiledClient; tests pass a fake.
        session_file: Where window state is saved; None disables it.
        check_server: Ask the server for its status at start-up.
    """

    def __init__(self, cfg: dict | None = None, client_factory=None,
                 session_file: str | None = SESSION_FILE, check_server: bool = True,
                 parent=None):
        super().__init__(parent)
        self._cfg = dict(SITE_CONFIG if cfg is None else cfg)
        self._registry = sd.load_registry(self._cfg)
        self._thresholds = VerdictThresholds.from_config(self._cfg)
        self._client_factory = client_factory or (lambda: TiledClient.from_config(self._cfg))
        self._session_file = session_file
        self._cache = sd.ScanCache()
        self._live: dict[str, sd.Scan] = {}      # downloaded scans of unfinished runs
        self._job: ScanJob | None = None
        self._job_mode = ""
        self._pending_fetch = False
        # uids requested without usable data, or declined in "Many downloads";
        # not requested again until a manual Refresh (review S4).
        self._attempted: set[str] = set()
        self._closing = False
        self._server_job: ServerCheckJob | None = None

        self.setWindowTitle(WINDOW_TITLE)
        self.resize(1500, 880)
        self._build_ui()

        self._replot_timer = QTimer(self)
        self._replot_timer.setSingleShot(True)
        self._replot_timer.setInterval(150)       # coalesce bursts of arriving scans
        self._replot_timer.timeout.connect(self._replot)
        self._auto_timer = QTimer(self)
        self._auto_timer.timeout.connect(self._auto_refresh)

        self._restore_session()
        if check_server:
            self._check_server()

    # --- UI -----------------------------------------------------------------------

    def _build_ui(self) -> None:
        tb = self.addToolBar("Main")
        tb.setMovable(False)
        title = QLabel("  Tune and find scans from Tiled")
        title.setStyleSheet("color: grey;")
        tb.addWidget(title)
        spacer = QWidget()
        spacer.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
        tb.addWidget(spacer)
        help_btn = QPushButton("? Help")
        raised_buttons.set_role(help_btn, "help")
        help_btn.setToolTip("Open the Scan Viewer documentation in a web browser")
        help_btn.clicked.connect(lambda: webbrowser.open(HELP_URL))
        tb.addWidget(help_btn)

        self.query = QueryPanel(self._registry, self._cfg["scan_viewer_max_curves"])
        self.query.setMinimumWidth(250)
        self.table = RunTable(self._registry, self.query.max_curves)
        self.table.setMinimumWidth(360)
        self.plots = PlotPanel(self._registry.groups(), self._cfg["energy_tolerance_keV"])
        self.plots.setMinimumWidth(420)

        self._splitter = QSplitter(Qt.Orientation.Horizontal)
        for widget in (self.query, self.table, self.plots):
            self._splitter.addWidget(widget)
        self._splitter.setStretchFactor(2, 1)
        self._splitter.setSizes([250, 560, 690])
        self.setCentralWidget(self._splitter)

        status = self.statusBar()
        self._progress = QProgressBar()
        self._progress.setMaximumWidth(220)
        self._progress.setTextVisible(True)
        self._progress.hide()
        self._cancel = QPushButton("Cancel")
        raised_buttons.set_role(self._cancel, "stop", size="small")
        self._cancel.setEnabled(False)
        self._cancel.clicked.connect(self._on_cancel)
        status.addPermanentWidget(self._progress)
        status.addPermanentWidget(self._cancel)
        status.showMessage("Choose plans and a time window, then Refresh.")

        self.query.refresh_requested.connect(self.refresh)
        self.query.auto_refresh_changed.connect(self._set_auto_refresh)
        self.table.checked_changed.connect(self._on_checked_changed)
        self.plots.odd_energy_changed.connect(self.table.model.set_odd_energy)
        self.plots.curve_clicked.connect(self._on_curve_clicked)

    # --- scans --------------------------------------------------------------------

    def scan(self, uid: str) -> sd.Scan | None:
        return self._cache.get(uid) or self._live.get(uid)

    def _have(self, uid: str) -> bool:
        return uid in self._cache or uid in self._live

    def _on_scan(self, scan: sd.Scan) -> None:
        if not self._cache.put(scan):
            self._live[scan.uid] = scan
        else:
            self._live.pop(scan.uid, None)
        self.table.model.set_scan(scan)
        self._replot_timer.start()

    def _on_no_data(self, uid: str) -> None:
        self._attempted.add(uid)

    def _replot(self) -> None:
        scans = [s for s in (self.scan(u) for u in self.table.model.checked_uids()) if s]
        self.plots.show_scans(scans)

    # --- jobs ---------------------------------------------------------------------

    def _busy(self) -> bool:
        return self._job is not None

    def _start_job(self, job: ScanJob, mode: str) -> None:
        if self._closing:
            return
        self._job, self._job_mode = job, mode
        job.runs_found.connect(self._on_runs_found)
        job.scan_ready.connect(self._on_scan)
        job.no_data.connect(self._on_no_data)
        job.progress.connect(self._on_progress)
        job.failed.connect(self._on_failed)
        job.finished.connect(self._on_job_finished)     # QThread.finished: run() returned
        self.query.set_busy(True)
        self._cancel.setEnabled(True)
        job.start()

    def refresh(self, auto: bool = False) -> None:
        """Search with the current query and download the default selection."""
        if self._busy():
            return
        plans = self.query.selected_plans()
        if not plans:
            if not auto:
                QMessageBox.information(self, "No plans", "Check at least one plan.")
            return
        if not auto:
            self._attempted.clear()
        since, until = self.query.time_window()
        query = {"plan_names": plans, "since": since, "until": until,
                 "max_runs": self._cfg["scan_viewer_max_runs"]}
        if auto:
            # New runs, and listed runs that were still running at the last search
            # and have since succeeded (review S2).  Finished runs never change.
            settled = {r.uid for r in self.table.model.runs() if r.finished}
            def select(runs):
                return [r.uid for r in runs if r.succeeded and r.uid not in settled]
        else:
            max_curves = self.query.max_curves()
            def select(runs):
                return sd.default_selection(runs, self._registry, max_curves)
        job = ScanJob(self._client_factory, self._registry, query=query, select=select,
                      skip_uids=frozenset(self._cache.uids()),
                      thresholds=self._thresholds, parent=self)
        self.statusBar().showMessage("Auto-refresh…" if auto else "Searching Tiled…")
        self._start_job(job, "auto" if auto else "refresh")

    def _fetch_missing(self) -> None:
        """Download checked runs that have no data yet.

        Runs already requested without usable data, and runs declined in the
        "Many downloads" question, are skipped until a manual Refresh.
        """
        if self._busy():
            self._pending_fetch = True
            return
        checked = set(self.table.model.checked_uids())
        missing = [r for r in self.table.model.runs()
                   if r.uid in checked and not self._have(r.uid) and r.uid not in self._attempted]
        if not missing:
            return
        if len(missing) > CONFIRM_DOWNLOADS:
            answer = QMessageBox.question(
                self, "Many downloads",
                f"Download {len(missing)} runs? This takes a while and loads the beamline "
                "server. Consider 'Default' or 'Every n' instead.")
            if answer != QMessageBox.StandardButton.Yes:
                self._attempted.update(r.uid for r in missing)
                self.statusBar().showMessage(
                    f"{len(missing)} runs not downloaded; Refresh to ask again.", 10000)
                return
        job = ScanJob(self._client_factory, self._registry, runs=missing,
                      thresholds=self._thresholds, parent=self)
        self.statusBar().showMessage(f"Downloading {len(missing)} runs…")
        self._start_job(job, "fetch")

    def _on_runs_found(self, runs: list, capped: bool) -> None:
        if self._job_mode == "auto":
            # A live scan of a run that has now finished is stale: drop it, so
            # the final data are downloaded (by this job or when checked).
            running = {r.uid for r in self.table.model.runs() if not r.finished}
            for run in runs:
                if run.finished and run.uid in running:
                    self._live.pop(run.uid, None)
                    self._attempted.discard(run.uid)      # may have data now
            changed = self.table.model.merge_runs(runs, check_new=True)
            self.statusBar().showMessage(
                f"Auto-refresh {time.strftime('%H:%M:%S')}: {len(changed)} new or "
                "newly finished runs", 10000)
        else:
            checked = sd.default_selection(runs, self._registry, self.query.max_curves())
            self.table.model.set_runs(runs, checked)
            failed = sum(1 for r in runs if not r.succeeded)
            text = f"{len(runs)} runs found"
            if capped:
                text += f" (limit {self._cfg['scan_viewer_max_runs']} reached; narrow the window)"
            if failed:
                text += f", {failed} failed/aborted (grey)"
            text += f"; {len(checked)} checked by default."
            self.table.set_summary(text)
            self.statusBar().showMessage(text)

    def _on_progress(self, done: int, total: int) -> None:
        if total <= 0:
            self._progress.hide()
            return
        self._progress.show()
        self._progress.setMaximum(total)
        self._progress.setValue(done)
        self._progress.setFormat(f"{done}/{total} runs")

    def _on_failed(self, message: str) -> None:
        self._pending_fetch = False         # no follow-up job after a failure (review S3)
        self.statusBar().showMessage(message.splitlines()[0], 15000)
        if self._job_mode != "auto":
            QMessageBox.warning(self, "Tiled", message)
        else:
            self.query.set_server_status(message.splitlines()[0], ok=False)

    def _on_job_finished(self) -> None:
        job, self._job = self._job, None
        if job is not None:
            job.deleteLater()
        self._progress.hide()
        self._cancel.setEnabled(False)
        self.query.set_busy(False)
        self._replot()
        if self._pending_fetch:
            self._pending_fetch = False
            self._fetch_missing()

    def _on_cancel(self) -> None:
        self._pending_fetch = False         # cancel means no follow-up job (review S3)
        if self._job is not None:
            self._job.cancel()
            self.statusBar().showMessage("Cancelling after the current request…")
        self._cancel.setEnabled(False)

    # --- reactions --------------------------------------------------------------------

    def _on_checked_changed(self, uids: list) -> None:
        self._replot_timer.start()
        if any(not self._have(u) for u in uids):
            self._fetch_missing()

    def _on_curve_clicked(self, scan: sd.Scan) -> None:
        self.statusBar().showMessage(curve_description(scan), 20000)
        runs = self.table.model.runs()
        row = next((i for i, r in enumerate(runs) if r.uid == scan.uid), None)
        if row is not None:
            self.table.view.selectRow(row)

    def _set_auto_refresh(self, on: bool, interval_s: int) -> None:
        if on and self.query.uses_date_range():
            self.statusBar().showMessage("Auto-refresh needs 'Last … h', not a date range.", 8000)
        if on:
            self._auto_timer.start(interval_s * 1000)
        else:
            self._auto_timer.stop()

    def _auto_refresh(self) -> None:
        if self._busy() or self.query.uses_date_range():
            return
        if not self.table.model.runs():
            self.refresh()
        else:
            self.refresh(auto=True)

    # --- server status --------------------------------------------------------------

    def _check_server(self) -> None:
        if self._closing:
            return
        job = ServerCheckJob(self._client_factory, self)
        job.checked.connect(self._on_server_info)
        job.failed.connect(lambda msg: self.query.set_server_status(msg, ok=False))
        job.finished.connect(job.deleteLater)
        self._server_job = job
        job.start()

    def _on_server_info(self, info: dict) -> None:
        auth = info.get("authentication") or {}
        required = bool(auth.get("required"))
        client = self._client_factory()
        text = (f"Server: {client.base_url}\nCatalog: {client.catalog}\n"
                f"Tiled {info.get('library_version', '?')}, login "
                f"{'REQUIRED' if required else 'not required'}")
        ok = not required or self._cfg.get("tiled_auth", "none") != "none"
        if not ok:
            text += "\n(set tiled_auth in ~/.matilda/config.json)"
        self.query.set_server_status(text, ok)

    # --- session ----------------------------------------------------------------------

    def _save_session(self) -> None:
        if not self._session_file:
            return
        state = {"geometry": bytes(self.saveGeometry().toHex()).decode("ascii"),
                 "splitter": self._splitter.sizes(),
                 "query": self.query.state(),
                 "plots": self.plots.state()}
        try:
            with open(self._session_file, "w", encoding="utf-8") as fh:
                json.dump(state, fh, indent=2)
        except OSError:
            pass                                          # non-fatal

    def _restore_session(self) -> None:
        if not self._session_file:
            return
        try:
            with open(self._session_file, encoding="utf-8") as fh:
                state = json.load(fh)
        except (OSError, ValueError):
            return
        if not isinstance(state, dict):                   # e.g. null or [] (review S6)
            return
        try:
            from .._qt import QtCore
            geometry = state.get("geometry")
            if isinstance(geometry, str):
                self.restoreGeometry(QtCore.QByteArray.fromHex(geometry.encode("ascii")))
            sizes = state.get("splitter")
            if isinstance(sizes, list) and len(sizes) == 3:
                self._splitter.setSizes([int(s) for s in sizes])
            if isinstance(state.get("query"), dict):
                self.query.restore(state["query"])
            plots = state.get("plots")
            if not isinstance(plots, dict):              # session files before 0.3
                plots = {"normalise": state.get("normalise", False)}
            self.plots.restore(plots)
        except (AttributeError, KeyError, TypeError, ValueError):
            pass                                          # a damaged file never stops start-up

    def _close_wait_ms(self) -> int:
        """How long closing waits for a running job, in ms.

        A job is cancelled between requests only, so the request in flight
        must be allowed to finish or time out: the client's timeout plus its
        throttle interval plus ``CLOSE_MARGIN_S``.  Destroying a ``QThread``
        that still runs aborts the process (code review 2026-12, S1).
        """
        timeout = float(self._cfg.get("tiled_timeout_s", 10) or 10)
        interval = float(self._cfg.get("tiled_min_interval_s", 0) or 0)
        return int(1000 * (timeout + interval + CLOSE_MARGIN_S))

    def closeEvent(self, event) -> None:
        self._closing = True                              # no new jobs from here on
        self._pending_fetch = False
        self._auto_timer.stop()
        jobs = [job for job in (self._job, self._server_job) if job is not None]
        for job in jobs:
            try:
                if job.isRunning() and hasattr(job, "cancel"):
                    job.cancel()
            except RuntimeError:
                pass                                      # already deleted by Qt
        wait_ms = self._close_wait_ms()
        for job in jobs:
            try:
                if job.isRunning():
                    self.statusBar().showMessage("Waiting for the Tiled server to answer…")
                    if not job.wait(wait_ms):
                        logger.warning("Scan viewer job still running after %d ms", wait_ms)
            except RuntimeError:
                pass                                      # already deleted by Qt
        self._save_session()
        super().closeEvent(event)

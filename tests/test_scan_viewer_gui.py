"""Scan viewer GUI smoke tests (offscreen; skipped where Qt is not installed).

The window runs its real worker threads against the recorded Tiled fixtures
(TestData/tiled/), served the way the beamline server answers.  No network,
no display.
"""

import os
import time

import numpy as np
import pytest

# The shim raises a plain ImportError (with advice), not ModuleNotFoundError,
# which pytest >= 9 importorskip no longer treats as "skip".
try:
    import matilda.gui._qt  # noqa: F401
except ImportError:
    pytest.skip("Qt binding not available", allow_module_level=True)
pytest.importorskip("pyqtgraph")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from matilda import config  # noqa: E402
from matilda import scan_data as sd  # noqa: E402
from matilda.gui._qt import QApplication  # noqa: E402
from matilda.gui.scan_viewer import main_window as mw  # noqa: E402
from matilda.tiled_client import TiledClient  # noqa: E402
from tests.test_scan_data import CAT, MANIFEST, FixtureSession, Resp  # noqa: E402


class ManifestSearchSession(FixtureSession):
    """Search returns exactly the recorded runs (newest first), so all are fetchable."""

    def get(self, url, params=None, timeout=None):
        if url.endswith(f"/search/{CAT}"):
            runs = sorted(MANIFEST["runs"], key=lambda r: r["time"], reverse=True)
            off, lim = params["page[offset]"], params["page[limit]"]
            data = [{"id": r["uid"], "attributes": {"metadata": {"selected": r["metadata"]}}}
                    for r in runs[off:off + lim]]
            return Resp(200, {"data": data, "meta": {"count": len(runs)}})
        return super().get(url, params, timeout)


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def make_window(app, session_cls=ManifestSearchSession, session_file=None):
    cfg = config.load_config()
    win = mw.ScanViewerWindow(
        cfg, client_factory=lambda: TiledClient("http://tiled.test:8000", CAT,
                                                session=session_cls(), min_interval_s=0.0),
        session_file=session_file, check_server=False)
    for cb in win.query._plan_boxes.values():          # all tune and find plans
        cb.setChecked(True)
    return win


def wait_idle(app, win, timeout=10.0):
    end = time.monotonic() + timeout
    while (win._job is not None or win._pending_fetch) and time.monotonic() < end:
        app.processEvents()
        time.sleep(0.01)
    app.processEvents()
    win._replot()
    assert win._job is None, "worker did not finish"


def uid_of(plan, scan_id):
    return next(r["uid"] for r in MANIFEST["runs"]
                if r["plan_name"] == plan and r["scan_id"] == scan_id)


def test_refresh_lists_runs_and_plots_default_selection(app):
    win = make_window(app)
    win.refresh()
    wait_idle(app, win)
    model = win.table.model
    assert model.rowCount() == len(MANIFEST["runs"])
    checked = set(model.checked_uids())
    aborted = uid_of("tune_ar", 1558)
    assert aborted not in checked                         # failed runs unchecked
    assert len(checked) == len(MANIFEST["runs"]) - 1
    assert all(win.scan(u) is not None for u in checked)
    ar_plot = win.plots._plots["ar"]
    assert len(ar_plot.scans) == 4                        # 3 x tune_ar + find_ar
    assert ar_plot.scans[0].time >= ar_plot.scans[-1].time
    tab_titles = [win.plots.tabs.tabText(i) for i in range(win.plots.tabs.count())]
    assert "ar (4)" in tab_titles and "dy (1)" in tab_titles
    win.close()


def test_checking_a_run_downloads_it_and_normalise(app):
    win = make_window(app)
    win.refresh()
    wait_idle(app, win)
    aborted = uid_of("tune_ar", 1558)
    assert win.scan(aborted) is None
    win.table.model.set_checked(win.table.model.checked_uids() + [aborted])
    wait_idle(app, win)
    scan = win.scan(aborted)
    assert scan is not None and scan.run.exit_status == "abort"
    assert any(s.uid == aborted for s in win.plots._plots["ar"].scans)
    win.plots.normalise.setChecked(True)
    curves = win.plots._plots["ar"].plot.listDataItems()
    assert curves and all(np.isclose(np.nanmax(c.yData), 1.0) for c in curves)
    win.table._none()
    win._replot()
    assert win.plots._plots["ar"].scans == []
    win.close()


def test_normalise_and_shift_refit_axes_after_user_zoom(app):
    # A mouse zoom switches pyqtgraph's auto-range off; toggling Normalise
    # must still bring the curves (max 1 vs raw currents) back into view.
    # pyqtgraph applies auto-range at paint time, so the window must be shown.
    win = make_window(app)
    win.show()
    win.refresh()
    wait_idle(app, win)
    win.plots.select_group("ar")
    app.processEvents()
    ar = win.plots._plots["ar"]
    view = ar.plot.getViewBox()
    raw_max = max(np.nanmax(c.yData) for c in ar.plot.listDataItems())
    assert raw_max > 2.0                                   # fixture is not already ~1
    view.scaleBy((0.1, 0.1))                               # what a wheel zoom does
    assert view.autoRangeEnabled() == [False, False]
    win.plots.normalise.setChecked(True)
    app.processEvents()
    assert view.autoRangeEnabled()[1] and not view.autoRangeEnabled()[0]
    lo, hi = view.viewRange()[1]
    assert lo < 1.0 <= hi < 1.5                            # fitted to the normalised curves
    win.plots.normalise.setChecked(False)
    app.processEvents()
    assert view.viewRange()[1][1] >= raw_max               # and back to raw scale
    view.scaleBy((0.1, 0.1))
    win.plots.shift.setChecked(True)
    app.processEvents()
    assert view.autoRangeEnabled()[0]
    xlo, xhi = view.viewRange()[0]
    assert xlo < 0.0 < xhi                                 # shifted curves sit around 0
    win.close()


def test_energy_banner_flags_odd_runs(app):
    win = make_window(app)
    win.refresh()
    wait_idle(app, win)
    scans = list(win.plots._plots["ar"].scans)
    odd = scans[-1]
    odd.baseline = dict(odd.baseline, **{sd.ENERGY_FIELD: odd.energy_keV + 0.050})
    flagged = win.plots._plots["ar"].show_scans(scans, False, 0.005)
    assert flagged == {odd.uid}
    assert not win.plots._plots["ar"].banner.isHidden()
    assert "50 eV" not in win.plots._plots["ar"].banner.text()     # states the tolerance
    assert "5 eV" in win.plots._plots["ar"].banner.text()
    win.close()


def test_many_curves_switch_to_time_colours(app):
    win = make_window(app)
    win.refresh()
    wait_idle(app, win)
    base = win.plots._plots["ar"].scans[0]
    many = [sd.Scan(base.run, base.plan, base.x, base.y + i, base.x_field, base.y_field,
                    base.baseline) for i in range(12)]
    win.plots._plots["ar"].show_scans(many, False, 0.005)
    assert win.plots._plots["ar"].plot.legend is None
    assert "colour = time" in win.plots._plots["ar"].info.text()
    win.close()


def test_unreachable_server_reports_error(app, monkeypatch):
    import requests

    class Down:
        def get(self, *a, **k):
            raise requests.ConnectionError("refused")

    shown = []
    monkeypatch.setattr(mw.QMessageBox, "warning", lambda *a, **k: shown.append(a[2]))
    win = make_window(app, session_cls=Down)
    win.refresh()
    wait_idle(app, win)
    assert shown and "not reachable" in shown[0]
    assert win.table.model.rowCount() == 0
    win.close()


def test_session_round_trip(app, tmp_path):
    path = str(tmp_path / "session.json")
    win = make_window(app, session_file=path)
    win.query._hours.setValue(12)
    win.query._max_curves.setValue(7)
    win.query._plan_boxes["find_ar"].setChecked(False)
    win.plots.normalise.setChecked(True)
    win.plots.shift.setChecked(True)
    win.plots.trend.setCurrentText("FWHM")
    win.close()
    win2 = make_window(app, session_file=path)          # make_window re-checks all plans
    win2._restore_session()
    assert win2.query._hours.value() == 12
    assert win2.query.max_curves() == 7
    assert "find_ar" not in win2.query.selected_plans()
    assert win2.plots.normalise.isChecked() and win2.plots.shift.isChecked()
    assert win2.plots.trend.currentText() == "FWHM"
    win2.close()


def test_old_session_file_still_restores(app, tmp_path):
    path = tmp_path / "session.json"
    path.write_text('{"normalise": true}')
    win = make_window(app, session_file=str(path))
    assert win.plots.normalise.isChecked() and not win.plots.shift.isChecked()
    win.close()


# --- Phase 3: peak analysis in the table, shift to center, trend ------------------

def test_scans_arrive_analysed_and_table_shows_verdict(app):
    win = make_window(app)
    win.refresh()
    wait_idle(app, win)
    model = win.table.model
    from matilda.gui.scan_viewer.run_table import COLUMNS
    col = {name: i for i, name in enumerate(COLUMNS)}
    rows = {model.run_at(r).uid: r for r in range(model.rowCount())}
    for uid in model.checked_uids():
        assert win.scan(uid).summary is not None
    r4330, r4325 = rows[uid_of("tune_ar", 4330)], rows[uid_of("tune_ar", 4325)]
    assert model.data(model.index(r4330, col["Verdict"])) == "bad"       # fwhm > 0.5 range
    assert model.data(model.index(r4325, col["Verdict"])) == "good"
    center = float(model.data(model.index(r4325, col["Center"])))
    assert abs(center - win.scan(uid_of("tune_ar", 4325)).center) < 1e-6
    tip = model.data(model.index(r4330, col["Verdict"]), mw.Qt.ItemDataRole.ToolTipRole)
    assert "fwhm=" in tip
    tip = model.data(model.index(r4325, col["Center"]), mw.Qt.ItemDataRole.ToolTipRole)
    assert "lineup2 peak test passed" in tip
    win.close()


def test_shift_to_center_and_trend(app):
    win = make_window(app)
    win.refresh()
    wait_idle(app, win)
    ar = win.plots._plots["ar"]
    win.plots.shift.setChecked(True)
    for curve, scan in zip(ar.plot.listDataItems(), ar.scans, strict=True):
        assert np.allclose(curve.xData, scan.x - scan.center)
    assert "center" in ar.plot.getAxis("bottom").labelText
    scatter = [i for i in ar.trend.listDataItems() if hasattr(i, "points")]
    assert sum(len(s.points()) for s in scatter) == len(ar.scans)
    win.plots.trend.setCurrentText("Off")
    assert ar.trend_widget.isHidden()
    win.close()


def test_trend_breaks_at_energy_change():
    from matilda.gui.scan_viewer.plot_panel import trend_points
    from matilda.scan_analysis import ScanSummary
    from matilda.tiled_client import RunSummary

    def scan(t, energy, center):
        s = sd.Scan(RunSummary(str(t), "tune_ar", 1, t, exit_status="success"), None,
                    np.zeros(3), np.zeros(3), "x", "y", {sd.ENERGY_FIELD: energy})
        s.summary = ScanSummary(center=center)
        return s

    scans = [scan(4.0, 17.0, 4), scan(3.0, 21.0, 3), scan(1.0, 21.0, 1), scan(2.0, 21.0, None)]
    segments = trend_points(scans, "center", 0.005)
    assert [[p[1] for p in seg] for seg in segments] == [[1, 3], [4]]


# --- code review 2026-12, section S ---------------------------------------------

def test_close_waits_for_request_timeout(app):
    """S1: closing waits for the request in flight, not a fixed 3 s."""
    win = make_window(app)
    assert win._close_wait_ms() >= 1000 * win._cfg["tiled_timeout_s"]
    win.close()


def test_close_during_slow_server_check_does_not_destroy_running_thread(app):
    """S1: a server check that blocks longer than the old 3 s wait finishes before close returns."""

    class Slow(ManifestSearchSession):
        def get(self, url, params=None, timeout=None):
            time.sleep(3.3)
            return super().get(url, params, timeout)

    cfg = config.load_config()
    win = mw.ScanViewerWindow(
        cfg, client_factory=lambda: TiledClient("http://tiled.test:8000", CAT,
                                                session=Slow(), min_interval_s=0.0),
        session_file=None, check_server=True)
    job = win._server_job
    assert job.isRunning()
    win.close()
    assert not job.isRunning()
    app.processEvents()


class RunningSession(ManifestSearchSession):
    """Search reports the runs in ``running`` without an exit status (still running)."""

    running: set = set()

    def get(self, url, params=None, timeout=None):
        response = super().get(url, params, timeout)
        if url.endswith(f"/search/{CAT}"):
            for entry in response._body["data"]:
                if entry["id"] in self.running:
                    md = dict(entry["attributes"]["metadata"]["selected"])
                    md.pop("exit_status", None)
                    entry["attributes"]["metadata"]["selected"] = md
        return response


def summary_of(plan, scan_id, **changes):
    import dataclasses

    from matilda.tiled_client import RunSummary
    run = next(r for r in MANIFEST["runs"] if r["plan_name"] == plan and r["scan_id"] == scan_id)
    summary = RunSummary.from_search_entry({"id": run["uid"],
                                            "attributes": {"metadata": run["metadata"]}})
    return dataclasses.replace(summary, **changes)


def test_merge_runs_replaces_unfinished_runs(app):
    """S2: a run listed while running is replaced once its fresh summary is finished."""
    from matilda.gui.scan_viewer.run_table import RunTableModel
    model = RunTableModel(sd.load_registry(config.load_config()))
    running = summary_of("tune_ar", 4330, exit_status=None)
    aborted = summary_of("tune_ar", 1558)
    model.set_runs([running, aborted], [])
    still = model.merge_runs([running, aborted], check_new=True)
    assert still == [] and model.checked_uids() == []

    done = summary_of("tune_ar", 4330)
    new = summary_of("tune_ar", 4325)
    changed = model.merge_runs([new, done, summary_of("tune_ar", 1558, exit_status="success")],
                               check_new=True)
    assert set(changed) == {done.uid, new.uid}               # finished runs are never replaced
    by_uid = {r.uid: r for r in model.runs()}
    assert by_uid[done.uid].exit_status == "success"
    assert by_uid[aborted.uid].exit_status == "abort"
    assert set(model.checked_uids()) == {done.uid, new.uid}
    assert len(model.runs()) == 3


def test_auto_refresh_picks_up_run_that_was_running(app):
    """S2: auto-refresh checks, downloads and plots a tune that was running at the search."""
    uid = uid_of("tune_ar", 4330)
    RunningSession.running = {uid}
    try:
        win = make_window(app, session_cls=RunningSession)
        win.refresh()
        wait_idle(app, win)
        assert uid not in win.table.model.checked_uids()
        assert win.scan(uid) is None
        RunningSession.running = set()
        win.refresh(auto=True)
        wait_idle(app, win)
        assert uid in win.table.model.checked_uids()
        scan = win.scan(uid)
        assert scan is not None and scan.run.finished and uid in win._cache
        assert any(s.uid == uid for s in win.plots._plots["ar"].scans)
        win.close()
    finally:
        RunningSession.running = set()


class FlakySession(ManifestSearchSession):
    """Search works; data requests of the uids in ``no_data`` give 404 (no usable
    data), those in ``down`` fail as if the server went away.  Requests are
    counted per uid across all clients (each job builds its own session)."""

    no_data: set = set()
    down: bool = False
    delay: float = 0.0
    requests: dict = {}

    def get(self, url, params=None, timeout=None):
        if "/primary/data" in url and "/node/full/" in url:
            import requests as rq
            uid = url.split(f"/node/full/{CAT}/")[1].split("/")[0]
            FlakySession.requests[uid] = FlakySession.requests.get(uid, 0) + 1
            time.sleep(self.delay)
            if self.down:
                raise rq.ConnectionError("refused")
            if uid in self.no_data:
                return Resp(404, {"detail": f"No such entry: {uid}/primary"})
        return super().get(url, params, timeout)


@pytest.fixture
def flaky():
    FlakySession.no_data, FlakySession.down = set(), False
    FlakySession.delay, FlakySession.requests = 0.0, {}
    yield FlakySession
    FlakySession.no_data, FlakySession.down = set(), False
    FlakySession.delay, FlakySession.requests = 0.0, {}


def test_cancel_and_failure_clear_pending_fetch(app):
    """S3: _on_cancel and _on_failed drop a queued follow-up download."""
    win = make_window(app)
    win._pending_fetch = True
    win._on_cancel()
    assert not win._pending_fetch
    win._pending_fetch = True
    win._job_mode = "auto"                                # no dialog
    win._on_failed("Tiled error: test")
    assert not win._pending_fetch
    win.close()


def test_server_failure_mid_download_shows_one_error(app, monkeypatch, flaky):
    """S3: a failed refresh does not start a second job (and a second dialog)."""
    shown = []
    monkeypatch.setattr(mw.QMessageBox, "warning", lambda *a, **k: shown.append(a[2]))
    flaky.down = True
    win = make_window(app, session_cls=flaky)
    starts = []
    start_job = win._start_job
    win._start_job = lambda job, mode: (starts.append(mode), start_job(job, mode))
    win.refresh()
    wait_idle(app, win)
    assert len(shown) == 1 and "not reachable" in shown[0]
    assert starts == ["refresh"]
    win.close()


def test_cancel_during_refresh_is_honoured(app, flaky):
    """S3: cancelling a refresh does not start a download job for the rest."""
    flaky.delay = 0.05
    win = make_window(app, session_cls=flaky)
    starts = []
    start_job = win._start_job
    win._start_job = lambda job, mode: (starts.append(mode), start_job(job, mode))
    win.refresh()
    end = time.monotonic() + 5
    while not win._pending_fetch and time.monotonic() < end:   # runs listed, download queued
        app.processEvents()
        time.sleep(0.005)
    assert win._pending_fetch
    win._on_cancel()
    wait_idle(app, win)
    assert starts == ["refresh"]
    checked = win.table.model.checked_uids()
    assert sum(1 for u in checked if win.scan(u) is None) > 0    # really stopped early
    win.close()


def test_runs_without_data_are_not_requested_again(app, flaky):
    """S4: a run that gave no data is skipped by later checkbox changes until Refresh."""
    empty = uid_of("tune_ar", 4325)
    flaky.no_data = {empty}
    win = make_window(app, session_cls=flaky)
    win.refresh()
    wait_idle(app, win)
    assert empty in win.table.model.checked_uids() and win.scan(empty) is None
    assert flaky.requests[empty] == 1
    aborted = uid_of("tune_ar", 1558)
    win.table.model.set_checked(win.table.model.checked_uids() + [aborted])
    wait_idle(app, win)
    assert win.scan(aborted) is not None
    assert flaky.requests[empty] == 1                        # not asked again
    win.table._none()
    win.table._all()
    wait_idle(app, win)
    assert flaky.requests[empty] == 1
    win.refresh()                                            # manual Refresh resets
    wait_idle(app, win)
    assert flaky.requests[empty] == 2
    win.close()


def test_declined_downloads_are_not_asked_again(app, monkeypatch, flaky):
    """S4: runs declined in "Many downloads" are not offered again on the next click."""
    asked = []

    def question(*args, **kwargs):
        asked.append(args[2])
        return mw.QMessageBox.StandardButton.No

    monkeypatch.setattr(mw.QMessageBox, "question", question)
    monkeypatch.setattr(mw, "CONFIRM_DOWNLOADS", 0)
    win = make_window(app, session_cls=flaky)
    win.refresh()
    wait_idle(app, win)
    aborted = uid_of("tune_ar", 1558)
    win.table.model.set_checked(win.table.model.checked_uids() + [aborted])
    wait_idle(app, win)
    assert len(asked) == 1 and win.scan(aborted) is None
    win.table._none()
    win.table._all()
    wait_idle(app, win)
    assert len(asked) == 1 and aborted not in flaky.requests
    win.close()


@pytest.mark.parametrize("content", ["null", "[]", "42", '"text"', '{"query": [], "plots": 3}'])
def test_damaged_session_file_does_not_stop_start(app, tmp_path, content):
    """S6: a session file holding null, [] or other non-objects is ignored."""
    path = tmp_path / "session.json"
    path.write_text(content)
    win = make_window(app, session_file=str(path))
    assert win.isWindow()
    win.close()

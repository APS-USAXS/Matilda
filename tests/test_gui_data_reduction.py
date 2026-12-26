"""Reduction GUI fixes from the 2026-12 review, section G (offscreen; skipped without Qt).

No real reduction runs here: technique detection and the per-file reduction
are replaced with stand-ins, so the tests need neither TestData nor Tiled.
"""

import json
import os
import threading

import h5py
import numpy as np
import pytest

# The shim raises a plain ImportError (with advice), not ModuleNotFoundError,
# which pytest >= 9 importorskip no longer treats as "skip".
try:
    import matilda.gui._qt  # noqa: F401
except ImportError:
    pytest.skip("Qt binding not available", allow_module_level=True)
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from matilda.gui._qt import QApplication  # noqa: E402
from matilda.gui.data_reduction import ascii_exporter  # noqa: E402
from matilda.gui.data_reduction import file_tree as ft  # noqa: E402
from matilda.gui.data_reduction import main_window as mw  # noqa: E402
from matilda.gui.data_reduction import reduction_worker as rw  # noqa: E402
from matilda.gui.data_reduction.graph_panel import GraphPanel  # noqa: E402
from matilda.gui.data_reduction.parameter_tabs import ParameterTabWidget  # noqa: E402
from matilda.reduce import BLANK_MODE_AUTO, BLANK_MODE_MANUAL  # noqa: E402


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


@pytest.fixture
def window(app, tmp_path, monkeypatch):
    """Main window with its session file in tmp_path and dialogs silenced."""
    monkeypatch.setattr(mw, "_SESSION_FILE", str(tmp_path / "session.json"))
    warnings = []
    monkeypatch.setattr(mw.QMessageBox, "warning",
                        staticmethod(lambda *a, **k: warnings.append(a)))
    monkeypatch.setattr(mw.QMessageBox, "information",
                        staticmethod(lambda *a, **k: warnings.append(a)))
    win = mw.MatildaReductionWindow()
    win.test_warnings = warnings
    yield win
    if win._worker is not None:
        win._worker.wait(10_000)
    win.deleteLater()


def _fake_detect(path, filename):
    if filename.startswith("bad"):
        raise IndexError("tuple index out of range")
    return "Flyscan"


# ── G1: the worker always finishes ────────────────────────────────────────────

def test_worker_reports_setup_failure_as_file_error_and_finishes(app, monkeypatch):
    monkeypatch.setattr(rw, "detect_technique", _fake_detect)
    monkeypatch.setattr(rw.ReductionWorker, "_process_one", lambda self, *a: {})
    worker = rw.ReductionWorker([("/d", "bad_0001.h5"), ("/d", "good_0002.h5")],
                                blanks={}, params_by_technique={})
    errors, done, finished, progress = [], [], [], []
    worker.file_error.connect(lambda p, m: errors.append((os.path.basename(p), m)))
    worker.file_done.connect(lambda p, r, t: done.append(os.path.basename(p)))
    worker.progress.connect(lambda c, t: progress.append((c, t)))
    worker.all_done.connect(lambda: finished.append(True))
    worker.run()
    assert errors == [("bad_0001.h5", "tuple index out of range")]
    assert done == ["good_0002.h5"]
    assert progress == [(1, 2), (2, 2)]
    assert finished == [True]


def test_worker_blank_resolution_failure_does_not_stall(app, monkeypatch):
    monkeypatch.setattr(rw, "detect_technique", lambda p, f: "Flyscan")

    def boom(*a, **k):
        raise IndexError("shallow path")

    monkeypatch.setattr(rw, "resolve_blank", boom)
    worker = rw.ReductionWorker([("/data", "S_0002.h5")], blanks={},
                                params_by_technique={})
    errors, finished = [], []
    worker.file_error.connect(lambda p, m: errors.append(m))
    worker.all_done.connect(lambda: finished.append(True))
    worker.run()
    assert errors == ["shallow path"] and finished == [True]


def test_cancelled_worker_still_emits_all_done(app):
    worker = rw.ReductionWorker([("/d", "a_0001.h5")], blanks={}, params_by_technique={})
    finished = []
    worker.all_done.connect(lambda: finished.append(True))
    worker.cancel()
    worker.run()
    assert finished == [True] and worker.was_cancelled


# ── G3: final status from integer counters ────────────────────────────────────

def _run_synchronously(win, monkeypatch, names):
    monkeypatch.setattr(rw, "detect_technique", _fake_detect)
    monkeypatch.setattr(rw.ReductionWorker, "_process_one", lambda self, *a: {})
    monkeypatch.setattr(rw.ReductionWorker, "start", rw.ReductionWorker.run)
    win._start_reduction([("/d", n) for n in names])


@pytest.mark.parametrize("names, expected", [
    (["good_1.h5", "good_2.h5"], "Done — 2 file(s) processed successfully."),
    (["bad_1.h5", "good_2.h5"], "Done — 2 file(s), 1 reduced, 1 failed"),
    (["bad_1.h5", "bad_2.h5", "good_3.h5"], "Done — 3 file(s), 1 reduced, 2 failed"),
])
def test_final_status_counts_errors(window, monkeypatch, names, expected):
    _run_synchronously(window, monkeypatch, names)
    assert window._status_label.text().startswith(expected)
    assert window._btn_process_all.isEnabled() and window._btn_export_ascii.isEnabled()
    assert not window._btn_cancel.isEnabled()


def test_cancelled_run_is_not_reported_as_success(window, monkeypatch):
    monkeypatch.setattr(rw.ReductionWorker, "run",
                        lambda self: (self.cancel(), self.all_done.emit()))
    _run_synchronously(window, monkeypatch, ["good_1.h5", "good_2.h5"])
    text = window._status_label.text()
    assert text.startswith("Cancelled — 0 of 2 file(s) attempted")
    assert "successfully" not in text


def test_warning_messages_are_not_counted_as_failures(window, monkeypatch):
    def run_with_warning(self):
        self.log_message.emit("WARNING: something odd")
        self.progress.emit(1, 1)
        self.all_done.emit()

    monkeypatch.setattr(rw.ReductionWorker, "run", run_with_warning)
    _run_synchronously(window, monkeypatch, ["good_1.h5"])
    text = window._status_label.text()
    assert text.startswith("Done — 1 file(s) processed successfully.")
    assert "1 warning message(s)" in text


# ── G6: busy state, blanks, session, close ───────────────────────────────────

class _RunningJob:
    def isRunning(self):
        return True


def test_export_refused_while_reduction_runs(window, monkeypatch):
    asked = []
    monkeypatch.setattr(mw.QFileDialog, "getExistingDirectory",
                        staticmethod(lambda *a, **k: asked.append(a) or ""))
    window._worker = _RunningJob()
    window._on_export_ascii()
    assert not asked and window.test_warnings
    window._worker = None


def test_reduction_refused_while_export_runs(window):
    window._export_worker = _RunningJob()
    window._start_reduction([("/d", "good_1.h5")])
    assert window._worker is None and window.test_warnings
    window._export_worker = None


def test_clear_blank_returns_to_auto_mode(window):
    tab = window._param_tabs._tabs["Flyscan"]
    window._file_tree.set_blank_external("Flyscan", "/d", "Blank_0001.h5")
    assert tab._blank_mode.currentText() == BLANK_MODE_MANUAL
    window._file_tree._clear_blank("Flyscan")
    assert tab._blank_mode.currentText() == BLANK_MODE_AUTO


@pytest.mark.parametrize("found, accepted", [
    ("StepScan", False), ("SAXS", False), ("Flyscan", True), ("Unknown", True)])
def test_browse_blank_checks_technique(window, monkeypatch, found, accepted):
    monkeypatch.setattr(mw.QFileDialog, "getOpenFileName",
                        staticmethod(lambda *a, **k: ("/d/Blank_0001.h5", "")))
    monkeypatch.setattr(mw, "detect_technique", lambda p, f: found)
    window._on_blank_browse("Flyscan")
    blank = window._file_tree.get_blanks()["Flyscan"]
    assert (blank == ("/d", "Blank_0001.h5")) is accepted
    assert bool(window.test_warnings) is not accepted


def test_blank_menu_offers_only_own_technique():
    assert ft.blank_slots_for("Flyscan") == ("Flyscan",)
    assert ft.blank_slots_for("StepScan") == ("StepScan",)
    assert ft.blank_slots_for("SAXS") == ("SAXS",)
    assert ft.blank_slots_for("Unknown") == ("Flyscan", "StepScan", "SAXS", "WAXS")


@pytest.mark.parametrize("content", [
    "[1, 2, 3]", '"text"', "null",
    json.dumps({"last_folder": 5, "splitter_sizes": "abc"}),
    json.dumps({"last_folder": None, "splitter_sizes": [1, "x", None]}),
])
def test_odd_session_file_does_not_stop_startup(app, tmp_path, monkeypatch, content):
    session = tmp_path / "session.json"
    session.write_text(content, encoding="utf-8")
    monkeypatch.setattr(mw, "_SESSION_FILE", str(session))
    win = mw.MatildaReductionWindow()
    assert win._last_folder == os.path.expanduser("~")
    win.deleteLater()


def test_close_waits_for_running_file(window, monkeypatch, app):
    entered, release = threading.Event(), threading.Event()

    def slow(self, *a):
        entered.set()
        release.wait(30)
        return {}

    monkeypatch.setattr(rw, "detect_technique", lambda p, f: "Flyscan")
    monkeypatch.setattr(rw.ReductionWorker, "_process_one", slow)
    window.show()                             # close() sends no event to a hidden window
    window._start_reduction([("/d", "good_1.h5")])
    assert entered.wait(10)                   # the worker is inside a file
    assert window.close() is False            # postponed, thread not destroyed
    assert window._close_pending
    release.set()
    assert window._worker.wait(10_000)
    app.processEvents()                       # delivers finished -> close()
    assert not window.isVisible()             # closed once the file was done


# ── G6: Qmin override survives a selection change ─────────────────────────────

def test_qmin_override_kept_on_selection_change(app):
    tabs = ParameterTabWidget()
    tab = tabs._tabs["Flyscan"]
    tab._override_qmin.setChecked(True)
    tab._qmin_spin.setValue(2e-4)
    tabs.reset_per_file_state("Flyscan")
    assert tab._override_qmin.isChecked()
    assert tabs.get_params("Flyscan")["qmin_override"] == pytest.approx(2e-4)
    tabs.deleteLater()


# ── G2: folders with data two or more levels below the root ──────────────────

def _make_tree(root):
    deep = root / "cycle" / "user" / "x_usaxs"
    deep.mkdir(parents=True)
    (deep / "S_0001.h5").write_bytes(b"")
    return deep


def _child_by_text(item, name):
    for i in range(item.childCount()):
        if name in item.child(i).text(0):
            return item.child(i)
    raise AssertionError(f"{name} not under {item.text(0)!r}")


def test_unexpanded_folders_visible_without_filter(app, tmp_path):
    deep = _make_tree(tmp_path)
    tree = ft.FileTreeWidget()
    tree.set_folder(str(tmp_path))
    top = tree._tree.invisibleRootItem()
    cycle = _child_by_text(top, "cycle")
    assert not cycle.isHidden()
    cycle.setExpanded(True)
    user = _child_by_text(cycle, "user")
    assert not user.isHidden()
    user.setExpanded(True)
    usaxs = _child_by_text(user, "x_usaxs")
    assert not usaxs.isHidden()
    # Process All only sees what is loaded: nothing until x_usaxs is expanded.
    assert tree.get_all_files() == []
    usaxs.setExpanded(True)
    assert tree.get_all_files() == [(str(deep), "S_0001.h5")]
    assert tree.get_all_files_unfiltered() == [(str(deep), "S_0001.h5")]
    tree.deleteLater()


def test_filter_hides_unloaded_folders_and_restores_them(app, tmp_path):
    _make_tree(tmp_path)
    tree = ft.FileTreeWidget()
    tree.set_folder(str(tmp_path))
    cycle = _child_by_text(tree._tree.invisibleRootItem(), "cycle")
    tree._filter_edit.setText("nomatch")
    assert cycle.isHidden()
    tree._filter_edit.setText("")
    assert not cycle.isHidden()
    tree.deleteLater()


# ── G6: ASCII export names ────────────────────────────────────────────────────

def _write_entries(path, names):
    with h5py.File(path, "w") as f:
        entry = f.create_group("entry")
        for name in names:
            g = entry.create_group(name)
            g.attrs["canSAS_class"] = "SASentry"
            g.attrs["NX_class"] = "NXsubentry"
            g.create_dataset("definition", data="NXcanSAS")
            sd = g.create_group("sasdata")
            sd.create_dataset("Q", data=np.linspace(0.01, 0.1, 5))
            sd.create_dataset("I", data=np.linspace(10, 1, 5))


def test_export_several_entries_get_distinct_names(tmp_path):
    src = tmp_path / "data_saxs"
    src.mkdir()
    _write_entries(src / "S_0001.hdf", ["S_0001", "S_0001_b"])
    out = tmp_path / "out"
    n, paths = ascii_exporter.export_file(str(src), "S_0001.hdf", str(out))
    assert n == 2
    assert sorted(os.path.basename(p) for p in paths) == [
        "S_0001_S_0001.dat", "S_0001_S_0001_b.dat"]


def test_export_single_entry_keeps_plain_name_and_reports_replacement(tmp_path):
    src = tmp_path / "data_saxs"
    src.mkdir()
    _write_entries(src / "S_0001.hdf", ["S_0001"])
    _write_entries(src / "S_0001.h5", ["S_0001"])     # same stem, other extension
    out = tmp_path / "out"
    used, replaced = set(), []
    _, p1 = ascii_exporter.export_file(str(src), "S_0001.hdf", str(out), used, replaced)
    _, p2 = ascii_exporter.export_file(str(src), "S_0001.h5", str(out), used, replaced)
    assert [os.path.basename(p) for p in p1 + p2] == ["S_0001.dat", "S_0001_2.dat"]
    assert replaced == []
    # A second export run replaces the earlier files and says so.
    replaced2 = []
    ascii_exporter.export_file(str(src), "S_0001.hdf", str(out), set(), replaced2)
    assert [os.path.basename(p) for p in replaced2] == ["S_0001.dat"]


def test_export_worker_reports_replaced_count(app, tmp_path):
    src = tmp_path / "data_saxs"
    src.mkdir()
    _write_entries(src / "S_0001.hdf", ["S_0001"])
    out = tmp_path / "out"
    results = []
    for _ in range(2):
        worker = ascii_exporter.AsciiExportWorker([(str(src), "S_0001.hdf")], str(out))
        worker.all_done.connect(lambda *a: results.append(a))
        worker.run()
    assert results == [(1, 0, 0, 0), (1, 0, 0, 1)]


# ── G4 / G5: graph panel ─────────────────────────────────────────────────────

def _saxs_result():
    q = np.linspace(0.01, 0.5, 50)
    return {
        "reducedData": {"Q": q, "Intensity": 1e3 * q ** -2, "Error": q * 0 + 1.0},
        "CalibratedData": {"Q": q, "Intensity": 10 * q ** -3, "Error": q},
    }


def test_linear_views_use_linear_ranges(app):
    panel = GraphPanel()
    panel.update_curves(_saxs_result(), "SAXS")
    x_log = panel._plot.viewRange()[0]
    assert x_log[0] < np.log10(0.01) < x_log[1]       # log view: log10(Q)

    panel._btn_xlog.setChecked(False)
    panel._update_log_mode()
    x_lin = panel._plot.viewRange()[0]
    assert x_lin[0] < 0.01 and 0.5 < x_lin[1] < 0.6   # linear view: Q itself
    right_x = panel._right_items[0].getData()[0]
    assert right_x.min() == pytest.approx(0.01)       # right curve follows the mode

    panel._btn_ylog.setChecked(False)
    panel._update_log_mode()
    y_lin = panel._plot.viewRange()[1]
    I = 10 * np.linspace(0.01, 0.5, 50) ** -3
    assert y_lin[0] < I.min() and I.max() < y_lin[1]
    assert panel._right_items[0].getData()[1].max() == pytest.approx(1e3 * 0.01 ** -2)

    panel._btn_xlog.setChecked(True)
    panel._btn_ylog.setChecked(True)
    panel._update_log_mode()
    assert panel._plot.viewRange()[0][0] < np.log10(0.01)
    panel.deleteLater()


def test_export_png_works_without_prior_jpeg_export(app, tmp_path, monkeypatch):
    from matilda.gui.data_reduction import graph_panel as gp
    target = tmp_path / "plot.png"
    monkeypatch.setattr(gp.QFileDialog, "getSaveFileName",
                        staticmethod(lambda *a, **k: (str(target), "")))
    failures = []
    monkeypatch.setattr(gp.QMessageBox, "warning",
                        staticmethod(lambda *a, **k: failures.append(a)))
    panel = GraphPanel()
    panel.resize(400, 300)
    panel.update_curves(_saxs_result(), "SAXS")
    panel._export_png()
    assert not failures and target.exists()
    panel.deleteLater()

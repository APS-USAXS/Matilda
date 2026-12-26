"""Sample-plate editor: export, run-time estimate, HDF5 persistence and table logic.

The module imports Qt and pyqtgraph at import time, so the whole file is
skipped where they are not installed.  GUI tests run offscreen; no EPICS.
"""

import os

import h5py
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

from matilda.gui import sample_plate_setup as sps  # noqa: E402
from matilda.gui._qt import QApplication, QFileDialog, QMessageBox  # noqa: E402
from matilda.gui.sample_plate_setup import SampleRow, SampleSet  # noqa: E402


def _set(rows, **kw):
    return SampleSet(name="T", rows=rows, **kw)


# ---------------------------------------------------------------------------
# P3: rows without a position are never exported, estimated or drawn
# ---------------------------------------------------------------------------

def test_export_skips_named_row_without_position():
    ss = _set([
        SampleRow(name="Good", sx=10.0, sy=20.0),
        SampleRow(name="NoPos"),                       # both empty
        SampleRow(name="HalfPos", sx=5.0),             # SY empty
        SampleRow(name="AtZero", sx=0.0, sy=0.0),      # a real (0, 0) position
    ])
    for order in sps.EXPORT_ORDERS:
        text = sps.generate_command_file([ss], export_order=order)
        assert '"Good"' in text
        assert "NoPos" not in text
        assert "HalfPos" not in text
        assert '0.000      0.000      1.000      "AtZero"' in text


def test_run_time_counts_only_exportable_rows():
    ss = _set([SampleRow(name="A", sx=1.0, sy=1.0), SampleRow(name="NoPos")])
    n_u, n_s, n_w, _ = sps.estimate_run_time(ss, 90, 1, 3)
    assert (n_u, n_s, n_w) == (1, 1, 1)


def test_hdf5_round_trip_keeps_empty_and_zero_positions(tmp_path):
    path = str(tmp_path / "plate.h5")
    ss = _set([
        SampleRow(name="A", sx=12.5, sy=-3.0),
        SampleRow(name="NoPos"),
        SampleRow(name="Zero", sx=0.0, sy=0.0),
        SampleRow(name="Half", sx=None, sy=7.0),
    ])
    sps.save_state_to_hdf5(path, {"T": ss}, current_set=ss)
    state = sps.load_state_from_hdf5(path)
    rows = state["current_set"].rows
    assert [(r.sx, r.sy) for r in rows] == [(12.5, -3.0), (None, None), (0.0, 0.0), (None, 7.0)]
    assert [(r.sx, r.sy) for r in state["saved_sets"]["T"].rows] == [
        (r.sx, r.sy) for r in rows]
    # Old readers (no mask) see 0.0 where a cell is empty, as they always wrote.
    with h5py.File(path, "r") as f:
        assert list(f["current_set/sx"][:]) == [12.5, 0.0, 0.0, 0.0]
        assert f.attrs["version"] == sps.SAMPLE_PLATE_FILE_VERSION


def _write_legacy_file(path):
    """A sample-plate file as Matilda <= 0.4 wrote it (format 3.0, no masks)."""
    with h5py.File(path, "w") as f:
        f.attrs["version"] = "3.0"
        g = f.create_group("current_set")
        g.attrs["name"] = "Old"
        g.attrs["usaxs_all"] = 0
        g.attrs["saxs_all"] = 1
        g.attrs["waxs_all"] = 1
        g.create_dataset("name", data=np.array([b"S1", b"S2", b""]))
        g.create_dataset("sx", data=np.array([10.0, 0.0, 0.0]))
        g.create_dataset("sy", data=np.array([20.0, 0.0, 0.0]))
        g.create_dataset("thickness", data=np.array([1.0, 2.0, 1.0]))
        g.create_dataset("usaxs", data=np.array([1, 0, 1]))
        g.create_dataset("saxs", data=np.array([1, 1, 1]))
        g.create_dataset("waxs", data=np.array([1, 1, 1]))
        g.create_dataset("metadata", data=np.array([b"", b"m", b""]))
        f.create_group("saved_sets")


def test_legacy_file_reads_zero_as_empty(tmp_path):
    path = str(tmp_path / "old.h5")
    _write_legacy_file(path)
    ss = sps.load_state_from_hdf5(path)["current_set"]
    assert ss.name == "Old" and ss.usaxs_all is False
    assert [(r.sx, r.sy) for r in ss.rows] == [(10.0, 20.0), (None, None), (None, None)]
    assert ss.rows[1].thickness == 2.0 and ss.rows[1].usaxs is False


# ---------------------------------------------------------------------------
# Beamline Survey (P1, P2, P4, P7) against a fake pyepics; no EPICS traffic
# ---------------------------------------------------------------------------



@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


class FakePV:
    def __init__(self, ep, name):
        self.ep, self.name = ep, name

    @property
    def connected(self):
        return self.ep.values.get(self.name) is not None

    def get(self, **kw):
        return self.ep.values.get(self.name)


class FakeEpics:
    """caget / caput / PV with a value table; records every put."""

    def __init__(self, values):
        self.values = dict(values)
        self.puts = []
        self.raise_on_get = False

    def caget(self, name, **kw):
        if self.raise_on_get:
            raise RuntimeError("CA error")
        return self.values.get(name)

    def caput(self, name, value, **kw):
        self.puts.append((name, value))
        return 1

    def PV(self, name, **kw):
        return FakePV(self, name)


IDLE = {
    sps.PV_DATA_COLLECTING: 0,
    sps.PV_SX_RBV: 120.0,
    sps.PV_SY_RBV: 50.0,
}


@pytest.fixture
def fake_epics(monkeypatch):
    def make(values=IDLE):
        ep = FakeEpics(values)
        monkeypatch.setattr(sps, "epics", ep, raising=False)
        monkeypatch.setattr(sps, "EPICS_AVAILABLE", True)
        return ep
    return make


@pytest.fixture
def warnings_shown(monkeypatch):
    shown = []
    monkeypatch.setattr(QMessageBox, "warning",
                        staticmethod(lambda *a, **k: shown.append(a[1:3])))
    return shown


def _dialog(rows):
    return sps.BeamlineSurveyDialog(SampleSet(name="T", rows=rows))


def test_jog_is_relative_to_readback_not_table(app, fake_epics, warnings_shown):
    ep = fake_epics()
    dlg = _dialog([SampleRow(name="A", sx=20.0, sy=5.0)])
    dlg._jog("SX", +1.0)
    dlg._jog("SY", -0.5)
    assert ep.puts == [(sps.PV_SX_VAL, 121.0), (sps.PV_SY_VAL, 49.5)]
    assert dlg._sx_tar.value() == 121.0


def test_jog_refused_when_readback_unreadable(app, fake_epics, warnings_shown):
    ep = fake_epics({sps.PV_DATA_COLLECTING: 0})
    dlg = _dialog([SampleRow(name="A", sx=20.0, sy=5.0)])
    dlg._jog("SX", +1.0)
    assert ep.puts == []
    assert "cannot read SX readback" in dlg._status_lbl.text()


def test_poll_enables_jog_and_seeds_targets_from_readback(app, fake_epics):
    ep = fake_epics({sps.PV_DATA_COLLECTING: 0, sps.PV_SX_RBV: 120.0})
    dlg = _dialog([SampleRow(name="A", sx=20.0, sy=5.0)])
    assert not any(b.isEnabled() for b in dlg._jog_buttons["SX"])     # before any readback
    dlg._connect_monitors()
    dlg._poll_epics()
    assert all(b.isEnabled() for b in dlg._jog_buttons["SX"])
    assert not any(b.isEnabled() for b in dlg._jog_buttons["SY"])     # SY unreadable
    assert dlg._sx_tar.value() == 120.0
    dlg._on_row_changed()                     # changing rows does not touch the target
    assert dlg._sx_tar.value() == 120.0
    assert ep.puts == []


@pytest.mark.parametrize("busy_values, raise_on_get", [
    ({sps.PV_SX_RBV: 120.0, sps.PV_SY_RBV: 50.0}, False),           # busy PV unreadable
    ({**IDLE, sps.PV_DATA_COLLECTING: 1}, False),                    # collecting
    (IDLE, True),                                                    # CA exception
])
def test_nothing_moves_unless_idle_is_verified(app, fake_epics, warnings_shown,
                                               busy_values, raise_on_get):
    ep = fake_epics(busy_values)
    ep.raise_on_get = raise_on_get
    dlg = _dialog([SampleRow(name="A", sx=20.0, sy=5.0)])
    dlg._drive_to_table()
    dlg._go_to_zero()
    dlg._set_slits("large")
    dlg._jog("SX", 1.0)
    assert ep.puts == []
    assert warnings_shown


def test_stop_is_never_gated(app, fake_epics, warnings_shown):
    ep = fake_epics({**IDLE, sps.PV_DATA_COLLECTING: 1})
    dlg = _dialog([SampleRow(name="A")])
    dlg._stop_motors()
    assert ep.puts == [(sps.PV_ALL_STOP, 1)]


def test_drive_refuses_row_without_position(app, fake_epics, warnings_shown):
    ep = fake_epics()
    dlg = _dialog([SampleRow(name="NoPos"), SampleRow(name="B", sx=7.0, sy=8.0)])
    dlg._drive_to_table()
    assert ep.puts == []
    dlg._row_spin.setValue(2)                 # 1-based, like the table header
    dlg._drive_to_table()
    assert ep.puts == [(sps.PV_SX_VAL, 7.0), (sps.PV_SY_VAL, 8.0)]


@pytest.mark.parametrize("mode, src", [
    ("usaxs", (sps.PV_USAXS_HSLIT, sps.PV_USAXS_VSLIT, sps.PV_USAXS_HGSLIT, sps.PV_USAXS_VGSLIT)),
    ("saxswaxs", (sps.PV_SAXS_HSLIT, sps.PV_SAXS_VSLIT, sps.PV_SAXS_HGSLIT, sps.PV_SAXS_VGSLIT)),
])
def test_slit_presets_also_set_guard_slits(app, fake_epics, warnings_shown, mode, src):
    h, v, hg, vg = 0.8, 0.4, 1.1, 0.6
    ep = fake_epics({**IDLE, **dict(zip(src, (h, v, hg, vg), strict=True))})
    dlg = _dialog([SampleRow(name="A")])
    dlg._set_slits(mode)
    assert ep.puts == [(sps.PV_C1M8, h), (sps.PV_GSLIT1H, hg),
                       (sps.PV_C1M7, v), (sps.PV_GSLIT1V, vg)]


def test_slit_preset_writes_nothing_if_a_setpoint_is_unreadable(app, fake_epics, warnings_shown):
    ep = fake_epics({**IDLE, sps.PV_USAXS_HSLIT: 0.8, sps.PV_USAXS_VSLIT: 0.4,
                     sps.PV_USAXS_HGSLIT: 1.1})            # vgslit missing
    dlg = _dialog([SampleRow(name="A")])
    dlg._set_slits("usaxs")
    assert ep.puts == []
    assert sps.PV_USAXS_VGSLIT in dlg._status_lbl.text()


@pytest.fixture
def window(app):
    win = sps.SamplePlateSetupWindow()
    yield win
    win._unsaved = False
    win._hdf5_dirty = False
    if win._survey_dlg is not None:
        win._survey_dlg.hide()
    win.close()


def test_survey_position_goes_into_table_and_survives_edits(window, fake_epics, warnings_shown):
    fake_epics({**IDLE, sps.PV_SX_RBV: 55.5, sps.PV_SY_RBV: 66.25})
    window._on_beamline_survey()
    dlg = window._survey_dlg
    dlg._row_spin.setValue(2)                 # table row 2 = index 1
    dlg._save_position()
    assert window._table.item(1, sps.COL_SX).text() == "55.500"
    assert window._table.item(1, sps.COL_SY).text() == "66.250"
    # Typing the next sample's name must not undo the surveyed position.
    window._table.item(1, sps.COL_NAME).setText("Sample2")
    window._usaxs_time_spin.setValue(120)
    row = window._current_set.rows[1]
    assert (row.name, row.sx, row.sy) == ("Sample2", 55.5, 66.25)
    assert dlg._sample_lbl.text() == "Sample2"


# ---------------------------------------------------------------------------
# Main window: loading (P5), "... all" flags (P6), paste (P8)
# ---------------------------------------------------------------------------



def _row_checks(win, col):
    return [win._table.cellWidget(r, col).isChecked() for r in range(win._table.rowCount())]


@pytest.mark.parametrize("slot", ["_on_open_hdf5", "_on_load_settings"])
def test_loading_a_file_keeps_its_current_set(window, tmp_path, monkeypatch, slot):
    path = str(tmp_path / "one.h5")
    one = SampleSet(name="Loaded", rows=[SampleRow(name="Only", sx=3.0, sy=4.0, usaxs=False)],
                    usaxs_all=False)
    sps.save_state_to_hdf5(path, {"Loaded": one}, current_set=one)
    monkeypatch.setattr(QFileDialog, "getOpenFileName", staticmethod(lambda *a, **k: (path, "")))
    getattr(window, slot)()
    cur = window._current_set
    assert cur.name == "Loaded"
    assert [(r.name, r.sx, r.sy, r.usaxs) for r in cur.rows] == [("Only", 3.0, 4.0, False)]
    assert cur.usaxs_all is False and not window._usaxs_all.isChecked()
    assert window._table.rowCount() == 1
    assert not window._table.isColumnHidden(sps.COL_USAXS)


def test_all_toggle_touches_only_its_own_column(window):
    window._usaxs_all.setChecked(False)          # all USAXS row boxes cleared, column shown
    assert not any(_row_checks(window, sps.COL_USAXS))
    for r in (0, 1):
        window._table.cellWidget(r, sps.COL_USAXS).setChecked(True)
    window._saxs_all.setChecked(False)
    usaxs = _row_checks(window, sps.COL_USAXS)
    assert usaxs[:2] == [True, True] and not any(usaxs[2:])
    assert not any(_row_checks(window, sps.COL_SAXS))
    assert all(_row_checks(window, sps.COL_WAXS))


def test_new_set_takes_flags_from_checkboxes(window):
    window._saxs_all.setChecked(False)
    window._load_template("9x9 Acrylic/magnetic plate")      # "Create New Set"
    assert window._current_set.saxs_all is False
    for r, name in enumerate(("S1", "S2", "S3")):
        window._table.item(r, sps.COL_NAME).setText(name)
    window._table.cellWidget(1, sps.COL_SAXS).setChecked(True)
    sets = window._collect_sets_for_export()
    text = sps.generate_command_file(sets, export_order="USAXS-SAXS-WAXS")
    saxs = [ln for ln in text.splitlines() if "saxsExp" in ln and '"' in ln and "#" not in ln]
    assert len(saxs) == 1 and '"S2"' in saxs[0]
    assert sum('USAXSscan' in ln and "#" not in ln for ln in text.splitlines()) == 3


def test_paste_with_trailing_newline_keeps_next_row(window, monkeypatch):
    window._table.item(2, sps.COL_NAME).setText("Keep")
    QApplication.clipboard().setText("A\t1\t2\r\nB\t3\t4\r\n")
    window._table.selectRow(0)
    window._table.paste_selection()
    names = [window._table.item(r, sps.COL_NAME).text() for r in range(3)]
    assert names == ["A", "B", "Keep"]
    assert (window._current_set.rows[1].sx, window._current_set.rows[1].sy) == (3.0, 4.0)


# ---------------------------------------------------------------------------
# P9: smaller items
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("bad", ["", "  ", "a/b"])
def test_bad_set_name_raises_before_touching_existing_file(tmp_path, bad):
    path = str(tmp_path / "keep.h5")
    good = _set([SampleRow(name="A", sx=1.0, sy=2.0)])
    sps.save_state_to_hdf5(path, {"Good": good}, current_set=good)
    with pytest.raises(ValueError):
        sps.save_state_to_hdf5(path, {bad: good}, current_set=good)
    assert list(sps.load_state_from_hdf5(path)["saved_sets"]) == ["Good"]
    assert os.listdir(tmp_path) == ["keep.h5"]            # no temp file left behind


def test_default_thickness_applies_to_empty_or_zero_thickness():
    ss = _set([SampleRow(name="Zero", sx=1.0, sy=1.0, thickness=0.0),
               SampleRow(name="Given", sx=2.0, sy=2.0, thickness=0.5)])
    text = sps.generate_command_file([ss], default_thickness=2.5)
    assert '1.000      1.000      2.500      "Zero"' in text
    assert '2.000      2.000      0.500      "Given"' in text


def test_experiment_name_and_hook_suffix_are_sanitized():
    ss = SampleSet(name='My "plate" 1', rows=[SampleRow(name="A", sx=1.0, sy=1.0)])
    text = sps.generate_command_file([ss], hook_offsets=[(1.0, 0.0, ' L"x', True)])
    assert 'CURRENT_EXPERIMENT_NAME "My__plate__1"' in text
    assert '"A_L_x"' in text and 'L"x' not in text


def test_blank_check_pools_all_exported_sets():
    samples = _set([SampleRow(name=f"S{i}", sx=1.0, sy=1.0) for i in range(20)])
    blanks = _set([SampleRow(name="Blank1", sx=1.0, sy=1.0),
                   SampleRow(name="Blank2", sx=1.0, sy=1.0)])
    assert sps.check_for_blanks(samples)
    assert sps.check_for_blanks([samples, blanks]) == ""
    # a "blank" without position is not exported and does not count
    assert sps.check_for_blanks([samples, _set([SampleRow(name="Blank")] * 2)])


def test_blank_thickness_cell_uses_default_spin(window):
    window._default_thick.setValue(2.0)
    window._table.item(0, sps.COL_NAME).setText("S1")
    window._table.item(0, sps.COL_THICK).setText("")
    window._table.selectRow(0)
    window._table.insert_row_below()
    assert window._table.item(1, sps.COL_THICK).text() == "2.000"
    text = window._command_text(window._collect_sets_for_export())
    assert '2.000      "S1"' in text


def test_save_set_keeps_timing_and_hook_in_file(window, tmp_path):
    path = str(tmp_path / "state.h5")
    window._hdf5_path = path
    window._usaxs_time_spin.setValue(123)
    window._on_save_set()
    state = sps.load_state_from_hdf5(path)
    assert state["timing"]["usaxs_time"] == 123
    assert state["hook"] is not None and len(state["hook"]["rows"]) == 4


def test_plate_click_without_selection_changes_nothing(window):
    window._table.clearSelection()
    before = [(r.sx, r.sy) for r in window._table.get_sample_set()]
    window._on_plate_clicked(33.0, 44.0)
    assert [(r.sx, r.sy) for r in window._table.get_sample_set()] == before
    window._table.selectRow(3)
    window._on_plate_clicked(33.0, 44.0)
    r3 = window._table.get_sample_set()[3]
    assert (r3.sx, r3.sy) == (33.0, 44.0)


def test_unreadable_file_shows_dialog_not_traceback(window, tmp_path, monkeypatch):
    path = str(tmp_path / "junk.h5")
    with open(path, "w") as f:
        f.write("not hdf5")
    shown = []
    monkeypatch.setattr(QMessageBox, "critical", staticmethod(lambda *a, **k: shown.append(a[1])))
    monkeypatch.setattr(QFileDialog, "getOpenFileName", staticmethod(lambda *a, **k: (path, "")))
    name_before = window._current_set.name
    window._on_open_hdf5()
    assert shown == ["Load failed"]
    assert window._current_set.name == name_before and window._hdf5_path is None

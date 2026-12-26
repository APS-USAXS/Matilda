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

"""Channel Access value coercion in `matilda.instrument.epics_io`.

Ported with the module from aievaluator (``tests/test_epics_io.py``).

None of these tests need pyepics or a live IOC: `coerce_ca_value` is pure,
and `EpicsIO.read` is exercised against a `_FakePv` that mimics the handful
of pyepics `PV` attributes it touches.

The bug these pin down: a bare `pv.get()` put raw pyepics values into the
reading, so a CHAR waveform (how EPICS stores any string over 40 characters)
came back as an array of integers, and any array-valued PV failed the whole
MCP tool call with "Unable to serialize unknown type: <class
'numpy.ndarray'>".
"""

from __future__ import annotations

import json
import math

import numpy as np
import pytest

from matilda.instrument.epics_io import EpicsIO, coerce_ca_value

USER_DIR = "/share1/USAXS_data/2026-09/09_12_Randy"


class _FakePv:
    """The pyepics `PV` surface that `EpicsIO.read` actually touches."""

    def __init__(self, value, field_type="time_double", *, connect=True):
        self._value = value
        self.type = field_type
        self._connect = connect
        self.units = "mA"
        self.severity = 0
        self.status = 0
        self.timestamp = 1234.5
        self.disconnected = False

    def wait_for_connection(self, timeout=None):
        return self._connect

    def get(self, timeout=None):
        return self._value

    def disconnect(self):
        self.disconnected = True


def _read(monkeypatch, pv):
    io = EpicsIO(timeout=1.0)
    monkeypatch.setattr(io, "_get_pv", lambda name: pv)
    return io.read("usxLAX:test")


# --- CHAR waveforms: the reported bug ------------------------------------


def test_char_waveform_decodes_to_string():
    raw = np.array([ord(c) for c in USER_DIR] + [0], dtype=np.uint8)
    assert coerce_ca_value(raw, "time_char") == USER_DIR


def test_char_waveform_stops_at_the_first_nul():
    """EPICS pads the waveform out to NELM; only the prefix is the string."""
    raw = np.array([72, 105, 0, 99, 114, 117, 100], dtype=np.uint8)
    assert coerce_ca_value(raw, "time_char") == "Hi"


def test_char_waveform_handles_signed_bytes():
    """CHAR is signed in EPICS, so a high byte can arrive as a negative int."""
    assert coerce_ca_value(np.array([-61, -87, 0], dtype=np.int8), "ctrl_char") == "é"


def test_integer_array_is_not_guessed_to_be_text():
    """Only an explicit CHAR field type decodes; a short int array stays one."""
    assert coerce_ca_value(np.array([72, 105], dtype=np.int32)) == [72, 105]


def test_char_scalar_stays_numeric():
    """A count-1 CHAR channel is a number, not a one-character string."""
    assert coerce_ca_value(np.uint8(65), "time_char") == 65


def test_bytes_decode_to_string():
    assert coerce_ca_value(b"open\x00\x00") == "open"


# --- numpy scalars and arrays: the serialization failure ------------------


@pytest.mark.parametrize(
    "raw, expected",
    [
        (np.float64(102.3), 102.3),
        (np.int32(3), 3),
        (np.bool_(True), True),
        (np.array(7.5), 7.5),  # 0-d array
    ],
)
def test_numpy_scalars_become_python_scalars(raw, expected):
    coerced = coerce_ca_value(raw)
    assert coerced == expected
    assert type(coerced) is type(expected)


def test_numpy_array_becomes_a_list_in_full():
    """No truncation: this reading shape has no `count`/`truncated` fields to
    declare one with, so clipping would be silently lossy."""
    raw = np.arange(8000, dtype=np.float64)
    coerced = coerce_ca_value(raw)
    assert isinstance(coerced, list)
    assert len(coerced) == 8000
    assert coerced[:3] == [0.0, 1.0, 2.0]


def test_plain_python_values_pass_through():
    assert coerce_ca_value("Passive") == "Passive"
    assert coerce_ca_value(1) == 1
    assert coerce_ca_value(None) is None


# --- non-finite floats ----------------------------------------------------


@pytest.mark.parametrize("raw", [float("nan"), float("inf"), float("-inf"), np.float64("nan")])
def test_non_finite_floats_become_none(raw):
    """`json.dumps` emits bare NaN/Infinity, which strict parsers reject --
    one undefined reading would make a whole response unparseable."""
    assert coerce_ca_value(raw) is None


def test_non_finite_elements_inside_an_array_become_none():
    coerced = coerce_ca_value(np.array([1.0, np.nan, np.inf]))
    assert coerced == [1.0, None, None]


# --- end to end through EpicsIO.read --------------------------------------


def test_read_decodes_a_char_waveform(monkeypatch):
    raw = np.array([ord(c) for c in USER_DIR] + [0], dtype=np.uint8)
    reading = _read(monkeypatch, _FakePv(raw, "time_char"))
    assert reading["value"] == USER_DIR
    assert reading["connected"] is True
    assert reading["error"] is None


def test_read_result_is_json_serializable(monkeypatch):
    reading = _read(monkeypatch, _FakePv(np.arange(5, dtype=np.float64)))
    assert json.loads(json.dumps(reading))["value"] == [0.0, 1.0, 2.0, 3.0, 4.0]


def test_read_of_a_connected_pv_that_returns_nothing_is_an_error(monkeypatch):
    """Connected but no value is not a reading of None -- say which it is."""
    reading = _read(monkeypatch, _FakePv(None))
    assert reading["connected"] is True
    assert reading["value"] is None
    assert "returned no value" in reading["error"]


def test_read_survives_a_pv_whose_type_cannot_be_read(monkeypatch):
    """Missing metadata degrades the CHAR decode, it does not fail the read."""

    class _NoType(_FakePv):
        @property
        def type(self):
            raise RuntimeError("channel is sick")

        @type.setter
        def type(self, _value):
            pass  # the base __init__ assigns it; the getter is the point

    reading = _read(monkeypatch, _NoType(np.float64(1.5)))
    assert reading["value"] == 1.5
    assert reading["error"] is None


def test_read_keeps_the_reading_shape_unchanged(monkeypatch):
    """epics-mcp pins its own PvReading as a superset of this one."""
    reading = _read(monkeypatch, _FakePv(np.float64(102.3)))
    assert set(reading) == {
        "pv", "value", "units", "connected", "timestamp", "severity", "status", "error",
    }
    assert reading["value"] == 102.3


def test_enum_value_stays_the_numeric_index(monkeypatch):
    """The flux rule decodes the SR570 gain by this integer."""
    reading = _read(monkeypatch, _FakePv(np.int32(1), "time_enum"))
    assert reading["value"] == 1


def test_nan_reading_reaches_a_check_as_none(monkeypatch):
    """Every check treats `value is None` as unusable; NaN previously slipped
    through numeric comparisons as a silently false result."""
    reading = _read(monkeypatch, _FakePv(np.float64("nan")))
    assert reading["value"] is None
    assert not math.isnan(reading["value"] or 0.0)


def test_missing_pyepics_gives_an_install_hint_not_an_exception(monkeypatch):
    """Without pyepics a read is an error reading naming the extra, never a crash."""
    import matilda.instrument.epics_io as eio

    def no_epics():
        raise RuntimeError(eio._EPICS_IMPORT_ERROR)

    monkeypatch.setattr(eio, "_get_epics", no_epics)
    reading = EpicsIO(timeout=0.1).read("XFD:srCurrent")
    assert reading["connected"] is False
    assert "matilda[epics]" in reading["error"]


def test_read_many_shares_one_deadline_for_unreachable_pvs(monkeypatch):
    """Unreachable IOCs cost one timeout in total, not one per PV.

    aievaluator waited for each PV in turn: the 28-PV fitness report without a
    Channel Access route took 140 s and outlived AIDA's 60 s tool timeout.
    """
    import time

    class _Unreachable(_FakePv):
        def wait_for_connection(self, timeout=None):
            time.sleep(timeout)
            return False

    io = EpicsIO(timeout=0.2)
    monkeypatch.setattr(io, "_get_pv", lambda name: _Unreachable(None))
    start = time.monotonic()
    readings = io.read_many([f"TEST:pv{i}" for i in range(10)])
    elapsed = time.monotonic() - start
    assert elapsed < 0.8, f"took {elapsed:.2f}s; serial waits would take 2.0s"
    assert all(not r["connected"] for r in readings)
    assert all("within 0.2s" in r["error"] for r in readings)


def test_read_many_keeps_order_and_values(monkeypatch):
    values = {"A": np.float64(1.5), "B": np.int32(2)}
    io = EpicsIO(timeout=1.0)
    monkeypatch.setattr(io, "_get_pv", lambda name: _FakePv(values[name]))
    assert [r["value"] for r in io.read_many(["B", " A "])] == [2, 1.5]

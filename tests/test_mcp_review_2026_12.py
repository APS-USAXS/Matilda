"""reduce / MCP / instrument-check fixes from the December 2026 review (M1-M8)."""

import math
import os
import shutil

import numpy as np
import pytest

h5py = pytest.importorskip("h5py")


# -------------------------------------------------------------------- M1
def _h5(path, value):
    with h5py.File(path, "w") as f:
        f["x"] = value


def test_m1_copy_reused_only_for_same_original(tmp_path):
    from matilda.rereduce import COPY_SOURCE_ATTR, _copy_checked, _Fail
    a, b, out = tmp_path / "a", tmp_path / "b", tmp_path / "out"
    for d in (a, b, out):
        d.mkdir()
    _h5(a / "Blank_0060.h5", 1)
    _h5(b / "Blank_0060.h5", 2)

    target = _copy_checked(str(a / "Blank_0060.h5"), str(out))
    with h5py.File(target, "r") as f:
        assert f.attrs[COPY_SOURCE_ATTR] == str(a / "Blank_0060.h5")
        assert f["x"][()] == 1
    assert _copy_checked(str(a / "Blank_0060.h5"), str(out)) == target     # reused
    with pytest.raises(_Fail) as exc:
        _copy_checked(str(b / "Blank_0060.h5"), str(out))
    assert exc.value.code == "NAME_CLASH"
    with pytest.raises(_Fail):                                             # sample copies too
        _copy_checked(str(b / "Blank_0060.h5"), str(out), reuse=False)


def test_m1_legacy_copy_without_source_is_replaced(tmp_path):
    from matilda.rereduce import _copy_checked
    src, out = tmp_path / "src", tmp_path / "out"
    src.mkdir()
    out.mkdir()
    _h5(src / "Blank_0001.h5", 7)
    _h5(out / "Blank_0001.h5", 99)            # 0.4.0 copy: no source attribute
    _copy_checked(str(src / "Blank_0001.h5"), str(out))
    with h5py.File(out / "Blank_0001.h5", "r") as f:
        assert f["x"][()] == 7


def test_m1_rereduce_refuses_other_blank_of_same_name(testdata_dir, tmp_path):
    from matilda.rereduce import rereduce_file
    src = os.path.join(testdata_dir, "TestSet/FLyscans")
    if not os.path.isfile(os.path.join(src, "PU_25C_orig_0061.h5")):
        pytest.skip("fixture missing")
    day1, day2 = tmp_path / "d1_usaxs", tmp_path / "d2_usaxs"
    day1.mkdir()
    day2.mkdir()
    for name in ("PU_25C_orig_0061.h5", "HeaterBlank_0060.h5"):
        shutil.copy2(os.path.join(src, name), day1 / name)
    shutil.copy2(os.path.join(src, "HeaterBlank_0059.h5"), day2 / "HeaterBlank_0060.h5")
    first = rereduce_file(str(day1 / "PU_25C_orig_0061.h5"), "test", check_busy=False)
    assert first.error is None, first.error
    assert first.provenance.get("blank_source_file") == str(day1 / "HeaterBlank_0060.h5")
    second = rereduce_file(str(day1 / "PU_25C_orig_0061.h5"), "test", check_busy=False,
                           blank=str(day2 / "HeaterBlank_0060.h5"))
    assert second.error and second.error["code"] == "NAME_CLASH"


@pytest.mark.parametrize("tag", ["..", "../x", "a/b", "."])
def test_m8_output_folder_rejects_path_tags(tmp_path, tag):
    from matilda.rereduce import output_folder
    with pytest.raises(ValueError):
        output_folder(str(tmp_path / "x_usaxs"), tag)


# -------------------------------------------------------------------- M2
@pytest.mark.parametrize("technique,params", [
    ("Flyscan", {"npts": None}),
    ("Flyscan", {"npts": 3}),
    ("Flyscan", {"npts": 0}),
    ("Flyscan", {"transmission_override": 0.0}),
    ("Flyscan", {"transmission_override": 5.0}),
    ("Flyscan", {"use_mu": True}),
    ("SAXS", {"per_gram": True}),
    ("Flyscan", {"desmear_iter": 0}),
    ("Flyscan", {"qmin_override": float("nan")}),
])
def test_m2_rejected(technique, params):
    from matilda.reduce import check_parameters
    with pytest.raises(ValueError):
        check_parameters(technique, params)


@pytest.mark.parametrize("technique,params", [
    ("SAXS", {"npts": None}),
    ("Flyscan", {"npts": 500, "transmission_override": 1.0}),
    ("Flyscan", {"use_mu": True, "mu": 2.5}),
    ("WAXS", {"per_gram": True, "density": 1.1}),
    ("Flyscan", {"thickness": -1.0}),        # repaired to 1 mm in the converter (R4)
])
def test_m2_accepted(technique, params):
    from matilda.reduce import check_parameters
    check_parameters(technique, params)


def test_m2_describe_reports_range():
    from matilda.reduce import REDUCTION_PARAMETERS
    d = REDUCTION_PARAMETERS["npts"].describe("Flyscan")
    assert d["minimum"] == 200 and d["maximum"] == 8000 and d["nullable"] is False
    assert REDUCTION_PARAMETERS["npts"].describe("SAXS")["nullable"] is True
    assert REDUCTION_PARAMETERS["mu"].describe()["exclusive_minimum"] == 0.0


# -------------------------------------------------------------------- M3
def _power_law():
    q = np.logspace(-3, -1, 50)
    i = q ** -3.0
    return q, i, 0.01 * i


def test_m3_negative_points_of_b_are_reported():
    from matilda.compare import compare_curves
    q, i, e = _power_law()
    ib = i.copy()
    ib[10:40] = -1.0
    out = compare_curves(q, i, e, q, ib, e)
    assert out["identical"] is False
    assert out["n_skipped_nonpositive_b"] == 30
    assert out["n_compared"] == 20           # b never interpolated across its gap


def test_m3_identical_still_identical():
    from matilda.compare import compare_curves
    q, i, e = _power_law()
    out = compare_curves(q, i, e, q, i.copy(), e)
    assert out["identical"] is True and out["n_skipped_nonpositive"] == 0


def test_m3_no_sigma_gives_none():
    from matilda.compare import compare_curves
    q, i, _ = _power_law()
    nan = np.full_like(i, np.nan)
    out = compare_curves(q, i, nan, q, i * (1 + 1e-6), nan)
    assert out["fraction_beyond_2sigma"] is None


# -------------------------------------------------------------------- M4
def test_m4_flyscan_by_content_in_plain_folder(tmp_path):
    from matilda import technique_detector as td
    folder = tmp_path / "usaxs_rereduced" / "lake"
    folder.mkdir(parents=True)
    with h5py.File(folder / "S_0001.h5", "w") as f:
        f.create_group("entry/flyScan")
    td.clear_cache()
    assert td.detect_technique(str(folder), "S_0001.h5") == "Flyscan"


def test_m4_cache_follows_file_changes(tmp_path):
    from matilda import technique_detector as td
    folder = tmp_path / "x_usaxs"
    folder.mkdir()
    path = folder / "S_0002.h5"
    path.write_bytes(b"not yet hdf5")              # file still being written
    td.clear_cache()
    assert td.detect_technique(str(folder), "S_0002.h5") == "Flyscan"   # folder fallback
    with h5py.File(path, "w") as f:
        f.create_dataset("entry/data/a_stage_r", data=[1.0, 2.0])
    os.utime(path, (1e9, 1e9))                     # make sure mtime differs
    assert td.detect_technique(str(folder), "S_0002.h5") == "StepScan"


def test_m4_unknown_is_not_cached(tmp_path):
    from matilda import technique_detector as td
    td.clear_cache()
    (tmp_path / "f.h5").write_bytes(b"")
    assert td.detect_technique(str(tmp_path), "f.h5") == "Unknown"
    assert os.path.normpath(str(tmp_path / "f.h5")) not in td._CACHE


# -------------------------------------------------------------------- M5
def test_m5_stale_waxs_time_replaced_by_frame_time(testdata_dir):
    from matilda.scan_info import read_scan_info
    folder = os.path.join(testdata_dir, "TestSet/WAXS")
    if not os.path.isdir(folder):
        pytest.skip("fixture missing")
    info = read_scan_info(folder, "HeaterBlank_0059.hdf")
    assert info.time and info.time.startswith("2025-02-21")


def test_m8_scan_info_survives_group_instead_of_dataset(tmp_path):
    from matilda.scan_info import read_scan_info
    with h5py.File(tmp_path / "S_0001.hdf", "w") as f:
        f.create_group("entry/start_time")
        f.create_group("entry/sample/name")
    info = read_scan_info(str(tmp_path), "S_0001.hdf")
    assert info.time is None and info.sample_name is None


# -------------------------------------------------------------------- M7
def test_m7_invalid_alarm_and_nan_are_problems():
    from matilda.instrument.rules import Readings
    r = Readings({
        "a": {"pv": "A", "connected": True, "value": 1.0, "severity": 3},
        "b": {"pv": "B", "connected": True, "value": math.nan, "severity": 0},
        "c": {"pv": "C", "connected": True, "value": 1.0, "severity": 1},
    })
    assert "INVALID" in r.problem("a")
    assert "finite" in r.problem("b")
    assert r.problem("c") is None


# -------------------------------------------------------------------- M8
def test_m8_os_errors_become_structured_codes():
    from matilda.mcp._mcp_common import safe_tool

    @safe_tool()
    def is_dir():
        raise IsADirectoryError("x is a folder")

    @safe_tool()
    def denied():
        raise PermissionError("no")

    assert is_dir()["code"] == "NOT_A_FILE"
    assert denied()["code"] == "PERMISSION_DENIED"

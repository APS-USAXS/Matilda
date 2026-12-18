"""scan_info, blanks and compare: facts about scan files, blank candidates, reduction comparison."""

import shutil

import numpy as np
import pytest

from matilda import reduce as rd
from matilda.blanks import check_blank, find_blank_candidates
from matilda.compare import compare_curves, compare_reductions, provenance_differences
from matilda.scan_info import ScanInfo, read_scan_info
from tests.test_reduce import _usaxs_dir
from tests.test_smoke_reduction import FLY_BLANK, FLY_SAMPLE, _stage

FLY_OLDER_BLANK = ("TestSet/FLyscans", "HeaterBlank_0059.h5")
STEP_BLANK_24KEV = ("TestSet/StepScans", "AirBlank_300pts_0110.h5")
FX4_FLY_BLANK = ("FX4Set/flyscan", "Blank_0130.h5")


# --- scan_info ------------------------------------------------------------------------

@pytest.mark.parametrize("subdir, name, technique, chain, energy, has_sdd", [
    ("TestSet/FLyscans", "PU_25C_orig_0061.h5", "Flyscan", "scaler", 21.0, False),
    ("TestSet/StepScans", "AirBlank_300pts_0110.h5", "StepScan", "scaler", 24.0, False),
    ("TestSet/SAXS", "PU_25C_orig_0061.hdf", "SAXS", "scaler", 21.0, True),
    ("TestSet/WAXS", "PU_25C_orig_0061.hdf", "WAXS", "scaler", 21.0, True),  # ctime-format start
    ("FX4Set/flyscan", "Blank_0130.h5", "Flyscan", "FX4", 21.0, False),
])
def test_read_scan_info_layouts(testdata_dir, subdir, name, technique, chain, energy, has_sdd):
    info = read_scan_info(f"{testdata_dir}/{subdir}", name)
    assert info.technique == technique and info.counting_chain == chain
    assert info.energy_keV == pytest.approx(energy, abs=0.001)
    assert info.time is not None and info.timestamp is not None
    assert (info.detector_distance_mm is not None) == has_sdd
    assert info.scan_number == int(name.rsplit("_", 1)[1].split(".")[0])
    assert info.is_blank == ("blank" in name.lower())


def test_read_scan_info_old_reduction_is_stale(testdata_dir):
    info = read_scan_info(f"{testdata_dir}/FX4Set/waxs", "GC_SRM3600_0044.hdf")
    assert info.reduced and info.reduction_version == 0 and info.reduction_stale is True


def test_read_scan_info_survives_a_bad_file(tmp_path):
    (tmp_path / "junk_0001.h5").write_text("not hdf5")
    info = read_scan_info(str(tmp_path), "junk_0001.h5")
    assert info.scan_number == 1 and info.energy_keV is None and not info.reduced


# --- blanks -------------------------------------------------------------------------------

def test_find_blank_candidates(testdata_dir, tmp_path):
    usaxs = _usaxs_dir(tmp_path)
    sample, blank, older, step24, fx4 = _stage(testdata_dir, usaxs, FLY_SAMPLE, FLY_BLANK,
                                               FLY_OLDER_BLANK, STEP_BLANK_24KEV, FX4_FLY_BLANK)
    rd.reduce_file(str(usaxs), sample, blank=(str(usaxs), blank))
    result = find_blank_candidates(str(usaxs), sample)
    assert result["current_blank"] == blank and result["daemon_choice"] == blank
    by_name = {c["filename"]: c for c in result["candidates"]}
    assert [c["filename"] for c in result["candidates"]][:2] == [blank, older]   # nearest first
    assert by_name[blank]["daemon_choice"] and by_name[blank]["used_now"]
    assert by_name[blank]["minutes_from_sample"] < 0                             # measured before
    assert by_name[older]["compatible"] and not by_name[older]["warnings"]
    assert not by_name[step24]["compatible"]                     # step-scan blank for a fly scan
    assert "3000 eV" in by_name[step24]["warnings"][0]
    assert not by_name[fx4]["compatible"] and "counting chain" in by_name[fx4]["problems"][0]
    assert sample not in by_name


def test_check_blank_rules():
    base = dict(path="/d", technique="SAXS", energy_keV=21.0, counting_chain="scaler",
                detector_distance_mm=450.0)
    sample = ScanInfo(filename="s_0002.hdf", **base)
    assert check_blank(sample, ScanInfo(filename="b_0001.hdf", **base)) == ([], [])
    problems, _ = check_blank(sample, sample)
    assert problems == ["this is the sample itself"]
    problems, _ = check_blank(sample, ScanInfo(filename="b.hdf", **dict(base, technique="WAXS")))
    assert "cannot be the blank" in problems[0]
    _, warnings = check_blank(sample, ScanInfo(filename="b.hdf",
                                               **dict(base, detector_distance_mm=520.0)))
    assert "detector distance" in warnings[0]
    fly = ScanInfo(filename="f.h5", **dict(base, technique="Flyscan"))
    step = ScanInfo(filename="b.h5", **dict(base, technique="StepScan"))
    problems, _ = check_blank(fly, step)                          # converters cannot mix them
    assert "cannot be the blank for Flyscan" in problems[0]


# --- compare --------------------------------------------------------------------------------

def test_compare_two_blanks_shows_where_and_why(testdata_dir, tmp_path):
    a, b = _usaxs_dir(tmp_path, "a_usaxs"), _usaxs_dir(tmp_path, "b_usaxs")
    sa, ba = _stage(testdata_dir, a, FLY_SAMPLE, FLY_BLANK)
    sb, bb = _stage(testdata_dir, b, FLY_SAMPLE, FLY_OLDER_BLANK)
    rd.reduce_file(str(a), sa, blank=(str(a), ba))
    rd.reduce_file(str(b), sb, blank=(str(b), bb), client=rd.CLIENT_MCP, note="older blank")
    result = compare_reductions(str(a), sa, str(b), sb)
    assert not result["identical"] and result["n_compared"] > 400
    assert result["provenance_differences"]["blank_file"] == [ba, bb]
    assert result["provenance_differences"]["reduction_client"] == ["matilda-gui", "matilda-mcp"]
    assert "date" not in result["provenance_differences"]
    assert result["b"]["reduction_note"] == "older blank"
    decades = {round(np.log10(d["q_from"])): d["median_ratio"] for d in result["ratio_by_decade"]}
    assert abs(decades[-3] - 1) < 0.05            # low Q barely moves with the blank
    assert decades[-1] > 1.1                      # high Q does


def test_compare_a_file_with_itself_is_identical(testdata_dir, tmp_path):
    usaxs = _usaxs_dir(tmp_path)
    sample, blank = _stage(testdata_dir, usaxs, FLY_SAMPLE, FLY_BLANK)
    rd.reduce_file(str(usaxs), sample, blank=(str(usaxs), blank))
    copy = _usaxs_dir(tmp_path, "copy_usaxs")
    shutil.copy(usaxs / sample, copy / sample)
    result = compare_reductions(str(usaxs), sample, str(copy), sample)
    assert result["identical"] and result["median_ratio_b_over_a"] == 1.0
    assert result["fraction_beyond_2sigma"] == 0.0 and result["provenance_differences"] == {}


def test_compare_needs_reduced_data(testdata_dir, tmp_path):
    sample, = _stage(testdata_dir, tmp_path, FLY_SAMPLE)
    with pytest.raises(ValueError, match="no reduced"):
        compare_reductions(str(tmp_path), sample, str(tmp_path), sample)


def test_compare_curves_synthetic():
    q = np.logspace(-4, -1, 50)
    i = q ** -3
    result = compare_curves(q, i, i * 0.01, q, 2 * i, 2 * i * 0.01)
    assert result["median_ratio_b_over_a"] == 2.0 and result["fraction_beyond_2sigma"] == 1.0
    ia = i.copy()
    ia[:5] = -1.0                                  # over-subtracted points are skipped
    assert compare_curves(q, ia, i * 0.01, q, i, i * 0.01)["n_skipped_nonpositive"] == 5
    with pytest.raises(ValueError, match="common Q range"):
        compare_curves(q, i, i, q * 1e4, i, i)


def test_provenance_differences():
    assert provenance_differences({"a": 1.0, "date": "x", "b": "s"}, {"a": 1.0, "date": "y"}) == \
        {"b": ["s", None]}

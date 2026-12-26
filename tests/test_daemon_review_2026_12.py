"""Daemon and I/O fixes from the December 2026 review (D1-D12).

No Tiled, no conda, no display: the Tiled queries, reducers and external tools
are replaced by fakes.
"""

import os
import subprocess
import sys
import time

import pytest

pytest.importorskip("pyFAI")
pytest.importorskip("requests")
pytest.importorskip("h5py")

import matilda.matilda as M  # noqa: E402


# --------------------------------------------------------------- D1, D2, D7
class _Fakes:
    def __init__(self, monkeypatch, scans, blanks=(("p", "Blank_0001.h5"),)):
        self.scans = [list(s) for s in scans]
        self.blanks = [list(b) for b in blanks]
        self.processed = []
        self.fail = set()
        self.plotted = []
        self.analyzed = []
        monkeypatch.setattr(M, "FindLastScanData", lambda plan, n, days: self.scans[:n])
        monkeypatch.setattr(M, "FindLastBlankScan", lambda *a, **k: self.blanks)
        monkeypatch.setattr(M, "_has_nxcansas_entry", lambda path: False)
        monkeypatch.setattr(M, "NumberOfImagesInGraphs", 2)
        monkeypatch.setattr(M, "NumberOfScansToCheck", 10)
        monkeypatch.setattr(M, "_checkAndRunPyirenaAnalysis",
                            lambda keys, tracker: self.analyzed.append(list(keys)))

    def processor(self, work, blanks, outcomes):
        self.processed.append(list(work))
        for key in work:
            outcomes[key] = None if key[1] in self.fail else {"CalibratedData": {"Intensity": [1]}}

    def plot(self, results):
        self.plotted.append(len(results))


def _scans(n):
    """Newest first, as Tiled returns them."""
    return [("p", f"S_{i:04d}.h5") for i in range(n, 0, -1)]


def test_d1_all_unreduced_scans_in_window_are_reduced(monkeypatch):
    f = _Fakes(monkeypatch, _scans(5))
    state = M._PlanState("Flyscan")
    M._runPlanCycle(state, "Flyscan", f.processor, f.plot, analyzed={})
    assert len(f.processed[0]) == 5          # not only the 2 plotted ones
    assert f.plotted == [2]


def test_d1_startup_skips_older_scans_already_reduced(monkeypatch):
    f = _Fakes(monkeypatch, _scans(5))
    monkeypatch.setattr(M, "_has_nxcansas_entry", lambda path: True)
    state = M._PlanState("Flyscan")
    M._runPlanCycle(state, "Flyscan", f.processor, f.plot)
    assert f.processed[0] == [("p", "S_0005.h5"), ("p", "S_0004.h5")]


def test_d2_failed_scan_is_retried_then_given_up(monkeypatch):
    f = _Fakes(monkeypatch, _scans(3))
    f.fail = {"S_0001.h5"}
    state = M._PlanState("Flyscan")
    for _ in range(5):
        M._runPlanCycle(state, "Flyscan", f.processor, f.plot)
    # first run + 2 retries (3 attempts), then the unchanged list is quiet
    assert len(f.processed) == M._MAX_TOOL_ATTEMPTS
    assert all(("p", "S_0001.h5") in w for w in f.processed)


def test_d2_retry_succeeds(monkeypatch):
    f = _Fakes(monkeypatch, _scans(3))
    f.fail = {"S_0001.h5"}
    state = M._PlanState("Flyscan")
    M._runPlanCycle(state, "Flyscan", f.processor, f.plot)
    f.fail = set()
    M._runPlanCycle(state, "Flyscan", f.processor, f.plot)
    M._runPlanCycle(state, "Flyscan", f.processor, f.plot)
    assert len(f.processed) == 2


def test_d2_empty_blank_query_counts_as_incomplete(monkeypatch):
    f = _Fakes(monkeypatch, _scans(1), blanks=())

    def uncalibrated(work, blanks, outcomes):
        f.processed.append(list(work))
        for key in work:
            outcomes[key] = {"CalibratedData": {"Intensity": None}}

    state = M._PlanState("Flyscan")
    M._runPlanCycle(state, "Flyscan", uncalibrated, f.plot)
    M._runPlanCycle(state, "Flyscan", uncalibrated, f.plot)
    assert len(f.processed) == 2


def test_d7_plot_failure_does_not_skip_analysis(monkeypatch):
    f = _Fakes(monkeypatch, _scans(2))

    def bad_plot(results):
        raise RuntimeError("no web directory")

    M._runPlanCycle(M._PlanState("SAXS"), "SAXS", f.processor, bad_plot, analyzed={})
    assert f.analyzed and len(f.analyzed[0]) == 2


def test_d7_failed_plot_closes_its_figure():
    import matplotlib.pyplot as plt
    from matilda.plotData import plotUSAXSResults
    plt.close("all")
    with pytest.raises(Exception):
        plotUSAXSResults([{"broken": True}], "/nonexistent-dir", isFlyscan=True)
    assert plt.get_fignums() == []


# -------------------------------------------------------------------- D3
def test_d3_only_newest_calibrant_is_run(monkeypatch):
    ran = []
    monkeypatch.setattr(M, "_runPynikaCalibration",
                        lambda p, f, inst, tracker: ran.append(f))
    scans = [("p", "AgBehenateLaB6_0010.hdf"), ("p", "S_0009.hdf"),
             ("p", "agbehenatelab6_0008.hdf")]
    M._checkAndRunPynikaCalibration(scans, "SAXS", {})
    assert ran == ["AgBehenateLaB6_0010.hdf"]


def test_d3_calibrant_present_at_startup_not_rerun():
    tracker = {}
    scans = [("p", "S_0011.hdf"), ("p", "AgBehenateLaB6_0010.hdf")]
    M._seed_calibrant(scans, "SAXS", tracker)
    assert M._job_settled(tracker, ("p", "AgBehenateLaB6_0010.hdf"))


# -------------------------------------------------------------------- D5
@pytest.mark.parametrize("returned,code", [
    ("None", 1),
    ("{'results': {'unified_fit': None}}", 1),
    ("{'results': {'unified_fit': {'success': False}}}", 1),
    ("{'results': {}}", 1),
    ("{'results': {'unified_fit': {'success': True}}}", 0),
])
def test_d5_pyirena_snippet_exit_code(monkeypatch, tmp_path, returned, code):
    """Run the daemon's real snippet against a fake pyirena.batch."""
    pkg = tmp_path / "fake" / "pyirena"
    pkg.mkdir(parents=True)
    (pkg / "__init__.py").write_text("")
    (pkg / "batch.py").write_text(f"def fit_pyirena(*a, **k):\n    return {returned}\n")
    data = tmp_path / "S_0001.h5"
    data.write_text("")
    (tmp_path / M._PYIRENA_CONFIG_FILENAME).write_text("{}")
    captured = {}

    def fake_run(cmd, timeout=None):
        captured["snippet"] = cmd[-1]
        return 0, ""

    monkeypatch.setattr(M, "_run_tool", fake_run)
    M._runPyirenaAnalysis(str(tmp_path), "S_0001.h5", {})
    env = dict(os.environ, PYTHONPATH=str(tmp_path / "fake"))
    result = subprocess.run([sys.executable, "-c", captured["snippet"]], env=env)
    assert result.returncode == code


@pytest.mark.parametrize("returned,code", [
    ("None", 1), ("{'success': False}", 1), ("{'success': True}", 0)])
def test_d5_merge_snippet_exit_code(monkeypatch, tmp_path, returned, code):
    pkg = tmp_path / "fake" / "pyirena"
    pkg.mkdir(parents=True)
    (pkg / "__init__.py").write_text("")
    (pkg / "batch.py").write_text(f"def merge_data(*a, **k):\n    return {returned}\n")
    usaxs = tmp_path / "x_usaxs"
    usaxs.mkdir()
    captured = {}
    monkeypatch.setattr(M, "_run_tool",
                        lambda cmd, timeout=None: (captured.setdefault("s", cmd[-1]), (0, ""))[1])
    M._runMergeData(str(usaxs), "S_0001.h5", str(tmp_path), "S_0001.hdf", "cfg.json", {})
    env = dict(os.environ, PYTHONPATH=str(tmp_path / "fake"))
    assert subprocess.run([sys.executable, "-c", captured["s"]], env=env).returncode == code


# -------------------------------------------------------------------- D6
@pytest.mark.skipif(os.name != "posix", reason="process groups are POSIX")
def test_d6_timeout_kills_grandchild(tmp_path):
    pidfile = tmp_path / "pid"
    child = (
        "import subprocess, sys, time; "
        "p = subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(60)']); "
        f"open({str(pidfile)!r}, 'w').write(str(p.pid)); p.wait()"
    )
    with pytest.raises(subprocess.TimeoutExpired):
        M._run_tool([sys.executable, "-c", child], timeout=2)
    grandchild = int(pidfile.read_text())
    for _ in range(50):
        try:
            os.kill(grandchild, 0)
        except ProcessLookupError:
            break
        time.sleep(0.1)
    else:
        os.kill(grandchild, 9)
        pytest.fail("grandchild survived the timeout")


def test_d6_run_tool_returns_code_and_stderr():
    code, err = M._run_tool([sys.executable, "-c", "import sys; sys.stderr.write('x'); sys.exit(3)"])
    assert code == 3 and err == "x"


# -------------------------------------------------------------------- D8
def test_d8_config_problems_do_not_configure_root_logger(tmp_path):
    import logging
    from matilda import config
    path = tmp_path / "config.json"
    path.write_text('{"old_removed_key": 3, "images_in_graphs": 0, "tiled_timeout_s": 2.5}')
    handlers_before = list(logging.root.handlers)
    cfg = config.load_config(str(path))
    assert logging.root.handlers == handlers_before
    assert cfg["tiled_timeout_s"] == 2.5                 # floats accepted
    assert cfg["images_in_graphs"] == config.DEFAULTS["images_in_graphs"]   # 0 rejected
    assert len(config.CONFIG_PROBLEMS) == 2


# -------------------------------------------------------------------- D9
def test_d9_partner_without_middle_token(tmp_path):
    (tmp_path / "exp_usaxs").mkdir()
    saxs = tmp_path / "exp_saxs"
    saxs.mkdir()
    (saxs / "Water_0045.hdf").write_text("")
    (saxs / "Water_0045.jpg").write_text("")
    found = M._find_matching_partner(str(tmp_path / "exp_usaxs"), "Water_0045.h5", "_saxs")
    assert found == (str(saxs), "Water_0045.hdf")


def test_d9_partner_with_glob_characters(tmp_path):
    (tmp_path / "exp_usaxs").mkdir()
    saxs = tmp_path / "exp_saxs"
    saxs.mkdir()
    (saxs / "S[1]_hot_0045.hdf").write_text("")
    found = M._find_matching_partner(str(tmp_path / "exp_usaxs"), "S[1]_cold_0045.h5", "_saxs")
    assert found == (str(saxs), "S[1]_hot_0045.hdf")


# -------------------------------------------------------------------- D10
def test_d10_sigterm_sets_flag_then_forces():
    M._STOP.clear()
    try:
        M._request_stop(15, None)
        assert M._STOP.is_set()
        with pytest.raises(KeyboardInterrupt):
            M._check_stop()
        with pytest.raises(KeyboardInterrupt):
            M._request_stop(15, None)
    finally:
        M._STOP.clear()


# -------------------------------------------------------------- D4, D12
def test_d12_smr_entry_by_suffix():
    from matilda.hdf5code import _is_smr_entry
    assert _is_smr_entry("entry/Gel_SMR")
    assert _is_smr_entry("entry/Gel_SMR/")
    assert not _is_smr_entry("entry/Gel_SMR_test")


def _default_ok(f):
    default = f["entry"].attrs.get("default")
    if isinstance(default, bytes):
        default = default.decode()
    return default is None or str(default) in f["entry"]


def _saxs_copy(testdata_dir, tmp_path):
    import shutil
    for name in ("PU_25C_orig_0061.hdf", "HeaterBlank_0060.hdf"):
        src = os.path.join(testdata_dir, "TestSet/SAXS", name)
        if not os.path.isfile(src):
            pytest.skip("SAXS fixture missing")
        shutil.copy(src, tmp_path / name)


def test_d4_failed_save_leaves_no_valid_cache(testdata_dir, tmp_path, monkeypatch):
    import h5py
    from matilda import hdf5code
    from matilda.convertSWAXS import process2Ddata
    _saxs_copy(testdata_dir, tmp_path)

    def boom(*a, **k):
        raise OSError("disk full")

    monkeypatch.setattr(hdf5code, "_write_SASprocess", boom)
    with pytest.raises(OSError):
        process2Ddata(str(tmp_path), "PU_25C_orig_0061.hdf", blankPath=str(tmp_path),
                      blankFilename="HeaterBlank_0060.hdf", recalculateAllData=True)
    with h5py.File(tmp_path / "PU_25C_orig_0061.hdf", "r") as f:
        assert not hdf5code.clearAndCheckCachedReduction(f, "x", False, True)
        assert not hdf5code.clearAndCheckCachedReduction(f, "x", False, False)
        assert _default_ok(f)
    monkeypatch.undo()
    S = process2Ddata(str(tmp_path), "PU_25C_orig_0061.hdf", blankPath=str(tmp_path),
                      blankFilename="HeaterBlank_0060.hdf")
    assert S["CalibratedData"]["Intensity"] is not None


def test_d12_blank_save_sets_no_dangling_default(testdata_dir, tmp_path):
    import h5py
    from matilda.convertSWAXS import process2Ddata
    _saxs_copy(testdata_dir, tmp_path)
    process2Ddata(str(tmp_path), "HeaterBlank_0060.hdf", recalculateAllData=True)
    with h5py.File(tmp_path / "HeaterBlank_0060.hdf", "r") as f:
        assert _default_ok(f)

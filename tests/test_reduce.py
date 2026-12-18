"""matilda.reduce: parameter table, blank selection, reduce_file, provenance.

The parity tests matter most: reduce_file must give the same numbers as the
converters called directly (what the GUI worker did before the move), and
the who-and-why provenance must reach the file for every front end.
"""

import inspect
import logging

import numpy as np
import pytest

from matilda import reduce as rd
from tests.test_smoke_reduction import FLY_BLANK, FLY_SAMPLE, SAXS_BLANK, SAXS_SAMPLE, _stage

h5py = pytest.importorskip("h5py")


def _usaxs_dir(tmp_path, name="exp_usaxs"):
    """A folder named like the beamline's: technique detection falls back to the
    folder name for these older test files (no fly/step markers inside)."""
    folder = tmp_path / name
    folder.mkdir()
    return folder


def _sasnote(path, sample):
    """The sasnote of the desmeared NXcanSAS entry as {key: value}."""
    from matilda import hdf5code as hc
    with h5py.File(path) as f:
        entry = hc._nxcansas_entry_name(f, sample["RawData"]["sample"]["name"], path.name)
        note = f[f"entry/{entry}/sasprocess/sasnote"]
        return {k: (v[()].decode() if isinstance(v[()], bytes) else v[()]) for k, v in note.items()}


# --- parameter table ---------------------------------------------------------------

@pytest.mark.parametrize("technique, module, func", [
    ("Flyscan", "matilda.convertFlyscan", "processFlyscan"),
    ("StepScan", "matilda.convertUSAXS", "processStepscan"),
    ("SAXS", "matilda.convertSWAXS", "process2Ddata"),
    ("WAXS", "matilda.convertSWAXS", "process2Ddata"),
])
def test_table_matches_converter_signatures_and_defaults(technique, module, func):
    """Every keyword exists in the converter and every default equals its own."""
    import importlib
    params = inspect.signature(getattr(importlib.import_module(module), func)).parameters
    for keyword, value in rd.converter_kwargs(technique, {}).items():
        assert keyword in params, keyword
        assert params[keyword].default == value, keyword
    assert "provenance_extra" in params


def test_converter_kwargs_maps_names_and_ignores_gui_keys():
    gui = {"thickness": 1.2, "npts": 300, "blank_mode": "manual", "recalculateAllData": True,
           "az_min": -30.0}
    fly = rd.converter_kwargs("Flyscan", gui)
    assert fly["thickness_override"] == 1.2 and fly["num_points"] == 300
    assert "blank_mode" not in fly and "npts" not in fly
    step = rd.converter_kwargs("StepScan", gui)
    assert "num_points" not in step and "npts" not in step        # step scans do not rebin
    assert rd.converter_kwargs("SAXS", gui)["npts"] == 300
    assert rd.converter_kwargs("WAXS", {})["npts"] is None


def test_check_parameters_is_strict():
    assert rd.check_parameters("Flyscan", {"thickness": 1, "desmear_method": "lake"}) == \
        {"thickness": 1.0, "desmear_method": "lake"}
    for technique, params, message in [
        ("Flyscan", {"thicknes": 1.0}, "unknown"),
        ("StepScan", {"npts": 200}, "does not apply"),
        ("SAXS", {"qmin_override": 1e-4}, "does not apply"),
        ("Flyscan", {"desmear_method": "magic"}, "one of"),
        ("Flyscan", {"npts": 2.5}, "integer"),
        ("Flyscan", {"use_mu": 1}, "true or false"),
        ("Flyscan", {"minQMinFindRatio": None}, "null"),
        ("Pinhole", {}, "unknown technique"),
    ]:
        with pytest.raises(ValueError, match=message):
            rd.check_parameters(technique, params)


def test_parameters_for_and_describe():
    names = [p.name for p in rd.parameters_for("StepScan")]
    assert "desmear_method" in names and "npts" not in names
    npts = rd.REDUCTION_PARAMETERS["npts"]
    assert npts.describe("Flyscan")["default"] == 500 and npts.describe("SAXS")["default"] is None


def test_provenance_for_marks_agents():
    assert rd.provenance_for(rd.CLIENT_MCP, "user: wrong blank", {"source_file": "/a/b.h5"}) == {
        "reduction_client": "matilda-mcp", "agent_reduced": True,
        "reduction_note": "user: wrong blank", "source_file": "/a/b.h5"}
    assert rd.provenance_for(rd.CLIENT_GUI)["agent_reduced"] is False


# --- blank selection ------------------------------------------------------------------------

def test_resolve_blank(testdata_dir, tmp_path):
    usaxs = _usaxs_dir(tmp_path)
    sample, blank = _stage(testdata_dir, usaxs, FLY_SAMPLE, FLY_BLANK)
    folder = str(usaxs)
    files = [(folder, sample), (folder, blank)]
    # an assigned blank is used in both modes and is never "auto"
    assert rd.resolve_blank("Flyscan", folder, sample, mode=rd.BLANK_MODE_MANUAL,
                            assigned={"Flyscan": ("/x", "Blank_0001.h5")}) == \
        ("/x", "Blank_0001.h5", False)
    # a step-scan blank is not used for a fly scan (the converter cannot read it)
    assert rd.resolve_blank("Flyscan", folder, sample, mode=rd.BLANK_MODE_MANUAL,
                            assigned={"StepScan": ("/x", "AirBlank_0001.h5")}) == \
        (None, None, False)
    # manual without an assignment: no blank
    assert rd.resolve_blank("Flyscan", folder, sample, candidates=files,
                            mode=rd.BLANK_MODE_MANUAL) == (None, None, False)
    # auto: the daemon's nearest-preceding rule over the candidates
    assert rd.resolve_blank("Flyscan", folder, sample, candidates=files) == (folder, blank, True)
    # SAXS blanks are not used for USAXS
    assert rd.resolve_blank("Flyscan", folder, sample, candidates=[]) == (None, None, False)


# --- reduce_file ----------------------------------------------------------------------------

def test_reduce_file_matches_the_converter_and_records_who(testdata_dir, tmp_path):
    from matilda.convertFlyscan import processFlyscan
    a, b = _usaxs_dir(tmp_path, "a_usaxs"), _usaxs_dir(tmp_path, "b_usaxs")
    sa, ba = _stage(testdata_dir, a, FLY_SAMPLE, FLY_BLANK)
    sb, bb = _stage(testdata_dir, b, FLY_SAMPLE, FLY_BLANK)
    S = rd.reduce_file(str(a), sa, blank=(str(a), ba), client=rd.CLIENT_MCP,
                       note="test: re-reduce", extra_provenance={"source_file": "/orig/x.h5"})
    direct = processFlyscan(str(b), sb, blankPath=str(b), blankFilename=bb,
                            recalculateAllData=True)
    assert np.array_equal(S["CalibratedData"]["Intensity"], direct["CalibratedData"]["Intensity"])
    note = _sasnote(a / sa, S)
    assert note["reduction_client"] == "matilda-mcp"
    assert note["agent_reduced"] == 1
    assert note["reduction_note"] == "test: re-reduce"
    assert note["source_file"] == "/orig/x.h5"
    assert note["blank_file"] == ba
    assert "reduction_client" not in _sasnote(b / sb, direct)   # direct call: no extra keys


def test_reduce_file_parameters_reach_the_converter(testdata_dir, tmp_path):
    usaxs = _usaxs_dir(tmp_path)
    sample, blank = _stage(testdata_dir, usaxs, FLY_SAMPLE, FLY_BLANK)
    S = rd.reduce_file(str(usaxs), sample, blank=(str(usaxs), blank),
                       params={"thickness": 2.5, "desmear_method": "lake"})
    prov = S["provenance"]
    assert prov["thickness_used"] == pytest.approx(2.5)
    assert prov["desmear_method"] == "lake"
    assert prov["reduction_client"] == "matilda-gui" and prov["agent_reduced"] is False


def test_reduce_file_saxs(testdata_dir, tmp_path):
    pytest.importorskip("pyFAI")
    sample, blank = _stage(testdata_dir, tmp_path, SAXS_SAMPLE, SAXS_BLANK)
    S = rd.reduce_file(str(tmp_path), sample, blank=(str(tmp_path), blank),
                       client=rd.CLIENT_MCP, note="saxs test")
    assert S["provenance"]["technique"] == "SAXS"
    assert _sasnote(tmp_path / sample, S)["reduction_note"] == "saxs test"


def test_reduce_file_rejects_unknown_technique(tmp_path):
    with pytest.raises(ValueError, match="Cannot process"):
        rd.reduce_file(str(tmp_path), "x.h5", technique="Unknown")


def test_daemon_records_itself(testdata_dir, tmp_path):
    from matilda.matilda import processFlyscans
    sample, blank = _stage(testdata_dir, tmp_path, FLY_SAMPLE, FLY_BLANK)
    folder = str(tmp_path)
    results = processFlyscans([(folder, sample)], [(folder, blank)], recalculateAllData=True)
    assert len(results) == 1
    note = _sasnote(tmp_path / sample, results[0])
    assert note["reduction_client"] == "matilda-daemon" and note["agent_reduced"] == 0


def test_capture_warnings():
    with rd.capture_warnings() as lines:
        logging.getLogger("matilda.test").warning("blank is old")
        logging.getLogger("matilda.test").info("not captured")
    assert lines == ["WARNING: blank is old"]
    logging.getLogger("matilda.test").warning("after")
    assert len(lines) == 1

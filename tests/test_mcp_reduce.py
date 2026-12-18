"""Re-reduction through the MCP layer: matilda.rereduce (copy mode) and the tools on top.

The guarantee that matters most: originals are byte-identical afterwards.
"""

import asyncio
import hashlib
import os
import time

import pytest

from matilda import rereduce as rr
from matilda.mcp import tools
from tests.test_blanks_compare import FLY_OLDER_BLANK, FX4_FLY_BLANK, STEP_BLANK_24KEV
from tests.test_instrument import no_user_override  # noqa: F401 (autouse fixture)
from tests.test_reduce import _usaxs_dir
from tests.test_smoke_reduction import FLY_BLANK, FLY_SAMPLE, _stage


def _sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def _age(folder, *names, seconds=3600):
    """Make staged files look old, as finished scans are (the busy check skips fresh ones)."""
    old = time.time() - seconds
    for name in names:
        os.utime(os.path.join(folder, name), (old, old))


@pytest.fixture
def user(testdata_dir, tmp_path):
    """A user folder with one USAXS folder: sample, its blank, an older blank, two odd blanks."""
    user_dir = tmp_path / "user"
    user_dir.mkdir()
    usaxs = _usaxs_dir(user_dir)
    names = _stage(testdata_dir, usaxs, FLY_SAMPLE, FLY_BLANK, FLY_OLDER_BLANK,
                   STEP_BLANK_24KEV, FX4_FLY_BLANK)
    _age(usaxs, *names)
    sample, blank, older, step24, fx4 = names
    return {"dir": usaxs, "sample": usaxs / sample, "blank": usaxs / blank,
            "older": usaxs / older, "step24": usaxs / step24, "fx4": usaxs / fx4}


# --- matilda.rereduce -------------------------------------------------------------------

def test_copy_mode_leaves_the_original_untouched(user):
    from matilda.reduce import reduce_file
    reduce_file(str(user["dir"]), user["sample"].name, blank=(str(user["dir"]), user["blank"].name))
    _age(user["dir"], user["sample"].name, user["blank"].name)
    before = {p: _sha(user[p]) for p in ("sample", "blank", "older")}
    result = rr.rereduce_file(str(user["sample"]), "user: try the older blank",
                              blank=str(user["older"]), mcp_client="test-client 1.0")
    assert result.error is None and result.status == "calibrated"
    assert {p: _sha(user[p]) for p in before} == before            # originals byte-identical
    out = user["dir"].parent / "exp_usaxs_rereduced" / user["sample"].name
    assert result.output == str(out) and out.is_file()
    assert (out.parent / user["older"].name).is_file()             # blank copied alongside


def test_copy_records_agent_provenance(user):
    from matilda.reduce import reduce_file
    reduce_file(str(user["dir"]), user["sample"].name, blank=(str(user["dir"]), user["blank"].name))
    _age(user["dir"], user["sample"].name, user["blank"].name)
    result = rr.rereduce_file(str(user["sample"]), "user: older blank",
                              blank=str(user["older"]), mcp_client="aida 0.9")
    prov = result.provenance
    assert prov["reduction_client"] == "matilda-mcp" and prov["agent_reduced"] is True
    assert prov["reduction_note"] == "user: older blank"
    assert prov["source_file"] == str(user["sample"])
    assert prov["mcp_client"] == "aida 0.9"
    assert prov["previous_blank_file"] == user["blank"].name
    assert prov["blank_file"] == user["older"].name


def test_tag_subfolder_and_auto_blank(user):
    result = rr.rereduce_file(str(user["sample"]), "desmearing comparison", tag="lake",
                              params={"desmear_method": "lake"})
    assert result.error is None, result.error
    assert result.output.endswith(os.path.join("exp_usaxs_rereduced", "lake", user["sample"].name))
    assert result.technique == "Flyscan"                            # from the original folder
    assert result.blank == {"path": str(user["blank"]), "auto_selected": True}
    assert result.provenance["desmear_method"] == "lake"


def test_incompatible_blank_is_refused_before_copying(user):
    result = rr.rereduce_file(str(user["sample"]), "test", blank=str(user["fx4"]))
    assert result.error["code"] == "BLANK_INCOMPATIBLE" and result.output is None
    assert not (user["dir"].parent / "exp_usaxs_rereduced").exists()


def test_step_scan_blank_is_refused_for_a_fly_scan(user):
    """Found while writing these tests: the converters cannot read the other USAXS kind."""
    result = rr.rereduce_file(str(user["sample"]), "test", blank=str(user["step24"]))
    assert result.error["code"] == "BLANK_INCOMPATIBLE" and "StepScan" in result.error["error"]


def test_warnings_survive_a_failed_reduction(user, monkeypatch):
    import logging

    def broken(*args, **kwargs):
        logging.getLogger("matilda.test").warning("converter said something first")
        raise RuntimeError("converter broke")

    monkeypatch.setattr(rr, "reduce_file", broken)
    result = rr.rereduce_file(str(user["sample"]), "test", blank=str(user["blank"]))
    assert result.error["code"] == "REDUCTION_FAILED"
    assert result.warnings == ["WARNING: converter said something first"]


@pytest.mark.parametrize("kwargs, code", [
    ({"note": " "}, "NOTE_REQUIRED"),
    ({"note": "x", "params": {"npts": "many"}}, "BAD_ARGUMENT"),
])
def test_refusals(user, kwargs, code):
    assert rr.rereduce_file(str(user["sample"]), **kwargs).error["code"] == code


def test_busy_file_is_refused(user):
    os.utime(user["sample"])                                       # just written
    assert rr.rereduce_file(str(user["sample"]), "x").error["code"] == "FILE_BUSY"


# --- tools ------------------------------------------------------------------------------

def test_reduce_tool_batch_and_per_file_parameters(user):
    data = tools.reduce([str(user["sample"])], "thickness from the user",
                        blank_path=str(user["blank"]),
                        per_file_parameters={str(user["sample"]): {"thickness": 2.0}})
    assert data["n_calibrated"] == 1 and data["n_failed"] == 0 and not data["in_place"]
    assert data["results"][0]["provenance"]["thickness_used"] == pytest.approx(2.0)
    assert data["output_folders"] == [str(user["dir"].parent / "exp_usaxs_rereduced")]


def test_reduce_tool_limits(user, monkeypatch):
    from matilda.mcp._mcp_common import ToolError
    monkeypatch.setenv("MATILDA_MCP_MAX_FILES", "1")
    with pytest.raises(ToolError, match="limit is 1"):
        tools.reduce([str(user["sample"])] * 2, "x")
    with pytest.raises(ToolError) as exc:
        tools.reduce([str(user["sample"])], "x", in_place=True)
    assert exc.value.code == "IN_PLACE_DISABLED"
    with pytest.raises(ValueError, match="plain name"):
        tools.reduce([str(user["sample"])], "x", tag="../escape")


def test_in_place_when_staff_allow_it(user, monkeypatch):
    monkeypatch.setenv("MATILDA_MCP_ALLOW_IN_PLACE", "1")
    data = tools.reduce([str(user["sample"])], "staff: in place", blank_path=str(user["blank"]),
                        in_place=True)
    result = data["results"][0]
    assert result["output"] == str(user["sample"]) and data["in_place"]
    assert not (user["dir"].parent / "exp_usaxs_rereduced").exists()


def test_data_root_confines_reads_and_copies(user, monkeypatch):
    from matilda.mcp._mcp_common import PathSecurityError
    monkeypatch.setenv("MATILDA_DATA_ROOT", str(user["dir"]))      # the sibling copy is outside
    with pytest.raises(PathSecurityError):
        tools.reduce([str(user["sample"])], "x")
    monkeypatch.setenv("MATILDA_DATA_ROOT", str(user["dir"].parent))
    assert tools.reduce([str(user["sample"])], "x")["n_failed"] == 0
    with pytest.raises(PathSecurityError):
        tools.inspect_file(str(user["dir"].parent.parent / "elsewhere.h5"))


def test_discovery_and_review_tools(user):
    data = tools.reduce([str(user["sample"])], "for review", blank_path=str(user["older"]))
    copy = data["results"][0]["output"]
    listed = tools.list_files(str(user["dir"]))
    assert listed["n_files"] == 5 and listed["files"][0]["scan_number"] == 130
    inspected = tools.inspect_file(str(user["sample"]))
    assert inspected["technique"] == "Flyscan" and inspected["rereduced_copies"] == [copy]
    blanks = tools.find_blanks(str(user["sample"]))
    assert blanks["daemon_choice"] == user["blank"].name
    described = tools.describe_parameters("StepScan")
    assert "npts" not in [p["name"] for p in described["parameters"]]
    from matilda.reduce import reduce_file
    reduce_file(str(user["dir"]), user["sample"].name, blank=(str(user["dir"]), user["blank"].name))
    compared = tools.compare_reductions(str(user["sample"]), copy)
    assert compared["provenance_differences"]["blank_file"] == [user["blank"].name,
                                                               user["older"].name]


def test_reduce_through_fastmcp(user):
    pytest.importorskip("mcp.server.fastmcp")
    from matilda.mcp import server
    _content, data = asyncio.run(server.mcp.call_tool("matilda_reduce", {
        "paths": [str(user["sample"])], "note": "through the SDK",
        "blank_path": str(user["blank"])}))
    assert data["n_calibrated"] == 1
    _content, err = asyncio.run(server.mcp.call_tool("matilda_reduce", {
        "paths": [str(user["sample"])], "note": "x", "in_place": True}))
    assert err["code"] == "IN_PLACE_DISABLED"

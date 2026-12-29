"""MCP server (matilda.mcp): tool surface, tool logic, shared plumbing, drift guards.

Tool logic and ``_mcp_common`` are tested without the MCP SDK; tests that
build the FastMCP server skip where ``mcp`` is not installed (CI installs
only ``.[dev]``). No IOC, no Tiled: FakeIO and the recorded Tiled fixtures.
"""

import asyncio
import json
import re
from pathlib import Path

import pytest

from matilda.mcp import _mcp_common as common
from matilda.mcp import tools
from tests.test_instrument import GOOD, FakeIO, no_user_override  # noqa: F401 (autouse fixture)

REPO = Path(__file__).resolve().parents[1]
ALL_TOOLS = [name for group in tools.TOOL_GROUPS.values() for name in group]


@pytest.fixture
def fake_epics(monkeypatch):
    import matilda.instrument.epics_io as eio
    from matilda.instrument import load_definition
    state = {"values": dict(GOOD)}
    monkeypatch.setattr(eio, "EpicsIO",
                        lambda timeout=None: FakeIO(load_definition(), state["values"]))
    return state


@pytest.fixture
def fixture_tiled(monkeypatch):
    from matilda.tiled_client import TiledClient
    from tests.test_scan_data import CAT, FixtureSession
    client = TiledClient("http://tiled.test:8000", CAT, session=FixtureSession(),
                         min_interval_s=0.0)
    monkeypatch.setattr(TiledClient, "from_config", classmethod(lambda cls, cfg=None: client))
    return client


@pytest.fixture
def server():
    pytest.importorskip("mcp.server.fastmcp")
    from matilda.mcp import server
    return server


# --- surface ------------------------------------------------------------------------

def test_tool_groups_are_frozen():
    assert tools.TOOL_GROUPS == {
        "discovery": ("matilda_list_files", "matilda_inspect_file", "matilda_find_blanks"),
        "reduce": ("matilda_describe_parameters", "matilda_reduce"),
        "review": ("matilda_compare_reductions",),
        "instrument": ("matilda_instrument_status", "matilda_fitness_report"),
        "scans": ("matilda_list_scans",),
        "plan": ("matilda_list_reference_blanks", "matilda_simulate"),
    }


def test_server_registers_exactly_the_grouped_tools(server):
    names = [t.name for t in asyncio.run(server.mcp.list_tools())]
    assert names == ALL_TOOLS


def test_instructions_mention_every_tool(server):
    for name in ALL_TOOLS:
        assert name in server.INSTRUCTIONS, name


def test_skills_name_only_tools_that_exist():
    """Drift guard: a skill must not send the agent to a tool that is not there."""
    skills = sorted((REPO / "matilda" / "skills").glob("*.md"))
    assert len(skills) >= 3
    for skill in skills:
        named = set(re.findall(r"\bmatilda_[a-z_]+\b", skill.read_text(encoding="utf-8")))
        assert named <= set(ALL_TOOLS), f"{skill.name}: unknown {sorted(named - set(ALL_TOOLS))}"


# --- instrument tools ------------------------------------------------------------------

def test_instrument_status(fake_epics):
    data = tools.instrument_status("beam")
    assert data["status"] == "ok" and data["components"] == ["ring", "a_shutter", "e_shutter"]
    assert "readings" not in data
    assert "readings" in tools.instrument_status("beam", include_readings=True)
    json.dumps(data)


def test_fitness_report_lists_problems(fake_epics):
    fake_epics["values"]["guard_x_pos"] = 16.14
    data = tools.fitness_report()
    assert data["status"] == "problem"
    assert data["problems"] == ["guard_slits: X 16.14 mm is outside every known position"]
    assert data["report_markdown"].startswith("# USAXS Instrument Fitness Report")


def test_tools_through_fastmcp_serialise(server, fake_epics):
    """End to end through the SDK: schema from the signature, structured output."""
    content, structured = asyncio.run(
        server.mcp.call_tool("matilda_instrument_status", {"group": "flux"}))
    assert structured["status"] == "ok" and structured["components"] == ["flux"]


def test_bad_argument_becomes_an_error_dict(server, fake_epics):
    result = server.matilda_instrument_status(group="optics")
    assert result["code"] == "BAD_ARGUMENT" and "unknown group" in result["error"]


def test_definition_error_has_its_own_code(server, fake_epics, monkeypatch, tmp_path):
    monkeypatch.setenv("MATILDA_INSTRUMENT", str(tmp_path / "missing.json"))
    assert server.matilda_fitness_report()["code"] == "DEFINITION"


# --- scan tools ---------------------------------------------------------------------------

def test_list_scans_from_fixtures(fixture_tiled):
    data = tools.list_scans(["tune_ar"], hours=1e6, limit=20)
    verdicts = {s["scan_id"]: s["verdict"] for s in data["scans"] if s["plan"] == "tune_ar"}
    assert verdicts[4330] == "bad" and verdicts[4325] == "good"
    assert data["n_bad"] >= 1 and data["n_scans"] == len(data["scans"])
    json.dumps(data)


@pytest.mark.parametrize("hours, limit", [(0, 5), (1, 0), (1, 101)])
def test_list_scans_argument_limits(hours, limit):
    with pytest.raises(ValueError):
        tools.list_scans(hours=hours, limit=limit)


def test_unreachable_tiled_has_its_own_code(server, monkeypatch):
    from matilda.tiled_client import TiledClient, TiledUnavailable

    def down(cls, cfg=None):
        raise TiledUnavailable("connection refused")

    monkeypatch.setattr(TiledClient, "from_config", classmethod(down))
    result = server.matilda_list_scans(hours=1)
    assert result["code"] == "TILED_UNREACHABLE" and "VPN" in result["suggestion"]


def test_energy_warning_only_beyond_tolerance():
    rows = [{"plan": "tune_ar", "energy_keV": 21.0}, {"plan": "tune_ar", "energy_keV": 21.002},
            {"plan": "tune_mr", "energy_keV": 17.0}, {"plan": "tune_mr", "energy_keV": 21.0}]
    warnings = tools._energy_warnings(rows, 0.005)
    assert len(warnings) == 1 and warnings[0].startswith("tune_mr")


# --- _mcp_common ----------------------------------------------------------------------------

def test_safe_tool_maps_exceptions():
    class Custom(Exception):
        pass

    @common.safe_tool({Custom: ("CUSTOM", "do this")})
    def tool(kind):
        raise {"tool": common.ToolError("NO_BLANK", "none found", "find blanks"),
               "custom": Custom("boom"), "value": ValueError("bad"),
               "path": common.PathSecurityError("outside"),
               "bug": RuntimeError("oops")}[kind]

    assert tool("tool") == {"error": "none found", "code": "NO_BLANK", "suggestion": "find blanks"}
    assert tool("custom")["code"] == "CUSTOM"
    assert tool("value")["code"] == "BAD_ARGUMENT"
    assert tool("path")["code"] == "PATH_OUTSIDE_ROOT"      # before the ValueError rule
    assert tool("bug")["code"] == "INTERNAL"
    assert tool.__name__ == "tool"                           # signature kept for the schema


def test_path_policy(tmp_path, monkeypatch):
    data, out = tmp_path / "data", tmp_path / "out"
    (data / "usaxs").mkdir(parents=True)
    (data / "usaxs" / "s1.h5").write_text("x")
    out.mkdir()
    policy = common.PathPolicy("TESTPKG")
    assert policy.resolve_file(data / "usaxs" / "s1.h5")     # no root: anything existing
    monkeypatch.setenv("TESTPKG_DATA_ROOT", str(data))
    monkeypatch.setenv("TESTPKG_OUTPUT_ROOT", str(out))
    assert policy.resolve_file("usaxs/s1.h5") == (data / "usaxs" / "s1.h5").resolve()
    assert policy.resolve_folder(out) == out.resolve()
    with pytest.raises(common.PathSecurityError):
        policy.resolve(data / ".." / "elsewhere", must_exist=False)
    with pytest.raises(FileNotFoundError):
        policy.resolve("usaxs/missing.h5")
    for bad in ("../x", "a/b", "..", ""):
        with pytest.raises(common.PathSecurityError):
            common.PathPolicy.safe_name(bad)
    assert common.PathPolicy.safe_name("tag_1") == "tag_1"


def test_import_fastmcp_explains_mcp_2(monkeypatch):
    import importlib.metadata
    import sys
    monkeypatch.setitem(sys.modules, "mcp.server.fastmcp", None)    # import fails
    monkeypatch.setattr(importlib.metadata, "version", lambda name: "2.1.0")
    with pytest.raises(ImportError, match="mcp 2.1.0 is installed"):
        common.import_fastmcp("pip install 'x[mcp]'")


def test_rereduction_skill_names_real_parameters():
    """Drift guard: every parameter the skill's request table tells the agent to use exists."""
    from matilda.reduce import REDUCTION_PARAMETERS
    text = (REPO / "matilda" / "skills" / "usaxs-rereduction.md").read_text(encoding="utf-8")
    table = text.split("## Routine requests → parameters", 1)[1].split("\n## ", 1)[0]
    named = set()
    for line in table.splitlines():
        if line.startswith("| ") and not line.startswith("| The user says"):
            named |= set(re.findall(r"`([a-zA-Z_]+)(?::[^`]*)?`", line.rsplit("|", 2)[1]))
    named = {n for n in named if not n.startswith("matilda_")}   # tools: checked above
    unknown = named - {"blank_path", "per_file_parameters"} - set(REDUCTION_PARAMETERS)
    assert named, "parsed no parameters from the table"
    assert not unknown, sorted(unknown)


def test_skills_are_package_data():
    import tomllib
    data = tomllib.loads((REPO / "pyproject.toml").read_text(encoding="utf-8"))
    assert "skills/*.md" in data["tool"]["setuptools"]["package-data"]["matilda"]


# --- plan (scattering simulator) ---------------------------------------------------------

@pytest.fixture
def plan_files(testdata_dir, tmp_path):
    import shutil
    out = {}
    for key, rel in (("blank", "TestSet/FLyscans/HeaterBlank_0060.h5"), ("model", "flyscan.h5")):
        src = Path(testdata_dir) / rel
        if not src.is_file():
            pytest.skip(f"test file not available: {src}")
        shutil.copy(src, tmp_path / src.name)
        out[key] = str(tmp_path / src.name)
    return out


@pytest.fixture
def toy_reference(tmp_path, monkeypatch):
    import numpy as np

    from matilda.simulate import InstrumentBlank
    site = tmp_path / "refs"
    site.mkdir()
    Q = np.geomspace(1e-3, 1.0, 200)
    InstrumentBlank(technique="SAXS", energy_keV=21.0, wavelength=0.5904, Q=Q,
                    intensity=1e-2 / Q, error=1e-4 / Q, k_per_cm=1e-3, exposure_s=10.0,
                    date="2026-12-01T10:00:00", notes="toy SAXS").to_json(site / "toy_saxs.json")
    cfg = tmp_path / "config.json"
    cfg.write_text(json.dumps({"reference_blanks_dir": str(site)}))
    monkeypatch.setenv("MATILDA_CONFIG", str(cfg))
    return "toy_saxs"


def test_list_reference_blanks(toy_reference):
    out = tools.list_reference_blanks()
    row = next(r for r in out["blanks"] if r["id"] == toy_reference)
    assert row["technique"] == "SAXS" and row["date"].startswith("2026-12-01")
    assert "path" not in row and out["site_folder"]


def test_simulate_with_blank_file_and_reduced_model(plan_files):
    out = tools.simulate(plan_files["blank"], plan_files["model"], thickness_mm=2.0)
    json.dumps(out)
    assert out["blank"]["technique"] == "Flyscan"
    assert not out["model"]["slit_smeared"]                      # pinhole curve chosen
    assert {c["curve_id"] for c in out["available_curves"]} >= {out["model"]["curve_id"]}
    # T comes from the model file's reduction, scaled to 2 mm by Beer-Lambert
    from matilda.simulate import load_model_curve
    m = load_model_curve(plan_files["model"])
    expected = m.transmission ** (2.0 / m.thickness_mm)
    assert out["sample"]["transmission"] == pytest.approx(expected, rel=1e-4)
    assert any("Beer-Lambert" in n for n in out["notes"])
    assert out["sample"]["transmission_source"] == "model file"
    assert out["q_range"]["reduction_qmin"] is not None
    assert len(out["curves"]["as_measured"]["Q"]) <= 150


def test_simulate_with_reference_blank_and_formula(toy_reference, tmp_path):
    pytest.importorskip("xraydb")
    model = tmp_path / "model.dat"
    model.write_text("\n".join(f"{q:.6g} {1e-6 * q ** -4 + 0.1:.6g}"
                               for q in [1e-3 * 1.05 ** i for i in range(140)]))
    out = tools.simulate(toy_reference, str(model), thickness_mm=1.0, formula="H2O",
                         density=1.0, n_points=40)
    assert out["sample"]["transmission_source"] == "formula"
    assert out["sample"]["optimum_thickness_mm"] > 10
    assert out["blank"]["source_kind"] == "reference"
    assert len(out["curves"]["reduced"]["Q"]) <= 40


def test_simulate_needs_transmission_and_absolute_model(toy_reference, tmp_path):
    import h5py
    import numpy as np
    model = tmp_path / "plain.dat"
    model.write_text("0.01 10\n0.1 1\n0.5 0.1\n")
    with pytest.raises(common.ToolError) as exc:
        tools.simulate(toy_reference, str(model), thickness_mm=1.0)
    assert exc.value.code == "TRANSMISSION_NEEDED"
    arb = tmp_path / "arb.h5"
    with h5py.File(arb, "w") as f:
        g = f.create_group("entry/s/sasdata")
        g.attrs["canSAS_class"] = "SASdata"
        g["Q"] = np.geomspace(1e-3, 1, 30)
        g["I"] = np.ones(30)
        g["I"].attrs["units"] = "counts"
    with pytest.raises(common.ToolError) as exc:
        tools.simulate(toy_reference, str(arb), thickness_mm=1.0, transmission=0.9)
    assert exc.value.code == "MODEL_UNUSABLE" and "entry/s/sasdata" in exc.value.suggestion
    with pytest.raises(common.ToolError) as exc:
        tools.simulate(toy_reference, str(arb), 1.0, model_curve="nope", transmission=0.9)
    assert exc.value.code == "MODEL_UNUSABLE"


def test_simulate_unknown_blank_lists_references(toy_reference, tmp_path):
    with pytest.raises(common.ToolError) as exc:
        tools.simulate("no_such_blank", str(tmp_path / "m.dat"), thickness_mm=1.0)
    assert exc.value.code == "NOT_FOUND" and toy_reference in exc.value.suggestion


def test_simulate_respects_data_root(plan_files, tmp_path, monkeypatch):
    inside = tmp_path / "inside"
    inside.mkdir()
    monkeypatch.setenv("MATILDA_DATA_ROOT", str(inside))
    with pytest.raises(common.PathSecurityError):
        tools.simulate(plan_files["blank"], plan_files["model"], thickness_mm=1.0)


def test_simulate_through_fastmcp(server, plan_files):
    raw = asyncio.run(server.mcp.call_tool("matilda_simulate", {
        "blank": plan_files["blank"], "model_path": plan_files["model"], "thickness_mm": 1.0,
        "n_points": 20}))
    content = raw[0] if isinstance(raw, tuple) else raw
    data = json.loads(content[0].text)
    assert "error" not in data and data["blank"]["technique"] == "Flyscan"
    bad = asyncio.run(server.mcp.call_tool("matilda_simulate", {
        "blank": plan_files["blank"], "model_path": plan_files["model"], "thickness_mm": -1}))
    content = bad[0] if isinstance(bad, tuple) else bad
    assert json.loads(content[0].text)["code"] == "BAD_ARGUMENT"


def test_planning_skill_ships_and_forbids_invented_models():
    text = (REPO / "matilda" / "skills" / "experiment-planning.md").read_text(encoding="utf-8")
    assert "matilda_simulate" in text and "matilda_list_reference_blanks" in text
    assert "never invent a model" in " ".join(text.replace("**", "").lower().split())


def test_simulate_with_companions(toy_reference, tmp_path):
    from matilda.simulate import list_reference_blanks
    if "saxs_21keV_air" not in {r["id"] for r in list_reference_blanks()}:
        pytest.skip("reference blanks not shipped")
    model = tmp_path / "model.dat"
    model.write_text("\n".join(f"{q:.6g} {3e-8 * q ** -4 + 0.05:.6g}"
                               for q in [2e-5 * 1.03 ** i for i in range(420)]))
    out = tools.simulate("saxs_21keV_air", str(model), thickness_mm=1.0, transmission=0.9,
                         companions=True, n_points=20)
    json.dumps(out)
    assert {c["instrument"] for c in out["companions"]} == {"usaxs", "waxs"}
    assert all("q_range" in c for c in out["companions"])
    assert out["dose"] and "text" in out["dose"]

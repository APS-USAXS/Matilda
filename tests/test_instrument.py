"""Instrument checks (matilda.instrument): definition, rules, groups, report, CLI.

No IOC and no Tiled: PVs come from FakeIO (values by logical key, taken from
a live 2026-12-18 reading and adjusted so that everything is OK), tune scans
from the recorded Tiled fixtures.
"""

import json

import pytest

from matilda.instrument import cli, definition, status
from matilda.instrument.definition import DefinitionError, load_definition, merge_override
from matilda.instrument.findings import INFO, OK, PROBLEM, UNREADABLE, overall_status
from matilda.instrument.report import render_markdown

# Everything OK (live values of 2026-12-18 with slit 3, E-shutter, flux and
# guard-slit X moved into range).
GOOD = {
    "ring_current": 150.37, "und_energy": 21.04, "und_harmonic": 3.0,
    "a_shutter_enable": 1, "a_shutter_ready": 1,
    "wbs_h_center": -0.2, "wbs_v_center": 0.2, "wbs_h_size": 0.6, "wbs_v_size": 0.6,
    "mirror_y": 9.0, "mono_energy": 20.99994,
    "slit3_top": 1.2, "slit3_bottom": -1.2, "slit3_inboard": -1.3, "slit3_outboard": 1.3,
    "e_shutter_ready": 1,
    "flux_counts": 150000.0, "sens_num": 6, "sens_unit": 1,
    "usaxs_h_center": -0.614, "usaxs_v_center": -0.156,
    "usaxs_h_size": 0.8, "usaxs_v_size": 0.8,
    "guard_x_pos": 14.5, "guard_h_size": 1.2, "guard_v_size": 1.2,
    "hutch_temp": 22.3, "beam_in_hutch": 1.0,
}


@pytest.fixture(autouse=True)
def no_user_override(monkeypatch, tmp_path):
    """Never pick up the developer's ~/.matilda/instrument.json."""
    monkeypatch.delenv(definition.OVERRIDE_ENV_VAR, raising=False)
    monkeypatch.setattr(definition, "DEFAULT_OVERRIDE_PATH", str(tmp_path / "absent.json"))


@pytest.fixture
def defn():
    return load_definition()


class FakeIO:
    """``read(pv, timeout)`` like EpicsIO; values by logical key, missing = not connected."""

    def __init__(self, defn, values=None, **changes):
        by_key = dict(GOOD if values is None else values, **changes)
        self.values = {defn.pv(k): v for k, v in by_key.items()}
        self.reads = []

    def read(self, pv, timeout=None):
        self.reads.append(pv)
        if pv not in self.values:
            return {"pv": pv, "value": None, "units": None, "connected": False,
                    "timestamp": None, "severity": None, "status": None,
                    "error": f"Could not connect to PV '{pv}' within 5.0s"}
        return {"pv": pv, "value": self.values[pv], "units": "", "connected": True,
                "timestamp": 1.0, "severity": 0, "status": 0, "error": None}

    def close(self):
        pass


def run(defn, group="all", values=None, components=None, **changes):
    return status.check(group, components=components, io=FakeIO(defn, values, **changes),
                        definition=defn)


def finding(result, component, item):
    return next(f for f in result.findings if f.component == component and f.item == item)


# --- definition ---------------------------------------------------------------------

def test_packaged_definition_covers_every_component(defn):
    for c in status.COMPONENTS:
        for key in c.pv_keys:
            assert defn.pv(key), key
    assert set(defn.raw["rules"]) <= set(status.BY_NAME)
    assert defn.rule("undulator")["offset_min_eV"] == -5.0          # decision D1


def test_override_changes_only_what_it_names(tmp_path, monkeypatch):
    file = tmp_path / "instrument.json"
    file.write_text(json.dumps({"_about": "test", "rules": {"flux": {"low_flux": 8000}},
                                "pvs": {"ring_current": {"pv": "TEST:ring"}}}))
    monkeypatch.setenv(definition.OVERRIDE_ENV_VAR, str(file))
    d = load_definition()
    assert d.rule("flux")["low_flux"] == 8000.0 and d.rule("flux")["no_beam"] == 500.0
    assert d.pv("ring_current") == "TEST:ring"
    assert d.pv_info("ring_current")["units"] == "mA"                 # untouched sibling
    assert set(d.overridden) == {"rules.flux.low_flux", "pvs.ring_current.pv"}
    assert d.override_path == str(file) and not d.warnings


def test_override_ignores_unknown_keys_and_wrong_types():
    base = {"a": 1.0, "b": {"c": "x"}, "flag": True, "bands": [1, 2]}
    merged, changed, warnings = merge_override(
        base, {"a": "text", "zz": 3, "b": {"c": 5}, "flag": 1, "bands": [3]})
    assert merged == {"a": 1.0, "b": {"c": "x"}, "flag": True, "bands": [3]}
    assert changed == ["bands"]
    assert len(warnings) == 4 and any("unknown key 'zz'" in w for w in warnings)


def test_default_override_file_is_optional_but_a_named_one_must_exist(tmp_path, monkeypatch):
    assert load_definition().override_path is None
    with pytest.raises(DefinitionError, match="not found"):
        load_definition(tmp_path / "missing.json")
    monkeypatch.setenv(definition.OVERRIDE_ENV_VAR, str(tmp_path / "missing.json"))
    with pytest.raises(DefinitionError):
        load_definition()


def test_broken_override_is_skipped_with_a_warning(tmp_path):
    file = tmp_path / "instrument.json"
    file.write_text("{not json")
    d = load_definition(file)
    assert d.override_path is None and d.warnings and "JSON" in d.warnings[0]
    assert d.rule("flux")["low_flux"] == 5000.0


# --- whole check ----------------------------------------------------------------------

def test_good_instrument_is_ok_with_info_items(defn):
    result = run(defn)
    assert result.status == "ok", [f for f in result.findings if f.status != OK]
    assert result.components == tuple(status.BY_NAME)
    assert finding(result, "hutch", "temperature").status == INFO              # D3
    assert finding(result, "undulator", "energy_setpoint").status == INFO
    assert len(result.readings) == len(GOOD)
    json.dumps(result.to_dict())                                                # JSON-safe


def test_dead_ioc_is_unreachable_not_a_problem(defn):
    """aievaluator reported this as status 'problem' (the beam is down)."""
    result = run(defn, values={})
    assert result.status == "unreachable"
    assert {f.status for f in result.findings} == {UNREADABLE}
    assert not result.problems


def test_problem_beats_unreachable(defn):
    values = dict(GOOD, ring_current=0.2)
    del values["hutch_temp"]
    assert run(defn, values=values).status == "problem"


def test_groups_read_only_their_pvs(defn):
    io = FakeIO(defn)
    result = status.check("beam", io=io, definition=defn)
    assert result.components == ("ring", "a_shutter", "e_shutter")
    assert set(io.reads) == {defn.pv(k) for k in ("ring_current", "a_shutter_enable",
                                                  "a_shutter_ready", "e_shutter_ready")}


def test_mono_energy_is_read_for_rules_that_need_it(defn):
    io = FakeIO(defn)
    result = status.check(components=["mirror"], io=io, definition=defn)
    assert result.group == "custom" and result.components == ("mirror",)
    assert defn.pv("mono_energy") in io.reads
    assert finding(result, "mirror", "stripe").status == OK


def test_unknown_group_or_component(defn):
    with pytest.raises(ValueError, match="unknown group"):
        status.check("optics", io=FakeIO(defn), definition=defn)
    with pytest.raises(ValueError, match="unknown component"):
        status.check(components=["laser"], io=FakeIO(defn), definition=defn)


# --- rules ------------------------------------------------------------------------------

@pytest.mark.parametrize("und, expected", [
    (20.99994 - 0.003, OK),       # -3 eV: OK since D1 (aievaluator's check_energy said problem)
    (20.99994 - 0.006, PROBLEM),  # below -5 eV
    (20.99994 + 0.101, PROBLEM),  # above +100 eV
    (21.04, OK),
])
def test_undulator_offset_window(defn, und, expected):
    assert finding(run(defn, und_energy=und), "undulator", "offset_from_mono").status == expected


@pytest.mark.parametrize("mono, harmonic, expected", [
    (8.0, 1, OK), (8.0, 3, PROBLEM), (17.0, 3, OK), (17.0, 5, PROBLEM),
    (30.0, 3, OK), (30.0, 5, OK), (30.0, 1, PROBLEM),
])
def test_harmonic_bands(defn, mono, harmonic, expected):
    result = run(defn, mono_energy=mono, und_energy=mono + 0.04, und_harmonic=harmonic)
    assert finding(result, "undulator", "harmonic").status == expected


def test_unreadable_mono_leaves_energy_comparisons_unjudged(defn):
    values = dict(GOOD)
    del values["mono_energy"]
    result = run(defn, values=values)
    assert finding(result, "undulator", "offset_from_mono").status == UNREADABLE
    assert finding(result, "undulator", "harmonic").status == UNREADABLE
    assert finding(result, "mirror", "stripe").status == INFO
    assert result.status == "unreachable"


def test_a_shutter_enabled_but_closed_mentions_eps(defn):
    f = finding(run(defn, a_shutter_ready=0), "a_shutter", "beam_ready")
    assert f.status == PROBLEM and "EPS" in f.message
    f = finding(run(defn, a_shutter_ready=0, a_shutter_enable=0), "a_shutter", "beam_ready")
    assert "EPS" not in f.message


@pytest.mark.parametrize("changes, item, expected", [
    ({"wbs_h_center": 0.5}, "centers", PROBLEM),
    ({"wbs_h_size": 0.9}, "size", PROBLEM),
    ({"wbs_v_size": 0.3}, "size", PROBLEM),
    ({"wbs_v_size": 0.9}, "size", OK),
])
def test_white_beam_slits(defn, changes, item, expected):
    assert finding(run(defn, **changes), "wbs", item).status == expected


@pytest.mark.parametrize("y, mono, stripe, expected", [
    (0.0, 10.0, "Si", OK), (0.0, 21.0, "Si", PROBLEM),
    (9.0, 21.0, "Pt", OK), (9.0, 10.0, "Pt", PROBLEM), (-9.0, 21.0, "Rh", OK),
])
def test_mirror_stripe(defn, y, mono, stripe, expected):
    f = finding(run(defn, mirror_y=y, mono_energy=mono, und_energy=mono + 0.04,
                    und_harmonic=1 if mono < 11 else 3), "mirror", "stripe")
    assert f.value["stripe"] == stripe and f.status == expected


def test_slit3_opening_from_blades(defn):
    """The live 2026-12-18 blades: H 1.3 x V 1.4 mm, below 2 x 2 mm."""
    f = finding(run(defn, slit3_top=0.38, slit3_bottom=-1.02, slit3_inboard=-0.56,
                    slit3_outboard=0.74), "slit3", "opening")
    assert f.status == PROBLEM
    assert f.value["h_mm"] == pytest.approx(1.3) and f.value["v_mm"] == pytest.approx(1.4)


@pytest.mark.parametrize("counts, level", [(150000.0, OK), (5000.0, PROBLEM), (187.0, PROBLEM)])
def test_flux_levels(defn, counts, level):
    f = finding(run(defn, flux_counts=counts), "flux", "upstream")
    assert f.status == level
    # 100 nA/V against the 200 nA/V reference halves the counts
    assert f.value["normalized_counts_per_s"] == pytest.approx(counts / 2, abs=0.1)


def test_flux_unknown_gain_encoding_is_unreadable(defn):
    assert finding(run(defn, sens_num=42), "flux", "upstream").status == UNREADABLE


@pytest.mark.parametrize("x, expected", [
    (-150.0, INFO),      # out of beam, other experiment (D2)
    (0.3, INFO),         # alignment (D2)
    (14.5, OK),
    (16.14, PROBLEM),    # the live value of 2026-12-18
])
def test_guard_slit_positions(defn, x, expected):
    assert finding(run(defn, guard_x_pos=x), "guard_slits", "position").status == expected


@pytest.mark.parametrize("h, v, expected", [(1.2, 1.2, OK), (0.15, 0.8, PROBLEM),
                                            (1.8, 0.8, PROBLEM)])
def test_usaxs_slit_size(defn, h, v, expected):
    f = finding(run(defn, usaxs_h_size=h, usaxs_v_size=v), "usaxs_slits", "size")
    assert f.status == expected


def test_overall_status_order():
    from matilda.instrument.findings import Finding
    f = lambda s: Finding("c", "i", s, "m")  # noqa: E731
    assert overall_status([f(OK), f(INFO)]) == "ok"
    assert overall_status([f(OK), f(UNREADABLE)]) == "unreachable"
    assert overall_status([f(UNREADABLE), f(PROBLEM)]) == "problem"


# --- report -----------------------------------------------------------------------------

def test_report_sections_in_order_with_limits_and_pv_table(defn):
    result = run(defn, guard_x_pos=16.14)
    text = render_markdown(result)
    titles = [line for line in text.splitlines() if line.startswith("## ")]
    assert titles[0] == "## 1. APS Storage Ring" and titles[-1] == "## 12. Hutch Conditions"
    assert len(titles) == 12
    assert "**PROBLEM**" in text and "Guard Slits: X 16.14 mm" in text
    assert "(expected data collection 12–16 mm" in text
    assert f"`{defn.pv('ring_current')}` = 150.37" in text


def test_report_says_unreachable_is_not_an_instrument_finding(defn):
    text = render_markdown(run(defn, "beam", values={}))
    assert "**UNREACHABLE**" in text and "not an instrument finding" in text
    assert "Status — beam" in text


# --- CLI --------------------------------------------------------------------------------

@pytest.fixture
def fake_epics(monkeypatch, defn):
    """Make check() build a FakeIO instead of a real EpicsIO."""
    import matilda.instrument.epics_io as eio
    state = {"values": dict(GOOD)}
    monkeypatch.setattr(eio, "EpicsIO", lambda timeout=None: FakeIO(defn, state["values"]))
    return state


def test_cli_exit_codes(fake_epics, capsys):
    assert cli.main(["check", "--group", "beam"]) == 0
    assert "OK" in capsys.readouterr().out
    fake_epics["values"]["e_shutter_ready"] = 0
    assert cli.main(["check", "--group", "beam"]) == 1
    fake_epics["values"] = {}
    assert cli.main(["check"]) == 2


def test_cli_json_and_fitness_markdown(fake_epics, capsys):
    assert cli.main(["check", "--components", "ring,flux", "--json"]) == 0
    data = json.loads(capsys.readouterr().out)
    assert data["group"] == "custom" and data["components"] == ["ring", "flux"]
    assert cli.main(["fitness"]) == 0
    assert capsys.readouterr().out.startswith("# USAXS Instrument Fitness Report")


def test_cli_bad_component_and_missing_definition(fake_epics, capsys, tmp_path):
    assert cli.main(["check", "--components", "laser"]) == 2
    assert cli.main(["check", "--definition", str(tmp_path / "nope.json")]) == 2
    assert "matilda-instrument:" in capsys.readouterr().err


def test_doctor_reports_without_crashing(fake_epics, monkeypatch):
    from matilda import tiled_client

    def unreachable(self):
        raise tiled_client.TiledUnavailable("no server in tests")

    monkeypatch.setattr(tiled_client.TiledClient, "server_info", unreachable)
    items = {i["name"]: i for i in cli.doctor()}
    assert items["definition"]["ok"] and not items["tiled"]["ok"]
    assert set(items) >= {"definition", "ca_environment", "pyepics", "tiled"}


# --- tune verdicts (recorded Tiled fixtures) ----------------------------------------------

def test_tune_verdicts_from_fixtures():
    from matilda import config
    from matilda.instrument.tunes import tune_verdicts
    from matilda.tiled_client import TiledClient
    from tests.test_scan_data import CAT, FixtureSession

    client = TiledClient("http://tiled.test:8000", CAT, session=FixtureSession(),
                         min_interval_s=0.0)
    rows = tune_verdicts(["tune_ar"], hours=1e6, limit=20, cfg=config.load_config(),
                         client=client)
    by_id = {r["scan_id"]: r for r in rows if r["plan"] == "tune_ar"}
    assert by_id[4330]["verdict"] == "bad" and by_id[4325]["verdict"] == "good"
    assert by_id[4325]["center"] is not None
    with pytest.raises(ValueError, match="unknown plan"):
        tune_verdicts(["tune_xyz"], cfg=config.load_config(), client=client)

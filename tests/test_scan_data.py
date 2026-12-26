"""matilda.scan_data on the recorded Tiled fixtures (no server needed).

A real TiledClient talks to a fake session that serves TestData/tiled/ and,
like the real server, answers HTTP 400 "No such field" for any column the
fixture does not contain.
"""

import json
import os
import re

import numpy as np
import pytest

from matilda import config
from matilda import scan_data as sd
from matilda.tiled_client import RunSummary, TiledClient, TiledUnavailable

FIXTURES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                        "TestData", "tiled")
CAT = "usaxs_MongoDB"


def load(name):
    with open(os.path.join(FIXTURES, name)) as fh:
        return json.load(fh)


MANIFEST = load("manifest.json")
RUNS = {r["uid"]: r for r in MANIFEST["runs"]}


class Resp:
    def __init__(self, status, body):
        self.status_code, self._body, self.text = status, body, json.dumps(body)

    def json(self):
        return self._body


class FixtureSession:
    """Serves the fixture set the way the beamline Tiled server answers."""

    def __init__(self):
        self.calls = []

    def get(self, url, params=None, timeout=None):
        self.calls.append(url)
        m = re.search(rf"/node/full/{CAT}/([^/]+)/(primary|baseline)/data$", url)
        if m:
            uid, stream = m.groups()
            run = RUNS.get(uid)
            if run is None or stream not in run:
                return Resp(404, {"detail": f"No such entry: {uid}/{stream}"})
            data = load(run[stream])
            fields = [v for k, v in params if k == "field"]
            for name in fields:
                if name not in data:
                    return Resp(400, {"detail": f"No such field {name}."})
            return Resp(200, {name: data[name] for name in fields})
        if re.search(rf"/search/{CAT}/[^/]+/primary/data$", url):
            return Resp(200, load("primary_keys_tune_ar_4330.json"))
        if url.endswith(f"/search/{CAT}"):
            return Resp(200, load("search_tunes.json"))
        return Resp(404, {"detail": "unexpected URL in test"})


@pytest.fixture
def client():
    return TiledClient("http://tiled.test:8000", CAT, session=FixtureSession(),
                       min_interval_s=0.0)


@pytest.fixture(scope="module")
def registry():
    return sd.load_registry(config.load_config())


def summary(plan_name, scan_id):
    run = next(r for r in MANIFEST["runs"]
               if r["plan_name"] == plan_name and r["scan_id"] == scan_id)
    return RunSummary.from_search_entry({"id": run["uid"],
                                         "attributes": {"metadata": run["metadata"]}})


# --- registry -------------------------------------------------------------------

def test_default_registry(registry):
    assert len(registry) == 8
    assert registry.groups() == ["mr", "ar", "a2rp", "dx", "dy"]
    assert [p.plan_name for p in registry.plans_in_group("ar")] == ["tune_ar", "find_ar"]
    assert registry.plan_names(kinds=["find"]) == ["find_mr", "find_ar", "find_a2rp"]
    assert registry.get("tune_dy").result_field == "terms_SAXS_dy_in"
    assert registry.get("unknown_plan") is None and registry.get(None) is None


def test_bad_and_duplicate_entries_skipped(caplog):
    good = {"plan_name": "energy_scan", "kind": "energy", "group": "energy",
            "x_field": None, "y_field": "I0", "shape": "none"}
    cfg = {"scan_plans": [
        good,
        {"plan_name": "x", "kind": "weird", "group": "g"},
        {"kind": "tune", "group": "g"},
        {"plan_name": "y", "kind": "tune", "group": "g", "x_field": 5},
        "not a dict",
        dict(good, y_field="I00"),
    ]}
    reg = sd.load_registry(cfg)
    assert reg.plan_names() == ["energy_scan"]
    assert reg.get("energy_scan").y_field == "I0"          # first one kept
    assert "Ignoring scan_plans entry" in caplog.text
    assert "listed twice" in caplog.text


# --- search and fetch ---------------------------------------------------------------

def test_find_runs(client, registry):
    runs = sd.find_runs(client, registry.plan_names(), since=0.0, max_runs=5)
    assert len(runs) == 5
    assert all(r.plan_name in registry for r in runs)


@pytest.mark.parametrize("run", [r for r in MANIFEST["runs"] if r["exit_status"] == "success"],
                         ids=lambda r: f"{r['plan_name']}_{r['scan_id']}")
def test_fetch_every_recorded_plan(client, registry, run):
    plan = registry.get(run["plan_name"])
    scan = sd.fetch_scan(client, summary(run["plan_name"], run["scan_id"]), plan)
    assert scan is not None
    assert (scan.x_field, scan.y_field) == (plan.x_field, plan.y_field)
    assert scan.x.dtype == np.float64 and scan.x.shape == scan.y.shape and scan.x.size >= 31
    assert 5.0 < scan.energy_keV < 30.0
    assert scan.group == plan.group and scan.kind == plan.kind
    if plan.result_field:
        assert scan.stored_result is not None
    else:
        assert scan.stored_result is None


def test_fetch_aborted_run_returns_partial_data(client, registry):
    scan = sd.fetch_scan(client, summary("tune_ar", 1558), registry.get("tune_ar"))
    assert scan is not None and scan.run.exit_status == "abort"
    assert 0 < scan.x.size < 31


def test_wrong_registry_field_falls_back_to_metadata(client, caplog):
    caplog.set_level("INFO", logger="matilda.scan_data")
    plan = sd.ScanPlan("tune_ar", "tune", "ar", "a_stage_r", "UPD_typo", "peak")
    scan = sd.fetch_scan(client, summary("tune_ar", 4330), plan, want_baseline=False)
    assert scan is not None
    assert (scan.x_field, scan.y_field) == ("a_stage_r", "UPD")
    assert "UPD_typo missing" in caplog.text
    assert any("/search/" in c for c in client.session.calls)        # columns were listed


def test_unregistered_plan_uses_metadata_only(client):
    scan = sd.fetch_scan(client, summary("tune_mr", 2073), plan=None)
    assert (scan.x_field, scan.y_field) == ("m_stage_r", "I0")
    assert scan.group == "tune_mr" and scan.kind == "line"
    assert scan.stored_result is None
    assert not any("/search/" in c for c in client.session.calls)    # no listing needed


def test_missing_baseline_field_is_dropped_not_fatal(client):
    plan = sd.ScanPlan("tune_ar", "tune", "ar", "a_stage_r", "UPD", "peak", "no_such_term")
    scan = sd.fetch_scan(client, summary("tune_ar", 4330), plan)
    assert scan.energy_keV is not None
    assert scan.stored_result is None


def test_run_without_primary_returns_none(client, registry):
    run = RunSummary("not-recorded", "tune_ar", 1, 1.0, ("a_stage_r",), ("UPD",))
    assert sd.fetch_scan(client, run, registry.get("tune_ar")) is None


def test_unreachable_server_propagates(registry):
    class Down:
        def get(self, *a, **k):
            import requests
            raise requests.ConnectionError("down")

    client = TiledClient("http://x", CAT, session=Down(), min_interval_s=0)
    with pytest.raises(TiledUnavailable):
        sd.fetch_scan(client, summary("tune_ar", 4330), registry.get("tune_ar"))


def test_metadata_helpers():
    run = summary("tune_ar", 4330)
    assert sd.metadata_x(run) == "a_stage_r"          # from hints
    bare = RunSummary("u", "p", 1, 1.0, motors=("m1",), detectors=("fx4", "scaler0", "I0"))
    assert sd.metadata_x(bare) == "m1"
    assert sd.metadata_y(bare) == "I0"
    cols = ["time", "m1", "m1_user_setpoint", "fx4_current_offsets_ch1", "I00"]
    assert sd.metadata_y(RunSummary("u", "p", 1, 1.0, detectors=("fx4",)), cols, "m1") == "I00"


# --- helpers ----------------------------------------------------------------------

@pytest.mark.parametrize("n,max_curves,expected", [
    (0, 5, 0), (1, 5, 1), (5, 5, 5), (6, 5, 3), (10, 5, 5), (11, 5, 4), (215, 50, 43),
])
def test_decimate_counts(n, max_curves, expected):
    items = list(range(n))
    out = sd.decimate(items, max_curves)
    assert len(out) == expected and len(out) <= max(max_curves, 0)
    if n:
        assert out[0] == 0                       # newest always kept


def test_decimate_rejects_zero():
    with pytest.raises(ValueError):
        sd.decimate([1, 2], 0)


def fake_scan(uid, t, energy):
    run = RunSummary(uid, "tune_ar", 1, t, exit_status="success")
    baseline = {} if energy is None else {sd.ENERGY_FIELD: energy}
    return sd.Scan(run, None, np.zeros(3), np.zeros(3), "x", "y", baseline)


def test_energy_mismatch_uses_newest_as_reference():
    scans = [fake_scan("a", 3.0, 21.000), fake_scan("b", 2.0, 21.004),
             fake_scan("c", 1.0, 21.010), fake_scan("d", 0.5, None)]
    assert sd.energy_mismatch(scans, 0.005) == {"c"}
    assert sd.energy_mismatch([fake_scan("d", 1.0, None)], 0.005) == set()


def test_energy_segments():
    energies = [21.0, 21.002, None, 17.0, 17.001, 21.0]
    scans = [fake_scan(str(i), float(i), e) for i, e in enumerate(energies)]
    assert sd.energy_segments(scans, 0.005) == [0, 0, 0, 1, 1, 2]


def test_cache_stores_only_finished_runs_and_evicts():
    cache = sd.ScanCache(max_items=2)
    running = sd.Scan(RunSummary("r", "tune_ar", 1, 1.0, exit_status=None), None,
                      np.zeros(1), np.zeros(1), "x", "y")
    assert cache.put(running) is False and "r" not in cache
    for uid in ("a", "b", "c"):
        assert cache.put(fake_scan(uid, 1.0, 21.0))
    assert len(cache) == 2 and "a" not in cache and cache.get("c").uid == "c"
    cache.clear()
    assert len(cache) == 0


# --- selection and export (used by the GUI and later matilda-mcp) ---------------

def run_(uid, plan, status="success"):
    return RunSummary(uid, plan, 1, 1.0, exit_status=status)


def test_default_selection_thins_per_group_and_skips_failures(registry):
    runs = ([run_(f"ar{i}", "tune_ar") for i in range(10)] + [run_("far", "find_ar")]
            + [run_("bad", "tune_mr", "fail"), run_("mr0", "tune_mr"),
               run_("x0", "some_line_scan")])
    sel = sd.default_selection(runs, registry, max_curves=4)
    ar = [u for u in sel if u.startswith(("ar", "far"))]
    assert len(ar) <= 4 and ar[0] == "ar0"          # tune_ar + find_ar share group 'ar'
    assert "bad" not in sel and "mr0" in sel and "x0" in sel


def test_every_nth_selection(registry):
    runs = [run_(f"ar{i}", "tune_ar") for i in range(7)] + [run_("mr0", "tune_mr")]
    assert sd.every_nth_selection(runs, registry, 3) == ["ar0", "ar3", "ar6", "mr0"]
    with pytest.raises(ValueError):
        sd.every_nth_selection(runs, registry, 0)


def test_write_scans_csv(tmp_path):
    a = fake_scan("a", 1.7e9, 21.0)
    a.x, a.y = np.array([1.0, 2.0]), np.array([10.0, 20.0])
    b = fake_scan("b", 1.7e9, None)
    b.x, b.y = np.array([3.0]), np.array([30.0])
    path = tmp_path / "out.csv"
    assert sd.write_scans_csv([a, b], path) == 3
    lines = path.read_text().splitlines()
    assert lines[0].startswith("# Matilda scan viewer export")
    assert lines[1] == ",".join(sd.CSV_COLUMNS)
    assert lines[2].split(",")[0] == "a" and lines[2].endswith("1.0,10.0")
    assert lines[4].split(",")[5] == ""                  # unknown energy left empty


# --- peak analysis and the stored-stats hook (Phase 3) ------------------------------

class StatsSession(FixtureSession):
    """Adds a synthetic ``signal_stats`` stream (apstools >= 1.7.10 lineup2) to
    tune_ar #4330; the beamline does not write it yet."""

    STATS = {"lineup2_signal_stats_centroid": [8.84123], "lineup2_signal_stats_fwhm": [0.0011],
             "lineup2_signal_stats_success": [True], "lineup2_signal_stats_max_y": [1.5e7]}

    def get(self, url, params=None, timeout=None):
        if url.endswith("/signal_stats/data"):
            self.calls.append(url)
            fields = [v for k, v in params if k == "field"]
            for name in fields:
                if name not in self.STATS:
                    return Resp(400, {"detail": f"No such field {name}."})
            return Resp(200, {name: self.STATS[name] for name in fields})
        return super().get(url, params, timeout)


def with_streams(run, *streams):
    return RunSummary(**{**run.__dict__, "stream_names": streams})


def test_stream_names_parsed_from_search():
    entry = {"id": "u1", "attributes": {"metadata": {"selected": {
        "plan_name": "tune_ar", "stream_names": ["baseline", "primary"]}}}}
    assert RunSummary.from_search_entry(entry).stream_names == ("baseline", "primary")
    assert summary("tune_ar", 4330).stream_names == ()        # older fixtures: unknown


def test_no_stats_request_without_the_stream(client, registry):
    run = with_streams(summary("tune_ar", 4330), "baseline", "primary")
    scan = sd.fetch_scan(client, run, registry.get("tune_ar"))
    assert scan.stored_stats == {}
    assert not any("signal_stats" in c for c in client.session.calls)


def test_stored_stats_read_when_listed(registry):
    client = TiledClient("http://tiled.test:8000", CAT, session=StatsSession(),
                         min_interval_s=0.0)
    run = with_streams(summary("tune_ar", 4330), "baseline", "primary", "signal_stats")
    scan = sd.fetch_scan(client, run, registry.get("tune_ar"))
    assert scan.stored_stats == {"centroid": 8.84123, "fwhm": 0.0011, "success": 1.0,
                                 "max_y": 1.5e7}               # missing keys dropped
    s = scan.analyse()
    assert s.source == "stored" and s.center == 8.84123 and s.success is True
    assert scan.center == 8.84123


def test_analyse_fetched_scan(client, registry):
    scan = sd.fetch_scan(client, summary("tune_mr", 2073), registry.get("tune_mr"))
    assert scan.summary is None and scan.center is None
    s = scan.analyse()
    assert scan.summary is s and s.source == "computed" and s.success is True
    assert abs(s.center - 8.84115) < 1e-4 and s.verdict == "good"


def test_write_summary_csv(tmp_path, client, registry):
    scans = [sd.fetch_scan(client, summary(p, n), registry.get(p))
             for p, n in (("tune_ar", 4330), ("tune_ar", 1558))]
    path = tmp_path / "summary.csv"
    assert sd.write_summary_csv(scans, path) == 2
    lines = path.read_text().splitlines()
    assert lines[0].startswith("# Matilda scan viewer peak summary")
    header = lines[1].split(",")
    assert header == list(sd.SUMMARY_COLUMNS)
    first = dict(zip(header, lines[2].split(","), strict=True))
    assert first["scan_id"] == "4330" and first["lineup_success"] == "True"
    assert first["verdict"] == "bad" and first["verdict_reason"].startswith("fwhm=")
    assert float(first["center"]) == pytest.approx(scans[0].center)
    aborted = dict(zip(header, lines[3].split(","), strict=True))
    assert aborted["verdict"] == "bad" and aborted["verdict_reason"] == "exit_status=abort"


def test_csv_exports_load_with_comment_option(tmp_path, client, registry):
    """S6: both exports load with read_csv(path, comment="#"): one '#' line, then the
    header, and no '#' in any data cell (comment= would cut the row there)."""
    import csv
    scans = [sd.fetch_scan(client, summary(p, n), registry.get(p))
             for p, n in (("tune_ar", 4330), ("tune_ar", 1558))]
    for writer, columns in ((sd.write_scans_csv, sd.CSV_COLUMNS),
                            (sd.write_summary_csv, sd.SUMMARY_COLUMNS)):
        path = tmp_path / f"{writer.__name__}.csv"
        writer(scans, path)
        lines = path.read_text().splitlines()
        assert lines[0].startswith("#") and all("#" not in line for line in lines[1:])
        rows = list(csv.reader(line for line in lines if not line.startswith("#")))
        assert rows[0] == list(columns)
        assert all(len(row) == len(columns) for row in rows[1:])
        try:
            import pandas as pd
        except ImportError:
            continue
        frame = pd.read_csv(path, comment="#")
        assert list(frame.columns) == list(columns) and len(frame) == len(rows) - 1

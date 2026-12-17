"""Integrity of the recorded Tiled fixtures in TestData/tiled/.

The scan viewer core is tested against these files instead of a live server
(see scripts/record_tiled_fixtures.py and PLAN-scan-viewer.md, Phase 0).  This
module only checks that the set is complete and self-consistent, so a bad
re-recording is caught here rather than as confusing failures elsewhere.
"""

import json
import os

import pytest

FIXTURE_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                           "TestData", "tiled")
MAX_TOTAL_BYTES = 100_000


def _load(name):
    with open(os.path.join(FIXTURE_DIR, name)) as fh:
        return json.load(fh)


@pytest.fixture(scope="module")
def manifest():
    return _load("manifest.json")


def test_every_listed_file_exists_and_parses(manifest):
    for name in manifest["files"]:
        assert isinstance(_load(name), (dict, list)), name


def test_fixture_set_stays_small():
    total = sum(os.path.getsize(os.path.join(FIXTURE_DIR, f))
                for f in os.listdir(FIXTURE_DIR) if f.endswith(".json"))
    assert total < MAX_TOTAL_BYTES, f"Tiled fixtures grew to {total} B"


def test_every_plan_has_a_successful_run_with_data(manifest):
    ok = {run["plan_name"] for run in manifest["runs"]
          if run["exit_status"] == "success" and "primary" in run}
    assert ok == set(manifest["plans"])


def test_consecutive_pairs_for_centroid_validation(manifest):
    for plan in ("tune_ar", "tune_mr"):
        runs = [r for r in manifest["runs"] if r["plan_name"] == plan and r["role"] == "consecutive"]
        assert len(runs) >= 2, plan
        assert all("baseline" in r for r in runs)


def test_failed_run_present(manifest):
    assert any(r["role"] == "failed" and r["exit_status"] != "success" for r in manifest["runs"])


def test_primary_files_hold_x_and_y_of_equal_length(manifest):
    for run in manifest["runs"]:
        if "primary" not in run:
            continue
        spec = manifest["plans"][run["plan_name"]]
        data = _load(run["primary"])
        assert set(data) == {spec["x"], spec["y"]}, run["primary"]
        assert len(data[spec["x"]]) == len(data[spec["y"]]) > 0


def test_baseline_files_hold_the_energy(manifest):
    for run in manifest["runs"]:
        if "baseline" in run:
            energy = _load(run["baseline"])["monochromator_dcm_energy"]
            assert 5.0 < energy[0] < 30.0, run["baseline"]      # keV, USAXS range


def test_search_response_shape():
    data = _load("search_tunes.json")
    assert data["data"], "empty search fixture"
    for entry in data["data"]:
        md = entry["attributes"]["metadata"]
        md = md.get("selected", md)
        assert md["plan_name"].startswith(("tune_", "find_"))
        assert entry["id"]


def test_missing_field_error_recorded():
    err = _load("error_no_such_field.json")
    assert err["status"] == 400
    assert "No such field" in err["body"]["detail"]


def test_server_info_reports_authentication():
    info = _load("server_info.json")
    assert "required" in info["authentication"]

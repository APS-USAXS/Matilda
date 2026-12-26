"""matilda.scan_analysis: instrument statistics (apstools) and aievaluator QC.

Reference values in TestData/scan_analysis/ were produced by the original
implementations (apstools 1.8.1 ``xy_statistics``; aievaluator ``checks/tunes.py``
701222e), so these tests need neither package installed.
"""

import json
import math
import os

import numpy as np
import pytest

from matilda import scan_analysis as sa

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TILED = os.path.join(ROOT, "TestData", "tiled")
REF = os.path.join(ROOT, "TestData", "scan_analysis")


def load(*parts):
    with open(os.path.join(*parts)) as fh:
        return json.load(fh)


MANIFEST = load(TILED, "manifest.json")
APSTOOLS = load(REF, "apstools_reference.json")["runs"]
AIEVALUATOR = load(REF, "aievaluator_reference.json")


def fixture_xy(run):
    plan = MANIFEST["plans"][run["plan_name"].replace("find_", "tune_")]
    data = load(TILED, run["primary"])
    return np.asarray(data[plan["x"]], float), np.asarray(data[plan["y"]], float)


def runs_named(plan_name):
    return sorted((r for r in MANIFEST["runs"] if r["plan_name"] == plan_name),
                  key=lambda r: r["time"])


def key_of(run):
    return f"{run['plan_name']}_{run['scan_id']}"


def gaussian(n=401, mu=0.3, sigma=0.2, background=0.0):
    x = np.linspace(-2, 2, n)
    return x, background + np.exp(-0.5 * ((x - mu) / sigma) ** 2)


# --- signal_stats: apstools parity ------------------------------------------------

@pytest.mark.parametrize("run", MANIFEST["runs"], ids=key_of)
def test_signal_stats_equals_apstools(run):
    x, y = fixture_xy(run)
    ours = sa.signal_stats(x, y)
    ref = APSTOOLS[key_of(run)]
    assert set(ref) <= set(ours)
    for key, value in ref.items():
        assert ours[key] == pytest.approx(value, rel=1e-12, abs=1e-15), key


def test_gaussian_values():
    x, y = gaussian()
    s = sa.signal_stats(x, y)
    assert s["centroid"] == pytest.approx(0.3, abs=1e-9)
    assert s["sigma"] == pytest.approx(0.2, rel=1e-6)
    assert s["fwhm"] == pytest.approx(2 * math.sqrt(2 * math.log(2)) * 0.2, rel=1e-3)
    assert s["x_at_max_y"] == pytest.approx(0.3, abs=0.01)
    assert sa.lineup_success(s) == (True, [])


def test_centroid_has_no_background_subtraction():
    """The instrument weights by raw y: a flat background pulls the centroid
    towards the middle of the scan (aievaluator's centroid_com does not)."""
    x, y = gaussian(background=1.0)
    s = sa.signal_stats(x, y)
    assert abs(s["centroid"]) < 0.1
    assert sa.peak_metrics(x, y)["centroid_com"] == pytest.approx(0.3, abs=1e-6)


def test_fwhm_follows_scan_order():
    x, y = gaussian(n=61)
    forward = sa.signal_stats(x, y)
    backward = sa.signal_stats(x[::-1], y[::-1])
    assert backward["fwhm"] == pytest.approx(forward["fwhm"])
    assert backward["centroid"] == pytest.approx(forward["centroid"])


def test_flat_signal():
    x = np.linspace(1, 2, 11)
    s = sa.signal_stats(x, np.full(11, 7.0))
    assert s["centroid"] == pytest.approx(1.5)
    assert s["fwhm"] == pytest.approx(1.0)
    assert "sigma" not in s and "x_at_max_y" not in s
    ok, reasons = sa.lineup_success(s)
    assert not ok
    assert reasons == ["No strong peak found.", "Peak is too wide.", "Computed peak sigma is zero."]


def test_all_negative_signal_does_not_raise():
    x, y = gaussian(n=31)
    s = sa.signal_stats(x, -y - 1.0)
    assert math.isfinite(s["centroid"]) and s["fwhm"] >= 0


def test_zero_sum_signal_gives_nan_centroid():
    s = sa.signal_stats([0.0, 1.0, 2.0], [-1.0, 2.0, -1.0])
    assert math.isnan(s["centroid"]) and math.isnan(s["sigma"])
    assert s["fwhm"] > 0


def test_few_points_and_bad_input():
    s = sa.signal_stats([1.0, 2.0], [1.0, 3.0])
    assert s["n"] == 2 and s["centroid"] == pytest.approx(1.75)
    assert sa.signal_stats([5.0], [2.0])["centroid"] == 5.0
    with pytest.raises(ValueError):
        sa.signal_stats([], [])
    with pytest.raises(ValueError):
        sa.signal_stats([1.0, 2.0], [1.0])
    with pytest.raises(ValueError):
        sa.signal_stats([np.nan], [1.0])


def test_non_finite_points_dropped():
    x, y = gaussian(n=31)
    xs, ys = x.copy(), y.copy()
    ys[3] = np.nan
    xs[7] = np.inf
    keep = np.ones(31, bool)
    keep[[3, 7]] = False
    assert sa.signal_stats(xs, ys) == sa.signal_stats(x[keep], y[keep])


def test_lineup_success_rules():
    x = np.linspace(0, 1, 21)
    # lineup2 accepts a plain slope as a peak (bluesky-bits _walk_to_peak notes
    # it; the reason find_* exists).  Reproduced faithfully.
    assert sa.lineup_success(sa.signal_stats(x, 1 + x)) == (True, [])
    x, y = gaussian(n=41)
    # 'strong' compares (max - min) with (mean - min), not with the background:
    # a dip, whose mean sits near its maximum, is not a strong peak.
    ok, reasons = sa.lineup_success(sa.signal_stats(x, 2 - y))
    assert not ok and "No strong peak found." in reasons
    wide = {"min_y": 0.0, "max_y": 10.0, "mean_y": 1.0, "min_x": 0.0, "max_x": 1.0,
            "fwhm": 0.81, "sigma": 0.2}
    assert sa.lineup_success(wide) == (False, ["Peak is too wide."])
    assert sa.lineup_success(dict(wide, fwhm=0.8)) == (True, [])
    assert sa.lineup_success(dict(wide, fwhm=0.0))[1] == ["FWHM is zero."]
    assert sa.lineup_success({}) == (False, ["No strong peak found.", "Peak is too wide.",
                                             "Computed peak sigma is zero."])


# --- the instrument check: centroid(run N) == center stored by run N ------------

# Stored value = motor readback after lineup2 moved there, read from the next
# run's baseline.  Observed agreement on the fixtures: <= 2.1e-6 deg.
MOTOR_TOLERANCE_DEG = 3e-6
RESULT_FIELD = {"tune_ar": "terms_USAXS_center_AR", "tune_mr": "terms_USAXS_center_MR"}
# tune_mr #2067: lineup2 succeeded (centroid 8.8411353) but MR stopped at
# 8.8412888, 1.5e-4 deg (0.1 FWHM) away: the next MR scan is centred there.
# A positioning miss of the motor, not an analysis difference.
POSITIONING_MISS = {2067}


def consecutive_pairs():
    for plan in RESULT_FIELD:
        runs = [r for r in runs_named(plan) if r["role"] == "consecutive"]
        yield from ((plan, a, b) for a, b in zip(runs, runs[1:], strict=False))


@pytest.mark.parametrize("plan,run,nxt", list(consecutive_pairs()),
                         ids=lambda v: str(v["scan_id"]) if isinstance(v, dict) else v)
def test_centroid_matches_stored_center(plan, run, nxt):
    x, y = fixture_xy(run)
    stats = sa.signal_stats(x, y)
    assert sa.lineup_success(stats)[0]
    stored = load(TILED, nxt["baseline"])[RESULT_FIELD[plan]][0]
    diff = abs(stats["centroid"] - stored)
    if run["scan_id"] in POSITIONING_MISS:
        assert 1e-4 < diff < 0.2 * stats["fwhm"]
    else:
        assert diff < MOTOR_TOLERANCE_DEG


# --- aievaluator port --------------------------------------------------------------

@pytest.mark.parametrize("name", ["tune_good", "tune_bad"])
def test_peak_metrics_aievaluator_fixtures(name):
    ref = AIEVALUATOR["aievaluator_fixtures"][name]
    metrics = sa.peak_metrics(np.array(ref["x"]), np.array(ref["y"]))
    assert metrics == ref["metrics"]
    assert list(sa.verdict_for("success", metrics, 5.0, 0.5, 0.05)) == ref["verdict"]


@pytest.mark.parametrize("run", MANIFEST["runs"], ids=key_of)
def test_peak_metrics_equals_aievaluator_on_tiled_fixtures(run):
    ref = AIEVALUATOR["tiled_fixtures"][key_of(run)]
    metrics = sa.peak_metrics(*fixture_xy(run))
    assert metrics == ref["metrics"]
    assert list(sa.verdict_for(run["exit_status"], metrics, 5.0, 0.5, 0.05)) == ref["verdict"]


def test_verdict_rules():
    good = {"peak_x": 0.0, "centroid_com": 0.0, "fwhm": 0.2, "snr": 50.0, "scan_range": [-1, 1]}
    assert sa.verdict_for("success", good, 5, 0.5, 0.05) == ("good", "")
    assert sa.verdict_for(None, good, 5, 0.5, 0.05) == ("good", "")
    assert sa.verdict_for("abort", good, 5, 0.5, 0.05) == ("bad", "exit_status=abort")
    assert sa.verdict_for("success", None, 5, 0.5, 0.05) == ("unknown", "no array data")
    assert sa.verdict_for("success", dict(good, snr=2.0), 5, 0.5, 0.05)[1].startswith("snr=")
    assert sa.verdict_for("success", dict(good, fwhm=float("nan")), 5, 0.5, 0.05)[0] == "bad"
    assert sa.verdict_for("success", dict(good, fwhm=1.5), 5, 0.5, 0.05)[1].startswith("fwhm=")
    assert "scan edge" in sa.verdict_for("success", dict(good, peak_x=0.95), 5, 0.5, 0.05)[1]


def test_peak_metrics_short_input():
    assert sa.peak_metrics([1, 2], [1, 2]) is None
    assert sa.peak_metrics([1, 2, 3], [1, 2]) is None


def test_thresholds_from_config():
    assert sa.VerdictThresholds.from_config(None) == sa.VerdictThresholds(5.0, 0.5, 0.05)
    t = sa.VerdictThresholds.from_config({"tune_verdict_snr_min": 8, "unrelated": 1})
    assert t == sa.VerdictThresholds(8.0, 0.5, 0.05)


def test_config_defaults_match_thresholds():
    from matilda import config
    assert sa.VerdictThresholds.from_config(config.DEFAULTS) == sa.VerdictThresholds()


# --- summarize ---------------------------------------------------------------------

def test_summarize_fixture_run():
    run = runs_named("tune_ar")[-1]
    x, y = fixture_xy(run)
    s = sa.summarize(x, y, "success")
    ref = APSTOOLS[key_of(run)]
    assert s.center == pytest.approx(ref["centroid"], rel=1e-12)
    assert s.fwhm == pytest.approx(ref["fwhm"], rel=1e-12)
    assert s.success is True and s.reasons == () and s.source == "computed"
    assert (s.verdict, s.verdict_reason) == tuple(AIEVALUATOR["tiled_fixtures"][key_of(run)]
                                                  ["verdict"])


def test_summarize_prefers_stored_stats():
    x, y = gaussian(n=31)
    s = sa.summarize(x, y, "success", stored={"centroid": 0.25, "fwhm": 0.4, "success": 0.0})
    assert s.source == "stored"
    assert s.center == 0.25 and s.fwhm == 0.4 and s.success is False
    assert s.sigma == pytest.approx(sa.signal_stats(x, y)["sigma"])   # not stored: computed


def test_summarize_never_raises():
    s = sa.summarize([], [], "abort")
    assert s.center is None and s.success is None
    assert (s.verdict, s.verdict_reason) == ("bad", "exit_status=abort")
    flat = sa.summarize(np.arange(5.0), np.ones(5))
    assert flat.success is False and flat.sigma is None
    assert flat.snr is None or math.isinf(flat.snr) or flat.snr >= 0


def test_summarize_ignores_non_finite_points_for_the_verdict():
    """S6: one NaN or inf point must not turn a good peak into a "bad" verdict."""
    x, y = gaussian(n=61, background=0.05)
    rng = np.random.default_rng(1)
    y = y + 0.002 * rng.standard_normal(y.size)
    assert sa.summarize(x, y, "success").verdict == "good"
    for i, bad in ((20, np.nan), (40, np.inf), (5, -np.inf)):
        for xb, yb in ((x, y.copy()), (x.copy(), y)):
            target = yb if xb is x else xb
            target[i] = bad
            s = sa.summarize(xb, yb, "success")
            keep = np.arange(x.size) != i
            ref = sa.summarize(x[keep], y[keep], "success")
            assert (s.verdict, s.verdict_reason) == (ref.verdict, ref.verdict_reason) \
                == ("good", "")
            assert s.snr == pytest.approx(ref.snr)
            assert s.centroid_com == pytest.approx(ref.centroid_com)
            assert s.center == pytest.approx(ref.center)


@pytest.mark.parametrize("stored", [np.nan, None, float("nan"), "n/a"])
def test_stored_success_missing_or_nan_is_unknown(stored):
    """S6: a stored success that is NaN or missing is unknown, never True."""
    x, y = gaussian(n=31)
    s = sa.summarize(x, y, "success", stored={"centroid": 0.25, "success": stored})
    assert s.success is None and s.reasons == ()


@pytest.mark.parametrize("stored, expected", [(1.0, True), (0.0, False), (True, True),
                                              (False, False), (np.bool_(True), True),
                                              ("False", False)])
def test_stored_success_values(stored, expected):
    x, y = gaussian(n=31)
    assert sa.summarize(x, y, "success", stored={"success": stored}).success is expected

"""
scan_analysis.py
================
Peak statistics of 1-D alignment scans (tune_* / find_*), for the scan viewer,
later the daemon's tune plots and matilda-mcp (PLAN-scan-viewer.md §6).

Two definitions live here on purpose:

* :func:`signal_stats` and :func:`lineup_success` reproduce what the
  instrument itself computed.  The tune plans (bluesky-bits ``axis_tuning.py``)
  run apstools ``lineup2``, which analyses the scan with
  ``apstools.utils.statistics.xy_statistics`` and then moves the motor to the
  ``centroid``.  This centroid is the one shown as "center" everywhere.
* :func:`peak_metrics` and :func:`verdict_for` are aievaluator's tune QC
  (``aievaluator/checks/tunes.py``), ported unchanged.  Its ``centroid_com``
  subtracts the minimum first, so it is *not* the instrument's centroid; it is
  kept for the good / bad verdict and for aievaluator compatibility.

Core module: numpy only; no Qt, no matplotlib.

Public API
----------
signal_stats(x, y), lineup_success(stats, peak_factor, width_factor)
peak_metrics(x, y), verdict_for(exit_status, metrics, ...)
VerdictThresholds, ScanSummary, summarize(x, y, exit_status, thresholds, stored)
"""

from __future__ import annotations

import math
from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np

#: lineup2 defaults (apstools 1.7.9 - 1.8.1); the tune plans do not override them.
LINEUP_PEAK_FACTOR = 1.5
LINEUP_WIDTH_FACTOR = 0.8


# ---------------------------------------------------------------------------
# Instrument definition: apstools xy_statistics + lineup2
# ---------------------------------------------------------------------------

def _peak_full_width(x: np.ndarray, y: np.ndarray) -> float:
    """Apparent FWHM by walking down from the maximum.

    Port of ``apstools.utils.statistics.peak_full_width`` (positive peaks):
    the goal is (max + min) / 2; from the first index of the maximum, step
    outwards on each side until y is no longer above the goal (or the data
    end), then interpolate x linearly at the goal between that point and its
    inner neighbour.  The walk follows the scan order, as the instrument does.
    """
    if y.min() == y.max():
        return float(x.max() - x.min())
    goal = (y.max() + y.min()) / 2
    i_lo = int(np.where(y == y.max())[0][0])
    i_hi = i_lo
    while i_lo > 0 and y[i_lo] > goal:
        i_lo -= 1
    while i_hi + 1 < len(y) and y[i_hi] > goal:
        i_hi += 1

    def interpolate(lo: int, hi: int) -> float:
        lo, hi = sorted((lo, hi))
        x1, x2, y1, y2 = x[lo], x[hi], y[lo], y[hi]
        if y2 == y1:
            return goal  # apstools returns the goal value itself here
        return (goal - y1) * (x2 - x1) / (y2 - y1) + x1

    return float(abs(interpolate(i_hi - 1, i_hi) - interpolate(i_lo, i_lo + 1)))


def signal_stats(x, y) -> dict:
    """Statistics of y vs x as the instrument computed them during a tune.

    Port of ``apstools.utils.statistics.xy_statistics`` (identical in apstools
    1.7.9 and 1.8.1; the beamline ran 1.7.10.dev23 when this was written),
    which ``SignalStatsCallback`` feeds to ``lineup2``.  Formulas:

    * ``centroid`` = sum(x*y) / sum(y), raw y as weights, **no background
      subtraction** (``np.average(x, weights=y)``).
    * ``variance`` = sum((x - centroid)**2 * y) / sum(y), clipped at 0;
      ``sigma`` = sqrt(variance).
    * ``fwhm``: apparent width at (max_y + min_y) / 2, see
      :func:`_peak_full_width`.
    * ``x_at_max_y`` / ``x_at_min_y``: x at the first maximum / minimum.
    * ``stddev_x`` / ``stddev_y`` are population standard deviations;
      ``median_*`` is (max + min) / 2, as in apstools.

    For constant y: centroid is the middle of the x range, fwhm the full x
    range, and sigma, variance and x_at_*_y are absent.

    Deviations from apstools, all for inputs the instrument never produces:
    non-finite (x, y) pairs are dropped first; when y sums to zero (apstools
    raises ZeroDivisionError) centroid, variance and sigma are NaN.  The
    straight-line fit keys (slope, intercept, correlation, ...) are not
    computed.

    Args:
        x: Motor positions, in scan order.
        y: Detector signal, same length.

    Returns:
        dict of floats (``n`` is an int).

    Raises:
        ValueError: x is empty (after dropping non-finite pairs) or the
            lengths differ.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.shape != y.shape:
        raise ValueError(f"Unequal shapes: x{x.shape} y{y.shape}")
    keep = np.isfinite(x) & np.isfinite(y)
    x, y = x[keep], y[keep]
    if x.size == 0:
        raise ValueError("No finite (x, y) pairs.")
    stats = {
        "n": int(x.size),
        "min_x": float(x.min()), "max_x": float(x.max()), "mean_x": float(x.mean()),
        "median_x": float((x.max() + x.min()) / 2), "range_x": float(x.max() - x.min()),
        "stddev_x": float(x.std()),
        "min_y": float(y.min()), "max_y": float(y.max()), "mean_y": float(y.mean()),
        "median_y": float((y.max() + y.min()) / 2), "range_y": float(y.max() - y.min()),
        "stddev_y": float(y.std()),
    }
    if y.min() == y.max():
        stats["centroid"] = float((x.max() + x.min()) / 2)
        stats["fwhm"] = float(abs(x.max() - x.min()))
        return stats
    stats["x_at_min_y"] = float(x[np.where(y == y.min())[0][0]])
    stats["x_at_max_y"] = float(x[np.where(y == y.max())[0][0]])
    stats["fwhm"] = _peak_full_width(x, y)
    weight = y.sum()
    if weight == 0:
        stats["centroid"] = stats["variance"] = stats["sigma"] = math.nan
        return stats
    centroid = float(np.average(x, weights=y))
    stats["centroid"] = centroid
    stats["variance"] = max(0.0, float(np.average((x - centroid) ** 2, weights=y)))
    stats["sigma"] = math.sqrt(stats["variance"])
    return stats


def lineup_success(stats: Mapping, peak_factor: float = LINEUP_PEAK_FACTOR,
                   width_factor: float = LINEUP_WIDTH_FACTOR) -> tuple[bool, list[str]]:
    """Would ``lineup2`` have accepted this peak and moved to it?

    Port of ``find_peak_position`` / ``strong_peak`` / ``too_wide`` in
    apstools ``plans/alignment.py`` (same in 1.7.9 and 1.8.1).  The tune
    stores its new center only on success, so an unsuccessful run leaves the
    previous center in place.  The reasons are apstools' own wording.

    Args:
        stats: Output of :func:`signal_stats`.
        peak_factor: (max - min) / (mean - min) must exceed this.
        width_factor: fwhm must not exceed this fraction of the x range.

    Returns:
        (success, reasons); reasons is empty on success.
    """
    try:
        denominator = stats["mean_y"] - stats["min_y"]
        strong = denominator != 0 and abs((stats["max_y"] - stats["min_y"]) / denominator) > peak_factor
    except (KeyError, TypeError):
        strong = False
    try:
        too_wide = stats["fwhm"] > width_factor * (stats["max_x"] - stats["min_x"])
    except (KeyError, TypeError):
        too_wide = True
    width_zero = stats.get("fwhm") == 0
    sigma_zero = stats.get("sigma", 0) == 0
    reasons = []
    if not strong:
        reasons.append("No strong peak found.")
    if too_wide:
        reasons.append("Peak is too wide.")
    if width_zero:
        reasons.append("FWHM is zero.")
    if sigma_zero:
        reasons.append("Computed peak sigma is zero.")
    return not reasons, reasons


# ---------------------------------------------------------------------------
# aievaluator tune QC (aievaluator/checks/tunes.py), ported unchanged
# ---------------------------------------------------------------------------

def peak_metrics(x, y) -> dict | None:
    """Compute peak_x, centroid_com, fwhm, snr, scan_range.

    Ported unchanged from aievaluator ``checks/tunes.py`` (2026-09): the data
    are sorted by x; ``centroid_com`` uses min-subtracted weights; fwhm is
    taken between the outermost points at or above half maximum, interpolated
    outwards; snr is (max - median(edges)) / std(edges) over the outer 20 % of
    the points.

    Returns None if the arrays are too short or mismatched.
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.size < 3 or y.size < 3 or x.size != y.size:
        return None

    order = np.argsort(x)
    x = x[order]
    y = y[order]

    peak_idx = int(np.argmax(y))
    peak_x = float(x[peak_idx])
    y_max = float(np.max(y))
    y_min = float(np.min(y))

    weights = y - y_min
    total = float(np.sum(weights))
    centroid_com = float(np.sum(x * weights) / total) if total > 0 else peak_x

    half = (y_max + y_min) / 2.0
    above = y >= half
    if np.any(above):
        idx = np.where(above)[0]
        i_left, i_right = int(idx[0]), int(idx[-1])
        if i_left > 0 and y[i_left] != y[i_left - 1]:
            xl = x[i_left - 1] + (half - y[i_left - 1]) * (x[i_left] - x[i_left - 1]) / (
                y[i_left] - y[i_left - 1]
            )
        else:
            xl = float(x[i_left])
        if i_right < y.size - 1 and y[i_right + 1] != y[i_right]:
            xr = x[i_right] + (half - y[i_right]) * (x[i_right + 1] - x[i_right]) / (
                y[i_right + 1] - y[i_right]
            )
        else:
            xr = float(x[i_right])
        fwhm = float(abs(xr - xl))
    else:
        fwhm = float("nan")

    n_baseline = max(2, int(0.2 * x.size))
    half_n = n_baseline // 2
    baseline = np.concatenate([y[: half_n + 1], y[-(n_baseline - half_n):]])
    base_med = float(np.median(baseline))
    base_std = float(np.std(baseline))
    snr = float((y_max - base_med) / base_std) if base_std > 0 else float("inf")

    return {
        "peak_x": peak_x,
        "centroid_com": centroid_com,
        "fwhm": fwhm,
        "snr": snr,
        "scan_range": [float(x.min()), float(x.max())],
    }


def verdict_for(exit_status: str | None, metrics: dict | None, snr_min: float,
                fwhm_max_fraction: float, edge_fraction: float) -> tuple[str, str]:
    """Return (verdict, reason); verdict in {'good', 'bad', 'unknown'}.

    aievaluator's ``verdict_for``, unchanged except that it takes the run's
    exit status instead of aievaluator's scan dict.  The checks run in order;
    the first one that fails decides: exit status, snr, a half-max crossing,
    fwhm against the scan range, and the peak position within
    ``edge_fraction`` of either end of the scan.
    """
    if exit_status not in (None, "success"):
        return "bad", f"exit_status={exit_status}"
    if metrics is None:
        return "unknown", "no array data"

    span = metrics["scan_range"][1] - metrics["scan_range"][0]
    if metrics["snr"] < snr_min:
        return "bad", f"snr={metrics['snr']:.1f} < {snr_min}"
    if not np.isfinite(metrics["fwhm"]):
        return "bad", "no half-max crossing (no peak shape)"
    if span > 0 and metrics["fwhm"] > fwhm_max_fraction * span:
        return "bad", f"fwhm={metrics['fwhm']:.4g} > {fwhm_max_fraction:g}*range({span:.4g})"
    if span > 0:
        edge = edge_fraction * span
        if (
            metrics["peak_x"] - metrics["scan_range"][0] < edge
            or metrics["scan_range"][1] - metrics["peak_x"] < edge
        ):
            return "bad", f"peak_x={metrics['peak_x']:.4g} within {edge_fraction:.0%} of scan edge"
    return "good", ""


@dataclass(frozen=True)
class VerdictThresholds:
    """Thresholds of :func:`verdict_for`; defaults are aievaluator's
    (``config/instrument_usaxs.yaml``, ``checks.tunes``)."""

    snr_min: float = 5.0
    fwhm_max_fraction: float = 0.5
    edge_fraction: float = 0.05

    @classmethod
    def from_config(cls, cfg: Mapping | None) -> VerdictThresholds:
        """From the site config keys ``tune_verdict_*``; missing keys keep the defaults."""
        cfg = cfg or {}
        default = cls()
        return cls(
            snr_min=float(cfg.get("tune_verdict_snr_min", default.snr_min)),
            fwhm_max_fraction=float(cfg.get("tune_verdict_fwhm_max_fraction",
                                            default.fwhm_max_fraction)),
            edge_fraction=float(cfg.get("tune_verdict_edge_fraction", default.edge_fraction)),
        )


# ---------------------------------------------------------------------------
# One summary per scan, for tables, trends and exports
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class ScanSummary:
    """Everything the viewer shows about one scan's peak.

    Attributes:
        center: The instrument's centroid (apstools definition); None if
            unavailable.
        fwhm, sigma, x_at_max_y, max_y, min_y: apstools statistics.
        success: lineup2's success test (the tune stored ``center``);
            None when it could not be evaluated.
        reasons: lineup2's reasons when not successful.
        source: 'computed' (from x, y here) or 'stored' (the run's own
            ``signal_stats`` stream, written by apstools >= 1.7.10).
        centroid_com, snr: aievaluator metrics (snr may be inf: flat edges).
        verdict, verdict_reason: aievaluator's verdict.
    """

    center: float | None = None
    fwhm: float | None = None
    sigma: float | None = None
    x_at_max_y: float | None = None
    max_y: float | None = None
    min_y: float | None = None
    success: bool | None = None
    reasons: tuple[str, ...] = ()
    source: str = "computed"
    centroid_com: float | None = None
    snr: float | None = None
    verdict: str = "unknown"
    verdict_reason: str = ""


_STAT_FIELDS = ("center", "fwhm", "sigma", "x_at_max_y", "max_y", "min_y")


def _finite_or_none(value) -> float | None:
    try:
        value = float(value)
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


def _finite_pairs(x, y):
    """x, y as float arrays without the pairs where either is not finite.

    Arrays of different shape are returned unfiltered (the callers reject them).
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if x.shape != y.shape:
        return x, y
    keep = np.isfinite(x) & np.isfinite(y)
    return x[keep], y[keep]


def _stored_success(value) -> bool | None:
    """lineup2's stored success flag; None (unknown) when missing, NaN or unreadable.

    The flag arrives through the ``signal_stats`` stream as a number (1.0 /
    0.0) or a bool; ``bool(nan)`` would read a missing value as success.
    """
    if value is None:
        return None
    if isinstance(value, str):
        return {"true": True, "1": True, "false": False, "0": False}.get(value.strip().lower())
    try:
        number = float(value)
    except (TypeError, ValueError):
        return None
    return None if not math.isfinite(number) else number != 0


def summarize(x, y, exit_status: str | None = None,
              thresholds: VerdictThresholds | None = None,
              stored: Mapping | None = None) -> ScanSummary:
    """Analyse one scan; never raises on bad data (fields become None).

    Args:
        x, y: The scan's data.
        exit_status: The run's exit status (for the verdict).
        thresholds: Verdict thresholds; default aievaluator's.
        stored: Statistics the run stored itself (keys as in apstools:
            centroid, fwhm, sigma, x_at_max_y, max_y, min_y, success); when
            given they take precedence over the values computed here.  A
            stored ``success`` that is missing (None) or NaN means unknown:
            ``success`` becomes None, never True.

    Non-finite (x, y) pairs are dropped before the aievaluator metrics too,
    as :func:`signal_stats` drops them (a deviation from aievaluator, which
    would call a scan with one NaN point "bad"; code review 2026-12, S6).
    """
    thresholds = thresholds or VerdictThresholds()
    values: dict = {}
    success, reasons = None, ()
    try:
        stats = signal_stats(x, y)
    except ValueError:
        stats = None
    if stats is not None:
        values = {"center": stats.get("centroid"), "fwhm": stats.get("fwhm"),
                  "sigma": stats.get("sigma"), "x_at_max_y": stats.get("x_at_max_y"),
                  "max_y": stats.get("max_y"), "min_y": stats.get("min_y")}
        ok, why = lineup_success(stats)
        success, reasons = ok, tuple(why)
    source = "computed"
    if stored:
        source = "stored"
        named = dict(stored)
        if "centroid" in named:
            named["center"] = named.pop("centroid")
        for key in _STAT_FIELDS:
            if key in named:
                values[key] = named[key]
        if "success" in named:
            success = _stored_success(named["success"])
            reasons = reasons if success is False else ()
    metrics = peak_metrics(*_finite_pairs(x, y))
    verdict, why = verdict_for(exit_status, metrics, thresholds.snr_min,
                               thresholds.fwhm_max_fraction, thresholds.edge_fraction)
    return ScanSummary(
        **{key: _finite_or_none(values.get(key)) for key in _STAT_FIELDS},
        success=success,
        reasons=reasons,
        source=source,
        centroid_com=_finite_or_none(metrics["centroid_com"]) if metrics else None,
        snr=(None if metrics is None or math.isnan(metrics["snr"]) else metrics["snr"]),
        verdict=verdict,
        verdict_reason=why,
    )

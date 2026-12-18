"""Compare two reductions of the same sample (e.g. original vs re-reduced copy).

Numbers an agent can reason with instead of a picture: the common Q range,
the median ratio I_b / I_a with its spread, the median ratio per Q decade
(so "only high Q changed" is visible), the fraction of points that moved by
more than 2 combined sigma, and which provenance keys differ (blank,
thickness, desmearing method, ...).

Curve b is interpolated onto the Q points of curve a inside the common range,
linearly in log Q – log I, using positive intensities only (points with
I <= 0, e.g. over-subtracted, are counted and left out).

Core module: numpy and h5py (via ``scan_info``).
"""

from __future__ import annotations

import math
from typing import Any

import numpy as np

from .scan_info import read_reduced_curve, read_scan_info

# Provenance keys that differ between any two runs and say nothing about the reduction.
_IGNORED_PROVENANCE = frozenset({"date"})


def compare_reductions(path_a: str, file_a: str, path_b: str, file_b: str,
                       smeared: bool = False) -> dict[str, Any]:
    """Compare the reduced curves (desmeared by default) of two files.

    Raises:
        ValueError: A file has no reduced data, or the Q ranges do not overlap.
    """
    a = read_reduced_curve(path_a, file_a, smeared)
    b = read_reduced_curve(path_b, file_b, smeared)
    for curve, name in ((a, file_a), (b, file_b)):
        if curve is None:
            raise ValueError(f"{name} holds no reduced {'SMR' if smeared else ''} data")
    info_a, info_b = read_scan_info(path_a, file_a), read_scan_info(path_b, file_b)
    result = {
        "a": _describe(file_a, a, info_a.provenance),
        "b": _describe(file_b, b, info_b.provenance),
        "provenance_differences": provenance_differences(info_a.provenance, info_b.provenance),
    }
    result.update(compare_curves(a["Q"], a["I"], a["Idev"], b["Q"], b["I"], b["Idev"]))
    return result


def compare_curves(qa, ia, ea, qb, ib, eb) -> dict[str, Any]:
    """The numerical comparison of curve b against curve a (see module docstring)."""
    qa, ia, ea = (np.asarray(x, dtype=float) for x in (qa, ia, ea))
    qb, ib, eb = (np.asarray(x, dtype=float) for x in (qb, ib, eb))
    good_b = np.isfinite(qb) & np.isfinite(ib) & (qb > 0) & (ib > 0)
    if good_b.sum() < 2:
        raise ValueError("curve b has fewer than two positive points")
    order = np.argsort(qb[good_b])
    qb_s, ib_s = qb[good_b][order], ib[good_b][order]
    eb_s = eb[good_b][order]
    lo, hi = max(np.nanmin(qa[qa > 0]), qb_s[0]), min(np.nanmax(qa), qb_s[-1])
    if not lo < hi:
        raise ValueError("the two curves have no common Q range")
    in_range = np.isfinite(qa) & np.isfinite(ia) & (qa >= lo) & (qa <= hi)
    positive = in_range & (ia > 0)
    q = qa[positive]
    i_a = ia[positive]
    i_b = np.exp(np.interp(np.log(q), np.log(qb_s), np.log(ib_s)))
    ratio = i_b / i_a
    sigma = np.sqrt(np.nan_to_num(ea[positive]) ** 2
                    + np.nan_to_num(np.interp(q, qb_s, eb_s)) ** 2)
    moved = np.abs(i_b - i_a) > 2 * sigma
    return {
        "q_overlap": [float(lo), float(hi)],
        "n_compared": int(q.size),
        "n_skipped_nonpositive": int(in_range.sum() - positive.sum()),
        "identical": bool(q.size and np.allclose(i_a, i_b, rtol=1e-9, atol=0)),
        "median_ratio_b_over_a": _round(np.median(ratio)) if q.size else None,
        "ratio_p10_p90": ([_round(np.percentile(ratio, 10)), _round(np.percentile(ratio, 90))]
                          if q.size else None),
        "fraction_beyond_2sigma": _round(moved.mean()) if q.size else None,
        "ratio_by_decade": _ratio_by_decade(q, ratio),
    }


def provenance_differences(a: dict, b: dict) -> dict[str, list]:
    """``{key: [value_a, value_b]}`` for provenance keys that differ (missing = None)."""
    differences = {}
    for key in sorted(set(a) | set(b)):
        if key in _IGNORED_PROVENANCE:
            continue
        va, vb = a.get(key), b.get(key)
        if not _same(va, vb):
            differences[key] = [va, vb]
    return differences


def _describe(filename: str, curve: dict, provenance: dict) -> dict[str, Any]:
    q = curve["Q"][np.isfinite(curve["Q"]) & (curve["Q"] > 0)]
    return {
        "file": filename, "entry": curve["entry"], "n_points": int(curve["Q"].size),
        "q_range": [float(q.min()), float(q.max())] if q.size else None,
        "blank_file": provenance.get("blank_file"),
        "reduction_client": provenance.get("reduction_client"),
        "reduction_note": provenance.get("reduction_note"),
    }


def _ratio_by_decade(q: np.ndarray, ratio: np.ndarray) -> list[dict[str, Any]]:
    if not q.size:
        return []
    rows = []
    for decade in range(math.floor(np.log10(q.min())), math.floor(np.log10(q.max())) + 1):
        lo, hi = 10.0 ** decade, 10.0 ** (decade + 1)
        mask = (q >= lo) & (q < hi)
        if mask.any():
            rows.append({"q_from": lo, "q_to": hi, "n": int(mask.sum()),
                         "median_ratio": _round(np.median(ratio[mask]))})
    return rows


def _same(a: Any, b: Any) -> bool:
    if isinstance(a, float) and isinstance(b, float):
        return math.isclose(a, b, rel_tol=1e-9) or (math.isnan(a) and math.isnan(b))
    return a == b


def _round(value: float) -> float:
    return float(f"{float(value):.4g}")

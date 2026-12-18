"""Good / bad verdicts for recent tune scans (aievaluator's ``check_tunes``).

A thin layer over the scan viewer core: ``scan_data`` finds and downloads the
runs from Tiled, ``scan_analysis`` computes the instrument's peak statistics
and aievaluator's verdict. Nothing here talks to Tiled directly.
"""

from __future__ import annotations

import datetime
import time
from collections.abc import Iterable

from .. import config as site_config
from ..scan_analysis import VerdictThresholds
from ..scan_data import fetch_scan, find_runs, load_registry
from ..tiled_client import TiledClient


def tune_verdicts(plans: Iterable[str] | None = None, hours: float = 24.0, limit: int = 20,
                  cfg: dict | None = None, client: TiledClient | None = None) -> list[dict]:
    """Analyse the newest tune / find scans.

    Args:
        plans: Plan names; default every ``tune`` and ``find`` plan in the
            scan registry (site config ``scan_plans``).
        hours: How far back to search.
        limit: Most runs analysed (newest first).
        cfg: Site config; default :func:`matilda.config.load_config`.
        client: Tiled client; default one built from the site config.

    Returns:
        One dict per run, newest first: plan, scan_id, uid, time, exit_status,
        x_field, y_field, energy_keV, center, fwhm, snr, max_y, verdict,
        verdict_reason, source ('computed' or 'stored').

    Raises:
        ValueError: A plan name that is not in the scan registry.
        matilda.tiled_client.TiledUnavailable, TiledAuthError: Tiled unusable.
    """
    cfg = cfg if cfg is not None else site_config.load_config()
    registry = load_registry(cfg)
    if plans is None:
        names = registry.plan_names(kinds=("tune", "find"))
    else:
        names = list(plans)
        unknown = [n for n in names if n not in registry]
        if unknown:
            raise ValueError(f"unknown plan(s) {unknown}; known: {registry.plan_names()}")
    client = client or TiledClient.from_config(cfg)
    thresholds = VerdictThresholds.from_config(cfg)
    runs = find_runs(client, names, since=time.time() - hours * 3600, max_runs=limit)
    rows = []
    for run in runs:
        row = {
            "plan": run.plan_name, "scan_id": run.scan_id, "uid": run.uid,
            "time": (datetime.datetime.fromtimestamp(run.time).isoformat(timespec="seconds")
                     if run.time else None),
            "exit_status": run.exit_status,
        }
        scan = fetch_scan(client, run, registry.get(run.plan_name))
        if scan is None:
            rows.append(row | {"verdict": "unknown", "verdict_reason": "no usable data"})
            continue
        summary = scan.analyse(thresholds)
        rows.append(row | {
            "x_field": scan.x_field, "y_field": scan.y_field, "energy_keV": scan.energy_keV,
            "center": summary.center, "fwhm": summary.fwhm, "snr": summary.snr,
            "max_y": summary.max_y, "verdict": summary.verdict,
            "verdict_reason": summary.verdict_reason, "source": summary.source,
        })
    return rows

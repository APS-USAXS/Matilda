"""The MCP tools as plain functions (no MCP import; ``server.py`` registers them).

Each function calls one public core API and returns JSON data. Errors are
raised (``ToolError`` or ordinary exceptions) and turned into
``{"error", "code", "suggestion"}`` by ``_mcp_common.safe_tool`` in the
server, so these functions stay testable on their own.

Tool groups (plans/mcp_server.md §4): this first slice has the read-only
``instrument`` and ``scans`` groups; the reduction groups follow.
"""

from __future__ import annotations

from collections import defaultdict
from typing import Any

from .. import config as site_config
from ..instrument import check, render_markdown
from ..instrument.tunes import tune_verdicts

TOOL_GROUPS: dict[str, tuple[str, ...]] = {
    "instrument": ("matilda_instrument_status", "matilda_fitness_report"),
    "scans": ("matilda_list_scans",),
}

MAX_SCANS = 100


def instrument_status(group: str = "all", components: list[str] | None = None,
                      include_readings: bool = False) -> dict[str, Any]:
    """Judge the instrument from live EPICS PVs (read-only)."""
    result = check(group, components=components)
    data = result.to_dict()
    if not include_readings:
        data.pop("readings")
    return data


def fitness_report() -> dict[str, Any]:
    """The front-to-back fitness report as Markdown, plus its status and problems."""
    result = check("all")
    return {
        "status": result.status,
        "generated_at": result.generated_at,
        "station": result.station,
        "problems": [f"{f.component}: {f.message}" for f in result.problems],
        "report_markdown": render_markdown(result),
    }


def list_scans(plans: list[str] | None = None, hours: float = 24.0,
               limit: int = 20) -> dict[str, Any]:
    """Recent tune / find scans with peak statistics and good/bad verdicts."""
    if hours <= 0:
        raise ValueError("hours must be > 0")
    if not 1 <= limit <= MAX_SCANS:
        raise ValueError(f"limit must be between 1 and {MAX_SCANS}")
    cfg = site_config.load_config()
    rows = tune_verdicts(plans, hours=hours, limit=limit, cfg=cfg)
    return {
        "n_scans": len(rows),
        "n_bad": sum(r["verdict"] == "bad" for r in rows),
        "hours": hours,
        "scans": rows,
        "warnings": _energy_warnings(rows, cfg["energy_tolerance_keV"]),
    }


def _energy_warnings(rows: list[dict], tol_keV: float) -> list[str]:
    """One warning per plan whose scans span more than the energy tolerance."""
    energies: dict[str, list[float]] = defaultdict(list)
    for row in rows:
        if row.get("energy_keV") is not None:
            energies[row["plan"]].append(row["energy_keV"])
    warnings = []
    for plan, values in sorted(energies.items()):
        if max(values) - min(values) > tol_keV:
            warnings.append(
                f"{plan}: X-ray energy differs between these scans "
                f"({min(values):.4f}–{max(values):.4f} keV, tolerance {tol_keV * 1000:.0f} eV); "
                f"do not compare their centers directly.")
    return warnings

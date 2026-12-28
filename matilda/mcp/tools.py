"""The MCP tools as plain functions (no MCP import; ``server.py`` registers them).

Each function calls public core APIs and returns JSON data. Errors are raised
(``ToolError`` or ordinary exceptions) and turned into
``{"error", "code", "suggestion"}`` by ``_mcp_common.safe_tool`` in the
server, so these functions stay testable on their own.

Paths go through ``PathPolicy("MATILDA")``: with ``MATILDA_DATA_ROOT`` set,
reads and copy-mode writes must stay inside it (and ``MATILDA_OUTPUT_ROOT``,
when that is set). Tool groups: plans/mcp_server.md §4.
"""

from __future__ import annotations

import os
from collections import defaultdict
from collections.abc import Mapping
from typing import Any

from .. import config as site_config
from ..blanks import find_blank_candidates
from ..compare import compare_reductions as _compare
from ..dose import dose_summary_text
from ..instrument import check, render_markdown
from ..instrument.tunes import tune_verdicts
from ..reduce import parameters_for
from ..rereduce import output_folder, rereduce_file
from ..scan_info import read_reduced_curve, read_scan_info
from ._mcp_common import PathPolicy, ToolError

TOOL_GROUPS: dict[str, tuple[str, ...]] = {
    "discovery": ("matilda_list_files", "matilda_inspect_file", "matilda_find_blanks"),
    "reduce": ("matilda_describe_parameters", "matilda_reduce"),
    "review": ("matilda_compare_reductions",),
    "instrument": ("matilda_instrument_status", "matilda_fitness_report"),
    "scans": ("matilda_list_scans",),
}

POLICY = PathPolicy("MATILDA")
SCAN_EXTENSIONS = (".h5", ".hdf", ".hdf5", ".nxs")
MAX_LISTED_FILES = 500
MAX_SCANS = 100
DEFAULT_MAX_FILES_PER_REDUCE = 20


# --- discovery ------------------------------------------------------------------------

def list_files(folder: str, technique: str | None = None, limit: int = 100) -> dict[str, Any]:
    """Scan files in one folder, newest scan number first, with their reduction state."""
    if not 1 <= limit <= MAX_LISTED_FILES:
        raise ValueError(f"limit must be between 1 and {MAX_LISTED_FILES}")
    root = POLICY.resolve_folder(folder)
    names = [n for n in sorted(os.listdir(root)) if n.lower().endswith(SCAN_EXTENSIONS)]
    infos = [read_scan_info(str(root), n) for n in names]
    if technique:
        infos = [i for i in infos if i.technique == technique]
    infos.sort(key=lambda i: (i.scan_number is not None, i.scan_number or 0, i.filename),
               reverse=True)
    return {
        "folder": str(root),
        "n_files": len(infos),
        "files": [_summary(i) for i in infos[:limit]],
        "truncated": len(infos) > limit,
    }


def inspect_file(path: str) -> dict[str, Any]:
    """Everything known about one scan file, and where its re-reduced copies are."""
    file = POLICY.resolve_file(path)
    info = read_scan_info(str(file.parent), file.name)
    data = info.to_dict()
    curve = read_reduced_curve(str(file.parent), file.name) if info.reduced else None
    if curve is not None:
        q = curve["Q"][curve["Q"] > 0]
        data["reduced_q_range"] = [float(q.min()), float(q.max())] if q.size else None
        data["reduced_n_points"] = int(curve["Q"].size)
    data["rereduced_copies"] = _rereduced_copies(str(file.parent), file.name)
    return data


def find_blanks(path: str, search_folders: list[str] | None = None) -> dict[str, Any]:
    """Candidate blanks for a sample: facts, problems and warnings (no ranking)."""
    file = POLICY.resolve_file(path)
    folders = [str(POLICY.resolve_folder(f)) for f in search_folders] if search_folders else None
    tolerance = site_config.load_config()["energy_tolerance_keV"]
    return find_blank_candidates(str(file.parent), file.name, folders, tolerance)


# --- reduce -----------------------------------------------------------------------------

def describe_parameters(technique: str) -> dict[str, Any]:
    """The reduction parameters for a technique: names, types, defaults, units, choices."""
    return {
        "technique": technique,
        "parameters": [p.describe(technique) for p in parameters_for(technique)],
        "note": "Pass these by name in matilda_reduce(parameters=...); anything not given "
                "keeps its default. thickness/transmission None = the file's own value.",
    }


def reduce(paths: list[str], note: str, blank_path: str | None = None,
           parameters: Mapping[str, Any] | None = None,
           per_file_parameters: Mapping[str, Mapping[str, Any]] | None = None,
           tag: str | None = None, in_place: bool = False,
           mcp_client: str | None = None) -> dict[str, Any]:
    """Re-reduce files (copy mode by default); see ``matilda.rereduce``."""
    if not paths:
        raise ValueError("paths is empty")
    limit = int(os.environ.get("MATILDA_MCP_MAX_FILES", DEFAULT_MAX_FILES_PER_REDUCE))
    if len(paths) > limit:
        raise ToolError("TOO_MANY_FILES", f"{len(paths)} files in one call; the limit is {limit}.",
                        f"Split the list into calls of at most {limit} files.")
    if not note or not note.strip():
        raise ToolError("NOTE_REQUIRED", "A reason (note) is required for every re-reduction.",
                        "Say why, e.g. 'user asked for desmearing method lake'.")
    if in_place and os.environ.get("MATILDA_MCP_ALLOW_IN_PLACE") != "1":
        raise ToolError("IN_PLACE_DISABLED",
                        "In-place re-reduction is disabled on this server.",
                        "Use the default copy mode; in place needs MATILDA_MCP_ALLOW_IN_PLACE=1 "
                        "set by beamline staff.")
    if tag is not None:
        PathPolicy.safe_name(tag)
    sources = [POLICY.resolve_file(p) for p in paths]
    blank = str(POLICY.resolve_file(blank_path)) if blank_path else None
    output_root = str(POLICY.output_root) if POLICY.output_root else None
    if not in_place:
        for src in sources:                              # check every target before writing
            POLICY.resolve(output_folder(str(src.parent), tag, output_root), must_exist=False)
    per_file = {str(POLICY.resolve_file(k)): dict(v) for k, v in (per_file_parameters or {}).items()}
    tolerance = site_config.load_config()["energy_tolerance_keV"]

    results = []
    for src in sources:
        params = {**(parameters or {}), **per_file.get(str(src), {})}
        results.append(rereduce_file(str(src), note, blank=blank, params=params, tag=tag,
                                     output_root=output_root, in_place=in_place,
                                     mcp_client=mcp_client,
                                     energy_tolerance_keV=tolerance).to_dict())
    return {
        "n_files": len(results),
        "n_calibrated": sum(r["status"] == "calibrated" for r in results),
        "n_failed": sum(r["status"] == "failed" for r in results),
        "in_place": in_place,
        "output_folders": sorted({os.path.dirname(r["output"]) for r in results if r["output"]}),
        "results": results,
    }


# --- review -----------------------------------------------------------------------------

def compare_reductions(path_a: str, path_b: str, smeared: bool = False) -> dict[str, Any]:
    """Compare two reductions of a sample (e.g. the original and a re-reduced copy)."""
    a, b = POLICY.resolve_file(path_a), POLICY.resolve_file(path_b)
    return _compare(str(a.parent), a.name, str(b.parent), b.name, smeared)


# --- instrument -------------------------------------------------------------------------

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


# --- scans ------------------------------------------------------------------------------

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


# --- helpers ----------------------------------------------------------------------------

def _summary(info) -> dict[str, Any]:
    prov = info.provenance
    return {
        "filename": info.filename, "technique": info.technique,
        "scan_number": info.scan_number, "sample_name": info.sample_name,
        "is_blank": info.is_blank, "time": info.time, "energy_keV": info.energy_keV,
        "counting_chain": info.counting_chain, "reduced": info.reduced,
        "reduction_stale": info.reduction_stale, "blank_file": prov.get("blank_file"),
        "reduction_client": prov.get("reduction_client"),
        "agent_reduced": bool(prov.get("agent_reduced")) if "agent_reduced" in prov else None,
        "dose": dose_summary_text(prov),
    }


def _rereduced_copies(folder: str, filename: str) -> list[str]:
    """Copies of ``filename`` under the sibling ``<folder>_rereduced`` tree."""
    base = output_folder(folder)
    copies = []
    if os.path.isdir(base):
        for dirpath, _dirs, files in os.walk(base):
            if filename in files:
                copies.append(os.path.join(dirpath, filename))
    return sorted(copies)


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


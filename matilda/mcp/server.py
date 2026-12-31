"""Stdio MCP server for Matilda (``matilda-mcp``).

Thin layer: every tool is one call into ``matilda.mcp.tools``, wrapped by
``_mcp_common.safe_tool`` so failures come back as
``{"error", "code", "suggestion"}`` instead of protocol errors. All tool
names carry the ``matilda_`` prefix (as ``pyirena_`` / ``bernardyn_``), stdout
belongs to the protocol and logging goes to stderr.

Run: ``matilda-mcp`` or ``python -m matilda.mcp.server``. Install the SDK with
``pip install 'matilda[mcp]'`` (and ``[epics]`` for the instrument tools).
Design: plans/mcp_server.md.
"""

from __future__ import annotations

import logging
import sys
from typing import Any

from ..instrument.definition import DefinitionError
from ..tiled_client import TiledAuthError, TiledUnavailable
from . import tools
from ._mcp_common import import_fastmcp, safe_tool

FastMCP, Image = import_fastmcp("pip install 'matilda[mcp]'")
from mcp.server.fastmcp import Context  # noqa: E402  (the SDK import is checked above)

INSTRUCTIONS = (
    "Matilda reduces and checks data of the APS 12-ID-E USAXS/SAXS/WAXS instrument. "
    "All tool names start with 'matilda_'. A failure comes back as {error, code, suggestion}: "
    "read the suggestion before retrying.\n\n"
    "RE-REDUCTION. Most requests are routine: the user wants a specific change (another "
    "desmearing method, a corrected thickness, a transmission or Qmin override, a different "
    "blank). Do exactly that; do not second-guess a clear request. Workflow: "
    "matilda_list_files(folder) or matilda_inspect_file(path) to see what a file is and how it "
    "was reduced (its provenance: blank, thickness, Qmin, desmearing); "
    "matilda_find_blanks(path) for candidate blanks with problems and warnings (it does not "
    "rank them: when several are valid, ask the user); matilda_describe_parameters(technique) "
    "for parameter names, defaults and choices; then matilda_reduce(paths, note, ...). "
    "matilda_reduce is the only tool that writes files. Tell the user what you will change and "
    "get their agreement before calling it. 'note' is required: say why, in the user's terms. "
    "By default it never touches the originals: it copies each file (and its blank) into a "
    "sibling '<folder>_rereduced' folder (or '<folder>_rereduced/<tag>' for alternatives) and "
    "reduces the copy; the result records that an AI agent did it. Do not ask for in_place "
    "unless beamline staff enabled it. After reducing, run "
    "matilda_compare_reductions(original, copy) and report what changed and where in Q "
    "(ratio_by_decade); a different blank typically changes high Q most.\n\n"
    "INSTRUMENT (live EPICS, read-only): matilda_instrument_status(group) judges 'beam' "
    "(ring, shutters), 'energy' (undulator vs mono, harmonic, mirror stripe), 'flux' or 'all'. "
    "Each finding is ok / problem / info / unreadable and states its own limits; quote them. "
    "Overall 'unreachable' means PVs could not be read (Channel Access or IOC), not that the "
    "beam is down. matilda_fitness_report() returns the full front-to-back report as Markdown; "
    "Matilda never saves it, so if the user wants it kept, save it with your own file tools. "
    "Limits are being revised for the next cycle: a problem right at a limit may be a stale "
    "limit.\n\n"
    "SCANS (Tiled, read-only): matilda_list_scans(plans, hours, limit) lists recent tune and "
    "find scans newest first with the instrument's centroid ('center'), FWHM, SNR and a "
    "good/bad verdict with its reason. Do not compare centers across an energy change; the "
    "result's 'warnings' say when that happened.\n\n"
    "PLANNING (read-only, writes nothing): matilda_simulate(blank, model_path, thickness_mm, "
    "...) predicts what USAXS, SAXS or WAXS will record for a sample, before it is measured. "
    "blank: a reference id from matilda_list_reference_blanks() or a raw blank scan file; it "
    "sets the technique, energy and instrument. model_path: the user's model of their sample "
    "ON ABSOLUTE SCALE (a pyIrena Modeling or Unified fit result, or a reduced measurement of "
    "a similar sample). Never invent a model or a composition: if the user has no model, say "
    "they need one (pyIrena Modeling) and stop. Transmission: given, or formula + density "
    "(ask the user), or taken from a reduced model file. Report q_range (reduction Qmin, "
    "range of signal above 2 sigma), ratio_by_decade (near 1 = indistinguishable from the "
    "blank), the transmission and optimum thickness, and multiple_scattering: above 10 % "
    "suggest the thinner thickness it gives; when dominated_by_low_q is true the probability "
    "is a lower bound and may be much larger. Quote the warnings. 'dose' is the radiation dose "
    "of the planned measurement (water assumed without a formula). companions=true adds the "
    "same sample on the other instruments, to say which technique covers which Q range.\n\n"
    "Elsewhere: arbitrary PV reads -> epics-mcp; reading reduced I(Q) arrays, plotting "
    "(pyirena_plot_iq with the original and the copy), merging USAXS with SAXS and fitting -> "
    "pyirena-mcp; publication figures -> bernardyn-mcp."
)

mcp = FastMCP("matilda", instructions=INSTRUCTIONS)

_guard = safe_tool({
    TiledUnavailable: ("TILED_UNREACHABLE",
                       "Tiled is reachable on the APS network or VPN only; check tiled_server "
                       "in ~/.matilda/config.json."),
    TiledAuthError: ("TILED_AUTH", "The Tiled server refused the credentials."),
    DefinitionError: ("DEFINITION",
                      "Fix or remove the instrument override file (~/.matilda/instrument.json "
                      "or MATILDA_INSTRUMENT)."),
})


def _client_name(ctx: Context | None) -> str | None:
    """'name version' of the MCP client from the initialize handshake, if known."""
    try:
        info = ctx.session.client_params.clientInfo
        return f"{info.name} {info.version}".strip()
    except Exception:  # noqa: BLE001 - provenance nicety, never a failure
        return None


# --- discovery ------------------------------------------------------------------------

@mcp.tool()
@_guard
def matilda_list_files(folder: str, technique: str | None = None,
                       limit: int = 100) -> dict[str, Any]:
    """Discovery: scan files in a folder, newest scan number first (read-only).

    Each file: technique (Flyscan, StepScan, SAXS, WAXS), scan number, sample name, is_blank,
    time, energy, counting chain, reduced, reduction_stale, blank_file used,
    reduction_client and agent_reduced. technique filters; limit 1-500.
    """
    return tools.list_files(folder, technique, limit)


@mcp.tool()
@_guard
def matilda_inspect_file(path: str) -> dict[str, Any]:
    """Discovery: everything known about one scan file (read-only).

    Technique, scan number, time, energy, counting chain, detector distance, raw thickness,
    reduction state and the full reduction provenance (blank, transmission, thickness, Qmin,
    desmearing, who reduced it and why), the reduced Q range, and any re-reduced copies.
    """
    return tools.inspect_file(path)


@mcp.tool()
@_guard
def matilda_find_blanks(path: str, search_folders: list[str] | None = None) -> dict[str, Any]:
    """Discovery: candidate blanks for a sample, nearest in time first (read-only).

    Each candidate: scan number, time, minutes_from_sample (negative = before), energy,
    counting chain, daemon_choice (the automatic rule's pick), used_now (the current
    reduction's blank), compatible, problems (would fail or be invalid) and warnings
    (probably wrong). Not ranked beyond that. search_folders: default the sample's folder.
    """
    return tools.find_blanks(path, search_folders)


# --- reduce -----------------------------------------------------------------------------

@mcp.tool()
@_guard
def matilda_describe_parameters(technique: str) -> dict[str, Any]:
    """Reduce: parameters for 'Flyscan', 'StepScan', 'SAXS' or 'WAXS' (read-only).

    Name, type, unit, default, allowed choices and a one-line meaning for each.
    """
    return tools.describe_parameters(technique)


@mcp.tool()
@_guard
def matilda_reduce(paths: list[str], note: str, blank_path: str | None = None,
                   parameters: dict[str, Any] | None = None,
                   per_file_parameters: dict[str, dict[str, Any]] | None = None,
                   tag: str | None = None, in_place: bool = False,
                   ctx: Context | None = None) -> dict[str, Any]:
    """Reduce: re-reduce scan files. WRITES FILES; get the user's agreement first.

    paths: up to 20 scan files. note: why (required, stored in the file). blank_path: the
    blank to use; default the automatic rule. parameters: e.g. {"thickness": 1.2,
    "desmear_method": "lake"} (see matilda_describe_parameters); per_file_parameters:
    {path: {...}} for per-sample values such as thickness. Copy mode: originals are never
    changed; copies go to '<folder>_rereduced' (or '<folder>_rereduced/<tag>'). in_place
    only when beamline staff enabled it. Per file: output path, status (calibrated /
    uncalibrated / failed), blank used, provenance, Q range, warnings or error.
    """
    return tools.reduce(paths, note, blank_path, parameters, per_file_parameters, tag,
                        in_place, mcp_client=_client_name(ctx))


# --- review -----------------------------------------------------------------------------

@mcp.tool()
@_guard
def matilda_compare_reductions(path_a: str, path_b: str, smeared: bool = False) -> dict[str, Any]:
    """Review: compare two reductions of a sample, e.g. original vs re-reduced copy (read-only).

    Common Q range, median ratio b/a with 10-90 % spread, ratio_by_decade (where in Q it
    changed), fraction of points moved beyond 2 sigma, identical flag, and
    provenance_differences (which reduction settings differ). smeared: compare the
    slit-smeared (_SMR) USAXS data instead of the desmeared.
    """
    return tools.compare_reductions(path_a, path_b, smeared)


# --- instrument -------------------------------------------------------------------------

@mcp.tool()
@_guard
def matilda_instrument_status(group: str = "all", components: list[str] | None = None,
                              include_readings: bool = False) -> dict[str, Any]:
    """Instrument: judge the 12-ID-E instrument from live EPICS PVs (read-only).

    group: 'beam' (ring current, A/E shutters), 'energy' (undulator offset from mono,
    harmonic, mirror stripe, mono), 'flux' (upstream diode) or 'all' (12 components front to
    back). components: explicit component names instead of a group (ring, undulator,
    a_shutter, wbs, mirror, mono, slit3, e_shutter, flux, usaxs_slits, guard_slits, hutch).
    Returns status ok / problem / unreachable and findings
    {component, item, status, message, value, limits, pvs}. include_readings adds the raw
    PV readings.
    """
    return tools.instrument_status(group, components, include_readings)


@mcp.tool()
@_guard
def matilda_fitness_report() -> dict[str, Any]:
    """Instrument: the full front-to-back fitness report (Markdown) with status and problems.

    Read-only; nothing is written. Save report_markdown yourself if the user wants it kept.
    """
    return tools.fitness_report()


# --- scans ------------------------------------------------------------------------------

@mcp.tool()
@_guard
def matilda_list_scans(plans: list[str] | None = None, hours: float = 24.0,
                       limit: int = 20) -> dict[str, Any]:
    """Scans: recent tune / find scans from Tiled with peak statistics and verdicts.

    plans: e.g. ['tune_ar', 'tune_mr']; default every tune and find plan (tune_mr, tune_ar,
    tune_a2rp, tune_dx, tune_dy, find_mr, find_ar, find_a2rp). hours: how far back.
    limit: most scans, 1-100, newest first. Each scan: plan, scan_id, time, exit_status,
    energy_keV, center (the instrument's centroid, the value the tune moves to), fwhm, snr,
    max_y, verdict (good / bad / unknown) and verdict_reason.
    """
    return tools.list_scans(plans, hours, limit)


# --- plan -------------------------------------------------------------------------------

@mcp.tool()
@_guard
def matilda_list_reference_blanks() -> dict[str, Any]:
    """Plan: the reference blanks for matilda_simulate (read-only).

    Each: id, technique (Flyscan, StepScan, SAXS, WAXS), energy_keV, slit_length (USAXS),
    q_range, chain, date measured and notes (which setup it stands for). A raw blank scan
    file can always be used instead.
    """
    return tools.list_reference_blanks()


@mcp.tool()
@_guard
def matilda_simulate(blank: str, model_path: str, thickness_mm: float,
                     model_curve: str | None = None, transmission: float | None = None,
                     formula: str | None = None, density: float | None = None,
                     exposure_s: float | None = None, n_points: int = 150,
                     q_unit: str = "1/angstrom", companions: bool = False,
                     flat_background: float | None = None) -> dict[str, Any]:
    """Plan: predict what the instrument will record for a sample. Read-only.

    blank: reference id (matilda_list_reference_blanks) or a raw blank scan file; sets the
    technique and energy. model_path: model or data file ON ABSOLUTE SCALE (pyIrena
    Modeling / Unified fit, reduced NXcanSAS, Q I [sigma] ASCII with q_unit); model_curve:
    one of available_curves (default: a pinhole model). thickness_mm. transmission (0-1), or
    formula (e.g. 'SiO2', 'kapton') + density in the beam (g/cm3); a reduced model file
    supplies T otherwise (scaled to thickness_mm; transmission_source 'model file').
    exposure_s changes the uncertainties and the dose. companions: also predict on the same
    blank on the other instruments (USAXS/SAXS/WAXS; q_range, ratio_by_decade, dose each).
    flat_background: flat instrument background E in blank units, which the sample does not
    attenuate (S = T*(B + K*d*I) + (1-T)*E); default from the blank (USAXS: mean of its last 6
    points, SAXS/WAXS: 0); leave unset unless the user gives it.
    Returns sample (T, mu,
    optimum thickness), multiple_scattering (probability, exceeds_limit,
    thickness_for_limit_mm, dominated_by_low_q), q_range (reduction_qmin, signal_start_q,
    signal_end_q), flat_background (E, reduced_excess_per_cm, crossover_q), ratio_by_decade, dose (of this measurement; water assumed without a
    formula), curves (as_measured: blank and sample; reduced: I, sigma; at most n_points
    each), warnings and notes.
    """
    return tools.simulate(blank, model_path, thickness_mm, model_curve, transmission, formula,
                          density, exposure_s, n_points, q_unit, companions,
                          flat_background=flat_background)


def main() -> None:
    """Run over stdio; logging goes to stderr so stdout stays clean for the protocol."""
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s",
                        stream=sys.stderr)
    mcp.run()


if __name__ == "__main__":  # pragma: no cover
    main()

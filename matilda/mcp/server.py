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

INSTRUCTIONS = (
    "Matilda reduces and checks data of the APS 12-ID-E USAXS/SAXS/WAXS instrument. "
    "All tool names start with 'matilda_'. Every tool is read-only unless its description "
    "says otherwise. A failure comes back as {error, code, suggestion}: read the suggestion "
    "before retrying.\n\n"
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
    "For arbitrary PV reads use the epics-mcp server; for reading reduced I(Q) data, merging "
    "and fitting use pyirena-mcp; for figures use bernardyn-mcp."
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


# --- instrument ---------------------------------------------------------------------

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


# --- scans ----------------------------------------------------------------------------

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


def main() -> None:
    """Run over stdio; logging goes to stderr so stdout stays clean for the protocol."""
    logging.basicConfig(level=logging.INFO, format="%(levelname)s %(name)s: %(message)s",
                        stream=sys.stderr)
    mcp.run()


if __name__ == "__main__":  # pragma: no cover
    main()

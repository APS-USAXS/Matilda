# Matilda MCP server (`matilda-mcp`)

A local stdio [MCP](https://modelcontextprotocol.io) server that lets an AI
agent (Claude Code, Claude Desktop, AIDA) use Matilda: check the instrument,
look at tune scans, and — in the next slice — re-reduce data for a user. It
follows the conventions of `pyirena-mcp` and `bernardyn-mcp`: `matilda_`
tool prefix, stdout for the protocol, logging on stderr, failures returned
as `{"error", "code", "suggestion"}`. Design: [`plans/mcp_server.md`](../plans/mcp_server.md).

**Status:** first slice — the read-only instrument and scan tools. The
re-reduction tools (`matilda_reduce` and friends) are next.

## Install

```bash
conda activate matilda
pip install -e ".[mcp,epics]"     # mcp 1.x SDK + pyepics for the instrument tools
which matilda-mcp                 # the path to put in the client configuration
```

## Connect a client

**Claude Code** (VS Code extension or terminal): a `.mcp.json` in the
project folder, or in your user configuration:

```json
{
  "mcpServers": {
    "matilda": {
      "command": "/opt/miniconda3/envs/matilda/bin/matilda-mcp",
      "env": {
        "EPICS_CA_AUTO_ADDR_LIST": "NO",
        "EPICS_CA_ADDR_LIST": "10.54.122.102:16661 10.54.122.63:16661"
      }
    }
  }
}
```

From a terminal the same is
`claude mcp add matilda -e EPICS_CA_AUTO_ADDR_LIST=NO -e "EPICS_CA_ADDR_LIST=10.54.122.102:16661 10.54.122.63:16661" -- /opt/miniconda3/envs/matilda/bin/matilda-mcp`.

**Claude Desktop**: the same `mcpServers` entry in
`~/Library/Application Support/Claude/claude_desktop_config.json`.

Use the absolute path to `matilda-mcp`: clients do not activate conda
environments. The `env` block matters because clients started outside a
terminal do not read `~/.zshrc`; on the beamline machines the Channel Access
variables are usually already set and the block can be left out.

## Tools

| Group | Tool | Does |
|---|---|---|
| instrument | `matilda_instrument_status(group, components, include_readings)` | Judge the instrument from live EPICS: `beam`, `energy`, `flux` or `all` (12 components). Findings carry status, message, value, limits, PVs |
| instrument | `matilda_fitness_report()` | The front-to-back report as Markdown, with status and problems. Never written anywhere by Matilda |
| scans | `matilda_list_scans(plans, hours, limit)` | Recent tune / find scans from Tiled: instrument centroid, FWHM, SNR, good/bad verdict and reason; warns when energies differ |

All three are read-only. The instrument tools need Channel Access (see
[instrument-checks.md](instrument-checks.md)); the scan tool needs Tiled
(APS network or VPN).

Error codes: `BAD_ARGUMENT`, `TILED_UNREACHABLE`, `TILED_AUTH`, `DEFINITION`
(bad instrument override file), `NOT_FOUND`, `PATH_OUTSIDE_ROOT`, `INTERNAL`.
An instrument result with status `unreachable` is not an error: the tool
worked, the PVs could not be read.

## Agent guidance

The server's own `instructions` (sent at connection) explain the tools.
Domain knowledge for agents is in [`skills/`](../skills/):
`usaxs-instrument.md` (instrument digest). AIDA attaches these through its
Matilda preset (planned).

## Development

```bash
pytest tests/test_mcp.py          # tool logic, plumbing, drift guards (SDK tests skip without mcp)
python -m matilda.mcp.server      # run without the console script
```

Tool logic lives in `matilda/mcp/tools.py` as plain functions;
`matilda/mcp/server.py` only registers them. `matilda/mcp/_mcp_common.py` is
the plumbing meant to be shared byte-identical with the pyIrena and
Bernardyn servers. Adding a tool: a function in `tools.py`, a registration in
`server.py`, its name in `TOOL_GROUPS`, a mention in `INSTRUCTIONS`, a test.

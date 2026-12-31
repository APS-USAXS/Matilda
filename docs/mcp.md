# Matilda MCP server (`matilda-mcp`)

A local stdio [MCP](https://modelcontextprotocol.io) server that lets an AI
agent (Claude Code, Claude Desktop, AIDA) use Matilda: re-reduce data for a
user (another blank, thickness, Qmin, desmearing method), check the
instrument, and look at tune scans. It
follows the conventions of `pyirena-mcp` and `bernardyn-mcp`: `matilda_`
tool prefix, stdout for the protocol, logging on stderr, failures returned
as `{"error", "code", "suggestion"}`. Design: [`plans/mcp_server.md`](../plans/mcp_server.md).

**Status:** all eleven tools work, the latest being the two planning tools for the
scattering simulator; agent skills ship with the package; AIDA configures the server with `aida mcp add-matilda`.

## Install

```bash
conda activate matilda
pip install -e ".[mcp,epics]"     # mcp 1.x SDK + pyepics for the instrument tools
which matilda-mcp                 # the path to put in the client configuration
```

## Connect a client

**AIDA**: one command finds `matilda-mcp`, sets the Channel Access gateway
and the data root, asks you before every `matilda_reduce`, and installs the
skills (see AIDA's guide *Matilda and AIDA*):

```bash
aida mcp add-matilda --epics-addr "10.54.122.102:16661 10.54.122.63:16661" \
                     --data-root /path/to/USAXS_data
```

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
| discovery | `matilda_list_files(folder, technique, limit)` | Scan files in a folder, newest first: technique, scan number, energy, chain, reduced?, blank used, who reduced it |
| discovery | `matilda_inspect_file(path)` | One file in full: metadata, reduction provenance, reduced Q range, re-reduced copies |
| discovery | `matilda_find_blanks(path, search_folders)` | Candidate blanks: minutes from the sample, energy, chain, daemon's choice, blank in use, problems and warnings (no ranking) |
| reduce | `matilda_describe_parameters(technique)` | Parameter names, types, defaults, units, choices |
| reduce | `matilda_reduce(paths, note, blank_path, parameters, per_file_parameters, tag, in_place)` | **Writes files.** Re-reduce up to 20 files in copy mode; `note` required |
| review | `matilda_compare_reductions(path_a, path_b, smeared)` | Ratio overall and per Q decade, points beyond 2σ, provenance differences |
| instrument | `matilda_instrument_status(group, components, include_readings)` | Judge the instrument from live EPICS: `beam`, `energy`, `flux` or `all` (12 components). Findings carry status, message, value, limits, PVs |
| instrument | `matilda_fitness_report()` | The front-to-back report as Markdown, with status and problems. Never written anywhere by Matilda |
| scans | `matilda_list_scans(plans, hours, limit)` | Recent tune / find scans from Tiled: instrument centroid, FWHM, SNR, good/bad verdict and reason; warns when energies differ |
| plan | `matilda_list_reference_blanks()` | Reference blanks for planning: technique, energy, slit length, Q range, date measured, notes |
| plan | `matilda_simulate(blank, model_path, thickness_mm, model_curve, transmission, formula, density, exposure_s, n_points, q_unit, companions, flat_background)` | Predict what USAXS / SAXS / WAXS will record for a sample from a model on absolute scale: T, μ and optimum thickness, multiple scattering, reduction Qmin and range of signal, flat instrument background, ratio per Q decade, dose, decimated curves; `companions=true` adds the same sample on the other instruments |

Only `matilda_reduce` writes; the planning tools read their files read-only. The instrument tools need Channel Access (see
[instrument-checks.md](instrument-checks.md)); the scan tool needs Tiled
(APS network or VPN).

### Re-reduction in copy mode

`matilda_reduce` never changes the originals. It copies each scan file (and
its blank) into a sibling folder and reduces the copy:

```
<user folder>/usaxs/S12_0042.h5                 untouched
<user folder>/usaxs_rereduced/S12_0042.h5       raw copy + new reduction
<user folder>/usaxs_rereduced/<tag>/S12_0042.h5 an alternative (tag="lake", ...)
```

Every copy records that an AI agent reduced it: `reduction_client =
matilda-mcp`, `agent_reduced = 1`, `reduction_note` (the agent's reason),
`mcp_client`, `source_file`, and what the original's reduction used
(`previous_blank_file`, `previous_reduction_date`). An explicit blank is
checked first: a different technique (even fly vs step scan) or counting
chain refuses the run; a different energy is a warning in the result.

Each result also carries a `dose` summary, which is the radiation dose of
that measurement (see [radiation-dose.md](radiation-dose.md)). The
`sample_formula` and `sample_density` parameters give the sample's chemistry
for the dose. They do not change I(Q).

### Planning a measurement

`matilda_simulate` is the MCP face of the USAXS scattering simulator
([scattering-simulator.md](scattering-simulator.md)). `blank` is a reference
id or a raw blank scan file; it fixes technique, energy and instrument.
`model_path` is the user's model on absolute scale, typically a pyIrena
Modeling or Unified fit result. Neither tool writes anything. There are no
built-in models, and the instructions tell the agent never to invent a model
or a composition. When neither `transmission` nor `formula` is given, a
Matilda-reduced model file supplies its measured T, scaled to the requested
thickness by Beer-Lambert (`transmission_source: "model file"`). The result
lists `available_curves` when the file holds several.

- **Dose:** `dose` is the radiation dose of the planned measurement (water
  assumed without a formula).
- **Companions:** `companions=true` adds a short result (Q range, ratio per
  decade, dose) for the same blank on the other instruments. These are
  reference blanks with the same name, or the same file in the sibling
  `_usaxs` / `_saxs` / `_waxs` folders, which must be inside the data root.

### Server settings (environment)

| Variable | Meaning |
|---|---|
| `MATILDA_DATA_ROOT` | Reads and copies must stay inside this folder (set it to the user or experiment folder, so the sibling `_rereduced` folder is inside too) |
| `MATILDA_OUTPUT_ROOT` | Put the `<folder>_rereduced` copies here instead of next to the originals |
| `MATILDA_MCP_MAX_FILES` | Most files per `matilda_reduce` call (default 20; one reduction takes about 0.5–2 s) |
| `MATILDA_MCP_ALLOW_IN_PLACE` | `1` lets `in_place=true` reduce the originals, as the GUI does (beamline staff only) |

Error codes: `BAD_ARGUMENT`, `NOTE_REQUIRED`, `MODEL_UNUSABLE` (model not on absolute scale, smeared for a pinhole blank, or unknown curve), `TRANSMISSION_NEEDED`, `TOO_MANY_FILES`,
`IN_PLACE_DISABLED`, `BLANK_INCOMPATIBLE`, `FILE_BUSY` (modified in the last
10 s), `UNKNOWN_TECHNIQUE`, `REDUCTION_FAILED`, `PATH_OUTSIDE_ROOT`,
`NOT_FOUND`, `TILED_UNREACHABLE`, `TILED_AUTH`, `DEFINITION` (bad
instrument override file), `INTERNAL`. In `matilda_reduce`, a failure of one
file is reported in its result and does not stop the others.
An instrument result with status `unreachable` is not an error: the tool
worked, the PVs could not be read.

## Agent guidance

The server's own `instructions` (sent at connection) explain the tools.
Three skills (Markdown files an agent host such as AIDA adds to the model's
context) ship inside the package, in [`matilda/skills/`](../matilda/skills/):

| Skill | For |
|---|---|
| `matilda-usage` | Working with a user: inspect first, agree before reducing, a note in the user's terms, compare and plot afterwards, where the copies are |
| `usaxs-rereduction` | The physics: user request → parameter, what each setting does, symptom → cause → change, what re-reduction cannot fix. **Draft, under review** |
| `usaxs-instrument` | Reading the instrument and tune-scan results |
| `experiment-planning` | Will my sample work? Using `matilda_simulate`: what it needs (never invent the model), reading Q range, ratio per decade, transmission and multiple scattering. **Draft, under review** |

They are package data, so a normal `pip install` has them too:
`python -c "import matilda, os; print(os.path.join(os.path.dirname(matilda.__file__), 'skills'))"`
prints the folder. `aida mcp add-matilda` installs `matilda-usage` and
`usaxs-rereduction` into `~/.aida/skills/` (never overwriting a copy you
edited); `experiment-planning` needs AIDA's installer to learn its name (an AIDA change, not done yet); `usaxs-instrument` follows when aievaluator, which installs a
skill of the same name, is retired.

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

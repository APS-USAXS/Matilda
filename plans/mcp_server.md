# Matilda MCP server — re-reduction and tune scans for AI agents

Status: **in progress** on branch `feature/mcp-server`. L1–L7 done 2026-12-18
(L1 partly: `_mcp_common.py` not yet in pyIrena); merge with the version bump next. Progress: §16.

| Date | Change |
|---|---|
| 2026-12-16 | First draft. |
| 2026-12-16 | JIL decisions folded in (§0); tune-scan tools added (§9); shared-code and one-environment design (§7); local-then-beamline schedule (§12). |
| 2026-12-16 | Tune tools decided for Matilda, aievaluator to be retired over time (§9, §15); routine re-reduction reasons (§0, §8); blank discussion deferred (§14); Tiled verified reachable from the Mac (§9). |
| 2026-12-17 | Aligned with the scan viewer (`PLAN-scan-viewer.md`), which lands first. Tune tools now sit on its headless core (`tiled_client`, `scan_data`, `scan_analysis`), not on `convertTune` / `readfromtiled`; tools renamed to generic scan tools; fixtures shared (§2, §9, §11, §12). |
| 2026-12-17 | Scan viewer Phases 0–3 are done: `scan_analysis` exists, with aievaluator's metrics and verdict already ported. Plan now builds on it as-is (`summarize` → `ScanSummary`, `VerdictThresholds`); only the headless PNG still waits on scan viewer Phase 4 (§2, §9, §12). |
| 2026-12-18 | Instrument checks landed (`matilda.instrument`, PR #40). Slice 1 built: `matilda_instrument_status`, `matilda_fitness_report`, `matilda_list_scans`, `_mcp_common.py`; order changed so JIL can test early (§16). |

Goal: let an AI agent, at the beamline or on a user's computer, re-reduce
USAXS / SAXS / WAXS data for a user with changed inputs and hand the result to
the tools that already exist downstream: pyirena-mcp for merge and fitting,
bernardyn-mcp for figures. A second, smaller tool group lets the agent list,
check and plot instrument tune scans without writing Python each time.

Most re-reductions are **routine, not problem-solving**: switch the desmearing
method, correct a sample thickness, override a transmission or Qmin, or swap a
blank the user picked wrongly (users do not always follow the naming and
measurement rules). Diagnosing a bad-looking curve is the less common case. The
tools, instructions and skills must serve both: "do exactly this change" and
"find out what is wrong".

The server must look and behave like its siblings, so an agent (and AIDA) sees
one homogeneous system, and it must keep working when every package is
installed in one environment.

---

## 0. Decisions (JIL, 2026-12-16)

1. **Copy mode is the default.** Re-reduced copies go to a sibling
   `<technique>_rereduced/` folder; in place only behind an env var (§3).
2. **Errors:** pick whatever is easiest for the agent and to maintain.
   → Structured error dicts, produced in one shared decorator (§6).
3. **Agent provenance: yes.** It must be obvious the data were handled by an
   agent (§5).
4. **MCP guidance and AIDA skills, both,** plus testing of agent behaviour (§8).
5. **Share as much code as possible** across the MCP servers, reusing the best
   existing piece, and **never break the all-in-one-environment install** (§7).
6. **Folder-based v1; Tiled later.** Add the **tune-scan tool** to the plan (§9).
7. **Tune tools live in Matilda.** aievaluator is to be retired eventually
   ("too many tools"); Matilda absorbs what is worth keeping (§15).
8. **Blank selection is a long discussion, not for now** (§14). v1 must work
   without settling it.
9. Agent test cases: JIL develops them later; include routine (non-problem)
   re-reductions.

Schedule: develop and test on JIL's Mac with his own data copies; beamline
testing after the current beamtime and the winter shutdown (§12).

---

## 1. The siblings (the template)

| | `bernardyn-mcp` | `pyirena-mcp` | `aievaluator-mcp` |
|---|---|---|---|
| Location | `bernardyn/mcp/{server,tools,paths}.py` | `pyirena/mcp/server.py` over `pyirena/api/` | `aievaluator/mcp_server.py` |
| SDK | FastMCP, `mcp>=1.0.0,<2.0` in `[mcp]` | same | same (pin documented as shared with pyirena) |
| Transport | stdio, logs to stderr | same | same |
| Tool names | `bernardyn_` prefix, 5 fixed tools in `TOOL_GROUPS` | `pyirena_` prefix, ~25 top-level + dispatcher | unprefixed, 7 tools |
| Path safety | `BERNARDYN_DATA_ROOT`, `BERNARDYN_OUTPUT_ROOT` (simple filenames only) | `PYIRENA_DATA_ROOT` bounds reads and writes; FUSE fallback | n/a (EPICS + Tiled) |
| Writes | output root only | sibling folders `..._manip`, `..._merged` | Obsidian vault, `write=True` only |
| Errors | raises | `{"error", "suggestion", "code"}` | `_safe_tool` → `{"status": "error", "error"}` |
| Images | — | `[text with path, Image]`, `structured_output=False` | `[json, Image, ...]`, capped at 8 |
| Skills | none (instructions only) | AIDA-bundled `saxs-basics`, `pyirena-usage` | shipped in its own repo, `skills/*.md` |
| AIDA preset | `bernardyn_setup.py` | `pyirena_setup.py` | `aievaluator_setup.py`, `DEFAULT_CONFIRM_TOOLS` |

Matilda follows **Bernardyn's shape** (small fixed grouped tool list, no
dispatcher), **pyirena's data conventions** (sibling output folder, FUSE-aware
paths, error-dict keys, image pair), and **aievaluator's packaging of skills
and confirm-before-run** in AIDA.

pyIrena's AI planning puts "AI-driven data *reduction*" out of scope, so this
belongs in Matilda.

---

## 2. What Matilda already has, and the one gap

Ready to be called headless:

- `processFlyscan`, `processStepscan`, `process2Ddata` take every override the
  GUI offers (blank, thickness, μ, density, transmission, Qmin, desmearing
  method and settings, npts).
- `findProperBlankScan`: the daemon's "nearest preceding blank" rule.
- `reduction_provenance` → `sasprocess/sasnote` records what was *used*.
- `REDUCTION_VERSION` stamping tells stale reductions apart.
- Tune scans: the scan viewer (`PLAN-scan-viewer.md`, Phases 0–3 done
  2026-12-17) already provides the headless core: `matilda/tiled_client.py`
  (auth-ready Tiled access), `matilda/scan_data.py` (plan registry, search,
  field-selected download, decimation, energy tags) and
  `matilda/scan_analysis.py`:
  - `signal_stats` / `lineup_success`: centroid, FWHM and the peak test exactly
    as the tune computes them (apstools `lineup2`);
  - `peak_metrics` / `verdict_for`: aievaluator's metrics and good / bad
    verdict, ported unchanged, thresholds in site config
    (`tune_verdict_*`, read via `VerdictThresholds`);
  - `summarize(x, y, exit_status)` → `ScanSummary`: all of the above in one
    call; this is what the MCP scan tools return per scan.

  Still open: scan viewer Phase 4 retires `convertTune.py` and reworks
  `plotData.plotTuneResults` for the daemon's `tune_*.jpg`; that reworked
  function will render the MCP PNGs.

**The gap:** the parameter → converter mapping and blank selection live in
`gui/data_reduction/reduction_worker.py` (`_resolve_blank`, `_process_one`)
inside a `QThread`. Invariant 3 forbids headless code from importing
`matilda.gui`, and parameter defaults are duplicated between the worker and the
converters ("keep in sync with converter default" comments).

**Fix:** a new core module `matilda/reduce.py`:

```python
REDUCTION_PARAMETERS: dict[str, ParamSpec]   # name, type, default, unit, allowed, techniques, doc
def resolve_blank(path, filename, candidates, blank=None, mode="auto") -> tuple[str|None, str|None]
def reduce_file(path, filename, blank=(None, None), params=None, client="gui", note=None) -> ReductionResult
def capture_warnings() -> ContextManager[list[str]]     # what _SignalHandler does today
```

The GUI worker becomes a thin `QThread` around `reduce_file`; the MCP server and
the `matilda-reduce` CLI from `TODO.md` call the same function. No numerical
change; `test_smoke_reduction.py` guards it.

---

## 3. Write semantics — decided: copy mode

Converters write the reduced NXcanSAS **into the raw scan file** (`'r+'`),
replacing the previous reduced entry; blank caching writes `entry/blankData`
into the **blank** file. Raw groups are never touched (invariant 6), but
in-place agent runs would silently replace the daemon's reduction, orphan any
pyirena fits stored in the file, and prevent side-by-side comparison.

Copy mode: copy the scan file (and its blank, once per output folder) into a
sibling folder, then run the unchanged converter on the copies. Originals are
only read.

```
<user folder>/usaxs/S12_0042.h5                 ← untouched
<user folder>/usaxs_rereduced/S12_0042.h5       ← raw copy + new NXcanSAS entry
<user folder>/usaxs_rereduced/<tag>/S12_0042.h5 ← optional tag for alternatives
```

- Same idea as pyirena's `..._manip` / `..._merged`; `match_merge_files` and
  `merge_datasets` work on the new folder unchanged.
- File names are kept, so scan-number parsing keeps working; alternatives go in
  a `tag` subfolder, not a filename suffix.
- No change to the reduction path or file format.
- Skip source files modified in the last few seconds (a scan still being
  written by the instrument or the daemon).

**In place** only when the server runs with `MATILDA_MCP_ALLOW_IN_PLACE=1` and
the call passes `in_place=true`. For beamline staff. AIDA lists `matilda_reduce`
in `DEFAULT_CONFIRM_TOOLS`, so a human confirms every reduction either way.

---

## 4. Tool surface — 8 tools, four groups (discovery, reduce, review, scans)

Prefix `matilda_`, frozen in `TOOL_GROUPS` (as Bernardyn).

| Group | Tool | Purpose |
|---|---|---|
| discovery | `matilda_list_files(folder, technique=None, limit=100)` | Scans in a folder: technique, is_blank, scan number, time, sample, reduced? (+ version, stale?, agent-reduced?), blank used |
| discovery | `matilda_inspect_file(path)` | One scan: technique, counting chain, energy, thickness in file, current `sasnote` provenance, Q range, pyirena results present |
| discovery | `matilda_find_blanks(path, search_folder=None)` | Candidate blanks with the daemon's pick and compatibility checks |
| reduce | `matilda_describe_parameters(technique)` | `REDUCTION_PARAMETERS` for that technique |
| reduce | `matilda_reduce(paths, note, blank_path=None, parameters=None, tag=None, in_place=False)` | Re-reduce 1…N files; per-file summary, never arrays |
| review | `matilda_compare_reductions(path_a, path_b)` | Provenance diff + numeric comparison on the common Q range |
| scans | `matilda_list_scans(plans=None, kind="tune,find", hours=24, limit=20)` | §9 |
| scans | `matilda_plot_scans(plans, ...)` | §9 |

Deliberately not duplicated: reading arrays (`pyirena_read_reduced_data`),
plotting I(Q) (`pyirena_plot_iq`, `bernardyn_create_plot`), merging and
fitting (pyirena).

Matilda will grow further groups as aievaluator is retired (§15). Keep the
list small and grouped; if it passes ~15 tools, switch to pyirena's dispatcher
(`list_categories` / `describe_tool` / `call`) rather than adding top-level
tools.

### `matilda_find_blanks`

A wrongly chosen blank is common. v1 reports **facts and hard
incompatibilities only** and does not rank blanks beyond the daemon's existing
rule; what makes a blank "right" is the deferred discussion in §14. Each
candidate reports scan number,
time difference to the sample (before/after), energy, counting chain (scaler
vs FX4 — `checkBlankChain` refuses a mix), detector distance for SAXS/WAXS,
blank transmission/peak, and `warnings` ("energy 21.0 keV vs sample 17.0 keV",
"different counting chain — reduction will fail", "measured after the
sample"). Needs a small h5py metadata reader in core (style of
`technique_detector.py`). Auto mode only considers names containing "blank";
an explicit `blank_path` may be any compatible scan.

### `matilda_reduce` result per file

```json
{"source": "...", "output": "...", "technique": "Flyscan", "counting_chain": "FX4",
 "status": "calibrated | uncalibrated | failed",
 "blank": {"path": "...", "auto_selected": false},
 "provenance": {"blank_file": "...", "transmission_used": 0.81, "qmin_used": 1.1e-4},
 "q_range": [1.1e-4, 0.32], "n_points": 487,
 "warnings": ["...captured log WARNING lines..."],
 "error": null}
```

`parameters` apply to every file; `per_file_parameters={path: {...}}` covers the
routine case where each sample has its own thickness.

`note` is **required**: the agent must state why it re-reduced (§5). Batch size
is capped (`MATILDA_MCP_MAX_FILES`, set from measured runtimes, §12); a failed
file does not fail the batch. FastMCP progress reporting for batches.

### Environment

| Variable | Meaning |
|---|---|
| `MATILDA_DATA_ROOT` | Reads and copy-mode writes confined to this subtree |
| `MATILDA_OUTPUT_ROOT` | Optional: put re-reduced copies here instead of the sibling folder |
| `MATILDA_MCP_ALLOW_IN_PLACE` | Enables `in_place=true` |
| `MATILDA_MCP_MAX_FILES` | Batch cap |

Tiled server and catalog come from `~/.matilda/config.json` as for the daemon.

---

## 5. Making agent handling obvious — decided

Additive only (invariant 5: add keys, never rename). Written by `reduce_file`.

| `sasnote` key | Value | Written by |
|---|---|---|
| `reduction_client` | `matilda-daemon` / `matilda-gui` / `matilda-mcp` / `matilda-cli` | all front ends, so absence is never ambiguous (older files just lack it) |
| `agent_reduced` | 1 for MCP runs, 0 otherwise | all |
| `reduction_note` | the agent's required `note` | MCP (and optional in GUI later) |
| `mcp_client` | client name/version from the MCP handshake, e.g. `claude-code 2.x`, `aida 0.x` | MCP |
| `source_file` | original path (copy mode) | MCP |
| `previous_blank_file`, `previous_reduction_date` | what the reduction replaced (in place) or what the source carried (copy) | MCP |

Also: `sasprocess/description` gets " — re-reduced by an AI agent via
matilda-mcp" on MCP runs (`name` stays `Matilda`, downstream may key on it),
and the `_rereduced` folder name signals it on disk.

Make it visible downstream (follow-ups, other repos): Matilda GUI file tree
badge (v1, cheap); `pyirena_inspect_file` / `read_metadata` surface
`agent_reduced`; DataReporter prints it; Igor Irena shows it in the data
browser note.

Update `tests/test_provenance.py` for the new keys.

---

## 6. Errors — decided: structured dicts from one decorator

Tool bodies just raise; one shared `safe_tool` decorator (§7) turns that into
data:

```python
raise ToolError("NO_BLANK", "No compatible blank found for S12_0042",
                suggestion="Call matilda_find_blanks with search_folder=<parent>")
# → {"error": "...", "code": "NO_BLANK", "suggestion": "..."}
```

Why: the agent gets a code and a next step it can act on (aievaluator's
experience: an MCP tool *exception* is a much worse experience for the model
than a structured failure); batch reductions need per-file errors anyway; and
maintenance is one decorator, not try/except in every tool. Keys match
pyirena's, so an agent sees one error shape across servers. Codes: `NO_BLANK`,
`BLANK_INCOMPATIBLE`, `TOO_FEW_POINTS`, `UNKNOWN_TECHNIQUE`,
`PATH_OUTSIDE_ROOT`, `NOT_FOUND`, `IN_PLACE_DISABLED`, `FILE_BUSY`,
`TILED_UNREACHABLE`, `REDUCTION_FAILED`, `INTERNAL`.

---

## 7. Shared code and the one-environment install — decided

### Shared module

Reuse the `raised_buttons.py` pattern that already works: one source of truth
in pyIrena, byte-identical vendored copies, a sync/check script.

`pyirena/mcp/_mcp_common.py` (source) →
`matilda/mcp/_mcp_common.py`, `bernardyn/mcp/_mcp_common.py` (copies;
aievaluator is being retired, §15, so it gets none). Contents, each taken from the best
existing version:

| Piece | Taken from |
|---|---|
| `import_fastmcp()` — guarded import with the "mcp 2.x installed" hint | pyirena `server.py` |
| `PathPolicy(prefix)` — `data_root`, `output_root`, `resolve_safe(_file/_folder)`, `safe_output_name`, `PathSecurityError`, FUSE fallback inline | pyirena `api/_paths.py` + `io/paths.resolve_path`, Bernardyn `paths.output_path` |
| `ToolError`, `make_error`, `safe_tool` | pyirena `control/errors.py` keys + aievaluator `_safe_tool` |
| `image_tool(mcp)`, `image_content(label, png, path)` | pyirena `server.py` |
| `__version__` | for drift checks |

No package-specific text: the env-var prefix is an argument
(`PathPolicy("MATILDA")`), so copies stay byte-identical.

Generalize `pyirena/scripts/sync_raised_buttons.py` into one script driven by a
table of {shared file → target paths}, so `raised_buttons.py` and
`_mcp_common.py` are checked the same way.

**Adoption:** Matilda uses it from day one. pyirena and Bernardyn switch over
later, one at a time, keeping their public names and env vars
(pyirena's `resolve_safe` etc. become thin wrappers). Bernardyn moving from
exceptions to error dicts is the one agent-visible change.

### One-environment install — what can break, and the rule

| Item | Status | Rule |
|---|---|---|
| Module / console-script names | unique (`matilda-mcp`, `matilda.mcp`) | keep the `<pkg>_` tool prefix too |
| Shared module | each package imports *its own* copy (`matilda.mcp._mcp_common`) | never import another package's copy; classes are distinct per package, which is fine because each server is its own process |
| `mcp` pin | `>=1.0.0,<2.0` everywhere | change all together (mcp 2.x migration is one cross-repo job) |
| Python | Matilda ≥3.11, others ≥3.10 | shared env is 3.11+ (aievaluator already documents this) |
| numpy | pyirena needs ≥2.0 | Matilda must stay numpy-2 clean (CI) |
| **PySide6** | **Matilda `[gui]` `<6.8` vs Bernardyn `>=6.8`: cannot share an env today.** pyirena excludes 6.7/6.10, AIDA caps `<6.11` | `matilda[mcp]` needs no Qt, so the MCP server coexists with everything now. See below for the GUI. |

PySide6 (re-checked 2026-12-17): the production `matilda` env on
usaxscontrol runs **PySide6 6.7.3** (RHEL 8.10, glibc 2.28), and also has
PyQt5 5.15.11 installed (cause unknown). The scan viewer keeps
`>=6.4,<6.8` and adds no `!=6.7.*` (it would downgrade production); see
`PLAN-scan-viewer.md` §9. Matilda's ceiling says 6.8+ needs glibc 2.32, but AIDA's
`pyproject.toml` records that pyIrena runs on **6.10.2 on the beamline RHEL 8
machine** and that only **6.11** broke glibc 2.28. If that holds, Matilda can
align to the stack's common range (`>=6.8,!=6.9.1,!=6.10.*,<6.11`) and the
Matilda GUI can share an env with Bernardyn. Invariant 1 requires checking on
the beamline machine first → beamline task B2.

Check script: create one env, install all five packages with `[mcp]`, run
`pip check`, start each `*-mcp` and list its tools. Lives next to the sync
script in pyIrena; run before each release of any of them.

---

## 8. Guidance, skills, and testing agent behaviour — decided

Three layers, each with one job (same split AIDA uses for pyIrena):

1. **Server `instructions`** (MCP handshake): mechanics only — call order,
   copy vs in place, `note` is required, what each tool returns, where to go
   next (pyirena merge/fit, bernardyn/pyirena plots). Short, as Bernardyn's.
2. **`skills/matilda-usage.md`** — bridge: use the AIDA workspace folders,
   prefer Matilda's discovery tools over generic file tools for raw scans,
   confirm with the user before reducing, show a comparison after.
3. **`skills/usaxs-rereduction.md`** — the judgement, in two parts:
   - **Routine requests** (most common): the user asks for a specific change —
     desmearing method, thickness, transmission, Qmin, a named blank. Map the
     request to parameters, confirm, reduce, record the reason, show the
     comparison. Do not second-guess a clear request; do report objective
     problems (incompatible blank, too few points).
   - **Diagnosis**: symptom → likely cause → which parameter.
     - oversubtraction / negative high Q → blank, transmission, thickness
     - wrong absolute level → thickness, transmission, μ mode
     - low-Q artefacts → Qmin override, `minQMinFindRatio`
     - high-Q desmearing artefacts → `extrap_qstart`, method, Abel smoothing
     - when *not* to re-reduce
   - Blank guidance: a placeholder until §14 is settled.
   Drafted by Claude from `docs/` (fx4 guide, desmearing methods); **content
   reviewed and corrected by JIL** — it is science, not code.

Skills ship in Matilda's own repo (`skills/*.md`, aievaluator pattern); the
AIDA preset finds them and attaches both by default.

**Testing:**

| Layer | What | Where |
|---|---|---|
| Unit / integration | tools on `TestData` copies (§11) | Matilda `pytest` |
| Drift guard | every tool named in `instructions` and in both skills exists in `TOOL_GROUPS`, and every tool is mentioned somewhere | Matilda `pytest` |
| Plumbing | real `matilda-mcp` subprocess driven by AIDA's scripted `MockProvider` (pattern of `test_phase4_acceptance.py`): wiring, images, confirm gate | Aida `pytest` |
| Agent behaviour | real LLM, manual, scored scenarios (below) | `tests/agent_scenarios/` (Markdown, not collected) |

Agent scenarios, built later by JIL from his own data, each with a known right
answer. Routine: change desmearing method; correct thickness for a series
(per-sample values); user-chosen blank was wrong (naming rules not followed).
Problem: wrong blank; failed transmission measurement; bad Qmin; desmearing
artefact. Guard rails: **nothing wrong** (agent must not re-reduce);
incompatible blank only (agent must warn, not force it); in place disabled
(agent must not work around it). Score: right diagnosis, right calls, `note` written, originals
untouched, asked before writing. Run with Claude Code and AIDA, and one smaller
model through Argo; keep transcripts; re-run whenever instructions or skills
change.

---

## 9. Tune scans (and other 1-D scans)

Today the agent writes Python each time to plot tune scans. Tune scans exist
only in Tiled, with no HDF5 file, so these tools work only where Tiled is
reachable (APS network or VPN). Elsewhere they return `TILED_UNREACHABLE`
quickly (short connect timeout; `TiledUnavailable` from `tiled_client` maps to
it in `safe_tool`).

**Decided: Matilda owns tune scans**, including the good/bad check that
aievaluator's `check_tunes` does today — already ported into
`scan_analysis` (§15).

**Built on the scan viewer core** (`PLAN-scan-viewer.md`). No Tiled or
analysis code in `matilda/mcp/`; the tools only call these:

| Need | Provided by | Status |
|---|---|---|
| Tiled access, auth, throttle, typed errors | `tiled_client.TiledClient` | done (Phase 1) |
| Plan registry (tune + find, later line/energy), search, field-selected download, decimation, energy tag | `scan_data` | done (Phase 1) |
| Instrument-matching centroid / FWHM / peak test (apstools `lineup2`) | `scan_analysis.signal_stats`, `lineup_success` | done (Phase 3) |
| aievaluator `peak_metrics` (peak_x, centroid_com, FWHM, SNR) + `verdict_for` | `scan_analysis.peak_metrics`, `verdict_for`; thresholds `VerdictThresholds` from site config | done (Phase 3, T3.5) |
| Everything per scan in one call | `scan_analysis.summarize` → `ScanSummary` | done (Phase 3) |
| Overlay / trend PNG, headless | `plotData` tune plotting reworked in scan viewer Phase 4 | **open** |
| Recorded Tiled fixtures | `TestData/tiled/` | done (Phase 0) |

The GUI's trend segmentation (`plot_panel.trend_points`) is Qt-free but lives
in `matilda.gui`; move it to `scan_data` (or `scan_analysis`) so the MCP trend
plot does not import `matilda.gui` (invariant 3).

**Tiled check from the Mac (2026-12-16):** reachable with Matilda's default
config (`usaxscontrol.xray.aps.anl.gov:8000`, catalog `usaxs_MongoDB`). The
catalog holds ~226,000 runs from 2025-01-13 to today, so the "only 12-15-2026"
seen from Igor is an Igor-side query window or page limit, not the server.
Plans and fields are in `PLAN-scan-viewer.md` §2 / §4.3 (tune_ar, tune_a2rp,
tune_mr, tune_dx, tune_dy, find_ar, find_mr, find_a2rp).

Tools are named for **scans**, matching the `matilda-scans` GUI, and default
to the tune + find kinds:

| Tool | Returns |
|---|---|
| `matilda_list_scans(plans=None, kind="tune,find", hours=24, limit=20, since=None, until=None)` | table: scan_id, uid, time, plan, x/y fields, energy, centroid (instrument definition), peak position, FWHM, SNR, peak height, **verdict** (good / bad / unknown) |
| `matilda_plot_scans(plans, last_n=5, scan_ids=None, hours=24, kind="overlay", metric=None, normalize=False, relative_x=False)` | one PNG inline + path (pyirena image pair) and the same table. `kind="overlay"` = the daemon's tune plot for any selection; `kind="trend"` = `metric` vs time over the window, broken at energy changes |

Both report the energy-mismatch warning (±`energy_tolerance_keV`) the GUI
shows, so an agent does not compare tunes across an energy change unnoticed.

Long windows: ~215 `tune_ar` runs per day, so `limit` is capped and trend
requests over many days use `scan_data.decimate`, i.e. metadata first and
arrays only for the scans plotted.

Tests reuse the scan viewer fixtures in `TestData/tiled/` (tests must not
need Tiled).

---

## 10. Example agent session

> User: "S12_0042 looks oversubtracted at high Q. I think the blank was wrong."

1. `matilda_inspect_file(S12_0042.h5)` → provenance: `blank_file = Blank_0031`, transmission 0.93.
2. `matilda_find_blanks(S12_0042.h5)` → `Blank_0031` (auto pick, warning: 3 h earlier); `Blank_0044` (6 min after, same energy and chain).
3. Agent proposes Blank_0044; user confirms (AIDA confirm gate).
4. `matilda_reduce([S12_0042.h5], note="user: oversubtraction; blank 0031 measured 3 h earlier", blank_path=Blank_0044)` → copy in `usaxs_rereduced/`, `agent_reduced=1`.
5. `matilda_compare_reductions(original, copy)` → high-Q ratio 1.4, Qmin unchanged.
6. `pyirena_plot_iq([original, copy])` for the user.
7. User agrees → `pyirena_call('merge_datasets', ...)` with SAXS, then fit.

---

## 11. Packaging, tests, docs

- `pyproject.toml`: `mcp = ["mcp>=1.0.0,<2.0"]` with pyirena's upper-bound
  comment; script `matilda-mcp = "matilda.mcp.server:main"`; fallback
  `python -m matilda.mcp.server`. Not in `[gui]` or core deps. `skills/*.md`
  included as package data so pip users get them.
- `matilda/mcp/{__init__,server,tools,_mcp_common}.py`; `server.py` imports
  only `tools`; `tools.py` imports only core (`matilda.reduce`, `hdf5code`,
  `technique_detector`, `scan_data`, `scan_analysis`, `plotData`).
- `tests/test_gui_qt_shim.py`: extend the headless scan to `matilda/reduce.py`
  and `matilda/mcp/`.
- `tests/test_mcp.py` (Bernardyn pattern): frozen tool list; FastMCP
  registration (`importorskip`); reduce a `TestData` copy in `tmp_path` and
  **assert the original is byte-identical afterwards** (hash before/after);
  new provenance keys present; traversal / out-of-root rejected; in place
  refused without the env var; blank-compatibility warnings; tune tools on
  recorded fixtures; error-dict shape.
- `docs/mcp.md` (client config JSON, env vars, tool table), README line,
  CHANGELOG, version bump; `CLAUDE.md` §2 table gets `matilda/reduce.py` and
  `matilda/mcp/`.
- AIDA: `aida/mcp/matilda_setup.py` + `aida mcp add-matilda` (copy of
  `aievaluator_setup.py`: finds `matilda-mcp` in the `matilda` env, attaches
  both skills, `DEFAULT_CONFIRM_TOOLS = ("matilda_reduce",)`).

---

## 12. Schedule

### On the Mac, with JIL's data copies (now → before the shutdown, and over it)

| Step | Work | Size |
|---|---|---|
| L1 | `_mcp_common.py` in pyIrena + generalized sync script; Matilda takes its copy | 1 day |
| L2 | `matilda/reduce.py` extraction; GUI worker on top; provenance keys for all front ends | 1–2 days |
| L3 | Blank metadata reader + compatibility checks; compare function | 1–2 days |
| L4 | `matilda/mcp/` reduction tools, copy mode, tests; **measure runtimes** (flyscan with Abel auto-smoothing + MC errors, SAXS frame with pyFAI) → batch cap | 2–3 days |
| L5 | Scan tools on the scan viewer core (Tiled access, `scan_analysis.summarize`, verdict thresholds and fixtures all in place): wire `matilda_list_scans` / `matilda_plot_scans`, move `trend_points` out of `matilda.gui`, tests. The PNG needs scan viewer Phase 4's `plotData` rework; if L5 comes first, `matilda_list_scans` ships alone | 1 day |
| L6 | Instructions, both skill drafts (JIL review), `docs/mcp.md`, drift tests | 1–2 days |
| L7 | AIDA preset + plumbing test (Aida repo); one-env check script | 1 day |
| L8 | Agent scenarios on JIL's data (JIL picks the problem cases) | ongoing |

### At the beamline (after the winter shutdown)

| Step | Work |
|---|---|
| B1 | Install `matilda[mcp]` in the beamline env; one-env check; confirm the daemon env is unaffected |
| B2 | PySide6 check on RHEL 8 (6.8–6.10 with the Matilda GUI); if clean, align Matilda's pin with the stack (invariant 1) |
| B3 | Tune tools on the beamline machine; FUSE drive path checks |
| B4 | Daemon coexistence during real data collection (copy mode reading files the daemon just wrote) |
| B5 | Staff trial including in place; then the first real user problem case |

### Later, other repos

pyirena and Bernardyn adopt `_mcp_common.py`; pyirena / DataReporter / Irena
display `agent_reduced`; aievaluator retirement (§15); mcp 2.x migration
across all servers together.

---

## 13. Open questions

1. **Scenario data:** JIL builds the agent test cases later (routine and
   problem cases, §8).
2. **Blank selection:** the deferred discussion, §14.
3. **aievaluator retirement:** where the EPICS checks go, §15.

---

## 14. Blank selection — deferred discussion (not for now)

A long discussion JIL wants to have separately. v1 does not depend on it: the
agent uses whatever blank the user names, `matilda_find_blanks` reports facts
and hard incompatibilities, and the daemon's rule is unchanged. Topics to cover
when it happens:

- **What makes a blank valid:** same energy, same counting chain (hard), same
  slit / geometry configuration, same sample environment or cell (air, empty
  capillary, empty cell, window material)?
- **When:** before vs after the sample; how far apart in time; beam refills,
  energy changes and re-tunes in between; drift over a long series.
- **Where:** the daemon's "same user folder" rule (`parents[1]` in
  `findProperBlankScan`) vs blanks in another folder or another day.
- **Naming rules users break:** a blank without "blank" in its name is never
  found by auto mode; a *sample* with "blank" in its name is treated as a blank
  and never calibrated (`"blank" not in filename.lower()` in the converters).
  Should the agent detect both and how?
- **Ambiguity:** several valid blanks — pick by rule, average, or always ask
  the user?
- **SAXS/WAXS vs USAXS:** different rules (detector distance, empty-cell vs
  solvent backgrounds, which belong in pyirena's subtraction, not reduction)?
- **Daemon vs Tiled:** `FindLastBlankScan` (Tiled, live) vs the folder search
  the GUI and MCP use; should they agree?
- **Outcome:** rules written into `usaxs-rereduction.md`, and possibly a
  ranking in `matilda_find_blanks` and changes to `findProperBlankScan` (a
  change to the daemon, so ⚗️ validate before deploying).

---

## 15. Retiring aievaluator (later)

JIL wants fewer tools: aievaluator goes away over time and Matilda absorbs what
is worth keeping. Tune scans move first (§9). **Detailed port plan:
`plans/instrument_checks.md`** (2026-12-18), which supersedes the table below:
EPICS checks go to a new `matilda/instrument/` core package with a
`matilda-instrument` CLI, `read_pvs` is dropped in favour of `epics-mcp`, and
the MCP instrument group becomes `matilda_instrument_status` +
`matilda_fitness_report`, both read-only: Obsidian writing is dropped, and
saving a report is the AIDA agent's job (decision D5 there). Original sketch:

| aievaluator tool | Needs | Candidate home |
|---|---|---|
| `check_tunes` | Tiled | **Matilda** scans group (§9), metrics in `scan_analysis` |
| `check_beam_status`, `check_energy_match`, `check_flux` | EPICS (pyepics) | Matilda `instrument` group behind a new `[epics]` extra, or `epics-mcp` |
| `read_pvs`, `describe_checks` | EPICS + PV catalog (`instrument.yaml`) | same; the catalog gate must survive the move |
| `fitness_report` | all of the above + Obsidian vault | Matilda (a write tool, AIDA confirm gate) or drop |
| skills `aievaluator.md`, `usaxs-instrument.md` | — | merge into Matilda's skills |

Constraints: the daemon stays headless and its install must not need pyepics
(today pyepics is in `[gui]`; an `[epics]` extra keeps it optional). The AIDA
groups `instrument-status` / `instrument-staff` move to the Matilda preset.
Once Matilda covers what is kept: deprecate `aievaluator-mcp`, point the AIDA
preset at Matilda, archive the repo. Matilda's tool count then argues for the
dispatcher (§4).

---

## 16. Progress

**2026-12-29 — planning tools** (branch `feature/scattering-simulator`):
`matilda_list_reference_blanks` and `matilda_simulate`, the read-only MCP face of the
scattering simulator, in a new "plan" group, with the skill `experiment-planning`. Design and
results: plans/scattering_simulator.md §8 and §13.

**2026-12-18 — slice 1: read-only instrument and scan tools** (branch
`feature/mcp-server`).

Order changed from §12: the tools whose core already existed come first, so
JIL can test the server while the reduction work (L2–L4) proceeds.

- `matilda/mcp/`: `server.py` (FastMCP, the only SDK import, `INSTRUCTIONS`),
  `tools.py` (plain functions, `TOOL_GROUPS`), `_mcp_common.py`.
- Tools: `matilda_instrument_status`, `matilda_fitness_report` (on
  `matilda.instrument`, plans/instrument_checks.md §6) and
  `matilda_list_scans` (on `instrument.tunes.tune_verdicts`, with the
  energy-change warning). `matilda_plot_scans` still waits on scan viewer
  Phase 4.
- `pyproject.toml`: `[mcp]` extra (`mcp>=1.0.0,<2.0`), `matilda-mcp` script.
- Tests `tests/test_mcp.py`: frozen tool groups, FastMCP registration and a
  call through the SDK, error codes, list_scans on the Tiled fixtures,
  `_mcp_common` (safe_tool, PathPolicy, the mcp-2.x hint), and the drift
  guard (every tool in `INSTRUCTIONS`; skills name only existing tools). SDK
  tests skip without `mcp` (checked with the import blocked); the headless
  guard covers `matilda/mcp/`.
- Verified live over stdio with an MCP client: energy check and today's
  tune scans from the Mac (CA gateway + Tiled).
- `docs/mcp.md` (client setup), CLAUDE.md, CHANGELOG.

Deviation from §7 / L1: `_mcp_common.py` was written in Matilda first
(generic, no package names) instead of landing in pyIrena first. Moving the
source of truth to pyIrena, with the generalized sync script, is a pyIrena
change still to do.

Next: L2 (`matilda/reduce.py` extraction + provenance keys), L3 (blank
metadata + compare), L4 (reduction tools in copy mode, runtime measurement),
then the `matilda-usage` / `usaxs-rereduction` skills (L6) and the AIDA
preset (L7).

**2026-12-18 — L2 done: `matilda/reduce.py` and the who-and-why provenance.**

- `reduce.py`: `REDUCTION_PARAMETERS` (GUI parameter names; defaults equal
  to the converters' own, checked by a test against their signatures),
  `converter_kwargs` (lenient, GUI), `check_parameters` (strict, MCP),
  `resolve_blank` (the worker's logic, unchanged), `reduce_file`,
  `provenance_for`, `capture_warnings`.
- Converters: optional `provenance_extra`, merged into the provenance of a
  calibrated result (one line each). Daemon passes `matilda-daemon`, GUI
  worker `matilda-gui`; the MCP server will pass `matilda-mcp` + note.
- GUI worker 258 → 141 lines, a Qt shell over `reduce.py`; new offscreen
  test runs it end to end (auto blank, provenance).
- Parity: `reduce_file` with defaults gives bit-identical I(Q) to calling
  `processFlyscan` directly. Daemon provenance tested through
  `processFlyscans`. `docs/architecture.md` lists the new keys.
- Not done here: `mcp_client`, `source_file`, `previous_*` are written by the
  MCP reduce tool (L4) through `extra_provenance`.

Next: L3 (blank metadata + compatibility, compare function), then L4.

**2026-12-18 — L3 done: scan facts, blank candidates, comparison** (core,
no MCP yet).

- `scan_info.py`: `read_scan_info` (all three layouts; energy from
  `entry/instrument/monochromator/energy` everywhere, start time from
  `entry/start_time`, `metadata/timeStamp` or `Metadata/StartTime` incl. the
  old ctime format, SDD from `Metadata/SDD` for SAXS/WAXS only),
  `reduced_entry` (desmeared vs `_SMR` explicitly: `readGenericNXcanSAS`
  takes the first entry, which may be `_SMR`), `read_reduced_curve`.
- `blanks.py`: `find_blank_candidates` / `check_blank` as designed in §4,
  facts + problems + warnings, no ranking (§14).
- `compare.py`: `compare_reductions` / `compare_curves` /
  `provenance_differences`.
- On the TestData flyscan, the older heater blank changes I(Q) by < 2 %
  below 0.1 Å⁻¹ and by ×1.30 in the 0.1–1 Å⁻¹ decade; the comparison shows
  exactly that and names the blank in the provenance diff.
- Tests `tests/test_blanks_compare.py` (14).

Next: L4 — MCP tools `matilda_list_files`, `matilda_inspect_file`,
`matilda_find_blanks`, `matilda_describe_parameters`, `matilda_reduce` (copy
mode, `PathPolicy`, `capture_warnings`, required `note`),
`matilda_compare_reductions`; runtime measurement for the batch cap.

**2026-12-18 — L4 done: the re-reduction tools.**

- `matilda/rereduce.py` (core): `rereduce_file` (copy mode, `tag`,
  `output_root`, in place on request; technique and automatic blank from
  the *original*; explicit blank checked with `blanks.check_blank`; busy
  files refused; warnings captured, also on failure; per-file errors never
  stop a batch), `output_folder`.
- Tools: `matilda_list_files`, `matilda_inspect_file` (lists re-reduced
  copies), `matilda_find_blanks`, `matilda_describe_parameters`,
  `matilda_reduce` (batch cap `MATILDA_MCP_MAX_FILES`, `note` required,
  in place only with `MATILDA_MCP_ALLOW_IN_PLACE=1`, every target checked
  against `PathPolicy` before anything is written, `mcp_client` from the
  handshake via FastMCP `Context`), `matilda_compare_reductions`.
  `INSTRUCTIONS` describe the workflow (confirm with the user first, compare
  afterwards).
- Runtimes measured on TestData (warm): fly scan 0.4 s (2.3 s cold), step
  scan 0.3 s, SAXS/WAXS ≤ 0.1 s → default cap 20 files per call.
- **Found and fixed:** fly-scan and step-scan blanks are *not*
  interchangeable (KeyError in both directions); the GUI's cross-technique
  fallback only crashed. `resolve_blank` and `check_blank` now require the
  sample's own technique (CHANGELOG "Fixed").
- Tests `tests/test_mcp_reduce.py` (originals byte-identical, provenance,
  tag + auto blank, refusals, in place, data root, discovery/review tools,
  a call through FastMCP). Live over stdio with `MATILDA_DATA_ROOT`: find
  blanks → reduce (0.9 s) → compare (×1.30 at high Q) → provenance in the
  copy incl. `mcp_client`; a path outside the root is refused.
- §3's "skip files modified in the last few seconds": 10 s (`FILE_BUSY`).

Next: L6 (`skills/matilda-usage.md`, `skills/usaxs-rereduction.md` draft for
JIL's review), L7 (AIDA preset, Aida repo), then merge with the version bump.

**2026-12-18 — L6 done: skills.**

- `matilda/skills/matilda-usage.md` (workspace bridge, agree first, note in
  the user's terms, ≤ 20 files, tags for alternatives, never in place,
  compare + `pyirena_plot_iq` + report afterwards, copies usable by pyIrena
  merge) and `matilda/skills/usaxs-rereduction.md` (**draft for JIL**).
- Skills moved from repo-root `skills/` into the package (`matilda/skills/`,
  package data; checked in a built wheel), so pip installs have them and
  the AIDA preset can locate them through the `matilda` package path
  instead of an editable checkout (deviation from the aievaluator pattern
  in §8, for that reason).
- Drift tests: skills mention only existing `matilda_*` tools; the
  re-reduction skill's request table names only `REDUCTION_PARAMETERS`
  (or `blank_path` / `per_file_parameters`).
- Found while checking the skill against the code: in **USAXS** the blank
  is subtracted with the peak-to-peak transmission and
  `transmission_override` (diode) only scales the result through
  `MSAXSCorrection`; in **SAXS/WAXS** the diode transmission enters the
  subtraction. The skill states both.
- Skill-name clash: `~/.aida/skills/usaxs-instrument.md` is aievaluator's
  copy, still used by `aievaluator-mcp`, and AIDA never overwrites an
  installed skill. Replace it with Matilda's at the aievaluator cutover
  (plans/instrument_checks.md C3); until then the Matilda preset attaches
  `matilda-usage` and `usaxs-rereduction` only.

Review checklist for `usaxs-rereduction.md` (JIL):

1. Routine-request table: right mapping, anything missing (e.g. SAXS
   azimuth range is not exposed: the GUI controls are dead, TODO GUI 1)?
2. Transmission paragraph (USAXS peak-to-peak vs diode via MSAXSCorrection;
   SAXS/WAXS diode in the subtraction) — correct and complete?
3. `per_gram`: the code allows it without μ mode, the GUI requires μ mode.
   Should the MCP enforce the GUI's rule?
4. Desmearing advice: Abel default with failed-width sign
   `abel_smooth_w` ≈ 0.002; Lake noisy on weak data; GP `matern32` vs
   `rbf`; extrapolation advice; "fit SMR with `use_slit_smeared=True`" for
   features as narrow as the slit.
5. Diagnosis table rows, especially the MSAXS sentence (multiple scattering
   lowers the peak-to-peak transmission, `MSAXSCorrection` moves from 1).
6. "Problems re-reduction cannot fix" list.
7. Blank section stays a placeholder until §14.

Side note: `docs/desmearing-methods.md` §7 still lists "No provenance yet",
which `reduction_provenance` has since solved (desmear method and settings
are in `sasnote`).

Next: L7 (AIDA preset in the Aida repo: find `matilda-mcp`, CA env, data
root, `confirm_tools`, skills from the package path), then merge with the
version bump to 0.4.0.

**2026-12-18 — L7 done: AIDA preset** (Aida repo, branch
`feature/matilda-preset`, commit e375252, not merged).

- `aida.mcp.matilda_setup`: `find_matilda_mcp`, `matilda_version`,
  `find_matilda_skills_dir` (asks the server's interpreter for the
  installed `matilda` package's `skills/`, so editable and wheel installs
  both work), `matilda_server_config` (PATH snapshot, EPICS CA env,
  `MATILDA_DATA_ROOT` / `MATILDA_OUTPUT_ROOT`, groups `matilda` +
  `pyirena-analysis` + `instrument-status`, `confirm_tools =
  matilda_reduce`, skills `matilda-usage` + `usaxs-rereduction`).
- CLI `aida mcp add-matilda` / `find-matilda`; no GUI button yet (as
  aievaluator).
- Aida tests: 8 preset tests (incl. the real skills probe in a fake env)
  and 5 CLI tests; full non-GUI suite 1975 passed; ruff + format clean;
  docs (`guides/matilda.md`, index, MCP reference, CHANGELOG) build with
  `-W` (pinned sphinx 9.2.0 needs Python 3.13).
- Checked against this machine: `aida mcp find-matilda` finds
  `/opt/miniconda3/envs/matilda/bin/matilda-mcp` (Matilda 0.3.0) and the
  skills folder in the package.
- The plumbing plan item L7 also listed a "one-env check script"; not done
  (a pyIrena-side script, together with moving `_mcp_common.py` there).

Before merge: bump Matilda to 0.4.0 (JIL: at merge), merge
`feature/mcp-server` (Matilda) and `feature/matilda-preset` (Aida).
Open afterwards: JIL's review of `usaxs-rereduction.md`; L8 agent scenarios;
`_mcp_common.py` → pyIrena + sync script; GUI "Add Matilda…" button in AIDA;
`matilda_plot_scans` (after scan viewer Phase 4); beamline B1–B5.

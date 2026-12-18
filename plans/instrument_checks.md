# Porting aievaluator's instrument checks into Matilda

Status: **I1–I5 implemented** on branch `feature/instrument-checks`
(2026-12-18). Left: beamline cutover C1, C3, C4. Comes before the MCP server (`plans/mcp_server.md`), whose instrument
tool group is designed on top of this (§6). Progress notes: §9.

| Date | Change |
|---|---|
| 2026-12-18 | First draft. |
| 2026-12-18 | JIL decisions: undulator offset −5…100 eV (D1); guard slits are `info` (D2); **no Obsidian** — Matilda only produces the report, writing it somewhere is the user's or the AIDA agent's job (D5); override file (D7). §3–§8 updated. |

**Principle (D5):** Matilda is a service. It checks the instrument and returns
results (structured findings, and a Markdown report on request); it does not
decide where reports are archived and has no dependency on an Obsidian or
other note-taking path. A user asks the AIDA agent ("write the fitness report
into my notes"), and the agent saves it with its own document tools. A
dedicated Matilda instrument-status GUI is a possible later addition.

Goal: retire aievaluator (decided 2026-12-16) without losing anything useful,
and end up with instrument checks in Matilda that are well structured, easy to
maintain and easy to extend.

---

## 1. What aievaluator does

Yes — it is read-only instrument-status checking. It never writes to EPICS.
~2,000 lines of package code:

| Piece | Lines | What it does | Reads | Verdict |
|---|---|---|---|---|
| `epics_io.py` | 247 | Channel Access reads; lazy pyepics; makes every value JSON-safe (CHAR waveform → str, numpy → Python, NaN → None) | EPICS | **Port as is** — well done |
| `config.py` + `instrument_usaxs.yaml` | 124 + 143 | Nested YAML: PV names, thresholds, SR570 maps, Obsidian paths, Tiled settings; seeded to `~/.aievaluator/` | file | **Port the data** (not Obsidian, not Tiled), new format (§4) |
| `checks/beam.py` | 101 | Ring current ≥ 1 mA, A-shutter enabled + ready, E-shutter ready | EPICS | Port into rules |
| `checks/energy.py` | 172 | Undulator 0–100 eV above mono; harmonic by energy band (<11 keV → 1, <25 → 3, else 3 or 5) | EPICS | Port into rules |
| `checks/flux.py` | 154 | Upstream diode counts, SR570 gain decoded, normalised to 200 nA/V, thresholds 500 / 5000 (placeholders) | EPICS | Port into rules |
| `checks/fitness.py` | 783 | 12 components front to back (ring … hutch), Markdown report, optional write to Obsidian | EPICS, file | **Restructure** (§2); Obsidian writing dropped (D5) |
| `checks/tunes.py`, `tiled_client.py` | 252 + 192 | Tune-scan metrics and good/bad verdict | Tiled | **Done** — `scan_analysis`, `tiled_client` |
| `pv_catalog.py`, `read_pvs`, `describe_checks` | ~80 | Read any PV in the config's catalog; dump the config | EPICS | **Drop** — `epics-mcp` does generic, policy-gated reads; findings carry their own limits (§3) |
| `cli.py`, `doctor.py` | 296 + 104 | `aievaluator check-*`, `fitness`, `read-pvs`, `doctor` | — | Port as `matilda-instrument` (§5) |
| `mcp_server.py` | 322 | 7 MCP tools | — | Replaced by Matilda's instrument group (§6) |
| `tools/*.py`, `fitness_report.sh` | — | Back-compat shims for BeamlineAdvisor and the Obsidian cron job | — | Drop after cutover; the cron job is retired (§7) |
| `skills/`, `instructions/` | ~950 md | Instrument digest, PV reference, beamline overview (also BeamlineAdvisor RAG) | — | **Move** into Matilda `docs/` and skills |
| `tests/` | ~900 | Fake-IO tests, no IOC needed | — | Port the pattern and cases |

---

## 2. Problems to fix in the port, not copy

1. **The same checks twice.** `fitness.py` re-implements beam, energy and
   flux with its own hardcoded constants (its comment says the duplication
   mirrors the original scripts). PV names are listed in four places.
2. **The two copies disagree.** Undulator offset: `check_energy` accepts
   0…100 eV, the fitness report −5…100 eV. At −3 eV one says OK, the other
   PROBLEM. **Decided (D1): −5…100 eV everywhere.**
3. **~25 thresholds hardcoded** in `fitness.py`, outside the YAML: WBS centre
   ±0.4 mm and size 0.4–0.8 / 0.4–0.9 mm; mirror stripe ±3 mm and the 12 keV
   boundary; slit 3 ≥ 2 mm; USAXS slits 0.2–1.7 mm and mode bands; guard-slit X
   positions (−100, ±5, 12–16 mm) and size 1–2 mm.
4. **Two code patterns.** beam / energy / flux each open their own `EpicsIO`
   and mix reading with judging; fitness separates `collect()` from
   `build_report()`. Only the second is testable without fakes.
5. **Unreachable reported as a fault.** Checked from the Mac today: no
   Channel Access, all four beam PVs "Cannot connect", and `check-beam`
   returns `"status": "problem"`, an instrument finding, although its own
   instructions say a dead IOC is not an instrument problem. An agent would
   tell the user the beam is down.
6. **Only ok / not-ok.** A legitimate mode shows as a failure (guard slits
   out of beam = "other experiment"), and informational items are either
   always OK (hutch) or unmarked (alignment position). **Decided (D2): guard
   slits out of beam and at the alignment position are `info`.** Only an X
   position outside every known mode (not < −100, not |X| < 5, not 12–16 mm)
   and a wrong opening stay `problem`.
7. **The fitness result is Markdown.** An agent has to parse prose to learn
   which item failed.
8. Flux thresholds are uncalibrated placeholders (known, stated in the code).

---

## 3. Design

New core subpackage `matilda/instrument/`: standard library + numpy, pyepics
imported lazily, no Qt, no matplotlib, never imported by the reduction path.

```
matilda/instrument/
  __init__.py        public API: check(), fitness_report(), Finding, StatusResult
  epics_io.py        EpicsIO + coerce_ca_value                 (ported unchanged)
  definition.py      load the instrument definition: packaged JSON + optional override
  usaxs_12ide.json   packaged definition: PV table, rule parameters, groups
  rules.py           one pure function per component: readings + parameters -> [Finding]
  status.py          COMPONENTS registry; collect(io, pv_keys); evaluate(); check(group)
  report.py          StatusResult -> Markdown text (pure; never writes a file)
  cli.py             matilda-instrument {check, fitness, tunes, doctor}
```

### One result model

```python
@dataclass(frozen=True)
class Finding:
    component: str        # "undulator"
    item: str             # "offset_from_mono"
    status: str           # "ok" | "problem" | "info" | "unreadable"
    message: str          # one human sentence
    value: object         # the number(s) judged, JSON-safe
    limits: str | None    # "-5 … 100 eV": the rule travels with the result
    pvs: tuple[str, ...]  # what was read

@dataclass(frozen=True)
class StatusResult:
    status: str           # "ok" | "problem" | "unreachable"
    group: str
    generated_at: str
    findings: list[Finding]
    readings: dict        # pv -> PvReading, for the report footer
```

Overall status: `problem` if any finding is a problem; otherwise
`unreachable` if anything needed could not be read; otherwise `ok`. A dead
IOC therefore never reads as a beam fault (fixes §2.5). `limits` in every
finding replaces `describe_checks`.

### One registry, front to back

```python
COMPONENTS = (            # order = report order
    Component("ring",        ("ring_current",),                rules.ring),
    Component("undulator",   ("und_energy", "und_harmonic"),   rules.undulator),  # needs mono
    Component("a_shutter",   ("a_shutter_enable", "a_shutter_ready"), rules.a_shutter),
    Component("wbs",         (...),                            rules.wbs),
    Component("mirror",      ("mirror_y",),                    rules.mirror),     # needs mono
    Component("mono",        ("mono_energy",),                 rules.mono),
    Component("slit3",       (...),                            rules.slit3),
    Component("e_shutter",   ("e_shutter_ready",),             rules.e_shutter),
    Component("flux",        ("flux_counts", "sens_num", "sens_unit"), rules.flux),
    Component("usaxs_slits", (...),                            rules.usaxs_slits),
    Component("guard_slits", (...),                            rules.guard_slits),
    Component("hutch",       ("hutch_temp", "beam_in_hutch"),  rules.hutch),
)
GROUPS = {"beam": ("ring", "a_shutter", "e_shutter"),
          "energy": ("undulator", "mono", "mirror"),
          "flux": ("flux",),
          "all": <every component>}          # = the fitness report
```

The quick checks are **subsets of the fitness report**, not separate code
(fixes §2.1, §2.2). Rules that need the mono energy get it from a shared
context computed first. Adding a component = PV entries in the JSON, one rule
function, one registry line. Each rule is a pure function, tested with plain
dicts (fixes §2.4).

### What is ported unchanged

`epics_io.py`; every PV name; every threshold value (moved into the JSON),
except the decided changes D1 and D2; the report's 12 sections, their order
and the PV table footer; exit codes 0 ok / 1 problem / 2 config error or
unreachable. Wording is regenerated from findings, so it may change slightly.

Not ported: the Obsidian path scheme, APS-cycle mapping and report writing
(D5).

---

## 4. The instrument definition file

JSON, not YAML: Matilda's config is already JSON and this adds no dependency
(pyyaml would be new; house rule: ask first).

- Packaged default `matilda/instrument/usaxs_12ide.json`: one PV table (each
  PV once), rule parameters per component (all thresholds from §2.3 included),
  groups, SR570 maps. No output paths of any kind.
- Optional override `~/.matilda/instrument.json` (or `MATILDA_INSTRUMENT`):
  **only the values that differ**, deep-merged over the default (decided,
  D7). Unknown keys and wrong types are logged and ignored, as `config.py`
  does. Never written by Matilda, so it cannot go stale the way aievaluator's
  seeded full copy does; `matilda-instrument doctor` shows the effective
  merged values and which came from the override.
- Tiled settings are not duplicated here; they come from `config.json` like
  everywhere else in Matilda.
- Kept separate from `config.json`: that file is flat daemon settings with
  per-key validation; this is a nested table of ~30 PVs and ~30 parameters.

---

## 5. Packaging and CLI

- `pyproject.toml`: new extra `epics = ["pyepics"]`; `[gui]` keeps pyepics
  (sample-plate editor). Daemon and server installs stay pyepics-free
  (invariant 3). `epics_io` raises a clear "install matilda[epics]" error
  only when a check actually runs.
- Console script `matilda-instrument`:
  - `check [--group beam|energy|flux|all] [--json]`
  - `fitness [--json]` — the Markdown report on stdout (or the structured
    result with `--json`); redirecting it to a file is the caller's choice
  - `tunes [--plan ...] [--hours N] [--json]` — tune verdicts from
    `scan_data` + `scan_analysis`, parity with `aievaluator check-tunes`
  - `doctor` — definition file in use (and override values), pyepics
    importable, one PV connects, Tiled reachable
- Docs: `docs/instrument-checks.md` (what each component checks and why, the
  definition file, cron), CLAUDE.md §2 map entry, CHANGELOG.

The sample-plate editor keeps its own `epics.caget`/`caput`; moving its reads
onto `epics_io` is a possible later cleanup, not part of this.

---

## 6. What this gives the MCP server

aievaluator's 7 tools become 2 new Matilda tools plus one already planned:

| aievaluator | Matilda |
|---|---|
| `check_beam_status`, `check_energy_match`, `check_flux`, `describe_checks` | `matilda_instrument_status(group="all", components=None)` → `StatusResult` |
| `fitness_report(write)` | `matilda_fitness_report()` → Markdown + `StatusResult`. Read-only, no `write` argument (D5); if the user wants it saved, the AIDA agent writes it with its own document tools |
| `check_tunes` | `matilda_list_scans` (verdicts), already in the MCP plan §9 |
| `read_pvs` | `epics-mcp` (generic, policy-gated) |

MCP total: 10 tools, under the ~15 where the plan switches to a dispatcher.
Both instrument tools are read-only, so neither needs AIDA's confirm gate. The
`instrument-status` / `instrument-staff` AIDA groups move to the Matilda
preset.

---

## 7. Schedule and cutover

On the Mac (no Channel Access here — verified; everything runs on fake
readings, as aievaluator's tests already do):

| Step | Work | Size |
|---|---|---|
| I1 | `epics_io` port; definition JSON + loader + override merge | 1 day |
| I2 | `Finding` / `StatusResult`, `rules.py` (12 components), registry, groups | 2 days |
| I3 | `report.py` (Markdown from findings); CLI + doctor | 0.5–1 day |
| I4 | Tests: one per rule branch, override merge, unreachable ≠ problem, report golden files (aievaluator's `fitness_report_good/problem.md` fixtures as the starting point) | 1 day |
| I5 | Docs; move `usaxs-instrument.md` and the `instructions/` PV references into `docs/` / `skills/` | 0.5 day |

At the beamline (after the shutdown):

| Step | Work |
|---|---|
| C1 | `matilda[epics]` in the beamline env; `matilda-instrument doctor` |
| C2 | Run both side by side for a few days (`aievaluator fitness --dry-run` vs `matilda-instrument fitness`); every difference must be one of the intentional ones (§2, decisions) |
| C3 | Retire the Obsidian cron job (`fitness_report.sh`) — tell whoever reads those records; repoint BeamlineAdvisor (`AIEVALUATOR_DIR` / env in its `settings.py`, RAG source path) and the AIDA preset |
| C4 | aievaluator: deprecation note in README, last release, archive the repo |

Order relative to the MCP plan: I1–I5 before MCP step L4, so the MCP
instrument group (§6) is a thin wrapper from day one.

---

## 8. Decisions

Decided (JIL, 2026-12-18):

| # | Question | Decision |
|---|---|---|
| D1 | Undulator offset window | **−5…100 eV** for every check (the −5 eV allows for PV readback precision) |
| D2 | Guard slits out of beam / at the alignment position | **`info`**, not `problem` |
| D5 | Fitness report to the Obsidian vault | **Dropped.** Matilda returns the report; saving it is the user's or the AIDA agent's job; a Matilda GUI may come later |
| D7 | Override file vs full seeded copy | **Override file**, only the differences |

Still open (the proposal's default applies if nothing is said):

| # | Question | Default |
|---|---|---|
| D3 | Hutch temperature and beam-in-hutch: `info` only? | `info` |
| D4 | Mirror stripe: \|Y\| < 3 mm Si (≤ 12 keV), Y > 3 mm Pt, Y < −3 mm Rh, both "higher energies" — correct? | port as is |
| D6 | Flux thresholds stay placeholders for now? (Calibrating per energy from history is a possible later feature.) | keep 500 / 5000 |
| D8 | Anything in aievaluator's `PLAN.md` wish list (e.g. HTTP transport) worth carrying over? | nothing |
| D9 | Live check 2026-12-18 flagged slit 3 at H 1.3 × V 1.4 mm (limit ≥ 2 × 2) and guard-slit X at 16.14 mm (data collection 12–16 mm). Real problems, or limits to widen? | **Decided: keep the limits for now.** All limits are revised during commissioning for the next cycle, together with other post-recommissioning changes; the skill tells agents that a problem right at a limit may be a stale limit |

---

## 9. Progress

**2026-12-18 — I1–I4 done** (branch `feature/instrument-checks`).

- `matilda/instrument/`: `epics_io.py` (ported unchanged), `definition.py` +
  `usaxs_12ide.json`, `findings.py`, `rules.py`, `status.py`, `report.py`,
  `tunes.py`, `cli.py`, `__main__.py`. `pyproject.toml`: `[epics]` extra,
  `matilda-instrument` script, JSON as package data.
- Tests: `tests/test_instrument.py` (definition and override merge, every
  rule's branches, groups, unreachable ≠ problem, report, CLI exit codes,
  doctor, tune verdicts on the recorded Tiled fixtures) and
  `tests/test_instrument_epics_io.py` (aievaluator's tests, ported). They need
  neither pyepics nor an IOC, so they run in CI. `test_gui_qt_shim.py` now
  also guards `matilda/instrument/` and resolves relative imports (checked by
  planting a violation). Full suite 456 passed, ruff clean.
- Docs: `docs/instrument-checks.md`, CLAUDE.md map, configuration.md
  pointer, CHANGELOG.
- **C2 done early, on the Mac.** Channel Access works from the Mac through
  the gateway `10.54.122.102:16661` (the backup `10.54.122.63:16661` did not
  answer that day). `matilda-instrument fitness` and `aievaluator fitness
  --dry-run` on the same live state gave identical verdicts on all 12
  components (4 problems: slit 3, E-shutter closed, flux near zero, guard X
  16.14 mm). Neither D1 nor D2 applied to that state.

As-built deviations from §3:

- Groups (`beam`, `energy`, `flux`, `all`) live in code next to the
  registry (`status.GROUPS`), not in the JSON: they are structure tied to
  the rule functions, not site values.
- `tunes.py` added as a core function (`tune_verdicts`) rather than CLI-only
  code, so the MCP server can reuse it.
- `check()` without pyepics does not raise: every finding is `unreadable`
  with the install hint, overall `unreachable`.
- D3, D4, D6, D8: proposal defaults applied (hutch `info`, mirror mapping as
  is, flux thresholds kept, nothing carried over).

**2026-12-18 — I5 done.** aievaluator's `instructions/*.md` moved to
`docs/instrument/` (provenance note added, offset window and tune-output
table updated to Matilda); the digest `skills/usaxs-instrument.md` adapted
(Matilda tool names, −5 … +100 eV, `unreachable` ≠ beam down, limits under
revision). aievaluator's own usage skills (`aievaluator.md`,
`aievaluator-scripts.md`) are not moved: Matilda's MCP instructions and
`matilda-usage` skill replace them (MCP plan §8).

Left: the beamline steps C1, C3 (BeamlineAdvisor's RAG source should then
point at `docs/instrument/`), C4; limit revision at commissioning (D9).

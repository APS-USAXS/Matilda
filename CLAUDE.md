# CLAUDE.md

Orientation file for AI agents working in this repository. It tells you *where*
things are and *what rules apply*, not what every function does.

Matilda reduces USAXS / SAXS / WAXS data collected at APS beamline 12-ID-E:
two desktop GUIs for users, plus a headless daemon for beamline staff. The
daemon runs **in production on `usaxscontrol.xray.aps.anl.gov`** — a bug here
corrupts live experiment data during a user's beamtime. Treat changes to the
reduction path accordingly.

---

## 1. Commands

```bash
pip install -e ".[gui,dev]"   # dev install
pytest                        # full suite (tests/, test_*.py only)
ruff check matilda/           # lint
matilda                       # the polling daemon (beamline only)
matilda-gui                   # launcher panel: one button per GUI tool (gui/launcher.py TOOLS)
matilda-reduce                # interactive data reduction
matilda-sample-plates         # sample-plate position editor
matilda-scans                 # scan viewer: tune/find scans from Tiled (staff)
matilda-simulate              # USAXS scattering simulator: model + blank → predicted measurement
matilda-instrument doctor     # instrument checks (needs .[epics]): check / fitness / tunes / doctor
matilda-mcp                   # MCP server for AI agents, stdio (needs .[mcp]); see docs/mcp.md
```

`tests/manual_test.py` is a hand-run integration script with hardcoded local
paths — it is deliberately excluded from collection. Don't wire it into CI.

---

## 2. Architecture

```
Tiled server (HTTP/REST)
        │  FindLastScanData() / FindLastBlankScan()
        ▼
matilda.py  ── polling loop (5 s sleep between cycles)
        ├── convertFlyscan.py   USAXS flyscan  → I(Q)
        ├── convertUSAXS.py     USAXS step-scan → I(Q)
        ├── convertSWAXS.py     SAXS/WAXS 2-D   → I(Q) via pyFAI
        ├── pynika   (subprocess, conda run)  triggered by AgBehenate/LaB6 names
        ├── pyirena  (subprocess, conda run)  fit_pyirena, merge_data
        ├── plotData.py         JPEG summary plots → web directory
        └── hdf5code.py         NXcanSAS read/write
```

| Path | Responsibility |
|---|---|
| `matilda/matilda.py` | Orchestrator; `main()` is the console-script entry point |
| `matilda/convert*.py` | Per-technique reduction to I(Q) |
| `matilda/reduce.py` | One entry point for all front ends (GUI worker, MCP, daemon provenance): `reduce_file`, `resolve_blank`, `REDUCTION_PARAMETERS` (names, defaults, units, choices), `provenance_for` (who/why sasnote keys) |
| `matilda/scan_info.py` | Cheap facts about a scan file (technique, number, time, energy, chain, SDD, reduction + provenance) for all three layouts |
| `matilda/blanks.py` | Blank candidates: facts and hard incompatibilities only (ranking deferred, `plans/mcp_server.md` §14) |
| `matilda/compare.py` | Compare two reductions: ratio overall and per Q decade, points beyond 2σ, provenance diff |
| `matilda/rereduce.py` | Copy-mode re-reduction for the MCP (`<folder>_rereduced/[tag]`), blank check, agent provenance; originals never touched |
| `matilda/desmearing*.py` | Slit desmearing (USAXS) |
| `matilda/hdf5code.py` | All NXcanSAS HDF5 read/write |
| `matilda/readfromtiled.py` | Tiled queries (daemon) |
| `matilda/tiled_client.py` | Auth-ready, throttled Tiled client (scan viewer; later daemon, MCP) |
| `matilda/scan_data.py` | 1-D scans (tune/find) from Tiled: registry, search, download, decimation |
| `matilda/scan_analysis.py` | Peak stats: instrument centroid (apstools `lineup2`), aievaluator verdict |
| `matilda/instrument/` | Read-only EPICS instrument checks (ex-aievaluator): component registry (`status.py`), pure rules (`rules.py`), JSON definition + override, Markdown report, `matilda-instrument` CLI. Headless; pyepics lazy (`[epics]` extra) |
| `matilda/mcp/` | MCP server (`matilda-mcp`): `tools.py` plain functions, `server.py` the only SDK import, `_mcp_common.py` plumbing shared with pyIrena/Bernardyn. Headless |
| `matilda/dose/` | Radiation dose per reduction → `dose_*` sasnote keys. `radiation_dose.py` + `radiation_dose_tables.py` are **vendored from pyIrena — never edit here** (`~/GitHub/pyirena/scripts/sync_dose_modules.py`); `ion_chamber.py` (Igor IonChamber port) and `sample_dose.py` (adapter, never raises) are Matilda's. Headless; xraydb lazy |
| `matilda/simulate/` | USAXS scattering simulator core: blank → instrument (`instrument_blank.py`, read-only; reference blanks JSON), model readers (`model_curve.py`: Matilda, pyIrena results, NXcanSAS, ASCII), forward model S = T·(B + K·d·Ĩ) (`forward.py`). `smearing.py` is **vendored from pyIrena — never edit here**. Headless |
| `matilda/config.py` | Site config `~/.matilda/config.json` (defaults = beamline values) |
| `matilda/supportFunctions.py` | Shared helpers; re-exports HDF5 helpers (`F401` allowed) |
| `matilda/supportNikaFunctions.py` | Nika-derived 2-D routines |
| `matilda/technique_detector.py` | Fly/step/SAXS/WAXS detection (h5py only; GUI + batch) |
| `matilda/plotData.py` | matplotlib JPEG plots (target for pyqtgraph replacement) |
| `matilda/gui/_qt.py` | Single Qt import point for `gui/` — import Qt names from here |
| `matilda/gui/launcher.py` | `matilda-gui` panel; `TOOLS` lists the buttons, each tool runs in its own process. A new GUI tool = one `TOOLS` entry (test enforces it for GUI console scripts) |
| `matilda/gui/data_reduction/` | Interactive reduction GUI (`matilda-reduce`) |
| `matilda/gui/sample_plate_setup.py` | Sample-plate editor |
| `matilda/gui/scattering_simulator/` | Scattering simulator GUI (`matilda-simulate`); thin front end over `simulate` |
| `matilda/gui/scan_viewer/` | Scan viewer GUI (`matilda-scans`); thin front end over `scan_data` |

Site settings (`imagePath`, conda paths, Tiled server/catalog, look-back
windows) come from `matilda/config.py`, i.e. `~/.matilda/config.json`, whose
built-in defaults are the beamline values. Change a default there, never by
hard-coding a module constant. See `docs/configuration.md`, and
`docs/architecture.md` for the remaining constants (`pyirena_config.json` /
`merge_config.json` filenames).

### Invariants — do not break these

1. **Deployment target is RHEL 8 with GLIBC 2.28.** `PySide6` is pinned
   `>=6.4,<6.8` because 6.8+ requires GLIBC 2.32. Do not raise that ceiling
   without checking the beamline machine first.
2. **PySide6, never PyQt6.** The two in one environment break Qt
   platform-plugin resolution (on macOS: "cocoa not found"). The `[gui]` extra
   installs PySide6 only. Qt enters the package through exactly one file,
   `matilda/gui/_qt.py` (PySide6, PyQt6 fallback, `Signal` normalised); GUI
   modules import their Qt names from it and never from a binding directly.
3. **The daemon must stay headless.** `matplotlib` is a core dependency and is
   used from the daemon path; Qt and `pyepics` live in the `[gui]` extra so a
   server install can omit them. Nothing on the reduction path may import
   `matilda.gui`.

   Invariants 2 and 3 are enforced by `tests/test_gui_qt_shim.py`, which scans
   source rather than imports — it fails on a new direct binding import even
   where Qt is not installed.
4. pynika and pyirena are invoked as **subprocesses via `conda run`**, not
   imported. They have their own environments on purpose — do not "simplify"
   this into an import.
5. NXcanSAS output is consumed downstream by pyirena, DataReporter and Igor
   Irena. Changing field names or units is a breaking change for all three.
   Reduction provenance goes in the subentry's `sasprocess/sasnote`; add
   keys, never rename them.
6. Raw data are never modified. Overrides (thickness, transmission, Qmin)
   live only in the reduced NXcanSAS entry.

---

## 3. Conventions

**Scientific.** Q in Å⁻¹, intensity in cm⁻¹ (absolute) after calibration.
Single-letter physics names (`I`, `Q`, `l`) are idiomatic — `E741` is disabled
for that reason, don't rename them.

**Code.** Python ≥3.11 — a deliberate deviation from the ≥3.10 house floor,
reasoned in `pyproject.toml` (server and CI are 3.11/3.12). `ruff` with
`select = ["E4","E7","E9","F","B006"]` — correctness rules only; style rules
are deliberately off for now. `line-length = 200` is a **legacy
accommodation**, annotated as such in `pyproject.toml`. New code should still
target 100 and the ceiling should come down as legacy files get rewritten.

Build is `setuptools>=77` with a **static `version` in `pyproject.toml`** — that
string is what `hdf5code.py` stamps into every NXcanSAS file, so bump it in the
same commit that earns the bump and tag the release `v<version>`.

**Testing.** New reduction math needs a test in `tests/`. `test_smoke_reduction.py`
is the end-to-end guard — keep it passing. Tests must not need Tiled or a display.

---

## 4. Where to look

| If you are… | Read |
|---|---|
| Getting oriented | `docs/architecture.md` (full module reference) |
| Working on desmearing | `docs/desmearing-methods.md`, `docs/desmearing-paper.md` |
| Working on the reduction GUI | `docs/matilda-gui.md` |
| Working on sample plates | `docs/sample-plate-setup.md` |
| Deploying or debugging the daemon | `docs/service.md`, `docs/configuration.md`, `docs/operations.md`, `serv_matilda.sh`, `matilda_server.service` |
| Installing | `docs/installation.md` |
| Looking for open work | `TODO.md` (open items), `PLAN.md` (design history / notes) |
| Working on the scan viewer / tune scans | `docs/scan-viewer.md` (user guide), `PLAN-scan-viewer.md` (design + task list), `TestData/tiled/` fixtures, `scripts/record_tiled_fixtures.py` |
| Working on the MCP server | `docs/mcp.md` (setup, tools), `plans/mcp_server.md` (design, schedule) |
| Working on instrument checks | `docs/instrument-checks.md` (user guide, CA setup), `plans/instrument_checks.md` (design, decisions D1–D8) |
| Working on the scattering simulator | `docs/scattering-simulator.md` (user guide), `plans/scattering_simulator.md` (design, decisions D1–D9, validation) |
| Working on the USAXS flat background (non-attenuated E, negative-intensity lifts) | `plans/usaxs_flat_background.md` (draft, decisions open; Matilda + Igor) |
| Working on the radiation dose | `docs/radiation-dose.md` (keys, inputs, accuracy), `plans/radiation_dose.md` (design, decisions D1–D6); the method itself is pyIrena's (`pyirena/planning/radiation-dose/PLAN.md`) |

`ControlData/`, `TestData/` and `IgorExample/` are fixtures and references, not
shipped code; `CodeFragments`, `IgorExample` and `docs` are excluded from ruff.

---

## 5. Maintaining this file

This is a map, not documentation. Update it when a module is added or removed
from §2, when an invariant changes, or when a command in §1 changes. Do not
duplicate `docs/architecture.md` here — link to it.

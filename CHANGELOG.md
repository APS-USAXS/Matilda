# Matilda Changelog

All notable changes to this project are documented here.
Format follows [Keep a Changelog](https://keepachangelog.com/en/1.0.0/).

---

## [Unreleased]

## [0.5.1] — 2026-12-30

### Changed — scattering simulator: flat instrument background (2026-12-30)

- The forward model now restores the flat instrument background E, which the
  sample does not attenuate: S = T·(B + K·d·Ĩ) + (1 − T)·E. Before, scaling
  the whole blank by T also scaled E away, so the high-Q floor of strongly
  absorbing samples was underpredicted (plans/scattering_simulator.md D10,
  §16).
- E defaults to the mean of the last 6 blank points for USAXS (Igor's `flat`;
  an upper bound) and 0 for SAXS/WAXS. Override it with `flat_background` in
  `predict`, the MCP `matilda_simulate`, and the GUI ("Flat background"); 0
  switches it off.
- The predicted reduced data include the flat excess E·(1 − T)/(T·K·d) that
  the reduction leaves in. New `Prediction` fields: `flat_background`,
  `flat_background_source`, `flat_excess_per_cm`, `flat_crossover_q`. New MCP
  result block: `flat_background`. Warnings appear when the excess exceeds the
  model inside the signal range, and when the model is measured data (which
  already contains the excess). Signal detection still uses the model alone.
- The reduction itself is unchanged.

## [0.5.0] — 2026-12-29

### Added — scattering simulator extras: dose, pyIrena template, combined view (2026-12-29)

- **Predicted dose** of the planned measurement:
  - Shown in the GUI summary, in `Prediction.dose` and in the MCP result.
  - Calculated by the reduction's own dose code: flux from the blank's I0
    ion chamber, the user's composition (water when none).
  - The planned exposure scales it; the blank's own composition is never
    used.
- **"pyIrena template…"** (GUI) and `write_pyirena_template` write a pyIrena
  model-data file whose Q grid covers the blank(s). Calculate the model on it
  in pyIrena Modeling and load it back. pyIrena's own reader accepts it.
  pyIrena's `core/model_data.py` is vendored byte-identically for the grid.
- **Combined view**, "USAXS + SAXS + WAXS (Q coverage)":
  - The same sample on the blank's companions: reference blanks with the
    same name, or the same file in the sibling `_usaxs` / `_saxs` / `_waxs`
    folders.
  - Plotted as the model coloured where each instrument sees it.
  - MCP: `matilda_simulate(..., companions=true)`.
- Formula and density are usable with an entered T (for μ, optimum thickness,
  dose). A formula without a density is then a warning, not an error.
- Plot fix: limits from one view no longer clamp the next view's range.

### Added — reference blanks for the scattering simulator (2026-12-29)

- Six reference blanks ship with Matilda, all 21 keV, 2026-12 setup, FX4
  chain: USAXS, SAXS and WAXS, each with an air blank and with a
  water-in-NMR-tube blank. The water blanks' notes explain that T and the
  model are relative to the blank.
- The GUI starts with the first reference blank loaded.
- A pyIrena model-data template's placeholder curve (I = 1) is no longer
  offered as a model; the models saved into the template are.

### Added — scattering simulator in the MCP server (2026-12-29)

- Two read-only tools, in a new "plan" group:
  - `matilda_list_reference_blanks()`.
  - `matilda_simulate(blank, model_path, thickness_mm, ...)` predicts what
    USAXS / SAXS / WAXS will record from a model on absolute scale: T, μ and
    optimum thickness, multiple scattering, reduction Qmin and range of
    signal, ratio per Q decade, decimated curves.
  - The blank is a reference id or a blank file. A reduced model file
    supplies its T scaled to the new thickness when none is given.
  - New error codes `MODEL_UNUSABLE` and `TRANSMISSION_NEEDED`.
- The server instructions gain a PLANNING section; new skill
  `matilda/skills/experiment-planning.md` (draft). Both forbid inventing a
  model or a composition.

### Added — USAXS scattering simulator GUI, `matilda-simulate` (2026-12-29)

- New tool, also a button in the `matilda-gui` panel. Choose a reference
  blank or a blank file, open a model (pyIrena result, reduced data, NXcanSAS
  or ASCII), and set thickness, transmission (or formula + density) and
  exposure. The plot recalculates on every change.
- Two views: **as measured** (default), the blank and the predicted sample in
  instrument units, so the effect of transmission is visible; and **reduced**,
  the predicted I(Q) ± σ with the usable Q range shaded.
- A summary gives T, μ and optimum thickness, multiple-scattering
  probability, predicted Qmin and signal range, sample/blank per Q decade, and
  warnings.
- CSV export (`matilda.simulate.export`), plot image, session kept in
  `~/.matilda_simulator_session.json`. User guide:
  `docs/scattering-simulator.md`.
- The predicted reduced USAXS data now start at the predicted reduction Qmin,
  as the reduction's own output does.
- The Qt shim exports `QRadioButton` and `QButtonGroup`.

### Added — USAXS scattering simulator, core (2026-12-29)

- `matilda.simulate` (headless): predicts what a sample will look like on
  USAXS (fly or step scan, Si 220 or Si 440), SAXS or WAXS, from a blank (the
  instrument) and a model on absolute scale (pyIrena Modeling / Unified fit
  result, a reduced measurement, generic NXcanSAS, or ASCII). The forward
  model S = T·(B + K·d·Ĩ) is the exact inverse of Matilda's reduction. Port and
  correction of Igor `IN3M_CalculateDataFromModel`, whose `Ĩ·K/T + B + flat/T`
  is wrong. Design: `plans/scattering_simulator.md`. GUI and MCP follow (M2, M3).
- Diagnostics: transmission and optimum thickness from formula + density;
  predicted reduction Qmin and range of usable signal; an uncertainty estimate;
  multiple-scattering probability over the model's range.
- Reference blanks (JSON) in `matilda/simulate/reference_blanks/`, made with
  `scripts/make_reference_blank.py`; the new site setting
  `reference_blanks_dir` adds or overrides blanks without a release.
- Blank files are never written: the simulator reads them read-only.

### Changed

- Internal extractions on the reduction path, with no change in numbers. Eight
  reductions (fly, step, SAXS, WAXS, both counting chains) were checked
  bit-for-bit before and after.
  - `computeBlankFlyscan` / `computeBlankStepscan` reduce a blank in memory;
    `getBlank*` add the cache.
  - `find_usaxs_qmin_index` is the automatic USAXS Qmin.
  - `convertSWAXS._monitor_terms` returns the monitor and transmission readings.
  - `readCachedBlank` reads a current blank cache read-only.

### Fixed

- `detect_technique` recognises a fly scan by its `/entry/flyScan` group.
  Before, a fly scan outside a `*flyscan*` / `*_usaxs*` folder came out as
  "Unknown". The markers it looked for (`AR_start`, `upd2`) are in no file.
  Step-scan detection is unchanged.

### Changed — `matilda-gui` is now the Matilda panel (2026-12-28)

- `matilda-gui` opens a small panel with one button per desktop tool (Data
  reduction, Sample plates, Scan viewer), so users need a single command.
  Each button runs its tool in a separate process: a crash or hung query in
  one tool cannot freeze the others, and closing the panel leaves open tools
  running. A tool that exits with an error is reported in a dialog.
- The data reduction GUI is now `matilda-reduce` (previously `matilda-gui`).
  `matilda-sample-plates` and `matilda-scans` are unchanged.
- `matilda/gui/launcher.py`: a new tool is one entry in `TOOLS`;
  `tests/test_launcher.py` fails if a GUI console script has no button.
- The `reduction_client` provenance value stays `matilda-gui`, so saved
  files are unchanged.

### Added — radiation dose per reduced measurement (2026-12-27)

- Every calibrated USAXS / SAXS / WAXS reduction (daemon, GUI, MCP) records
  the X-ray dose it delivered in `sasprocess/sasnote`: `dose_Gy`,
  `dose_upper_Gy` (Eq. 10 bound), `dose_rate_Gy_s`, `energy_density_J_cm3`,
  the dose per 10¹² ph/mm² for every file, and the inputs used (`dose_*`;
  full list in `docs/radiation-dose.md`). Additive keys only; I(Q) and
  `REDUCTION_VERSION` unchanged.
- `matilda/dose/`: pyIrena's dose method vendored byte-identical
  (`radiation_dose.py`, `radiation_dose_tables.py` v1.0.0, kept in step by
  `pyirena/scripts/sync_dose_modules.py`); `ion_chamber.py`, a verbatim port
  of Igor `IonChamber3.3.ipf` (flux from the FX4 I0 current; Ar K-edge
  comparison fixed); `sample_dose.py`, the adapter, which never raises into
  a reduction.
- Composition from `entry/sample/chemical_formula` / `density`, or the new
  reduction parameters `sample_formula` / `sample_density`. Without a
  formula, water is assumed and marked; a sample absorbing > 2× water is
  flagged `dose_reported_as = lower_bound`.
- Exposure time from `entry/sample/exposure/xray_exposure_time` when
  present, else the scan intervals (`dose_time_source`).
- `ion_chamber` block in `~/.matilda/config.json` (N₂, 60/17.5/17.5 mm,
  1 mil Kapton); dict-valued config keys now merge sub-key by sub-key.
- GUI status line shows the dose after each file; MCP `matilda_reduce`
  results carry a `dose` summary and `matilda_list_files` a one-line `dose`.
- **New dependency `xraydb`** (core). Install it in the production env
  before deploying (`docs/service.md`).
- Scaler-chain files (before 2026-09-26) get the per-fluence dose only.

---

## [0.4.0] — 2026-12-18

### Added — agent skills shipped with the package (2026-12-18)

- `matilda/skills/` (package data, so a normal `pip install` has them):
  `matilda-usage` (working with a user through the MCP tools),
  `usaxs-rereduction` (draft, under review: request → parameter, what each
  setting does, symptom → cause → change, what re-reduction cannot fix) and
  `usaxs-instrument` (moved here from the repo-root `skills/`).
- Drift tests: skills name only existing tools, and the re-reduction
  skill's parameter table names only real parameters.
- `docs/matilda-gui.md`: extrapolation choices and Q start (0.15 Å⁻¹)
  corrected; desmearing default is truncated Abel.

### Added — MCP re-reduction tools (2026-12-18)

- `matilda-mcp` now has `matilda_list_files`, `matilda_inspect_file`,
  `matilda_find_blanks`, `matilda_describe_parameters`, `matilda_reduce`
  and `matilda_compare_reductions` (nine tools in all).
- `matilda/rereduce.py`: copy-mode re-reduction into
  `<folder>_rereduced[/<tag>]`; originals byte-identical (tested). Records
  `matilda-mcp`, the agent's note, the MCP client, the source file and the
  previous blank. Server settings `MATILDA_DATA_ROOT`,
  `MATILDA_OUTPUT_ROOT`, `MATILDA_MCP_MAX_FILES` (default 20),
  `MATILDA_MCP_ALLOW_IN_PLACE`. See `docs/mcp.md`.

### Fixed — fly-scan and step-scan blanks mixed (2026-12-18)

- The reduction GUI treated USAXS fly-scan and step-scan blanks as
  interchangeable (a blank assigned on the other tab, or the nearest blank
  of the other kind in auto mode), but the converters read the blank with
  the sample's own importer and fail with `KeyError` in both directions.
  Blanks are now taken only from the sample's own technique; a case that
  used to crash now reduces with a valid blank or without one. Results
  that reduced before are unchanged.

### Added — scan facts, blank candidates, reduction comparison (2026-12-18)

- `matilda/scan_info.py`: what a scan file says about itself (technique,
  scan number, start time, energy, counting chain, SAXS/WAXS detector
  distance, raw thickness, whether and how it was reduced, provenance),
  read cheaply from all three file layouts.
- `matilda/blanks.py`: candidate blanks for a sample, nearest in time first,
  with problems (incompatible technique, different counting chain) and
  warnings (energy, detector distance); marks the daemon's choice and the
  blank in use. Ranks nothing more: blank rules are a deferred discussion.
- `matilda/compare.py`: compare two reductions of a sample (median ratio,
  10–90 % spread, ratio per Q decade, fraction beyond 2σ, provenance
  differences).

### Changed — one reduction entry point; who reduced a file is recorded (2026-12-18)

- `matilda/reduce.py`: `reduce_file`, `resolve_blank`, `check_parameters`,
  `capture_warnings` and `REDUCTION_PARAMETERS` (the single table of
  parameter names, defaults, units and allowed values), moved out of the
  GUI worker so headless code (the MCP server) can use them. The GUI worker
  is now a thin Qt shell over it. Defaults are unchanged; a test checks that
  `reduce_file` gives bit-identical intensities to the converter.
- New `sasprocess/sasnote` keys (additive): `reduction_client`
  (`matilda-daemon` / `matilda-gui` / `matilda-mcp` / `matilda-cli`),
  `agent_reduced` (1 when an AI agent reduced the file) and
  `reduction_note`. The daemon and the GUI write them from now on. The
  converters take a `provenance_extra` argument for this.
- Reduced numbers do not change (`REDUCTION_VERSION` unchanged).

### Added — MCP server, first slice (2026-12-18)

- `matilda-mcp` (`matilda/mcp/`, extra `matilda[mcp]`, mcp 1.x): stdio MCP
  server for AI agents with the read-only tools `matilda_instrument_status`,
  `matilda_fitness_report` and `matilda_list_scans`. Failures come back as
  `{"error", "code", "suggestion"}`. Re-reduction tools follow.
- `matilda/mcp/_mcp_common.py`: guarded SDK import, structured errors,
  path confinement and image helpers, written to be shared byte-identical
  with the pyIrena and Bernardyn servers.
- `docs/mcp.md`: client setup (Claude Code, Claude Desktop) and tool list.

### Fixed — instrument checks hung without Channel Access (2026-12-18)

- `EpicsIO.read_many` now connects to all PVs at once with one shared
  deadline, and the checks use it. Without a CA route the full fitness
  report took 28 × 5 s (inherited from aievaluator) and timed out in AIDA
  (60 s tool limit); it now returns `unreachable` in about 5 s.

### Added — Instrument checks, ported from aievaluator (2026-12-18)

- `matilda/instrument/`: read-only EPICS checks of the 12-ID-E instrument —
  ring, undulator (offset from mono, harmonic), A/E shutters, white-beam
  slits, mirror stripe, mono, slit 3, upstream flux, USAXS and guard slits,
  hutch. One component registry; the beam / energy / flux checks are
  subsets of the fitness report. Results are `Finding`s with their own
  limits, overall `ok` / `problem` / `unreachable`.
- `matilda-instrument` (also `python -m matilda.instrument`): `check`,
  `fitness` (Markdown on stdout), `tunes` (verdicts via `scan_analysis`),
  `doctor`. New extra `matilda[epics]` (pyepics); the daemon does not need it.
- PV names and all thresholds in `matilda/instrument/usaxs_12ide.json`;
  local changes in an override file `~/.matilda/instrument.json` holding
  only the differences.
- Differences from aievaluator: undulator offset window −5…+100 eV for every
  check; guard slits out of beam / at alignment and the hutch items are
  `info`; an unreachable IOC is `unreachable`, never a beam fault; no
  Obsidian writing and no generic PV reads (use `epics-mcp`). Same verdicts
  as aievaluator on the live instrument, checked side by side 2026-12-18.
- `docs/instrument-checks.md`, including Channel Access setup for a laptop
  through the CA gateway.
- `tests/test_gui_qt_shim.py` now also guards `matilda/instrument/` and
  resolves relative imports.

## [0.3.0] — 2026-12-17

### Added — Scan Viewer peak analysis (2026-12-17)

- `matilda/scan_analysis.py`: the peak center, FWHM and peak test exactly as
  the tune computes them (apstools `lineup2`: centroid = sum(x·y)/sum(y), raw
  y). Checked against the centers the tunes stored. Also aievaluator's
  good / bad tune verdict, ported unchanged; its thresholds are site
  settings (`tune_verdict_snr_min`, `tune_verdict_fwhm_max_fraction`,
  `tune_verdict_edge_fraction`).
- Scan Viewer: Verdict, Center, FWHM and Max columns with the reasons in
  tooltips; "Shift to center"; a trend plot of center / FWHM / max vs time
  under the curves, broken at energy changes; "Export table…" (one row per
  scan).
- Runs written by apstools ≥ 1.7.10 carry their own `signal_stats` stream;
  the viewer shows those stored values when present. The search now also
  returns each run's stream names, so there are no extra requests.

### Fixed — Scan Viewer axes after "Normalise to max" (2026-12-17)

- Toggling "Normalise to max" now re-fits the y axis, and "Shift to center"
  the x axis, on every tab. After any mouse zoom pyqtgraph had switched
  auto-range off, so the curves (max 1 normalised vs raw currents of 1e8)
  stayed out of view until right-click → View All. It showed on `ar`, the
  tab users zoom into, but the code was the same for all tabs. New scans and
  auto refresh still keep the user's zoom.

### Fixed — Linux GUI start-up messages (2026-12-17)

- All Matilda GUIs: no more `Could not find the Qt platform plugin
  "wayland"` and `Qt: Session management error` lines on RHEL 8 Wayland
  desktops (`_qt.prepare_platform_env`).

### Added — Scan Viewer GUI, `matilda-scans` (2026-12-17)

Staff tool for the instrument's tune and find scans stored in Tiled
(`tune_mr/ar/a2rp/dx/dy`, `find_mr/ar/a2rp`). It replaces the Igor "Bluesky
Plots" panel for these scans. User guide: `docs/scan-viewer.md`.

- Pick scan types and a time window (quick "last 1 h … 3 d" buttons or a
  date range). Runs are listed newest first; the checked ones are overlaid,
  one tab per axis.
- Long windows are thinned to "Max curves" per tab (newest kept, then evenly
  spaced) and only checked runs are downloaded. Downloads run in the
  background, throttled and cancellable, and are cached for the session.
- Up to 10 curves get distinct colours and a legend; more are coloured by
  time. Find scans are dashed, failed or aborted runs dotted and grey in the
  table.
- An orange banner, and orange energies in the table, when compared runs
  differ by more than 5 eV.
- Normalise to max, click a curve to identify it, CSV and image export,
  optional auto-refresh, server and login status, remembered window state.

### Added — scan viewer core (2026-12-17)

Headless groundwork for the `matilda-scans` staff tool, which plots tune and
find scans from Tiled (replacing the Igor Bluesky reader for tunes). Design
and task list: `PLAN-scan-viewer.md`. No change to the daemon or the
reduction path.

- `matilda/tiled_client.py`: Tiled client with a request throttle (protects
  the beamline server), typed errors, and an authentication hook ready for
  API-key or token login (only "no login" today). It downloads only the
  columns needed (~1 kB per tune instead of ~24 kB).
- `matilda/scan_data.py`: scan-plan registry (`tune_mr/ar/a2rp/dx/dy`,
  `find_mr/ar/a2rp`), run search, download with a fallback to run metadata,
  decimation of long series, energy checks (±5 eV) and a session cache.
- Site config keys `tiled_url`, `tiled_auth`, `tiled_min_interval_s`,
  `scan_plans`, `scan_viewer_max_curves`, `scan_viewer_max_runs`,
  `energy_tolerance_keV` (see `docs/configuration.md`). Existing config files
  load unchanged.
- Recorded Tiled responses in `TestData/tiled/` (from
  `scripts/record_tiled_fixtures.py`) so the tests run without a server.
- `pyqtgraph>=0.13.7` floor in the `[gui]` extra, matching Bernardyn.

### Fixed — FX4 "Ext. trig." sliver points (2026-12-06)

- Firmware 26.10.151957 occasionally closes a fly-scan point twice at one
  PSO edge, leaving a 1-2 sample "sliver" (0.2-0.4 ms) next to the real
  interval: 0-18 per 8000 pulses, independently on each box, while the D1
  edge counter stays exactly 2 x NumPulses. Left in, each sliver shifted
  every later point one AR position (Q ~0.2-0.3 % high, up to ~1.3 %) and
  put UPD and I0 out of step. `_importFlyscanFX4` now folds each sliver back
  into the point it was split from (totals and counts add, sigma pooled,
  channel_time summed) before pairing with `AR_PulsePositions`, Ext. trig.
  files only; bulb files reduce bit-identically. A sliver is a point with
  < 25 % of the median sample count of its 9 neighbours
  (`fx4support.FX4_SLIVER_FRACTION`, `merge_fx4_slivers`). Merge counts go
  to `RawData["SliversMerged"]` and provenance
  `fx4_slivers_merged_upd` / `fx4_slivers_merged_i0`.

### Added — application icon

- **Matilda has its own icon in the Dock, taskbar and window title bars.** Both GUIs (`matilda-gui`, `matilda-sample-plates`) used to show the generic Python icon. The icon (concentric scattering rings) is part of one family with pyIrena, Matilda, Anisa, Bernardyn and AIDA: the same tile shape and line weight, a colour per tool. Files: `matilda/gui/icon.py`, `matilda/gui/resources/app_icon.png` (shipped via `package-data`); the source SVG, `.icns` and `.ico` are in `icons/`.

### Changed — raised buttons shared with pyIrena

- Push buttons in both GUIs are drawn raised (gradient face, bevel, sunken
  when pressed), with the same look and colour meaning as pyIrena, Bernardyn,
  AIDA and DataReporter. Sample-plate setup: Drive to table values and
  Export usaxs.mac are green (main action), Save current position to table is
  orange (caution: overwrites the row), STOP MOTORS is red, Reset Tool is
  orange (revert), Beamline Survey is blue (tool). Data reduction: "? Help"
  stays red.
- `matilda/gui/raised_buttons.py` is a vendored copy of pyIrena's; do not
  edit it here, refresh it with `pyirena/scripts/sync_raised_buttons.py`.

### Added — FX4 "Ext. trig." fly scans (firmware 26.10.151957)

- `_importFlyscanFX4` reads `flyScan/fx4_trigger_mode` (dataset or group
  attribute). In `Ext. trig.` a point runs from rising edge *i* to *i+1*, so
  point *i* is paired with `AR_PulsePositions[i]` — shifted by one from the
  bulb rule — and no point is dropped (the point count matches the pulse
  positions exactly). Files without the marker, or in `Ext. bulb`, keep the
  bulb rule (drop the leading position) and reduce bit-identically. The mode
  is carried as `RawData["TriggerMode"]`.

### Added — reduction provenance, site configuration

Reduced I(Q), Q, errors and SMR data are bit-identical to before. The only
changes to saved files are additions, plus the `run` and `Tdev` values below.
`REDUCTION_VERSION` is unchanged, so existing caches stay valid; they simply
lack the new group until they are re-reduced.

- **Provenance in every NXcanSAS subentry** (`<name>` and `<name>_SMR`): a new
  `sasprocess` group (NXprocess / SASprocess) records the technique, the
  counting chain and the blank. It also records the transmission used and
  measured and whether it was overridden, the thickness used, from the file,
  and overridden, μ mode, Qmin used, auto and overridden, the desmearing
  method, and the Abel smoothing width that was actually used. All of it is
  under `sasprocess/sasnote`; the key list is in `docs/architecture.md`.
  Additive only.
  `desmear_dispatch(..., info=dict)` reports the desmearing parameters.
- **Cached results are complete.** `readMyNXcanSAS` reads the provenance
  back, so a cached Sample now carries `MSAXSCorrection`, `calculated_qmin`,
  `calculated_mu`, and `reducedData` `PeakToPeakTransmission` / `FWHM` /
  `Center` / `Chi-Square` / `wavelength`, like a fresh reduction.
- **NXcanSAS `run`** is the Bluesky uid (`/entry/entry_identifier`), or the
  file stem, instead of the literal `"run_identifier"`.
  `sastransmission_spectrum/Tdev` is NaN (attribute
  `note = "not estimated by Matilda"`) instead of a misleading 0.
- **Site configuration file** `~/.matilda/config.json` (or `$MATILDA_CONFIG`),
  read by the new `matilda/config.py`. It holds the web-plot folder, the conda
  and environment paths, the Tiled server, port, catalog and timeout, the
  look-back windows and the plot counts. Without the file the built-in
  12-ID-E defaults apply, unchanged. The daemon writes the defaults on first
  start; so does `python -m matilda.config`, which also prints the values in
  force. Bad keys, types or JSON are logged and the defaults are used.
  `MATILDA_IMAGE_PATH` still overrides `image_path`. See
  `docs/configuration.md`.

### Changed — overrides no longer modify raw files

- A thickness override is no longer written into the raw file
  (`/entry/sample/thickness`, or the step-scan `sample_thickness_mm`, with the
  original kept as `<path>_original`). It is used in the reduction and
  recorded only in the reduced entry (`sasdata/I@thickness`,
  `sassample/thickness`, `sasprocess`). `writeThicknessOverride` is removed.
  Consequence: an override is no longer "sticky". A later re-reduction
  without the override uses the measured thickness again. Files edited by
  earlier versions keep their edited value.
- SAXS/WAXS `CalibratedData["thickness"]` (and `sassample/thickness`) is the
  thickness the calibration actually used. Before, it was the file value, or
  the override through the raw-file write. In μ mode it is now the thickness
  derived from T and μ, as for USAXS.

### Fixed — November 2026 code review (Matilda side; Igor items excluded)

Reduced intensities, Q and SMR data are bit-identical to before on all bundled
test files (scaler and FX4 fly, step, SAXS, WAXS). Only the desmeared Abel
error bars differ, because their Monte Carlo is now seeded (see below).

- **Raw data could be deleted by `saveNXcanSAS`.** A sample named after a raw
  group (`sample`, `metadata`, `data`…), a reserved name such as `QRS_data`,
  or an empty name replaced that group or the whole `/entry`. The entry is now
  overwritten only if it is Matilda's own NXcanSAS subentry; otherwise it is
  written as `<name>_NXcanSAS` (empty name → file stem) with a warning. `/` in
  a name becomes `_`. Normal names keep the usual `/entry/<sample name>`.
- **Stale cached reductions are recomputed.** Every group `saveNXcanSAS`
  writes carries `matilda_reduction_version` (`hdf5code.REDUCTION_VERSION = 1`);
  a missing or different stamp is a cache miss in all three converters, so
  files reduced before the November error fix are re-reduced on next access.
  Additive attribute only; downstream readers are unaffected.
- **Step-scan blanks are versioned** like fly-scan blanks; `BLANK_CACHE_VERSION`
  is now 3 and cached blanks record their counting chain.
- **USAXS sample and blank must share a counting chain** (fly and step), as
  SAXS/WAXS already required: counts and picoamps are never mixed.
- **`KeyError: 'SMR_dQ'`** for fly scans with 51–800 SMR points (short scans,
  Qmin override): un-rebinned data get the point spacing as dQ, the same
  convention `rebin_QRSdata` already uses below Q = 2e-4.
- **`TypeError`** when a Qmin override was used and auto Qmin was not found.
- **SAXS/WAXS blanks were re-integrated every daemon cycle**; `process2Ddata`
  now uses the shared `clearAndCheckCachedReduction`.
- **Abel desmeared error bars are reproducible**: the Monte Carlo is seeded
  from the data (same input → same errors). Statistically unchanged.
- `saveNXcanSAS` no longer requires `metadata['timeStamp']`; `smooth_r_data`
  leaves points with a non-positive or missing dwell time unsmoothed instead of
  raising; a cached USAXS result now also carries `MeasuredTransmission`.

### Changed — daemon robustness

- pynika, pyirena analysis and USAXS+SAXS merges share one retry policy: a
  success is not repeated, a failure is retried up to 3 times per session
  (merges used to be blocked forever after one failure; pyirena retried a
  failing file on every list change).
- A merge waits until both partners hold an NXcanSAS entry.
- Each technique block in `main()` has its own exception handler, so an error
  in plotting or tune handling no longer ends the daemon.
- `processUSAXSFolder` sends step scans to the step-scan reducer (it sent every
  `.h5` to the fly-scan reducer) and pairs each scan with a blank of its kind.
  `technique_detector` moved from `matilda/gui/data_reduction/` to
  `matilda/technique_detector.py` (h5py only) so the core can use it.

### Removed

- Dead code: `reduceADToQR`, `ImportAndReduceAD`, `PlotResults`
  (convertSWAXS), `test_matildaLocal` (convertFlyscan), the `__main__` blocks
  with personal paths (convertFlyscan, convertSWAXS, convertUSAXS), the
  `debugme` plotting block (supportFunctions).

### Changed — FX4 SAXS/WAXS absolute scale

- `I_scaling` is now recalibrated for the FX4 monitor at the beamline and stored
  in every instrument energy profile, so FX4 frames are reduced with the
  recorded value and the per-frame "absolute level is not right" warning is
  gone. `FX4_I_SCALING` remains as an optional override (logged when used).
  The FX4 commissioning test frames predate the recalibration.

### Docs

- `TODO.md` added for open work; the November 2026 review document was folded
  into it and into this changelog.
- Polling interval corrected to 5 s in CLAUDE.md, architecture, operations
  and service docs; stale module headers and package docstrings updated;
  `ruff` added to the `dev` extra.

### Fixed — Abel auto smoothing over-smoothed localized features

The automatic smoothing width of the truncated-Abel desmearing used one robust
(median) χ² over the whole curve, so a misfit confined to one Q range could not
move it. On glassy carbon (SRM 3600) the noisy low-Q majority accepted any width
and the knee at Q ≈ 0.08 came out clearly over-smoothed (auto w = 0.2–0.4).

- **Local guard.** The robust χ² must now also pass in every window of 40
  points, against a limit calibrated on pure noise (95% quantile of the worst
  window). Outlier robustness is kept. SRM 3600 widths drop to 0.078–0.088.
- **Hard ceiling** on the auto width lowered from 0.5 to **0.25** ln Q. A
  hand-set width in the GUI is unaffected.
- An INFO log line says when, and near which Q, the local guard limited the width.

Not yet mirrored in Igor (`IN3_Abel_FindSmoothWidth`, which still uses the mean
χ² and a 0.5 ceiling). Port plan with code: `docs/desmearing-methods.md` §4a.1.
Details: `docs/desmearing-methods.md` §4a.

### Fixed — USAXS SMR error bars were scaled by the peak-to-peak transmission

**`SMR_Error` no longer gets multiplied by `PeakToPeakTransmission`, on both
counting chains, so error bars on strongly multiple-scattering samples are no
longer far too small.** The line was ported from Igor's 2/2014 change, where
it undoes an extra division by the transmission earlier in Igor's own formula.
Matilda divides only once, so the multiplication shrank the *relative* error by
T_pp: ~8 % on the bundled scaler fly scan, 35 % on the bundled step scan, 18×
on a strong ceramic with MSAXS = 7. SMR and DSM intensities are unchanged
(desmeared values move ≤ 0.06 % through the Abel width choice). Historical
error bars move by the same factor. Igor keeps the line; see
`docs/fx4-reduction-guide.md` §6.3 before porting.

### Fixed — FX4 fly-scan noise and uncertainties

**FX4 fly-scan error bars now match the real noise to within ~0.7–1.6× across
1 pA to 4e5 pA and 12–28 keV; they were 3–7× too large on weak samples and up
to 20× too small on strong multiple-scattering ones.** Measured by reducing the
even and the odd raw points of a scan independently and comparing them, on
glassy carbon (12 and 21 keV), a strong ceramic in an NMR tube (24 keV) and a
28 keV air blank. Full write-up: `docs/fx4-flyscan-uncertainties.md`; Igor
porting steps: `docs/fx4-reduction-guide.md` §3.7, §3.8, §3.11. FX4 only; the
scaler chain is unchanged apart from the fix above.

- **Per-interval error** (`_calculatePDErrorFlyFX4`, `fx4support.current_sigma`):
  electronic floor `upd_sigma/sqrt(N·values_per_read)` plus a shot-like term
  `FX4_SHOT_CHARGE_PC·(I−dark)/t` with one energy-independent constant
  (6.5e-4 pC; the fitted value does not follow E/3.65 eV). Both depend on signal
  level only, never on Q. A point exactly on the dark current keeps its error.
- **Smoothing** (`smooth_r_data(..., fx4_noise_model=True)`): averages in linear
  intensity (ln(I) averaging read 1–12 % low on weak data and NaN-replaced
  negative points), divides the error by √(points averaged), returns that count
  as `SmoothWindow`, and applies the negative-intensity lift **after** smoothing.
  Before, the lift was set by the single most negative raw point (0.3–0.7 pA,
  as large as the net high-Q signal) and differed between sample and blank.
- **Rebinning**: a bin's error counts only its independent points,
  RMS/√max(n/window, 1). Replaces switch 1 (error of the mean), which
  double-counted the smoothing.
- **Final floor**: `SMR_Error ⊕ 0.1 % of SMR_Int`, once, after rebinning.
- **Switches retired:** `FX4_ERROR_OF_MEAN_ON_REBIN` and
  `FX4_USE_EFFECTIVE_SAMPLES` are gone (the latter had the direction wrong).
  `FX4_SIGNAL_DERIVED_SMOOTHING_RANGE` stays, unchanged.
- **Cached blanks are recomputed** when they were reduced by an older version
  (`BLANK_CACHE_VERSION` in `entry/blankData`), so a stale blank is never mixed
  with a sample reduced the new way.
- Intensity effect on `GC_SRM3600_0131`/`Blank_0130`: a flat +0.17 cm⁻¹ at every
  Q (smaller blank lift); plateau 29.52 → 29.71 cm²/cm³.
- New tests: `tests/test_fx4_noise.py`, including the even/odd halves acceptance
  test on the bundled FX4 fly scan.

### Fixed

- **Abel desmearing returned NaN error bars, intermittently.** The Monte-Carlo
  loop reused the log/linear choice made from the unperturbed curve, but a
  noisy realization can push a weak point to zero or below; `log` of that made
  the whole draw NaN and poisoned `DSM_Error`. Hit roughly one run in ten on
  the FX4 step-scan smoke test, depending on the random draw. `use_log` is now
  a preference that is overridden when the values are not all positive.
- `rebinData()` raised `ValueError: too many values to unpack` on its non-SMR
  branch — `rebin_QRSdata` returns four values, not three. That path runs for
  any fly scan reduced **without** a blank (the web-plot `displayData` route),
  on both counting chains. Pre-existing, unrelated to FX4.

### Added — FX4 counting chain

The 12-ID-E counting chain changed on 2026-09-26 from Femto amplifier + V/F
converter + Struck scaler to **FX4 electrometers**. All four data formats
changed with it. Matilda now reads both chains; which one produced a file is
taken from the `counting_chain` marker each format carries, never guessed
from field names (`UPD` and `I0` in the step-scan file kept their names and
changed their units). Reference: `bits_usaxs/docs/FX4_data_formats.md`.

- **`matilda/fx4support.py`** (new): `detect_counting_chain()` / `is_fx4()`
  and the FX4 arithmetic helpers (`range_indexed_array`, `mean_of_samples`,
  `ratio_error`, `warn_ring_overflows`). Chain detection covers all four
  marker locations, including the fly scan's — which `saveFlyData.xml` writes
  as an *attribute* of `/entry/program_name`, not as the dataset the format
  document describes. Both spellings are accepted.
- **Fly scan** (`supportFunctions.importFlyscan`, `calculatePD_Fly`,
  `calculatePDErrorFly`): FX4 files are read from `upd_current` / `I0_current`
  (mean pA over each PSO interval). `I(q) = (upd_current − dark) / I0_current`
  — no gain term and no dwell divisor. Uncertainties come from the recorded
  `upd_sigma` / `I0_sigma` divided by √N (N = total/mean), combined with the
  dark-current error and propagated through the ratio. `ring_overflows` and
  `ring_overflows_I0` are checked and a non-zero value is reported.
- **Step scan** (`convertUSAXS.importStepScan`, `CorrectUPDGainsStep`,
  `createUPDGainsAndBkgErrArrays`, `calculatePDErrorStep`): FX4 `UPD` / `I0`
  are picoamps; gains are 1, dark current is looked up per point from
  `/entry/data/fx4_autorange_lurange` against the FX4 sequence program's
  `fx4_autorange_ranges_range*_background`. There is no `seconds` column on
  this chain, so the per-point count time is reconstructed from `plan_args`
  and `useDynamicTime` (reporting only — nothing divides by it).
- **SAXS / WAXS** (`convertSWAXS.calibrateAD2DData`): the monitor is
  `I0_cts_gated` (equivalently `/entry/control/integral`) with gain 1, not the
  stale `I0_cts` / `I0_gain` that FX4 frames still carry. WAXS transmission
  uses `TR_current` against `I0_current`; `TR_cts_gated` is deliberately
  ignored — only I0 is gated, so that field holds the leftover total of the
  0.05 s autoscale read rather than the exposure.
- **Transmission** (`supportFunctions.transmissionTerms`): `saveFlyData.xml`
  v2.0 stops recording `trans_pin_gain` / `trans_I0_gain` because the diode
  and I0 readings are gain-independent. Their absence is now the expected case
  on the FX4 chain and both are taken as 1; a recorded value that is not 1 is
  reported and ignored. Only a missing *count* falls back to T = 1.0 with a
  warning, and the scaler chain still divides by the recorded gains.
- Reducing an FX4 frame against a scaler-chain blank (or vice versa) now
  raises instead of silently mixing counts with picoamps.
- **`TestData/FX4Set/`**: real commissioning data (glassy carbon SRM 3600 and
  blank) for all four formats, with the known quirks of those particular files
  documented. The synthetic fly scan in `tests/test_fx4support.py` is kept
  alongside it for the cases the real files cannot exercise — a known
  transmission to recover, and a file with no `/entry/metadata` group.
- 34 new tests. The legacy scaler-chain reduction is bit-for-bit unchanged.

### Validation

`GC_SRM3600_0131` / `Blank_0130` (fly scan) reduces to transmission 0.936 and
an absolute plateau of 29.8 cm²/cm³ over 0.01 < q < 0.1, against a certified
SRM 3600 value near 30; a repeat pair agrees to ~1% there. USAXS absolute
calibration therefore carried across the conversion unchanged, which is what
the self-referencing K-factor predicts.

### Known limitations of the FX4 path

- **SAXS/WAXS absolute intensity is not calibrated.** `I_scaling` was
  determined against the old `I0_cts/I0_gain` monitor; the FX4 monitor is a
  different quantity, so FX4 frames come out roughly ten orders of magnitude
  low. The curve *shape* is correct (diode/I0 is a ratio). Set
  `convertSWAXS.FX4_I_SCALING` from a standard reference material. A warning
  is logged on every FX4 frame until that is done. USAXS is unaffected — its
  K-factor is derived from the blank's own peak.
- **FX4 step-scan uncertainties are modelled, not measured.** The uascan file
  records no per-point sigma for the currents, so
  `fx4support.FX4_RELATIVE_CURRENT_ERROR` (1%) stands in. Error bars only.
- **FX4 fly-scan uncertainties: measured, see above.** The shot-like constant
  is confirmed at 12, 21, 24 and 28 keV; nothing below 12 keV yet.
- **The FX4 fly scan records the amplifier range once, after the scan.** There
  is no per-point range, so one dark current is subtracted throughout and the
  amplifier dead-time masking the scaler chain did from
  `changes_DDPCA300_mcsChan` has no equivalent. In practice the range-4
  smoothing window this implies only applies above q = 3e-4, so the rocking
  curve itself is untouched.
- The first deployed `saveFlyData.xml` v2.0 wrote no `/entry/metadata` group
  (an over-long XML comment swallowed the tag); fixed at the beamline on
  2026-09-27. Matilda still falls back to reading those fields from
  `/entry/flyScan`, prefers the FX4 `upd_bkg*` over any Femto-era copies in
  `/entry/metadata`, and raises a specific error if the geometry fields are
  missing entirely.

### Added — desmearing methods
- **Truncated-Abel desmearing** (`desmearing_methods.py`, `method='abel'`): an
  analytical, non-iterative inversion of the slit integral, with the exact
  finite-slit correction to Huang *et al.*'s Eq. 15 (their form is off by up to
  ~5% near Q ≈ slit length for USAXS). Linear in the data, so uncertainties come
  from Monte Carlo over the measured points. Mandatory smoothing is a
  Gaussian-weighted local-linear regression in ln Q whose width is chosen
  automatically for a robust (median-based) reduced χ² ≈ 1 — the mean-based
  form the paper prescribes is driven to zero width by a couple of outliers on
  real data, which gives back Lake-like noise. On synthetic data its rms error is several
  times smaller than Lake's at the same noise level. Parameters
  `abel_auto_smooth` / `abel_smooth_w` / `abel_num_mc` are plumbed through both
  converters and exposed in the reduction GUI. Derivation and validation in
  `docs/new_desmearing.md`; implementation notes in `docs/desmearing-methods.md`.
- **Selectable desmearing methods** (`desmearing_methods.py`): `desmear_dispatch()`
  offers `lake` (unchanged behaviour), `gp` (Huang Gaussian-process,
  Matérn/RBF, resolution-aware prior, posterior 1σ returned as `DSM_Error`) and
  `gp_lake_mean`; the converters take `desmear_method` / `gp_length_scale` /
  `gp_kernel`, the reduction GUI exposes them. See `docs/desmearing-methods.md`.

### Changed
- **The default desmearing method is now truncated Abel, not Lake.** This
  changes `desmear_dispatch`, `processFlyscan`, `processStepscan`, the reduction
  worker and the GUI dropdown — and therefore the production daemon, which does
  not pass the argument. Lake is still selectable and still bit-for-bit
  identical to the historical path.
- **Single Qt import point, `matilda/gui/_qt.py`** (house standard, matches
  pyirena and MailToVault). Nine `try: from PySide6 … except ImportError: from
  PyQt6 …` blocks across the GUI package — plus two inline ones in the middle
  of functions — collapse into one shim that also normalises `Signal`
  (`pyqtSignal` under PyQt6). GUI modules now do `from .._qt import QWidget, Qt,
  Signal`; changing binding is a one-file edit. Behaviour is unchanged: PySide6
  first, PyQt6 fallback, same names. `tests/test_gui_qt_shim.py` fails on a new
  direct binding import, and on any Qt or `matilda.gui` import from the daemon
  path — by scanning source, so it works on a machine with no Qt installed.
- **Build backend is `setuptools>=77` with a static `version`** in
  `pyproject.toml`, replacing `hatchling` + `hatch-vcs`. This matches the house
  standard used by pyirena/MailToVault and removes a real failure mode: the
  version string is stamped into every NXcanSAS file by `hdf5code.py`, and a
  git-derived version reported garbage from a shallow CI checkout or a source
  tarball with no tags. Bump `version` in `pyproject.toml`, then tag `v<version>`.
- Wheel contents now come from `[tool.setuptools.packages.find]`
  (`include = ["matilda*"]`); `LICENSE.txt` ships via PEP 639 `license-files`.
- `IMPROVEMENT_PLAN.md` renamed to `PLAN.md` — the plan-file name used across
  the other USAXS Python repos.
- The `>=3.11` floor (house baseline is `>=3.10`) is now annotated in
  `pyproject.toml` with the reason: server and CI run 3.11/3.12 only.
- `build/`, `dist/` and `*.egg-info/` are gitignored and excluded from ruff —
  setuptools leaves them in the tree where hatchling did not.

### Fixed
- Dead `from .desmearing import desmearData` imports in `convertFlyscan.py` and
  `convertUSAXS.py`, left over when the dispatcher replaced the direct call.
  These were failing `ruff check` (F401) in CI. Module docstrings updated to
  name `desmear_dispatch()`.

---

## [0.2.0] — 2026-07-10

### Added
- **Live tune plots** (`convertTune.py`): new module with `getTuneResults()` that
  searches Tiled/DataBroker for the last N tune scans and derives axes from
  metadata (no per-plan hardcoding). `FindLastTuneScans()` and
  `tiled_get_primary_data()` added to `readfromtiled.py`; `plotTuneResults()`
  added to `plotData.py`. The service loop now publishes `tune_ar.jpg`,
  `tune_mr.jpg`, and `tune_a2rp.jpg` alongside SAXS/WAXS/USAXS images.
  Failure-tolerant: offline or dead-server installations never crash the loop.
- **pytest suite** (54 tests, all pass):
  - `test_support_functions.py` — blank matching, subtraction, rebinning,
    smoothing with range indices, filename parsing.
  - `test_desmearing.py` — return signatures, synthetic desmear run, all four
    extrapolation methods.
  - `test_hdf5code.py` — None handling, tuple bug regression, NXcanSAS
    round-trip, malformed files.
  - `test_matilda_helpers.py` — filename regex, FIFO tracker, partner matching.
  - `test_technique_detector.py` — `/entry/Metadata` path, folder fallbacks.
  - `test_smoke_reduction.py` — full flyscan and step-scan end-to-end;
    asserts finite calibrated I(Q) and physically sensible transmission (0 < T < 1).
  - `test_readfromtiled.py` — URI construction and one-condition-per-filter-type
    constraint.
- **GitHub Actions CI** (`.github/workflows/ci.yml`): ruff + pytest on Python
  3.11 and 3.12 for all pushes and pull requests.
- **ruff** linting added to `pyproject.toml`; ~50 unused imports cleaned;
  `rebinData` import moved to its correct home in `supportFunctions.py`.
- `MATILDA_IMAGE_PATH` environment variable: overrides default image-output
  directory; set to `"none"` to disable image saving entirely.
- `_setup_logging()` helper: logging setup moved out of module-level code so
  `import matilda.matilda` no longer creates directories or reconfigures the
  root logger.
- `_list_sorted_files()` helper in `matilda.py` for sorted folder listings.
- Diagnostic script `TestData/check_clock_frequency.py` to verify V-to-F clock
  constants from real data.

### Fixed

**Service / data-access**
- Retry interval between live-page attempts shortened.
- pyIrena merging script path was hardcoded, forcing the wrong directory for all
  data; now resolved correctly at runtime.

**Science fixes (Phase 2, validated against Igor Pro reference data by JIL 2026-07-08)**
- Duplicate `"UPD_gains"` key in `calculatePD_Fly` silently dropped the range-index
  array; `smooth_r_data` smoothed every point with the 4 s time constant (range 4).
  Return dict now uses `UPD_gainsIndx` (index 0–4) and `UPD_gains` (values) as
  distinct keys; index mapping corrected 1-based → 0-based.
- Tail of `AmpGainReq_array` filled from `AmpGain` instead of `AmpReqGain`.
- Step-scan transmission: `trans_pin_*` ← diode and `trans_I0_*` ← I0 were
  swapped; `MeasuredTransmission` was the reciprocal of the intended value.
- Blank cache for step scans was never invalidated: `getBlankStepscan` now
  receives the caller's `recalculateAllData` flag (was hardcoded `False`).

**Crash fixes (Phase 1)**
- `desmearData` failure path returned 5 values; callers unpack 4 — fixed.
- `oneDesmearIteration` returned bare `1`; `ExtensionFailed` flag now truthful.
- `find_crossing_index` returned `float`, breaking downstream `range()` call.
- `reduceFlyscanToQR` raised `KeyError` on group deletion without existence check.
- `processUSAXSFolder` raised `IndexError` on missing technique folders; now skips
  with a warning and continues.
- `forceFirstBlank` with empty blank list silently failed; now logs one clear error
  and returns early.
- `save_dict_to_hdf5` crashed on `None` values and duplicate datasets.
- `subtract_data`: guard against `Y2_min == 0` (avoids `log(0)`).
- `calibrateAndSubtractFlyscan`: `nanmax`/`nanmin` replacing `max`/`min` (NaN-safe).
- `rebin_QRSdata`: added `< 2`-point guard; rebinning threshold changed to `>=`.
- `desmearData`: guard for `endme == 0` / NaN.
- `readGenericNXcanSAS`: defensive rewrite — returns `None` on malformed files.
- `saveNXcanSAS` / `readMyNXcanSAS`: `None`-attribute guards.
- `readMyNXcanSAS` trailing-comma `(None,)` tuple bug fixed.
- `extract_number_from_filename` regex now matches `.h5`, `.hdf`, `.hdf5`, `.nxs`.

**ASCII export (Phase 4)**
- `_read_group_data` used Python `or` between two `_read_arr()` calls to pick the
  dQ array; multi-element numpy arrays raised *"The truth value of an array is
  ambiguous"*. Fixed with explicit `None` check.
- `_hdf5_str()` helper safely converts HDF5 attributes (`np.ndarray`, `np.bytes_`,
  `bytes`, or `str`) to plain Python strings before comparison in
  `_find_nxcansas_groups`.
- Thickness attribute normalised to `float` or `""` at read time.
- Worker now logs full tracebacks via `logging.exception`.

**Robustness (Phase 3)**
- Duplicate Tiled filter keys removed; `title` and `hdf5_path` now matched
  client-side; module docstring documents the one-condition-per-filter-type limit.
- N+1 HTTP: `exit_status` added to `select_metadata`; per-uid fallback only when
  absent from metadata.
- `technique_detector` now checks `/entry/Metadata` first (Bluesky path fallback).
- FIFO eviction: `_remember_file()` helper + ordered dicts replace `set.pop()`
  (which removed an arbitrary element). Bound: `_MAX_TRACKED_FILES = 100`.
- `_find_matching_partner` disambiguates multiple matches by full stem and warns.
- `Bkg_map`/gain matching uses `np.isclose` (rtol 1e-3) with warnings on unknown
  gains in both `createUPDGainsAndBkgErrArrays` and `CorrectUPDGainsStep`.
- Path handling: `os.path.join` replaces manual string concatenation in four
  converters (`importFlyscan`, `importStepScan`, `ImportAndReduceAD`,
  `reduceFlyscanToQR`).
- Stray `print(Totaltime)` converted to `logging.debug`.

**GUI fixes (Phase 6)**
- `EXTRAP_METHODS` in `parameter_tabs.py` listed method names unknown to
  `desmearing.extendData`; the extension region silently recycled garbage.
  GUI list now matches real method names; unknown methods fall back to flat with
  a warning.
- STOP MOTORS was gated by the instrument-busy check; emergency stop now always
  sends `allstop`.
- Beamline-survey saved positions were overwritten by stale table contents on
  the next export/save; the table now reloads on dialog close.
- `main_window.closeEvent` cancels and joins running worker threads (destroying
  a running `QThread` was crashing the app on exit).
- `_set_slits` guards against `caget` timeout returning `None` before `caput`.

### Changed / Refactored (Phase 5, behavior-preserving)
- `read_group_to_dict` / `filter_nested_dict`: canonical copies in `hdf5code`,
  re-exported from `supportFunctions` for backwards compatibility.
- `clearAndCheckCachedReduction()` + `writeThicknessOverride()` in `hdf5code`
  replace ~50 duplicated lines across `processFlyscan`, `processStepscan`, and
  `process2Ddata`.
- `empty_calibrated_data()` factory replaces 4 pasted all-`None` dicts.
- `_build_search_uri()` in `readfromtiled` replaces 8 near-identical URI blocks;
  sort standardised to `-time`; 6 new unit tests cover URI construction.
- `convertSWAXS`: `_geometry_from_dicts()` + `_build_mask()` unify diverged
  geometry/mask copies; `ImportAndReduceAD` now gets detector-aware masks and
  `StartTime` metadata for the SAXS year branch.
- Large commented-out legacy blocks removed (`results_to_dataset`,
  `reduceStepScanToQR`, `find_NXcanSAS_entries`, tilt-test scaffolding).
- `tifffile` removed from runtime dependencies (only referenced in commented-out
  debug code).

### Documentation
- Clock-frequency invariants documented at all sites: flyscans use MCA 1 MHz
  clock; step scans use Joerger scaler 10 MHz clock. Both values confirmed
  correct against measurement data; must not be unified.
- Docstring drift corrected: 15 s → 5 s polling interval; `extrap_qstart` 0.15
  everywhere; desmear `MaxNumIter` 50 → 20.
- `thickness_override` file-mutation side-effect documented with NOTE comments
  in all three converters.

---

## [0.1.1] — 2026-05-11

Minor bug-fix release.

- Step-scan plotting bug fixes (two rounds).
- Blank plotting bug fix.
- Thickness override: honour user choice in HDF5 output.
- Flyscan: fix occasional wrong number of points.
- Old detector masks added.
- Thickness leakage in batch reduction fixed.
- Old step-scan structure compatibility fix.
- Blank search with name filter fixed.
- Input-variable stepping fixed.
- Graph-scaling behaviour fix.
- Installation instructions updated (clone-first flow for end users).

---

## [0.1.0] — 2026-04 (initial release)

First packaged release of Matilda. Core live-processing service for
USAXS/SAXS/WAXS at APS beamline 9-ID: flyscan and step-scan reduction,
Tiled/DataBroker integration, pyFAI-based 2-D integration, NXcanSAS output,
ASCII export, GUI tools (sample-plate setup, data-reduction monitor).

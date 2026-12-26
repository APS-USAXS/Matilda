# Scan viewer (tunes first) — design plan

Status: **design complete, implementation not started.** Drafted and
revised 2026-12-16. Next step: the detailed Phase 0/1 implementation plan
(§11), then code on branch `feature/scan-viewer`.

Scope chosen: **Option B** (separate staff tool inside Matilda on a shared,
headless Tiled layer) **plus Option D** (revise the daemon's existing tune
JPEGs on the same layer). Options A (tabs in the Data Reduction GUI), C (full
port of the Igor Bluesky browser) and E (separate package) were rejected.

The tool is named for **scans**, not tunes. v1 covers the alignment scans,
but the same viewer should later show sample line scans and energy scans
(e.g. energy calibration). Name (decided): entry point **`matilda-scans`**,
window title **"Matilda — Scan Viewer"**.

---

## 1. Goal and non-goals

**Goal.** Let staff look at 1-D Bluesky scans as stored in Tiled: overlay
several scans and watch drift over hours to a few days. v1 handles the
alignment scans: `tune_mr`, `tune_ar`, `tune_a2rp`, `tune_dx`, `tune_dy`, and
`find_mr`, `find_ar`, `find_a2rp`. More tunes can be added later through
config. This replaces `IN3_BlueSkyReader.ipf` for tunes, so the Igor code no
longer has to follow every Tiled change.

**Audience.** Staff. The tool warns when compared scans differ in X-ray
energy. Knowing whether the instrument setup changed is the user's job; the
tool does not try to detect it.

**Non-goals (v1).**
- Live point-by-point plotting during a scan. `usaxs-qmonitor` (bluesky-bits)
  already does that. This tool is for history and comparison.
- Generic 1-D scans (sample line scans, energy scans). The core is designed
  for them (§4.2); the GUI support comes in a later phase (§9).
- Flyscans, SAXS/WAXS and other file-based runs.
- Peak-shape fitting. v1 gets at most the instrument's own statistics (§6).
- Long-term (weeks or more) trending and a disk cache.

**Platforms.** macOS, Windows and Linux (RHEL 8 and newer). The tool needs
network access to Tiled, currently only from the beamline subnet.

---

## 2. Facts that drive the design (live server, 2026-12-16)

Server `usaxscontrol.xray.aps.anl.gov:8000`, Tiled `library_version` 0.2.3,
catalog `usaxs_MongoDB` (225 k runs). The second catalog, `raw`, holds
simulated test runs.

| Fact | Consequence |
|---|---|
| The server root (`GET /api/v1/`) reports `authentication: {required: false, providers: []}` | We can detect at connect time whether a login is needed |
| ~215 `tune_ar`/day, ~700/week; `tune_a2rp` similar; `tune_mr` a few per day; `tune_dx`/`tune_dy` a few hundred in total; `find_ar` ~300 in total | "Last day" means hundreds of runs, so overlays need decimation and color-by-time |
| `filter[in]` (or `filter[regex]`) on `plan_name` works: one query covers all selected plans | One search per refresh, not one per plan |
| Search with `select_metadata` returns 250 runs in ~1 s (~100 KB); full metadata is ~30 KB/run | Always use `select_metadata` |
| Primary stream has 85 columns (80 are `fx4_*` housekeeping), ~24 KB; `&field=UPD&field=a_stage_r` returns ~1 KB in ~0.03 s | Always request only the columns needed. The daemon currently downloads all 85 |
| JSON key order in the primary stream starts with `fx4_current_offsets_ch1` | Never pick axes by key order (the Igor tool does, and is probably broken now). Use the plan registry, then fall back to metadata (`hints`, `motors`, `detectors`) |
| Baseline has `monochromator_dcm_energy` in keV (2 values; ~0.05 s for one field) | Cheap energy tag per run (§5.4) |
| No peak result is stored in the run. `terms_USAXS_center_AR` in a run's baseline is the *previous* tune's result | Drift must be computed from the scan data, or stored upstream (§6.1) |
| bluesky-bits `axis_tuning.py`: all tunes use apstools `lineup2` with `SignalStatsCallback`, feature `centroid` (`stages.py: TUNE_METHOD_PEAK_CHOICE`) | Our "center" must reproduce apstools' centroid exactly. Validation: the centroid of run N equals the stored center in run N+1 (matched to ~1e-6 deg in a spot check) |
| Axis and detector fields: ar → `a_stage_r`/`UPD`; mr → `m_stage_r`/`I0`; a2rp → `a_stage_r2p`/`UPD`; dx → `d_stage_x`/`UPD`; dy → `d_stage_y`/`UPD`. Each `find_*` uses the same fields as its tune (confirmed for `find_mr`, `find_a2rp` in Phase 0) and has more points (e.g. 61) | Same names as `usaxs_qmonitor/settings.py`. Keep them in one registry |

**Phase 0 findings (2026-12-17, Tiled 0.2.3, no auth):**

| Probe | Result | Consequence |
|---|---|---|
| Percent-encoded query parameters (`requests` `params=`) | accepted, for search, `filter[in]`, `time_range` and `select_metadata` | `TiledClient` uses `params=`; no hand-built query strings |
| Primary request with a field that does not exist | the **whole request fails** with HTTP 400, `{"detail": "No such field <name>."}` | `fetch_scan` catches this specific 400, lists the columns (next row), resolves the fallback fields, and retries once |
| Column listing | `GET search/<catalog>/<uid>/primary/data?fields=&omit_links=true`: ids of all columns, ~33 KB for 85 columns | Used only on the fallback path above |
| Filter on `stop.exit_status` (`filter[noteq]`) | silently ignored (count unchanged) | Failed and aborted runs are flagged client-side from `select_metadata` (`exit_status: stop.exit_status` works there) |
| Failed runs | exist, e.g. `tune_ar` with `abort` (partial primary data, 369 B) and several `tune_mr` with `fail` | The failed-run path is real; the fixture is `primary_tune_ar_1558.json` |
| Stored tune results in the baseline | AR `terms_USAXS_center_AR` (= `ar_val_center`); MR `terms_USAXS_center_MR`; DX `terms_USAXS_DX0`; **DY `terms_SAXS_dy_in`**; **A2RP stores nothing** | Validation is possible for ar, mr, dx, dy, not a2rp |
| What the stored value is (bluesky-bits `axis_tuning.py`) | the **motor readback after `lineup2` moved to the centroid**, and it is written **only if the statistics analysis succeeded** | No exact match is possible. A run whose analysis failed leaves the previous value, so the next run's baseline does not reflect it |
| Fixture spot check | centroid(N) vs stored(N+1): ar 4300→4325 −2.1e-6 deg, ar 4325→4330 −1.5e-7, mr 2070→2073 −3.8e-7, but **mr 2067→2070 −1.5e-4** (2067's analysis did not update the center) | T3.2 uses a motor-resolution tolerance and must tolerate runs that did not update. The upstream stats stream (§6.1) removes the guesswork |

---

## 3. Architecture

```
Tiled REST
   │
matilda/tiled_client.py      headless: requests only
   │   TiledClient(base_url, catalog, auth, throttle)
   │   AuthProvider: NoAuth (v1) | ApiKeyAuth | TokenAuth (later)
   │
matilda/scan_data.py          headless: numpy only
   │   ScanPlan registry (from site config)
   │   find_runs(), fetch_scan(), decimate(), session cache
   │
matilda/scan_analysis.py      headless: numpy only   (Phase 3)
   │   signal_stats(x, y)  — same definitions as apstools SignalStatsCallback
   │
   ├── matilda/gui/scan_viewer/        Option B: PySide6 + pyqtgraph
   └── matilda/matilda.py → plotData.plotTuneResults()   Option D: matplotlib, headless
```

**Consumers of the core:** the scan viewer GUI, the daemon (Phase 4) and,
later, the `matilda-mcp` server (`plans/mcp_server.md` §9: tools
`matilda_list_scans` / `matilda_plot_scans`). The core API therefore returns
plain data (dataclasses, numpy arrays, dicts) and typed errors, with no GUI
assumptions. The MCP server maps `TiledUnavailable` to its
`TILED_UNREACHABLE` error code.

Rules (from CLAUDE.md invariants):
- `tiled_client`, `scan_data` and `scan_analysis` import nothing from Qt,
  matplotlib or `matilda.gui`. The daemon imports them.
- The GUI imports Qt only through `matilda/gui/_qt.py`. Buttons are coloured
  with `raised_buttons.set_role()`. Run the raised-buttons sync check when
  touching the GUI.
- The daemon keeps matplotlib for its JPEGs. It must stay headless, so Qt
  graphics are GUI-only.
- `readfromtiled.py` is **not touched** in Phases 1–4. It serves the
  reduction path in production. It moves onto `TiledClient` in Phase 5, when
  authentication forces every Tiled call through one place. The aim is one
  Tiled implementation in the end; two only exist temporarily.

---

## 4. Headless core (Phase 1)

### 4.1 `matilda/tiled_client.py`

```python
class TiledClient:
    def __init__(self, base_url, catalog, auth=None, timeout=10.0,
                 min_interval_s=0.05): ...
    def server_info(self) -> dict          # GET /api/v1/ (auth discovery)
    def search(self, filters, select_md, limit=250, offset=0,
               sort="-time") -> list[RunSummary]
    def iter_search(self, ..., max_runs) -> Iterator[RunSummary]  # paging
    def stream_columns(self, uid, stream, fields) -> dict[str, np.ndarray]
```

- One `requests.Session`. Every request goes through one private `_get()`,
  which applies auth, the timeout and the throttle (a minimum interval between
  requests, `min_interval_s`). On a 401 it calls `auth.refresh()` once,
  retries, then raises `TiledAuthError`.
- Errors are typed: `TiledUnavailable`, `TiledAuthError`, `TiledBadResponse`.
  The GUI shows them. The daemon wrapper catches them and logs, so it never
  raises into the polling loop.
- Handles both metadata shapes: plain, and wrapped in `"selected"` (already
  handled in `FindLastTuneScans`).
- `base_url` includes the scheme, so a later move to https only changes
  config.

### 4.2 `matilda/scan_data.py`

```python
@dataclass(frozen=True)
class ScanPlan:          # one per plan name, from site config
    plan_name: str       # "tune_ar", "find_ar", later e.g. an energy scan
    kind: str            # "tune" | "find" | "line" | "energy"
    group: str           # plot group; plans in one group share an x axis ("ar")
    x_field: str | None  # "a_stage_r"; None → take it from run metadata (hints)
    y_field: str | None  # "UPD";       None → take it from run metadata (detectors)
    shape: str           # "peak" | "tophat" | "none"  (picks the analysis later)

@dataclass
class Scan:
    uid: str; plan_name: str; kind: str; scan_id: int | None; time: float
    exit_status: str | None
    x: np.ndarray; y: np.ndarray; x_field: str; y_field: str
    energy_keV: float | None
```

- `find_runs(client, plans, since, until, max_runs)` makes one `filter[in]`
  search with `select_metadata` limited to `plan_name`, `time`, `scan_id`,
  `motors`, `detectors`, `hints` and `stop.exit_status`, sorted newest first
  and paged.
- `fetch_scan(client, run, plan)` gets the primary stream with
  `field=x_field&field=y_field`, plus the baseline `monochromator_dcm_energy`.
  - If a field is unset or missing, it falls back to the metadata:
    `hints.dimensions` / `motors[0]` for x, and the first detector not in the
    `scaler0`/`fx4_` families for y. This is the logic already in
    `convertTune._derive_detector_key`, moved here.
  - A missing field makes the server reject the whole request (HTTP 400
    "No such field …", Phase 0). `fetch_scan` then lists the columns, resolves
    the fallback and retries once. Typical cost is one extra ~33 KB request,
    only when a registry entry is wrong.
  - This fallback is what lets a generic line or energy scan work later
    without a registry entry.
- `decimate(runs, max_curves)` keeps the newest run and then every k-th run,
  with k chosen so the count stays ≤ `max_curves`. The run list is cheap to
  fetch; only the kept runs get their data downloaded.
- Session cache: `dict[uid, Scan]`. Only runs that have a stop document are
  cached, because a finished run never changes.

### 4.3 Site config additions (`matilda/config.py`, `docs/configuration.md`)

| Key | Default | Purpose |
|---|---|---|
| `tiled_url` | *derived* | Optional full base URL (`https://…`). If unset, built from `tiled_server`/`tiled_port` as now, so existing configs are untouched |
| `tiled_auth` | `"none"` | `none` / `api_key` / `password` / `oidc` (§7) |
| `tiled_min_interval_s` | `0.05` | Throttle between requests |
| `scan_plans` | list below | Registry. Adding a tune macro or scan type is a config edit |
| `scan_viewer_max_curves` | `50` | Decimation ceiling for overlays |
| `scan_viewer_max_runs` | `1000` | Hard cap per refresh |
| `energy_tolerance_keV` | `0.005` | ±5 eV: runs differing by more get the energy warning |

Default `scan_plans`:

| plan | kind | group | x | y | shape |
|---|---|---|---|---|---|
| `tune_mr`, `find_mr` | tune / find | mr | `m_stage_r` | `I0` | peak |
| `tune_ar`, `find_ar` | tune / find | ar | `a_stage_r` | `UPD` | peak |
| `tune_a2rp`, `find_a2rp` | tune / find | a2rp | `a_stage_r2p` | `UPD` | peak |
| `tune_dx` | tune | dx | `d_stage_x` | `UPD` | tophat |
| `tune_dy` | tune | dy | `d_stage_y` | `UPD` | tophat |

`find_mr` and `find_a2rp` field names confirmed against live runs (Phase 0,
2026-12-17).

Stored-result baseline fields per group, for validation and later display:
ar `terms_USAXS_center_AR`, mr `terms_USAXS_center_MR`, dx `terms_USAXS_DX0`,
dy `terms_SAXS_dy_in`, a2rp none.

---

## 5. Scan viewer GUI (Phase 2) — `matilda/gui/scan_viewer/`

Entry point `matilda-scans = "matilda.gui.scan_viewer:main"` under
`[project.scripts]`, like the other two GUIs. Window title "Matilda — Scan
Viewer". Optional later: a "Tools → Scan viewer" menu item in the Data
Reduction GUI that only opens this window.

### 5.1 Layout

```
┌──────────────┬───────────────────────────┬──────────────────────────────┐
│ Query        │ Run table                 │ Plot tabs:  mr | ar | a2rp | │
│ ☑ tune_ar    │ ☑ time  plan  scan  E  ok │             dx | dy          │
│ ☑ find_ar    │ …                         │  overlay (pyqtgraph, linear) │
│ ☑ tune_a2rp  │                           │  ───────────────────────────  │
│ ☐ tune_mr …  │ [All] [None] [Every Nth]  │  trend: center/FWHM vs time  │
│ Last: 1h 4h  │                           │  (Phase 3)                   │
│  12h 24h 3d  │                           │                              │
│ from/to …    │                           │ ☐ normalise  ☐ shift to ctr  │
│ max curves   │                           │ colour: time-map | tab10     │
│ [Refresh]    │                           │ [Export CSV] [Save image]    │
│ ☐ auto 60 s  │                           │ ⚠ energies differ > 5 eV     │
│ server: ok   │                           │                              │
└──────────────┴───────────────────────────┴──────────────────────────────┘
 status / progress / [Cancel]
```

Plan checkboxes are grouped by kind (Tunes / Find, later Line / Energy).

### 5.2 Behaviour
- **Fetching** runs in one `QThread` worker, sequential and throttled by the
  client, and can be cancelled. Curves appear as they arrive. The UI never
  blocks on the network.
- **Auto-refresh** re-runs the search only (cheap) and downloads new uids
  only, plus listed runs that were still running at the previous search and
  have since succeeded (code review 2026-12, S2).
- **Colours:** ≤10 curves use tab10 with a legend (`#scan HH:MM`). More than
  that uses a time colormap with a colorbar and no legend.
- **`find_*` scans** share their tune's plot tab and are drawn with a dashed
  line, so they stand out from the tune.
- **Failed or aborted runs** (`exit_status != success`) are listed in grey,
  unchecked by default.
- **Normalise** divides y by its maximum. **Shift to center** subtracts the
  centroid (Phase 3) to compare shapes when the peak has moved.
- **Export:** CSV of the selected curves (x, y per run, with a header giving
  uid, scan_id and time), and a PNG via the pyqtgraph exporter (reuse the
  `sas_plot` helper where it fits).
- Session state (window geometry, selected plans, time window) is saved to
  `~/.matilda_scans_session.json`, the same pattern as the reduction GUI.

### 5.3 Size
- Thin panels; all data work happens in `scan_data` / `scan_analysis`.
- Target: about 4 small modules (`main_window`, `query_panel`, `run_table`,
  `plot_panel`) plus a `worker`.

### 5.4 Energy warning
- Each run carries `energy_keV`, shown in the run table.
- If the runs plotted in one tab differ by more than `energy_tolerance_keV`
  (default ±5 eV), the tab shows a warning banner and the energy column
  highlights the odd ones.
- The trend plot draws a break at each energy change.
- No other setup detection: that is the user's job.

---

## 6. Analysis (Phase 3, minimal)

`matilda/scan_analysis.py`, numpy only:

- `signal_stats(x, y) -> dict` reproduces apstools `SignalStatsCallback`
  (pysumreg): `centroid`, `sigma`, `fwhm`, `x_at_max_y`, `max_y`, `min_y`.
  The exact formulas (background handling, FWHM definition) are copied from
  the apstools source, and the docstring says so.
- **Validation test** uses recorded fixtures: centroid(run N) against the
  stored result in the baseline of run N+1 (AR `terms_USAXS_center_AR`, MR
  `terms_USAXS_center_MR`, DX `terms_USAXS_DX0`, DY `terms_SAXS_dy_in`; A2RP
  stores nothing).
  - The stored value is the motor readback after moving to the centroid, so
    the tolerance is the motor's positioning tolerance (to be read from its
    configuration, e.g. `a_stage_r` tolerance). It is not "close enough by
    eye".
  - Runs whose analysis did not succeed leave the stored value unchanged
    (fixture pair mr 2067→2070). The test picks pairs where the stored value
    changed, or the upstream stats stream (§6.1) replaces this guesswork.
- The same statistic applies to `peak` and `tophat` plans, because that is
  what the instrument uses for both. Top-hat edges and width (dx/dy) and model
  fits for rocking curves (Gauss, Lorentz, modified Lorentz, pseudo-Voigt;
  error-function edges; scipy is already a dependency) are **later**, as
  needed.
- GUI: table columns for center, FWHM and max; a trend panel per plot tab;
  "shift to center" enabled.
- **aievaluator port** (for the GUI and the later MCP tools,
  `plans/mcp_server.md` §9/§15): `peak_metrics` (peak_x, `centroid_com`
  with min-subtracted weights, FWHM from half-max crossings, SNR from a 20 %
  edge baseline, scan range) and `verdict_for` (good / bad / unknown) from
  `aievaluator/checks/tunes.py`, unchanged numerically. Thresholds go to site
  config (`tune_verdict_snr_min`, `tune_verdict_fwhm_max_fraction`,
  `tune_verdict_edge_fraction`, using aievaluator's current values as
  defaults). Two centroids then exist: the apstools one is the instrument's
  definition and the one shown as "center"; `centroid_com` is kept for
  aievaluator compatibility. The T3.2 fixture test reports how far each is
  from the stored center.

### 6.1 Upstream: store tune results in the run (bluesky-bits, Jan, when convenient)

- The tune plans compute `SignalStatsCallback` results and only `print()`
  them (`axis_tuning.py`, `stats.report()`). Writing them into the run would
  make trends exact, with no re-analysis, and nearly free to query: a small
  extra event stream (e.g. `tune_stats`: centroid, sigma, fwhm, x_at_max_y,
  max_y, success) emitted after `lineup2`.
- **Not scheduled.** Jan will patch it in outside of operations.
- Matilda prefers the stored stream when it is present and falls back to
  `scan_analysis.signal_stats()` for older runs. The validation test then
  also compares both.
- Agree the stream and field names before the patch, so Matilda can read
  them unchanged.
- **Update 2026-12-17 (T3.1): no bluesky-bits patch is needed.** Released
  apstools 1.7.10 and newer `lineup2` already write this stream: stream
  `signal_stats`, device `lineup2_signal_stats`, so columns
  `lineup2_signal_stats_centroid`, `_fwhm`, `_sigma`, `_x_at_max_y`,
  `_max_y`, `_min_y`, `_success`, … (plus `_reasons` as text), written just
  before the run closes. The beamline runs the older snapshot
  1.7.10.dev23+g1992abc27, which predates it (live runs have only
  `baseline` and `primary`). **Upgrading apstools on the beamline to
  ≥ 1.7.10 is the whole change.** Matilda already reads the stream (T3.4).

---

## 7. Authentication — upgrade path

First deployment: no authentication (the authentication scheme is still
under discussion). Everything goes through the single `AuthProvider` hook, so
adding a scheme does not touch callers.

| Stage | Provider | Mechanism | Credential storage |
|---|---|---|---|
| v1 | `NoAuth` | — | — |
| next | `ApiKeyAuth` | header `Authorization: Apikey <key>` | env `MATILDA_TILED_API_KEY`, or `~/.matilda/tiled_api_key` (refuse to read it unless mode is `0600` on Unix; per-user profile directory on Windows). Never in `config.json` |
| next | `TokenAuth` (password provider) | POST to the provider's token endpoint → access + refresh tokens; refresh on 401 | tokens in memory only. GUI login dialog. `keyring` optional later (pyIrena already uses it in its GUI extra; it covers macOS Keychain, Windows Credential Manager and Linux Secret Service) |
| if SSO | OIDC device-code flow | browser login, polling for the token | decide then: hand-written, or adopt the `tiled` client library (new dependency, and client/server version coupling is what made the Igor upgrades painful) |

- On connect, the GUI calls `server_info()`. If `authentication.required` is
  true and `tiled_auth` is `none`, it shows a clear message naming the
  providers the server offers.
- **Daemon:** a service-account API key passed through the systemd unit
  (`EnvironmentFile=`). Update `docs/service.md` and `matilda_server.service`
  at that point. This is why Phase 5 has to move `readfromtiled.py` onto
  `TiledClient`: once Tiled requires a login, every daemon call needs it.
- Endpoint paths for token login and refresh must be **verified against the
  server version running when auth is turned on**. Tiled has changed these
  between releases.

---

## 8. Option D — daemon tune JPEGs (Phase 4)

**Today:**
- `convertTune.py`, `FindLastTuneScans`, `plotData.plotTuneResults` (see
  `matilda/matilda.py:919`).
- `tune_ar`, `tune_mr` and `tune_a2rp` only: the last 5 from the last 1 day,
  one search per plan per 5 s cycle, all 85 columns downloaded, matplotlib
  JPEGs.

**Revised (basic):**
- Uses `scan_data` (kinds `tune` + `find`): one multi-plan search per cycle
  (3 requests per cycle become 1), field-selected downloads (~24× less data),
  and `tune_dx` / `tune_dy` plus the `find_*` scans from the shared registry.
- One JPEG per plot group, as now (`tune_ar.jpg`, …, plus `tune_dx.jpg` and
  `tune_dy.jpg`). `find_*` scans are drawn dashed in their tune's image.
- Each image's legend shows the centroid (after Phase 3).
- Stays matplotlib (headless invariant). Every block stays in its own
  try/except, as now.
- `convertTune.py` is retired or reduced to a thin wrapper.
  `FindLastTuneScans` / `tiled_get_primary_data` are removed from
  `readfromtiled.py` once no caller remains.
- Must be validated on usaxscontrol before deploying. It runs on the
  production machine.

**Optional, after the basic version works:**
- `tune_trend.jpg`: center vs time over the last 24 h, one panel per plot
  group, with breaks at energy changes. Off by default (config key
  `daemon_tune_trend`).
- Watch for the web page getting too busy with 5 tune images plus a trend
  image. Decide the layout (e.g. one combined tune panel, or a separate tune
  page) after the basic version works. The page layout lives outside this
  repo.

---

## 9. Phases

Each phase is its own branch and PR, with a CHANGELOG entry. Phases 1–3
change no saved file format.

| Phase | Content | Touches production path? |
|---|---|---|
| 0 | Record Tiled fixtures (search page, 2–3 primary/baseline responses per plan incl. `find_*`, one failed run) into `TestData/tiled/`. Check `find_mr` / `find_a2rp` field names | no |
| 1 | `tiled_client.py` (NoAuth plus the auth hook), `scan_data.py`, config keys and docs, tests on fixtures | no (new modules only) |
| 2 | Scan viewer GUI v1 (tunes + find), entry point, `docs/scan-viewer.md`, CLAUDE.md §1/§2/§4, README | no |
| 3 | `scan_analysis.py` and validation test; table columns, trend panel, shift-to-center. Read the upstream stats stream if it exists by then (§6.1) | no |
| 4 | Option D basic: daemon tune block on the new core, dx/dy/find, centroid legend; retire `convertTune.py`. Then the optional trend JPEG | **yes**: tune block only, not reduction |
| 5 | When auth is decided: providers, daemon credentials, move `readfromtiled.py` searches onto `TiledClient` | **yes**: reduction-path queries; live validation required |
| 6 | Generic 1-D scans: sample line scans, energy scans. Registry entries where the plan is known, metadata fallback otherwise, a y-column picker in the GUI (from the run's detectors / primary keys) | no |
| later | Disk cache for week-long views, model fits, top-hat edges, baseline correlations (e.g. energy, ring current) | — |

Version: bump the static `pyproject.toml` version in the commit that
completes a releasable phase (CLAUDE.md §3), and tag `v<version>`.

### Testing (all phases)
- No test needs Tiled or a display. `requests.Session.get` is patched to
  serve the recorded fixtures.
- Covered: URL and parameter construction (`filter[in]`, `time_range`,
  `select_metadata`, `field=`), both metadata shapes, field fallback, failed
  runs, decimation, the energy-tolerance check, auth header injection, the
  401 → refresh → retry path, and the throttle (with a mocked clock).
- `tests/test_gui_qt_shim.py` already covers the new GUI package. Add a check
  that `tiled_client`, `scan_data` and `scan_analysis` do not import Qt,
  matplotlib or `matilda.gui`.
- GUI: keep it thin and test the core. `pytest-qt` (Bernardyn uses it) is
  **not** added unless agreed.
- CI already runs Linux. Do a manual smoke test of the GUI on macOS and
  Windows before each GUI release.

### Dependencies
- **Core:** nothing new. `requests` and `numpy` are already used. No `tiled`
  client library (revisit only for OIDC).
- **`[gui]`:** PySide6 + pyqtgraph, already present.
  - **usaxscontrol `matilda` env, checked 2026-12-16:** PySide6 6.7.3,
    shiboken6 6.7.3, pyqtgraph 0.14.0, RHEL 8.10 (kernel 4.18.0-553),
    GLIBC 2.28. **PyQt5 5.15.11 is also installed** in that env.
  - PySide6 stays `>=6.4,<6.8` because RHEL 8 (GLIBC 2.28) must keep working.
    The reason is disputed: AIDA's `pyproject.toml` records pyIrena running
    PySide6 6.10.2 on a glibc-2.28 beamline machine, with only 6.11 breaking.
    The MCP plan's beamline task B2 tests 6.8–6.10 with the Matilda GUI on
    RHEL 8 and may lift the ceiling. The scan viewer does not depend on it.
  - **No `!=6.7.*` pin.** pyIrena excludes 6.7, but production runs 6.7.3,
    so the pin would force a downgrade of a working environment. Matilda
    already carries the `_SafeInfiniteLine` workaround (`sas_plot.py`) for
    the 6.x cursor crashes. Any draggable lines in the scan viewer reuse that
    class. Revisit only if a crash is seen on 6.7.3.
  - No per-OS environment markers for now. One range on all platforms is
    simpler, and it does not hold macOS/Windows back from anything the
    viewer needs.
  - Add the floor `pyqtgraph>=0.13.7` (Bernardyn's; currently unpinned here),
    in `pyproject.toml` (`[gui]` and `[all]`) and `environment.yml`.
    Production's 0.14.0 satisfies it. Separate small commit, with a comment
    next to the pin.
  - **PyQt5 in the production env:** it is not used by Matilda (`_qt.py`
    tries PySide6, then PyQt6). Qt5 and Qt6 libraries normally coexist, so
    this is not the PyQt6 clash described in CLAUDE.md, but it is
    unexpected. Find out which package pulled it in (`conda list` /
    `pip show PyQt5` → "Required-by") and remove it if nothing needs it.
    Not a blocker; housekeeping for a maintenance day.
- **No `pyirena[qtplot]`** (agreed 2026-12-16). Matilda does not depend on
  pyIrena's setup; tune plots are simple, and Matilda has its own pyqtgraph
  helpers.

---

## 10. Decisions and open questions

**Decided (2026-12-16):**
- Staff tool. Energy warning at ±5 eV. Setup changes are the user's
  responsibility; no detection.
- `find_mr` / `find_ar` / `find_a2rp` are included, sharing their tune's
  plot group, drawn dashed.
- No dependency on `pyirena[qtplot]`.
- Upstream tune-stats stream: in the plan (§6.1), not scheduled. Jan will do
  it outside operations.
- Daemon trend JPEG: optional, after the basic version. Revisit the web page
  layout then.
- Platforms: macOS, Windows, RHEL 8+. Tiled access from the beamline subnet
  for now.
- Name: `matilda-scans`, "Matilda — Scan Viewer". Generic, so the tool can
  later show line and energy scans (Phase 6).
- Qt pins: keep PySide6 `>=6.4,<6.8` (production runs 6.7.3, so no
  `!=6.7.*`), add `pyqtgraph>=0.13.7`, no per-OS markers.

**Open (none block Phases 0–2):**
1. **Plan names of the energy scan and sample line scans** (Phase 6). Are
   they standard `scan` / `rel_scan`, or USAXS-specific plans?
2. **Field names for the upstream tune-stats stream** (§6.1). Agree them
   before the bluesky-bits patch.
3. **Web page layout** for the extra tune images (§8, optional part). Decide
   after the basic daemon update.
4. **Why PyQt5 is in the production `matilda` env** (housekeeping, §9
   Dependencies).

---

## 11. Implementation task list

Written 2026-12-17. Tick boxes as work lands. Each task should be one commit
(or a few small ones), and every commit should pass `ruff check .` and
`pytest`, the same checks CI runs.

### Ground rules

- **Branches:**
  - `feature/scan-viewer` (from `main`) carries Phases 0–3. Nothing in them
    touches the production path.
  - Phase 4 gets its own branch, `feature/daemon-tune-plots`, from `main`
    after `feature/scan-viewer` is merged.
  - Phase 5 gets its own branch too.
- **Hands off until Phase 4:** `readfromtiled.py`, `convertTune.py`,
  `matilda.py` and `plotData.py`. Code moved out of `convertTune.py` is
  *copied* into `scan_data.py`, and the original is retired only in Phase 4.
- **Tests** never need Tiled or a display. They use the recorded fixtures in
  `TestData/tiled/`. GUI tests, if any, use `pytest.importorskip("PySide6")`,
  because CI installs `.[dev]` only (no Qt).
- **Lint:** new code targets line length 100, even though the legacy ceiling
  is 200. Google-style docstrings on the public API.

### Phase 0 — probes and fixtures

- [x] **T0.1 Live probes** (read-only). Record the answers in §2 of this
  file.
  - The server still reports `authentication.required: false`; note the
    Tiled version.
  - Tune and find plan names and recent counts are unchanged.
  - Does the server accept *percent-encoded* query parameters (`%5B`,
    `%5D`, `%22`), as `requests` sends them through `params=`? If not,
    `TiledClient` builds query strings by hand, as `readfromtiled` does.
  - What does `node/full/.../primary/data?field=<missing>` return
    (404, 500, or the other fields only)? This decides how `fetch_scan`
    falls back.
  - Can the search filter on `stop.exit_status`? If not, failed runs are
    flagged client-side from `select_metadata`.
  - Baseline names of the stored centers for MR, AR, A2RP, DX and DY
    (`terms_USAXS_center_AR`, `terms_USAXS_center_MR`, DX0/DY0 names to
    confirm).
- [x] **T0.2 `scripts/record_tiled_fixtures.py`.** A dev helper, not
  shipped, using `requests` only.
  - Arguments: `--server`, `--catalog`, `--out` (default `TestData/tiled/`).
  - Writes:
    - `server_info.json`
    - `search_tunes.json`: one `filter[in]` page, ~20 runs, `select_metadata`
    - `primary_<plan>_<scan_id>.json`: field-selected x and y only
    - `baseline_<plan>_<scan_id>.json`: energy and stored centers only
    - `manifest.json`: uid, plan, scan_id, time, recording date, server
      version
  - Runs to record:
    - two *consecutive* `tune_ar` runs and two consecutive `tune_mr` runs
      (for the Phase 3 centroid validation)
    - one each of `tune_a2rp`, `tune_dx`, `tune_dy`, `find_ar`, `find_mr`,
      `find_a2rp`
    - one failed or aborted run
- [x] **T0.3 Record and commit the fixtures** (keep the total under 100 KB).
  Confirm the `find_mr` / `find_a2rp` fields and the DX0/DY0 baseline names,
  and fix the §4.3 registry table if they differ.
  **Done 2026-12-17:** 31 files, 81 KB, plus `tests/test_tiled_fixtures.py`
  (integrity of the set). Findings in §2.

Phase 0 status: **done 2026-12-17.**

### Phase 1 — headless core

- [x] **T1.1 Site config** (`matilda/config.py`, `tests/test_config.py`,
  `docs/configuration.md`).
  - New keys with defaults and `HELP` text:
    - `tiled_url` = `""`
    - `tiled_auth` = `"none"`
    - `tiled_min_interval_s` = `0.05`
    - `scan_plans` = the §4.3 list of dicts
    - `scan_viewer_max_curves` = `50`
    - `scan_viewer_max_runs` = `1000`
    - `energy_tolerance_keV` = `0.005`
  - Add `resolve_tiled_base_url(cfg)`: returns `tiled_url` if it is set,
    otherwise `http://{resolve_tiled_server(cfg)}:{tiled_port}`.
  - Tests:
    - defaults load
    - an existing config file *without* the new keys loads unchanged
    - wrong types fall back to the default
    - `resolve_tiled_base_url` in both modes
- [x] **T1.2 `matilda/tiled_client.py`, transport.**
  - Typed errors: `TiledError` → `TiledUnavailable`, `TiledAuthError`,
    `TiledBadResponse`.
  - `AuthProvider` protocol: `apply(session)`, `refresh() -> bool`,
    `describe() -> str`. Plus `NoAuth`.
  - `TiledClient.__init__(base_url, catalog, auth=None, timeout,
    min_interval_s, session=None, clock=time.monotonic)`.
  - `_get()` applies the throttle, the timeout and error mapping:
    - connection or timeout failure → `TiledUnavailable`
    - 401/403 → `refresh()` once and retry, then `TiledAuthError`
    - other HTTP errors or bad JSON → `TiledBadResponse`
  - Tests use a fake session and fake clock: throttle spacing, each error
    path, refresh-and-retry.
- [x] **T1.3 `TiledClient.server_info()`, `search()`, `iter_search()`.**
  - Filter builders: plans (`filter[in]` on `plan_name`), time range
    (`since`/`until`, `timezone`), `select_metadata`, sort, paging with
    `page[offset]` / `page[limit]`.
  - Returns `RunSummary(uid, plan_name, scan_id, time, motors, detectors,
    hints, exit_status)` and accepts both the plain and the `"selected"`
    metadata shapes.
  - `iter_search` stops at `max_runs` or when a short page arrives.
  - Tests: query construction (per the T0.1 encoding finding), parsing of
    the `search_tunes.json` fixture, paging.
- [x] **T1.4 `TiledClient.stream_columns(uid, stream, fields)`** →
  `dict[str, np.ndarray]` (float).
  - Uses repeated `field=` parameters.
  - Missing-field behaviour follows the T0.1 finding.
  - Tests on the primary and baseline fixtures.
- [x] **T1.5 `matilda/scan_data.py`, registry.**
  - `ScanPlan` (frozen dataclass) and `load_registry(cfg)`, which validates
    entries and logs and skips bad ones.
  - Lookups: by plan name, groups in display order, plans by kind.
  - Tests: the default registry, a bad entry skipped, a user-added plan.
- [x] **T1.6 `find_runs(client, plan_names, since, until, max_runs)`**:
  newest first, through `iter_search`. Test on fixtures.
- [x] **T1.7 `fetch_scan(client, run, plan, want_energy=True) -> Scan | None`.**
  - Resolves the fields from the registry first, then the metadata fallback
    (`hints` / `motors[0]` for x; first detector outside the `scaler0` /
    `fx4_` families for y). The fallback logic is copied from
    `convertTune._derive_detector_key`.
  - Energy is the first value of `monochromator_dcm_energy` in the baseline.
  - Checks array sizes. Returns `None` and logs on bad data; the typed error
    propagates when the server is unreachable.
  - Tests: every fixture plan, metadata fallback with a registry entry of
    `None`, a mismatched-size case.
- [x] **T1.8 Helpers.**
  - `decimate(runs, max_curves)`: newest run kept, then every k-th.
  - `energy_mismatch(scans, tol_keV)`: returns which runs differ.
  - `ScanCache`: keyed by uid; caches only runs that have an exit status.
  - Tests for each, including the edges: 0 or 1 runs, and `max_curves`
    greater than or equal to the number of runs.
- [x] **T1.9 Headless guard test.** `tiled_client`, `scan_data` (and later
  `scan_analysis`) must not import `matplotlib`. Qt and `matilda.gui` are
  already covered by `test_gui_qt_shim.py`'s daemon scan.
- [x] **T1.10 `python -m matilda.scan_data` demo.** Prints the last N runs
  per group from the live server (like `convertTune.__main__`). Manual live
  check on the subnet.
- [x] **T1.11 pyqtgraph floor.** `pyqtgraph>=0.13.7` in `pyproject.toml`
  (`[gui]` and `[all]`) and `environment.yml`, with a comment.
- [x] **T1.12 Docs.** CHANGELOG `[Unreleased]` "Added — scan viewer core";
  `docs/architecture.md` module entries; CLAUDE.md §2 table rows for
  `tiled_client.py` and `scan_data.py`.

Phase 1 status: **done 2026-12-17.** No daemon or `readfromtiled.py`
changes. As built:
- `scan_data.Scan.baseline` holds the first reading of each fetched baseline
  field. `stored_result` is the plan's `result_field` read at the *start* of
  the run, i.e. the previous successful run's result.
- `TiledNoSuchField.field` names the missing column. `fetch_scan` lists the
  columns and retries once.
- `iter_search` caps each page at the requested size even if the server
  returns more.
- Each `scan_plans` entry has an optional `result_field` (not in the first
  draft of §4.2).
- Live demo, 72 h window: 1000 runs found, downloads in ~5 s. The dx/dy
  tunes (2026-12-15) ran at 28 keV versus 21 keV now, a real case for the
  energy warning.

### Phase 2 — Scan Viewer GUI (`matilda/gui/scan_viewer/`)

- [x] **T2.1 Skeleton.**
  - `__init__.py` with `main()`: `QApplication`, app icon from
    `matilda/gui/icon.py`, window title "Matilda — Scan Viewer".
  - `main_window.py` with the three-pane splitter and a status bar.
  - Entry point `matilda-scans = "matilda.gui.scan_viewer:main"` in
    `pyproject.toml`.
- [x] **T2.2 `worker.py`.**
  - A `QObject` moved to a `QThread`, with its own `TiledClient`.
  - Signals: `runs_found(list)`, `scan_ready(object)`, `progress(int, int)`,
    `failed(str)`, `finished()`.
  - The cancel flag is checked between requests. Fetching is sequential,
    and the throttle lives in the client.
- [x] **T2.3 `query_panel.py`.**
  - Plan checkboxes grouped by kind (Tunes / Find), built from the registry.
  - Quick buttons 1h / 4h / 12h / 24h / 3d, plus from/to `QDateTimeEdit`.
  - Max-curves spin box.
  - Refresh button.
  - Auto-refresh checkbox and interval.
  - Server status line from `server_info()` (host, catalog, auth required
    or not).
- [x] **T2.4 `run_table.py`.**
  - `QTableView` with a table model. Columns: check, time, plan, scan_id,
    energy, x field, y field, status.
  - Failed runs greyed and unchecked.
  - Buttons: All / None / Every Nth.
  - Emits the checked set.
- [x] **T2.5 `plot_panel.py`.**
  - One tab per group, each a pyqtgraph `PlotWidget` with a linear axis.
  - ≤10 curves: tab10 colours and a legend `#scan HH:MM`. More: a time
    colormap with a `ColorBarItem`.
  - `find_*` curves dashed.
  - Normalise checkbox.
  - Energy warning banner, using `energy_mismatch` with
    `energy_tolerance_keV`.
- [x] **T2.6 Export.**
  - CSV of the checked curves in the current tab, with a header giving uid,
    scan_id, time, fields and energy.
  - Save image via the pyqtgraph `ImageExporter`. Either make the
    `sas_plot._save_plot_as_jpeg` helper public and reuse it, or add a small
    local one; decide when there.
- [x] **T2.7 Auto-refresh.** A `QTimer` that re-runs the search only and
  fetches only uids not yet in the `ScanCache`.
- [x] **T2.8 Session persistence** in `~/.matilda_scans_session.json`:
  geometry, splitter sizes, checked plans, time window, max curves.
- [x] **T2.9 Buttons.**
  - Colour with `raised_buttons.set_role()`, picking the role by what the
    button does.
  - No per-button background style sheets.
  - Run `python ~/GitHub/pyirena/scripts/sync_raised_buttons.py` and
    report any drift.
- [x] **T2.10 Docs.** `docs/scan-viewer.md` (with a screenshot); README;
  CLAUDE.md §1 (command), §2 (module row) and §4 (where to look); CHANGELOG.
- [~] **T2.11 Manual test checklist**, run on macOS, Windows and
  usaxscontrol (RHEL 8.10, PySide6 6.7.3):
  - start with Tiled reachable and unreachable
  - refresh over 1 h and over 3 d (decimation)
  - cancel mid-fetch
  - auto-refresh picks up a new tune
  - energy banner (use fixtures or a known energy change)
  - export CSV and image
  - session restore

  2026-12-17: macOS OK; usaxscontrol OK (two harmless console messages,
  wayland plugin and X session manager, now silenced by
  `_qt.prepare_platform_env`). Windows not yet run.

Phase 2 status: **T2.1–T2.10 done 2026-12-17; T2.11 macOS + usaxscontrol done, Windows open.** As built:
- Jobs are short-lived `QThread` subclasses (`ScanJob`, `ServerCheckJob`),
  each with its own `TiledClient`. Cleanup happens on `QThread.finished`, so
  a thread is never destroyed while running.
- A refresh reports whether the run list was capped at
  `scan_viewer_max_runs` (no extra count request).
- The selection logic (`default_selection`, `every_nth_selection`) and the
  CSV export (`write_scans_csv`) live in `scan_data`, headless and tested in
  CI. The GUI only calls them.
- Checking a run that is not downloaded fetches it. More than 200 downloads
  ask first. Auto-refresh adds, checks and downloads only new runs, and
  updates runs that were running at the previous search.
- Code review 2026-12 (S1–S6), fixed: closing waits for the request in
  flight (timeout + throttle + 2 s); Cancel and job failures drop the queued
  follow-up download; runs without usable data, or declined in the "Many
  downloads" question, are not requested again until a manual Refresh;
  `list_columns` pages with `MAX_PAGE`; repeated runs across search pages
  are dropped; non-finite points no longer decide the verdict; a NaN stored
  `success` is unknown; a session file holding `null` or `[]` is ignored.
- The run table shows `MM-DD HH:MM:SS`, with the full date and uid in the
  tooltip.
- Qt shim gained `QObject`, `QDateTime`, `QDateTimeEdit`, `QTableView`,
  `QAbstractTableModel`, `QModelIndex`, `QPen`.
- Offscreen GUI tests (`tests/test_scan_viewer_gui.py`, skipped without Qt)
  run the real threads on the fixtures.
- Live, offscreen on macOS: 4 h = 42 runs in 6 s; 24 h = 488 runs thinned to
  98 curves in 14 s. The AR peak drift over the day is visible with colour
  by time.
- T2.11 still needs interactive runs on a real display: macOS, Windows, and
  usaxscontrol (RHEL 8.10, PySide6 6.7.3).

### Phase 3 — minimal analysis

- [x] **T3.1 Read the source** of apstools `SignalStatsCallback` and
  pysumreg. The versions are in the run metadata: apstools
  1.7.10.dev23, pysumreg 1.0.7. Write down the exact centroid, sigma and
  FWHM definitions, including background handling.
- [x] **T3.2 `matilda/scan_analysis.py`: `signal_stats(x, y)`.** Tests:
  - a synthetic Gaussian with known values
  - edge cases: a flat signal, all-negative values, fewer than 3 points
  - the **fixture validation**: centroid(run N) == stored center in run
    N+1, for the AR and MR pairs.
  Find out whether the match is exact. If not, document the source of the
  difference (rounding of the stored PV, or a different background
  treatment) before choosing a tolerance.
- [x] **T3.3 GUI.** Table columns for center, FWHM and max;
  "shift to center"; a trend panel per tab (center, FWHM or max vs time)
  with breaks at energy changes.
- [x] **T3.4 Stored-stats hook.** A placeholder in `fetch_scan` that reads
  the upstream `tune_stats` stream when present (§6.1). Keep it inactive
  until the stream exists.
- [x] **T3.5 aievaluator port** (§6): `peak_metrics` and `verdict_for` into
  `scan_analysis`, thresholds in site config. Tests are ported from
  aievaluator's tests, and a fixture check that the numbers equal what
  aievaluator reports for the same runs. GUI: a verdict column in the run
  table.
- [ ] **T3.6 Wrap-up.** Docs and CHANGELOG. Decide the version bump
  (e.g. `0.3.0`) together with the merge of `feature/scan-viewer`, and open
  the PR. *Docs, CHANGELOG and screenshot done 2026-12-17; version bump and
  PR open.* Version 0.3.0 set 2026-12-17; PR opened.

Phase 3 status: **T3.1–T3.5 done 2026-12-17.** Findings and as-built notes:

- **T3.1 — the instrument's definition.** In apstools ≥ 1.7.9 (so also the
  beamline's 1.7.10.dev23) `SignalStatsCallback` uses
  `apstools.utils.statistics.xy_statistics` (numpy); pysumreg is only a
  deprecated side path. The code is identical in 1.7.9, 1.7.10 and 1.8.1.
  - centroid = `np.average(x, weights=y)`: raw y, **no background
    subtraction**.
  - variance = y-weighted spread about the centroid, clipped at 0; sigma =
    its square root.
  - FWHM: from the first maximum, walk outwards in scan order until y ≤
    (max + min) / 2, then interpolate linearly.
  - `lineup2` peak test: (max − min) / (mean − min) > `peak_factor` 1.5,
    FWHM ≤ `width_factor` 0.8 × x range, FWHM ≠ 0, sigma ≠ 0. On success it
    moves to the centroid, clipped to the scan range. On failure it returns
    the motor to the start, and the tune writes nothing. The bluesky-bits
    tunes use the defaults, with `nscans=1`.
  - It accepts a plain slope as a "peak" (ratio 2, half-width 0.5): the
    reason find_* exists. Reproduced and tested.
- **T3.2 — validation.**
  - The port equals apstools on all 13 fixture runs and about 2000 random
    signals, to 1e-12 relative. Reference values are frozen in
    `TestData/scan_analysis/apstools_reference.json`.
  - centroid(run N) vs the center stored by run N, read from run N+1's
    baseline: tune_ar 4300 −2.1e-6, 4325 −8.5e-7; tune_mr 2070 −9.0e-7 deg.
    That is the motor positioning accuracy; tolerance 3e-6 deg.
  - **tune_mr 2067 is a positioning miss.** It passed the peak test
    (centroid 8.8411353), but MR stopped at 8.8412888, 1.5e-4 deg
    (≈ 0.1 FWHM) away. Scan 2068, 10 s later, already shows that value, and
    the next MR scan (2070) is centred on it. Worth checking the MR motor's
    retry deadband / backlash. The test asserts the miss explicitly.
  - aievaluator's `centroid_com` is within the same 2e-6, so these data
    cannot tell the two centroids apart. The instrument's one is shown.
- **T3.3 — GUI.**
  - Run table: Verdict (red when bad), Center (grey italic when the peak
    test fails), FWHM, Max; tooltips with the reasons and the center stored
    before the run.
  - Plots: "Shift to center"; a trend plot under each overlay (center /
    FWHM / max / off vs time, in the curves' colours, broken at energy
    changes, hollow = peak test failed, triangle = find_*, clickable).
    "Export table…" uses `scan_data.write_summary_csv`.
  - Scans are analysed in the worker thread. Session stores shift and trend.
  - Live, 24 h: 490 runs, 98 plotted in 14 s, all good. The AR center
    drifted 2.7e-4 deg over the day.
- **T3.4.** The search asks for `summary.stream_names`
  (`RunSummary.stream_names`). `fetch_scan` reads `signal_stats` only for
  runs that list it, so there is no extra request today. Stored values
  override recomputed ones (`ScanSummary.source = "stored"`). Tested with a
  synthetic stream; not yet seen live.
- **T3.5.** `peak_metrics` / `verdict_for` are numerically identical to
  aievaluator 701222e on its two fixtures and all 13 Tiled fixtures. The
  only API change: `verdict_for` takes `exit_status` instead of the scan
  dict. Thresholds: `tune_verdict_*` (5.0 / 0.5 / 0.05).
  - The verdict is stricter than the peak test. tune_ar 4330 succeeded
    (stored center matched) but is `bad`: FWHM 0.62 of the range, SNR 11,
    edges at about 8e6 UPD.
- Known, harmless: the offscreen GUI tests end with a pyqtgraph
  "Failed to disconnect … destroyed()" RuntimeWarning at interpreter exit
  (its exit hook meets a widget Python already deleted). It does not occur
  on a real application exit.

### Phase 4 — daemon tune JPEGs (`feature/daemon-tune-plots`, outline)

- [ ] T4.1 Daemon tune block on `scan_data`: one multi-plan search per
  cycle, field-selected downloads, dx/dy and `find_*` added.
- [ ] T4.2 `plotTuneResults`: one JPEG per group, `find_*` dashed, centroid
  in the legend.
- [ ] T4.3 Retire `convertTune.py`. Remove `FindLastTuneScans` /
  `tiled_get_primary_data` once nothing calls them. Update tests.
- [ ] T4.4 Validate on usaxscontrol before deploying, then bump the version.
- [ ] T4.5 Optional `tune_trend.jpg` (`daemon_tune_trend`, off by default);
  web page layout decision.

### Phase 5 / 6 — later, outline only

- Phase 5 (when auth is decided): `ApiKeyAuth` / `TokenAuth`, a GUI login
  dialog, daemon credentials via the systemd `EnvironmentFile=`, and moving
  `readfromtiled.py` searches onto `TiledClient` (live validation required).
- Phase 6: generic line and energy scans: registry entries, the metadata
  fallback, and a y-column picker.

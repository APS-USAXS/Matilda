# Matilda Scan Viewer — User Guide

> Other guides: [matilda-gui.md](matilda-gui.md) |
> [configuration.md](configuration.md) | [installation.md](installation.md)

## Overview

The Scan Viewer (`matilda-scans`) is a staff tool for the instrument's
alignment scans, which live only in the Tiled server (they write no data
file). Use it to:

- overlay recent tune scans and see whether a peak moved, widened or lost
  intensity,
- follow drift over hours to a few days, as a trend of the peak center,
  FWHM or height,
- see which tunes look bad (an automatic good / bad verdict) and why,
- compare a failed or aborted tune with the good ones before it.

It covers `tune_mr`, `tune_ar`, `tune_a2rp`, `tune_dx`, `tune_dy` and
`find_mr`, `find_ar`, `find_a2rp`. It replaces the Igor "Bluesky Plots"
panel for these scans. Sample line scans and energy scans are planned.

You need network access to the Tiled server. Today that means the beamline
subnet. No login is required yet.

![Scan Viewer: 24 hours of tune_ar scans, with the center trend below](figures/scan-viewer.png)

---

## Launching

```bash
conda activate matilda
matilda-scans
```

Or from Python:

```python
from matilda.gui.scan_viewer import main
main()
```

Works on macOS, Windows and Linux (RHEL 8 and newer).

---

## Typical use

1. In **Tunes** / **Find**, check the scan types you want.
2. Click a **Last** button (1 h, 4 h, 12 h, 24 h, 3 d). This sets the window
   and refreshes at once. Or set **Last** by hand, or tick **Use date range
   instead** and pick **From** / **To**, then click **Refresh**.
3. The run table lists every run found, newest first. The plots show the
   checked ones, one tab per axis (mr, ar, a2rp, dx, dy). The tab title shows
   how many curves it holds.
4. Check or uncheck runs to change the plots. A run that has not been
   downloaded yet is fetched when you check it.

### What you see

| In the plot | Meaning |
|---|---|
| Solid line | tune scan |
| Dashed line | find scan (shares the tab with its tune) |
| Dotted line | failed or aborted run |
| 10 curves or fewer | distinct colours, legend `#scan HH:MM` |
| More than 10 curves | colour = time: dark is oldest, yellow is newest; no legend |
| Orange banner | the runs in this tab were taken at X-ray energies more than 5 eV apart; the curves are not directly comparable |

Click a curve to identify it: the status bar shows plan, scan number, time,
exit status, energy and uid, and the run is selected in the table.

**Normalise to max** divides each curve by its maximum, to compare peak
shapes when the intensity changed.

**Shift to center** subtracts each scan's center (see below) from its x
values, so peaks that moved line up and their shapes can be compared. Use it
together with **Normalise to max** to compare shapes only.

### Trend

Under the curves, each tab plots one number per curve against time. Pick it
with **Trend**: **Center**, **FWHM**, **Max** (peak height), or **Off**.

- Points have the same colours as their curves.
- The line breaks where the X-ray energy changed by more than 5 eV.
- A hollow point means the tune's peak test failed (see below). A triangle
  is a find scan.
- Click a point to identify its run, as for a curve.

Drag the boundary between the curves and the trend to resize them.

### Center, FWHM and verdict

Every downloaded run is analysed at once.

- **Center** is the peak centroid, sum(x·y) / sum(y), computed exactly as the
  tune itself computes it (apstools `lineup2`). After a successful tune the
  motor was moved to this value. Raw y is used, so a high background pulls
  the center towards the middle of the scan, just as it does on the
  instrument.
- **Peak test**: `lineup2` accepts a peak only if it stands out
  ((max − min) / (mean − min) > 1.5) and is narrower than 0.8 of the scan
  range. Otherwise the tune stores nothing and returns the motor to where it
  started. Such runs show their center in grey italics, with the reason in
  the tooltip. A find scan's wide search steps move to the maximum instead
  of the centroid.
- **FWHM**: width at half height, (max + min) / 2, the tune's definition.
- **Verdict** (`good` / `bad` / `unknown`) is the check aievaluator used to
  run. A run is `bad` if it failed or aborted, if its peak is weak against
  the scan edges (SNR below 5), if the FWHM is wider than half the scan
  range, or if the maximum lies within 5 % of either end of the scan. Hover
  over the verdict for the reason. The thresholds are site settings
  (`tune_verdict_*`).

The verdict is stricter than the tune's own peak test. A tune can succeed,
move the motor and store its center, and still be called `bad`: for
example, a peak wider than half the scan means the scan barely covered it.

### The run table

| Column | |
|---|---|
| ☑ | plotted or not |
| Time | start of the run (hover for the full date and the uid) |
| Plan, Scan | Bluesky plan name and scan number |
| E (keV) | monochromator energy (filled in once downloaded); orange if it differs from the rest of its tab |
| Status | `success`, `fail`, `abort`, or `running` |
| Verdict | `good` / `bad` (red) / `unknown`; hover for the reason |
| Center | peak centroid, the value the tune moved to; grey italics if the tune's peak test failed. The tooltip also gives the center that was stored before this run |
| FWHM, Max | peak width and height |
| x, y | the columns plotted, e.g. `a_stage_r` / `UPD`, `m_stage_r` / `I0` |

Failed and aborted runs are grey and unchecked by default. Verdict, Center,
FWHM and Max fill in once a run is downloaded.

Buttons under the table:

- **All**: check everything. Asks first if that means downloading more than
  200 runs.
- **None**: uncheck everything.
- **Default**: the newest successful runs, thinned to **Max curves** per tab.
- **Every** *n*: every n-th successful run of each tab, starting with the
  newest.

### Long time windows

A day holds about 200 `tune_ar` runs. To stay readable and to spare the
beamline server, a refresh checks at most **Max curves** runs per tab
(default 50). It keeps the newest and then every k-th run, evenly spaced.
Unchecked runs are not downloaded. At most 1000 runs are listed per refresh;
if the limit is hit, the summary line says so, and you should narrow the
window.

Downloaded runs are kept for the session, so changing the selection or
refreshing again never downloads a run twice. A run that gave no usable data,
and runs you declined to download when asked, are not requested again when
you change the selection; a manual **Refresh** tries them again. **Cancel**
stops after the current request and starts nothing else.

### Auto-refresh

Tick **Auto-refresh every** *N* s to repeat the search periodically. New runs
are added to the table, checked and downloaded; nothing else is fetched
again. A run that was still running at the previous search is updated once
it has finished, and checked and downloaded if it succeeded. Auto-refresh
works with **Last … h**, not with a date range.

### Export

- **Export CSV…** saves the curves of the current tab as one table, one row
  per point. Columns: uid, plan_name, scan_id, start_time, exit_status,
  energy_keV, x_field, y_field, x, y.
- **Export table…** saves one row per curve of the current tab: center,
  FWHM, sigma, peak position and height, the peak test and its reasons,
  aievaluator's centroid, SNR and verdict, and the center stored before the
  run.

Both files start with one comment line (`# Matilda scan viewer …`, with the
export time); the column names are on the second line. In pandas use
`pandas.read_csv(path, comment="#")`. Plain `read_csv(path)` takes the
comment line as the header and gives wrong columns. In Igor or Excel, skip
the first line.
- **Save image…** saves the current curve plot as PNG or JPEG (1600 px wide).

---

## Server status and problems

The bottom of the left panel shows the server, the catalog, the Tiled version
and whether a login is required. Red text means the server could not be
reached, or it requires a login that Matilda is not set up for.

| Message | What to do |
|---|---|
| "Tiled server not reachable. Are you on the beamline network?" | Connect to the beamline subnet (or VPN) and Refresh. |
| "login REQUIRED" | The server started requiring a login. Set `tiled_auth` in `~/.matilda/config.json` once that is supported. |
| A run lists but shows no curve | The run has no usable data (e.g. aborted before the first point). The reason is logged in the terminal. |

Server, catalog, the request throttle, the scan types and the 5 eV energy
tolerance are site settings in `~/.matilda/config.json`; see
[configuration.md](configuration.md) (keys `tiled_*`, `scan_plans`,
`scan_viewer_*`, `energy_tolerance_keV`). Adding a new tune macro is a
`scan_plans` entry, not a code change.

Window size, splitter positions, the checked scan types, the time window,
**Max curves**, **Normalise**, **Shift to center** and the **Trend** choice
are remembered in `~/.matilda_scans_session.json`.

---

## How it works (for maintainers)

- `matilda/tiled_client.py`: Tiled access with a throttle, typed errors and
  an authentication hook.
- `matilda/scan_data.py`: scan-type registry, search, download, thinning,
  energy checks, CSV export.
- `matilda/scan_analysis.py`: peak statistics. `signal_stats` reproduces
  apstools `xy_statistics` (the tune's own analysis) and `lineup_success` its
  peak test; `peak_metrics` / `verdict_for` are aievaluator's QC, ported
  unchanged. When a run carries its own `signal_stats` stream (written by
  apstools 1.7.10 and newer `lineup2`), those stored values are shown
  instead of recomputed ones.
- `matilda/gui/scan_viewer/`: the Qt front end. Each refresh runs in a
  background thread with its own client, so the window never waits on the
  network.

Design and task list: `PLAN-scan-viewer.md`.

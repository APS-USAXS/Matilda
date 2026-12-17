# Matilda Scan Viewer — User Guide

> Other guides: [matilda-gui.md](matilda-gui.md) |
> [configuration.md](configuration.md) | [installation.md](installation.md)

## Overview

The Scan Viewer (`matilda-scans`) is a staff tool for the instrument's
alignment scans, which live only in the Tiled server (they write no data
file). Use it to:

- overlay recent tune scans and see whether a peak moved, widened or lost
  intensity,
- follow drift over hours to a few days,
- compare a failed or aborted tune with the good ones before it.

It covers `tune_mr`, `tune_ar`, `tune_a2rp`, `tune_dx`, `tune_dy` and
`find_mr`, `find_ar`, `find_a2rp`. It replaces the Igor "Bluesky Plots"
panel for these scans. Sample line scans and energy scans are planned.

You need network access to the Tiled server. Today that means the beamline
subnet. No login is required yet.

![Scan Viewer with 4 hours of tune_ar scans](figures/scan-viewer.png)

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

### The run table

| Column | |
|---|---|
| ☑ | plotted or not |
| Time | start of the run (hover for the full date and the uid) |
| Plan, Scan | Bluesky plan name and scan number |
| E (keV) | monochromator energy (filled in once downloaded); orange if it differs from the rest of its tab |
| Status | `success`, `fail`, `abort`, or `running` |
| x, y | the columns plotted, e.g. `a_stage_r` / `UPD`, `m_stage_r` / `I0` |

Failed and aborted runs are grey and unchecked by default.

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
refreshing again never downloads a run twice.

### Auto-refresh

Tick **Auto-refresh every** *N* s to repeat the search periodically. New runs
are added to the table, checked and downloaded; nothing else is fetched
again. Auto-refresh works with **Last … h**, not with a date range.

### Export

- **Export CSV…** saves the curves of the current tab as one table, one row
  per point. Columns: uid, plan_name, scan_id, start_time, exit_status,
  energy_keV, x_field, y_field, x, y. Loads directly into Igor, Excel or
  pandas.
- **Save image…** saves the current plot as PNG or JPEG (1600 px wide).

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

Window size, splitter positions, the checked scan types, the time window and
**Max curves** are remembered in `~/.matilda_scans_session.json`.

---

## How it works (for maintainers)

- `matilda/tiled_client.py`: Tiled access with a throttle, typed errors and
  an authentication hook.
- `matilda/scan_data.py`: scan-type registry, search, download, thinning,
  energy checks, CSV export.
- `matilda/gui/scan_viewer/`: the Qt front end. Each refresh runs in a
  background thread with its own client, so the window never waits on the
  network.

Design and task list: `PLAN-scan-viewer.md`.

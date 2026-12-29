# Site configuration

Matilda's daemon needs a few site-specific settings: where to write the live
web plots, where conda and the pynika / pyirena environments are, which Tiled
server and catalog to query, and how far back to look for scans. These live in
one JSON file:

```
~/.matilda/config.json
```

Set the `MATILDA_CONFIG` environment variable to use a different file
(for example a shared file for a service account).

The reduction GUI (`matilda-gui`) does not use any of these settings.

## How it behaves

| Situation | What Matilda does |
|---|---|
| No file | Uses the built-in defaults: the APS 12-ID-E values. The beamline behaves exactly as before the file existed. |
| Daemon start-up, no file | Creates `~/.matilda/` and writes the defaults to `config.json`, so you have a complete file to edit. If the home folder is read-only, it logs a warning and carries on with the defaults. |
| File exists | Reads it. An existing file is **never rewritten**. |
| A key is missing from the file | That key keeps its default. |
| Unknown key, or a value of the wrong type | Logged as a warning in `matilda.log`. That key keeps its default. |
| File is not valid JSON | Logged as an error. **All** keys keep their defaults, and the file is left as it is so you can fix it. |

The file is read once, when Matilda starts, so **restart the daemon after
editing it**.

To create the file and see the values in force without starting the daemon:

```bash
python -m matilda.config
```

This prints the file path, writes the defaults if the file was missing, and
marks every value that differs from the default.

To go back to the defaults, delete the file. The next daemon start (or
`python -m matilda.config`) writes a fresh one.

## Settings

| Key | Default | Meaning |
|---|---|---|
| `image_path` | `/home/joule/WEBUSAXS/www_live/` | Folder for the live JPEG web plots. `null` turns them off. |
| `conda_executable` | `/APSshare/miniconda/x86_64/bin/conda` | Conda used to run pynika and pyirena (`conda run`). |
| `pynika_conda_env_path` | `/home/beams/USAXS/.conda/envs/pynika` | pynika environment (auto-calibration). |
| `pyirena_conda_env_path` | `/home/beams/USAXS/.conda/envs/pyirena` | pyirena environment (auto-analysis, merging). |
| `tiled_server` | `auto` | Tiled host name. `auto` means `localhost` when running on usaxscontrol itself and `usaxscontrol.xray.aps.anl.gov` everywhere else. |
| `tiled_port` | `8000` | Tiled port. |
| `tiled_catalog` | `usaxs_MongoDB` | Tiled catalog that holds the USAXS runs. |
| `tiled_timeout_s` | `10` | Timeout for one Tiled request, in seconds. |
| `days_to_look_back` | `1` | How many days back to search for new scans. |
| `days_to_look_back_blanks` | `5` | How many days back to search for blanks. |
| `days_to_look_back_tunes` | `1` | How many days back to search for tune scans. |
| `images_in_graphs` | `10` | How many of the most recent scans each web plot shows. |
| `tunes_to_show` | `5` | Tune curves per tune plot. Keep this at 10 or fewer. |
| `tiled_url` | `""` | Full Tiled base URL, e.g. `https://tiled.example.org`. Empty means it is built from `tiled_server` and `tiled_port` (http). Use it when the server moves to https. |
| `tiled_auth` | `none` | Tiled authentication. Only `none` works today; `api_key`, `password` and `oidc` are reserved for when the server requires a login. |
| `tiled_min_interval_s` | `0.05` | Minimum time between two Tiled requests from one client (scan viewer), in seconds. Protects the beamline server. |
| `scan_plans` | tune and find scans | The 1-D scans the scan viewer knows. See [Scan plans](#scan-plans). |
| `scan_viewer_max_curves` | `50` | Most curves overlaid in one scan viewer plot. Older runs are thinned to stay under it. |
| `scan_viewer_max_runs` | `1000` | Most runs listed per scan viewer refresh. |
| `energy_tolerance_keV` | `0.005` | Runs whose X-ray energies differ by more than this (5 eV) are flagged when compared. |
| `tune_verdict_snr_min` | `5.0` | Tune good/bad verdict: "bad" if (peak − median of the scan edges) / spread of the edges is below this. |
| `tune_verdict_fwhm_max_fraction` | `0.5` | Tune verdict: "bad" if the FWHM is wider than this fraction of the scan range. |
| `tune_verdict_edge_fraction` | `0.05` | Tune verdict: "bad" if the maximum lies within this fraction of the scan range from either end. |
| `ion_chamber` | N₂, 60/17.5/17.5 mm, 1 mil Kapton | The I0 ion chamber behind the radiation-dose flux. See [Ion chamber](#ion-chamber). |
| `reference_blanks_dir` | `""` | Folder with extra reference blanks (`*.json`) for the scattering simulator; empty = only the ones shipped in `matilda/simulate/reference_blanks/`. A file here overrides a shipped one with the same name. |

The three `tune_verdict_*` defaults are aievaluator's, so both tools give the
same verdict for the same scan.

The generated file also contains an `_about` note and a `_help` block that
describes each key. Matilda ignores every key that starts with `_`.

### Ion chamber

`ion_chamber` describes the I0 ion chamber whose FX4 current gives the photon
flux for the [radiation dose](radiation-dose.md). The model is Igor's
`IonChamber3.3.ipf`. Sub-keys you leave out keep their defaults:

| Sub-key | Default | Meaning |
|---|---|---|
| `gas` | `"N2"` | Fill gas at 1 atm: `N2`, `He`, `Ar`, `air` or `CO2`. The Igor panel defaults to air; ours is N₂. |
| `active_mm` | `60.0` | Active (collecting) length, mm |
| `dead_front_mm`, `dead_rear_mm` | `17.5` | Dead gas length before and after the active region, mm |
| `kapton_front_in`, `kapton_rear_in` | `0.001` | Kapton window thickness, inch |
| `air_path_mm` | `0.0` | Air between the chamber and the sample, mm (10 cm costs 0.8 % at 21 keV) |
| `dark_pA` | `0.0` | I0 dark current subtracted from the mean current, pA |

### Scan plans

`scan_plans` is a list with one entry per Bluesky plan:

```json
{"plan_name": "tune_ar", "kind": "tune", "group": "ar",
 "x_field": "a_stage_r", "y_field": "UPD", "shape": "peak",
 "result_field": "terms_USAXS_center_AR"}
```

* `kind`: `tune`, `find`, `line` or `energy` (groups the checkboxes).
* `group`: plans in one group share a plot (and an x axis), e.g. `tune_ar`
  and `find_ar`.
* `x_field`, `y_field`: column names in the run's primary stream. `null`
  means "take it from the run metadata" (first motor, first detector that is
  not a housekeeping channel).
* `shape`: `peak`, `tophat` or `none`; chooses the analysis.
* `result_field`: baseline field where the tune stores the position it moved
  to, or `null`.

The defaults cover `tune_mr`, `tune_ar`, `tune_a2rp`, `tune_dx`, `tune_dy`
and `find_mr`, `find_ar`, `find_a2rp`. To add a scan, copy the whole list
into your file and append an entry; a list in the file replaces the default
list, it is not merged with it.

### Environment variables

Two variables that existed before the config file still work:

* `MATILDA_IMAGE_PATH` **overrides** `image_path`. The literal value `none`
  turns the web plots off.
* `MATILDA_LOG_DIR` sets where `matilda.log` goes. It is not in the config
  file, because the log has to exist before the config is read.

## Example: running off the beamline

```json
{
  "image_path": null,
  "tiled_server": "tiled.example.org",
  "tiled_catalog": "my_catalog",
  "conda_executable": "/opt/miniconda3/bin/conda",
  "pynika_conda_env_path": "/opt/miniconda3/envs/pynika",
  "pyirena_conda_env_path": "/opt/miniconda3/envs/pyirena"
}
```

Any key you leave out keeps its default.

## Not in this file

Per-folder switches stay next to the data, as before:

* `pyirena_config.json` turns on pyirena analysis for a folder.
* `merge_config.json` turns on USAXS+SAXS merging.

See [operations.md](operations.md).

The instrument checks (`matilda-instrument`) keep their PV names and
thresholds in a separate definition, with an optional override file
`~/.matilda/instrument.json`; see [instrument-checks.md](instrument-checks.md).

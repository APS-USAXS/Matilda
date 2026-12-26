# Code review, December 2026

Whole-package bug review of Matilda 0.4.0 (`main` at `1e9fa2f`), done on
2026-12-24. The aim was to find bugs worth fixing before further development,
not style or refactoring. Nothing in the repository was changed by the review.

## Summary

The normal reduction path is sound: calibration algebra, blank handling, FX4
support, the Abel/GP desmearing cores, NXcanSAS writing and the "originals are
never touched" guarantee of the MCP all held up, and the suite is green
(532 passed, ruff clean). That agrees with your impression that the data come
out as expected.

The bugs are on the less-travelled paths. Twelve deserve attention first:

- **Two write wrong numbers.** Scaler-chain step scans get uncertainties about
  10⁶ too small (R1), and fly-scan rebinning can emit a (Q=0, I=0) point (R2).
- **Four concern hardware in the sample-plate editor.** Jog buttons move
  relative to the table value instead of the motor position (P1), the
  "instrument busy" check passes when it cannot read the PV (P2), rows with
  empty positions are driven and exported at (0, 0) (P3), and the slit presets
  do not restore the guard slits (P4).
- **Five are daemon robustness.** Scans can be skipped silently (D1, D2),
  a partly written entry is treated as a valid cache (D4), old calibrant frames
  are pushed to PVs again after a restart (D3), and pyirena failures are
  recorded as successes (D5).
- **One is in the MCP.** Copy-mode re-reduction can silently use a different
  blank than the one requested (M1).

The remaining findings are real but narrower; they are listed per area below.

## How to read this

- IDs: **R** reduction math, **D** daemon and I/O, **M** reduce / MCP /
  instrument checks, **G** reduction GUI, **P** sample-plate editor,
  **S** scan viewer and Tiled client.
- **Verified** says how the finding was established: *run* = reproduced by
  executing the code on copies of the `TestData` fixtures or offscreen Qt;
  *read* = reasoning from the source only. R1 and R2 were re-run a second time
  independently; every priority-1 item was re-checked against the source.
- Line numbers refer to `1e9fa2f`.
- Items already in `TODO.md` are not repeated.

## Suggested order of work

| Priority | Items | Why |
|---|---|---|
| 1. Before anything else | R1, R2, P1, P2, P3, P4, D1, D2, D3, D4, D5, M1 | Wrong data written, hardware moved unexpectedly, or scans lost silently |
| 2. Before the next release | R3, D6, D7, D8, D9, D10, M2, M3, M4, G1, G2, G3, P5, P6, P7, P8, S1, S2, S3 | Wrong or missing results on plausible inputs; several are one-line fixes |
| 3. When touching the file | everything else | Unlikely paths, misleading messages, latent problems |

Four items need a check on the beamline machine before or instead of a code
change; they are collected in [Needs a check at the beamline](#needs-a-check-at-the-beamline).

---

## R — Reduction math

### R1. Scaler-chain step scans: uncertainties about 10⁶ too small — priority 1
- **Where:** `matilda/convertUSAXS.py:341-355` (`_calculatePDErrorStepScaler`)
  against `:656` (`_CorrectUPDGainsStepScaler`).
- **What:** the intensity has no V-to-F factor, the error divides by it:
  ```python
  UPD_corrected = (UPD_array_corr*I0gain)/(AmpGain*Monitor)   # :656, no 1e6
  SigmaPDwDC = SigmaPDwDC/(VToFFactor*UPD_gains)              # :344, VToFFactor = 1e6
  A = (UPD_array)/(VToFFactor*UPD_gains)                      # :345
  ```
  The fly-scan path divides both by 10⁶ (`supportFunctions.py:906-907`,
  `:1114`), so it is consistent there. FX4 step scans use a different error
  function and are not affected.
- **Effect:** median relative error on the fixtures:

  | Fixture | R data | SMR | Desmeared |
  |---|---|---|---|
  | Step, scaler (`SRM3607_300pts_0097`) | 4e-9 | 1.7e-6 | 3e-6 |
  | Step, FX4 (`GC_SRM3600_0044`) | 1.6e-2 | 1.8e-2 | 6.9e-3 |
  | Fly, scaler (`PU_25C_orig_0061`) | 1.4e-2 | 1.8e-2 | 1.8e-2 |

  These values go into `Idev` of both NXcanSAS entries. They also move I(Q)
  slightly, because Abel auto-smoothing picks its width from χ² against the
  errors (0.0044 as shipped, 0.0186 with errors scaled by 10⁶ on this fixture;
  the fixture has a bad range-4 dark current, so take that as direction only).
- **Scope:** scaler-chain step scans, i.e. data before the FX4 change and any
  re-reduction of them.
- **Verified:** run, twice.
- **Fix:** drop `VToFFactor` from `:344-345`. Applying it to the intensity
  instead would rescale `QRS_data` and the blank cache, so it is the riskier
  option. Bump `REDUCTION_VERSION` and `BLANK_CACHE_VERSION`. The `/5` factor
  at `:354` then needs re-validation against Igor.
- **Two smaller defects in the same function**, both measured:
  - `createUPDGainsAndBkgErrArrays` (`:264`) uses the dark-current value as its
    own uncertainty although the file carries `..._gainN_background_error`
    (range 3 in the fixture: 1354 ± 43), and `:343` multiplies by the
    measurement time a second time.
  - The intensity uses the gain array shifted by one point (`:601-604`), the
    error uses the unshifted one (`:245-264`), so one point per range change
    has a relative error about 100× off.

### R2. Fly-scan rebinning can write a (Q=0, I=0, Idev=0) point — priority 1
- **Where:** `matilda/supportFunctions.py:1746-1796` (`rebin_log_data`).
- **What:** output arrays start as zeros and a bin that receives no input
  point stays zero; nothing removes empty bins. The only guard is
  `2 * NumberOfPoints > OldNumPnts` (`:1706`).
- **Effect:** `PU_25C_orig_0061.h5` (7901 SMR points) with `num_points=2600`
  gives `SMR_Qvec` with one zero, non-monotonic, written to the `_SMR` entry.
  Abel drops the point (it filters Q > 0); Lake keeps it, so it reaches the
  desmeared entry too. 2600–3900 requested points give 1 to 7 such points; the
  GUI allows 200–8000.
- **At the default 500 points:** not reproduced on a full scan. Calling the
  rebinner on decimated data gave one zero point at about 1270–1320 input
  points, so a short fly scan is at risk with defaults.
- **Verified:** run, twice.
- **Fix:** count points per bin and drop empty bins from all returned arrays.
  Igor's `IN2G_RebinLogData` does the same. Results are unchanged wherever no
  bin is empty.

### R3. Scaler fly scans: masked gain-change points re-enter with too small an error — priority 2
- **Where:** `matilda/supportFunctions.py:910-912`, `:1384-1394`.
- **What:** masked points have NaN intensity; the error terms become 0, then
  `smooth_r_data(replaceNans=True)` interpolates the intensity back in. The
  point returns as data with zero sample error.
- **Effect:** 31 such points in `PU_25C_orig_0061.h5`; at raw index 978 the SMR
  error is 0.27 against 6.3 and 1.1 for its neighbours. Affected bins come out
  roughly 30 % low in error. Intensities are not affected.
- **Verified:** run.
- **Fix:** interpolate the error for masked points too, or exclude them from
  the rebin sums as Igor does.

### R4. Zero sample thickness gives an obscure crash — priority 3
- **Where:** `matilda/supportFunctions.py:763-773`.
- **What:** `Kfactor` is 0, intensities become ±inf, Abel dies with
  `IndexError: boolean index did not match…`. Nothing is written, but the log
  does not name the thickness. Reachable from the GUI (override spin allows
  0.0), the MCP, and a file whose recorded thickness is 0.
- **Verified:** run.
- **Fix:** raise `ValueError` naming the thickness when it is not positive.

### R5. Lake desmearing: `extendData` catches only `RuntimeError` — priority 3
- **Where:** `matilda/desmearing.py:27, 41-45, 80-152`.
- **What:** on synthetic data through `desmear_dispatch(method="lake")`: one
  zero error bar in the extrapolation range raises `ValueError` and the flat
  fallback is never reached; two equal last Q values raise `OverflowError`; a
  slit length that is `np.float32` or 0-d fails the `isinstance` test. The
  default Abel path sanitises its inputs and is not affected.
- **Verified:** run.
- **Fix:** catch `(RuntimeError, ValueError)`, pass `float(slitLength)`, guard
  `Qstep <= 0`.

### R6. Scaler fly scan: last gain transition never filled in — priority 3
- **Where:** `matilda/supportFunctions.py:1044`, `:1072`
  (`range(0, len(Channel)-2)`), related `:1079`.
- **What:** the loops stop one pair early, so the last interval keeps the
  default gain. Harmless on the fixtures because the dead-time mask covers
  those points; it would give points 100× off if the last change went into a
  range with a mask time shorter than the transition.
- **Verified:** read; no wrong output reproduced.
- **Fix:** `len(Channel)-1` in both loops, then compare against current output
  on real files before shipping.

---

## D — Daemon and I/O

### D1. Scans beyond the newest `images_in_graphs` are never reduced — priority 1
- **Where:** `matilda/matilda.py:855, 872, 890, 908`; `readfromtiled.py:427`.
- **What:** the only work list is `FindLastScanData(plan, NumberOfImagesInGraphs, …)`.
  The plot size (default 10) doubles as the Tiled page limit, and there is no
  per-file bookkeeping.
- **Effect:** if 11 or more scans of one plan finish during one cycle, the
  older ones are never reduced, analysed or merged, and nothing is logged. A
  cycle can be long: three synchronous subprocesses at up to 300 s each, a
  restart (`RestartSec=120`), or a fast SAXS/WAXS series.
- **Verified:** read.
- **Fix:** query a larger page, reduce every file not yet reduced (the cache
  makes that cheap), plot only the newest N.

### D2. A scan that fails once is not retried until another scan of that plan arrives — priority 1
- **Where:** `matilda/matilda.py:859, 876, 894, 912` (and `:934` for tunes).
- **What:** `listofFlyscansOld = ListOfScans` is set before the work, and
  per-file exceptions are caught and skipped.
- **Effect:** a transient failure (file not yet flushed on NFS, file locked by
  the GUI or Igor, blank query timed out so the scan is reduced without a
  blank) is permanent for the last scan of a series, until someone measures
  again.
- **Verified:** read. How often the transient failures occur on the beamline
  is not known.
- **Fix:** keep a per-file outcome and re-run while any file in the list has
  failed, capped as `_record_job` already does.

### D3. pynika calibration is re-run from old frames after a restart — priority 1
- **Where:** `matilda/matilda.py:253-261, 898, 916`.
- **What:** "already calibrated" lives only in memory. After a restart every
  `AgBehenateLaB6` frame in the window is pushed to the PVs again with
  `--save-to-pvs`, and the list is iterated newest first, so the oldest frame
  wins.
- **Effect:** with two calibrant frames in the window (before and after an SDD
  or energy change), or PVs refined by hand since, a restart leaves the older
  geometry in the PVs.
- **Verified:** read. What pynika does internally was not examined.
- **Fix:** iterate oldest first; persist a marker (in the file or a sidecar),
  or only calibrate a frame that is the newest of its plan and a few minutes
  old at most.

### D4. A save that fails part-way leaves a version-stamped partial entry, then served as cache — priority 1
- **Where:** `matilda/hdf5code.py:194-201` (`_replace_group` stamps on
  creation), `:682-847`, `:1146-1157`.
- **What:** the cache check accepts a file if the group exists with the
  current version stamp. If `saveNXcanSAS` raises after the first datasets,
  the `with` block still flushes the partial group.
- **Effect:** with an `OSError` injected during a SAXS save, the next call
  logged "Using existing processed data" and returned a sample without
  `reducedData`; the plot then raised `KeyError`. The file is never
  re-reduced, and downstream readers get an entry without transmission,
  sample, instrument or process groups.
- **Verified:** run.
- **Fix:** write the version stamp as the last statement of `saveNXcanSAS`, or
  write to a temporary group name and move it.

### D5. pyirena failures are recorded as successes — priority 1
- **Where:** `matilda/matilda.py:300-311, 463-477`.
- **What:** success is the return code of `python -c "…fit_pyirena(…)"`.
  Both pyirena functions catch their own errors and return `None` or
  `{'success': False}`; the process exits 0.
- **Effect:** "Pyirena analysis succeeded" is logged, the job is marked done
  and never retried. A merge that failed because the SAXS partner was briefly
  locked is lost for the session.
- **Verified:** run (missing input file exits 0).
- **Fix:** make the snippet exit non-zero, e.g.
  `import sys; r = fit_pyirena(...); sys.exit(0 if r else 1)`, and for merge
  `sys.exit(0 if (r and r.get('success')) else 1)`.

### D6. On the 300 s timeout the real worker is orphaned and keeps running — priority 2
- **Where:** `matilda/matilda.py:232-247, 309, 474`.
- **What:** `subprocess.run(…, timeout=300)` kills only `conda`; the Python
  that `conda run` started survives. This is separate from the "synchronous
  subprocess" item in `TODO.md`.
- **Effect:** a timed-out fit keeps writing into the HDF5 file while the
  daemon reopens it; a timed-out pynika can push PVs minutes later.
- **Verified:** run (grandchild alive after `TimeoutExpired`).
- **Fix:** `Popen(…, start_new_session=True)` and `os.killpg` on timeout.

### D7. A plot failure leaks the figure and skips pyirena and merge — priority 2
- **Where:** `matilda/plotData.py:87-122, 130-164, 201-296, 369-396`;
  `matilda/matilda.py:864-866, 881-883, 900-902, 918-919`.
- **What:** no `try/finally` around `plt.figure()` … `plt.close()`, and the
  plot call sits before analysis and merge in the same `try`.
- **Effect:** 40 failed plots left 40 open figures and 710 MB of extra memory.
  A site without the web directory never runs pyirena or merge.
- **Verified:** run.
- **Fix:** `try/finally: plt.close(fig)`; give each plot call its own
  `try/except` in `main()`.

### D8. Any problem in `config.json` silently disables `matilda.log` — priority 2
- **Where:** `matilda/config.py:175-190, 257`; `matilda/matilda.py:188-194`.
- **What:** `load_config()` runs at import and calls `logging.warning()` on an
  unknown key or wrong type. That installs a stderr handler at WARNING, after
  which `logging.basicConfig(...)` in `_setup_logging()` is a no-op.
- **Effect:** `{"old_removed_key": 3}` gave an empty `matilda.log` and no INFO
  logging. Because `ensure_config_file` writes all current keys, removing or
  renaming a key in a release triggers this on every existing install.
- **Also:** a float for `tiled_timeout_s` is rejected (default is an int); no
  range checks (`images_in_graphs: 0` is accepted).
- **Verified:** run.
- **Fix:** `logging.basicConfig(…, force=True)`; report config problems after
  logging is set up.

### D9. USAXS+SAXS merge never finds the partner for names without a middle token — priority 2
- **Where:** `matilda/matilda.py:349-353, 399-401`.
- **What:** the glob is `f"{prefix}_*_{scan_number}.{ext}"`. `Water_0045.h5`
  gives `Water_*_0045.hdf`, which does not match `Water_0045.hdf`. The prefix
  is also unescaped, so `[` or `?` in a name breaks matching.
- **Verified:** run. Existing tests use three-part names only.
- **Fix:** list the partner folder and compare `_extract_sample_key()` per
  file.

### D10. SIGTERM kills the daemon without unwinding — priority 2
- **Where:** `matilda/matilda.py:942-943`; `matilda_server.service`.
- **What:** only `KeyboardInterrupt` is handled; `systemctl stop/restart`
  sends SIGTERM, which ends the interpreter without closing HDF5 files.
  Reduced data live inside the raw file, so a kill mid-write could leave the
  raw file unreadable. The window is tens of milliseconds per file.
- **Verified:** read.
- **Fix:** install a SIGTERM handler that raises `KeyboardInterrupt` or sets a
  stop flag checked between files.

### D11. The daemon loads Qt at runtime and the matplotlib backend is not pinned — priority 3
- **Where:** `matilda/plotData.py:30`; `matilda/convertSWAXS.py:25`.
- **What:** `import matilda.matilda` pulls in PySide6 through
  `pyFAI → pyFAI.gui.model → silx.gui.qt` whenever a Qt binding is installed
  (`environment.yml` installs it on the server). `tests/test_gui_qt_shim.py`
  scans Matilda's own source and cannot see this. `plotData.py` never calls
  `matplotlib.use("Agg")`.
- **Verified:** import chain run; the Linux consequence (a leaked `DISPLAY`
  selecting QtAgg) is reasoning only.
- **Fix:** `matplotlib.use("Agg")` before importing pyplot in `plotData.py`.

### D12. Smaller items — priority 3
- **`_SMR` in a sample name** (`hdf5code.py:905, 938, 1139-1147`): entries are
  classified by `'_SMR' in entry`. A SAXS sample named `Gel_SMR_test` never
  hits the cache and `readMyNXcanSAS` raises `KeyError`. Run. Use
  `entry.endswith('_SMR')`.
- **Dangling `/entry@default`** (`hdf5code.py:673`): set to the sample name
  even when no calibrated entry is written (blanks, scans without a blank).
  Run.
- **Unguarded `del`** (`convertSWAXS.py:295`):
  `del instrument_dict['detector']['data']` has no guard, while its twin at
  `hdf5code.py:1090-1093` is wrapped with a comment that the key is sometimes
  missing. Read; use `.pop('data', None)`.
- **`os.makedirs` outside the `try`** (`matilda.py:460`): a permission error
  is not counted as an attempt and repeats on every list change.
- **No pyFAI version floor** (`pyproject.toml`): `convertSWAXS` imports
  `pyFAI.integrator.azimuthal`; an older pyFAI would stop the daemon at
  import. The `all` extra omits `mcp`.
- **Stale docs:** `docs/operations.md` says failed merges are not retried
  (they are, three times); `environment.yml` comments on `six` and pyepics are
  out of date.

---

## M — reduce, MCP, instrument checks

### M1. Copy mode uses the wrong blank when a same-named blank copy already exists — priority 1
- **Where:** `matilda/rereduce.py:175-182` (`_copy_blank`); same mechanism in
  `output_folder`, `:68-74`.
- **What:** the blank copy is keyed by file name and reused when it is not
  older than the requested blank. The converter writes `entry/blankData` into
  the copy, so its mtime is always "now" and it is never refreshed.
- **Effect:** re-reduce `02_21_usaxs/S_0061.h5` with the automatic blank
  `HeaterBlank_0060.h5`, then ask for `02_20_usaxs/HeaterBlank_0060.h5`
  (scan numbers repeat between folders). The second run uses the first blank.
  The result reports the requested path and status `calibrated`; provenance
  holds only the bare file name. The curve differed from a fresh-tag run
  (median ratio 0.994, 1.30 in the 0.1–1 Å⁻¹ decade).
- **Variants:** with `MATILDA_OUTPUT_ROOT` only the folder basename is kept,
  so two source folders with the same basename share one output folder (run:
  user B's copy overwrote user A's). `blanks.py:144-145` flags
  `daemon_choice` / `used_now` by bare name.
- **Verified:** run.
- **Fix:** reuse a copy only when it is known to come from the same source
  path; otherwise recopy or refuse with a "use a tag" error. Add a provenance
  key such as `blank_source_file` (adding a key keeps invariant 5).

### M2. Reduction parameters have no range or cross checks — priority 2
- **Where:** `matilda/reduce.py:128-131, 168-188, 331-352`.
- **What:** `_check_value` checks type only. Through `rereduce_file` on a
  fly-scan copy:

  | Input | Outcome |
  |---|---|
  | `thickness: -1.0` | status `calibrated`, every intensity negative |
  | `thickness: 0` | `IndexError` after divide by zero (see R4) |
  | `npts: null` on Flyscan | `TypeError`; the spec advertises `nullable: true` |
  | `npts: 0`, `-5` | `IndexError` / "negative dimensions" |
  | `npts: 3` | accepted; 28-point curve written as `calibrated` |
  | `transmission_override: 0` | silently ignored, no warning |
  | `transmission_override: 5.0` | accepted |
  | `use_mu: true` without `mu` | silently ignored |
  | `per_gram: true` without `density` | silently ignored |

- **Verified:** run.
- **Fix:** add minimum/maximum to `ParamSpec`, make `npts` non-nullable for
  Flyscan, add the two cross-checks to `check_parameters`. The GUI benefits
  too (see G6).

### M3. `compare_curves` hides non-positive points of curve b — priority 2
- **Where:** `matilda/compare.py:55-72`.
- **What:** non-positive points of b are dropped before interpolation and b is
  log-interpolated across the gap; only a's non-positive points are counted.
- **Effect:** with 30 of b's 50 points negative on a power law the result is
  `identical: True`, `n_skipped_nonpositive: 0`. An over-subtracting blank is
  the case the tool exists to flag.
- **Also:** with `Idev` missing or NaN, sigma becomes 0 and
  `fraction_beyond_2sigma` is 1.0 for a 1e-6 difference.
- **Verified:** run.
- **Fix:** count b's non-positive in-range points, exclude a-points that fall
  in a b-gap, make `identical` false when any were skipped; return `None` for
  the 2σ fraction when no finite sigma exists.

### M4. Fly scans are recognised by folder name only; a failed first read is cached forever — priority 2
- **Where:** `matilda/technique_detector.py:28-36, 82-124`.
- **What (a):** the content tests look for `/entry/data/AR_start`,
  `/entry/data/upd2` or a `scan_type`; the fly-scan fixtures (scaler and FX4)
  have none of them, only `/entry/flyScan`. Fly scans in a folder named
  `usaxs` or in a tag subfolder are `Unknown`, so tagged fly-scan copies
  cannot be re-reduced from.
- **What (b):** any exception on open falls through to the folder rule and the
  answer is cached with no invalidation. A truncated step-scan file in a
  `_usaxs` folder is cached as `Flyscan`; after the complete file arrives it
  is still `Flyscan` and reduction fails with `KeyError` until the process
  restarts. In `matilda-mcp` and the GUI this happens when a folder is listed
  while a step scan is being written.
- **Verified:** run.
- **Fix:** add `if "/entry/flyScan" in f: return "Flyscan"` after the
  `a_stage_r` test; do not cache a failed open or `Unknown`, or key the cache
  on `(path, mtime, size)`; accept a folder named exactly `usaxs`.

### M5. Start time of scaler-era WAXS files is a stale constant — priority 3
- **Where:** `matilda/scan_info.py:37-39, 97`.
- **What:** those frames carry `'Tue Oct 18 14:16:18 2022'` in every file. On
  `TestSet/WAXS` (2025-02-21 data) sample and blanks all report that time and
  `minutes_from_sample = 0.0`, so "nearest in time" is meaningless.
- **Verified:** run.
- **Fix:** prefer `entry/Metadata/NDArrayTimeStamp` for area-detector files,
  or return `time=None` for the known stale string.

### M6. Automatically chosen blank is never run through `check_blank` — priority 3
- **Where:** `matilda/rereduce.py:168-172`.
- **What:** only an explicit blank is checked, so an energy or SDD mismatch on
  the automatic pick gives no warning in the MCP result.
- **Verified:** read.
- **Fix:** call `check_blank` in the automatic branch too.

### M7. Instrument rules ignore EPICS alarm severity — priority 3
- **Where:** `matilda/instrument/rules.py:55-69` and the size rules at
  `220-226, 355-361, 413-418`.
- **What:** `EpicsIO` records severity but `Readings.problem` never looks at
  it, so a PV in INVALID alarm is judged on its last value. A NaN passes the
  "below / above / else OK" rules as OK (only with a reader other than
  `EpicsIO`, which maps NaN to None).
- **Verified:** read; could not be tested live.
- **Fix:** in `problem()`, return a problem for `severity == 3` and for
  non-finite values.

### M8. Smaller items — priority 3
- `_mcp_common.py:196-206`: `IsADirectoryError` / `PermissionError` come back
  as `INTERNAL … "This is a bug in the server"`. Run.
- `rereduce.py:143-145`: any `ValueError` from inside a converter is reported
  as `BAD_ARGUMENT … "Check the parameters"`.
- `scan_info.py:115, 144-155`: a group where a dataset is expected raises
  `TypeError`; one such file fails a whole folder listing. Run.
- `rereduce.py:68-74`: `tag` is validated only in `tools.reduce`. A direct
  caller (the planned CLI) with `tag="../other_usaxs"` would write into an
  original folder. Validate in `output_folder`.
- Uncalibrated results carry no agent provenance: `provenance_extra` is merged
  only in the calibrated branch. Run.

---

## G — Reduction GUI

### G1. An exception outside the per-file `try` leaves the GUI in "busy" — priority 2
- **Where:** `gui/data_reduction/reduction_worker.py:93-102`; one trigger at
  `supportFunctions.py:438`.
- **What:** `detect_technique` and `_resolve_blank` run before the `try`. If
  either raises, `run()` exits without `all_done`: "Process All" stays
  disabled and nothing reaches the log panel.
- **Trigger:** `findProperBlankScan` uses `Path(bl_path).parents[1]`, which
  raises `IndexError` for a data folder directly under a drive root
  (`C:\data`, `/data`).
- **Verified:** run.
- **Fix:** move both calls inside the `try`, emit `all_done` from `finally`,
  and make `findProperBlankScan` tolerate shallow paths.

### G2. File tree hides folders whose data are two or more levels below the root — priority 2
- **Where:** `gui/data_reduction/file_tree.py:154-160, 176-182, 279-295`.
- **What:** an unexpanded folder holds only a placeholder child; the filter
  treats it as empty and hides it and its parents, even with no filter text.
- **Effect:** selecting a cycle folder (`<cycle>/<user>/<x>_usaxs/`) gives an
  empty tree; "Process All" and the auto-blank candidates exclude those files.
- **Verified:** run.
- **Fix:** treat a folder that still has its placeholder as visible when no
  filter is set. Decide whether "Process All" should walk unexpanded folders.

### G3. Final status reports success after exactly one error — priority 2
- **Where:** `gui/data_reduction/main_window.py:335-341`.
- **What:** `n_errors = blockCount() - 1`; an empty document and a one-line
  document both have one block. One error gives "all files processed
  successfully", two give "1 error(s)". A cancelled run also reports success.
- **Verified:** run.
- **Fix:** count errors in an integer.

### G4. "Export PNG" raises `AttributeError` — priority 3
- **Where:** `gui/data_reduction/graph_panel.py:418`.
- **What:** `pg.exporters` is used without importing `pyqtgraph.exporters`. It
  works only after "Save graph as JPEG…" has been used once.
- **Verified:** run.

### G5. "X log" / "Y log" toggles give a wrong view — priority 3
- **Where:** `gui/data_reduction/graph_panel.py:292-299, 365-391, 400-404`.
- **What:** ranges and limits are always set in log10 units and the right-axis
  curve is pre-logged, so the linear view is unusable. Display only.
- **Verified:** run.

### G6. Smaller items — priority 3
- The context menu offers "Set as StepScan Blank" on a fly-scan file and the
  reverse (`file_tree.py:328-330`), and "Browse…" accepts any file; the result
  is a `KeyError` per file.
- Reduction and ASCII export can run at once (`main_window.py:260, 364`).
- Closing during a file that takes over 10 s destroys a running thread
  (`main_window.py:482-485`).
- After "Clear as … Blank" the mode stays on "manual": later files reduce
  with no blank and no warning (`main_window.py:214-216`).
- "Override Qmin" is unticked on every selection change
  (`parameter_tabs.py:640-646`), so ticking it and double-clicking another
  file reduces without it.
- ASCII export overwrites silently and several entries of one file collide on
  `<stem>.dat` (`ascii_exporter.py:200, 226`).
- A session file that is valid JSON but not the expected shape stops the GUI
  from starting (`main_window.py:468-477`).

---

## P — Sample-plate editor

P1–P4 involve EPICS writes. They were established by reading the code and
comparing with `IgorExample/IN3_SamplePlate.ipf`; no EPICS call was made.

### P1. Survey jog buttons move relative to the table value, not the motor — priority 1
- **Where:** `gui/sample_plate_setup.py:1610-1617, 1682-1690`.
- **What:** the target spin boxes are seeded from the table row
  (`self._sx_tar.setValue(r.sx)`), and `_jog` sends `target + delta`. Igor
  seeds the target from the readback (`SampleXTAR = SampleXRBV`).
- **Effect:** stage at SX = 120, row 0 at 20 (or blank, which reads 0). One
  click on "SX +" with a 1 mm step sends the stage to 21 (or 1).
- **Verified:** read, Igor comparison.
- **Fix:** seed the targets from the RBV when the dialog opens and disable jog
  if it cannot be read; base `_jog` on the RBV or the last commanded target.

### P2. "Instrument busy" check passes when the PV cannot be read; polling blocks the GUI — priority 1
- **Where:** `gui/sample_plate_setup.py:1661-1672, 1629-1638`.
- **What:** `_check_instrument_busy` treats `caget(...) is None` and any
  exception as "not busy", so motor and slit writes go ahead.
  `_poll_epics` calls `caget` twice every 500 ms on the GUI thread with the
  pyepics default 5 s timeouts; with unreachable PVs the whole window freezes,
  STOP button included.
- **Verified:** read.
- **Fix:** treat None or an exception as "cannot verify — do not move"; use
  `epics.PV` with callbacks or a short timeout.

### P3. A named row with empty SX/SY is exported and driven at (0, 0) — priority 1
- **Where:** `gui/sample_plate_setup.py:607-620, 846-850, 1692-1699`.
- **What:** `SampleRow.sx/sy` are always floats (empty cell → 0.0), so the
  `r.sx != ""` guard is dead code. Igor skips such rows.
- **Effect:** a row "NoPos" with empty X/Y produces
  `USAXSscan 0.000 0.000 1.000 "NoPos"` plus the SAXS and WAXS lines; "Drive"
  sends the stage to (0, 0).
- **Verified:** run (export); read (drive).
- **Fix:** make `sx`/`sy` `float | None` and skip None rows in export,
  markers, run-time estimate and "Drive". `from_dict` must keep accepting old
  files.

### P4. "USAXS Slits" / "SAXS/WAXS Slits" do not restore the guard slits — priority 1
- **Where:** `gui/sample_plate_setup.py:1743-1758`; the guard-slit setpoint
  PVs at `:100-101, 104-105` are defined and never used.
- **What:** "Open Slits Large" sets beam and guard slits; the two presets
  write only the beam slits. Igor also writes `GSlit1H` / `GSlit1V`.
- **Effect:** after "Open Slits Large" → "USAXS Slits" the guard slits stay at
  2.8 × 1.4 mm.
- **Verified:** read, Igor comparison. Whether Bluesky resets guard slits at
  scan start is not known.

### P5. Open HDF5 / Load Settings discards the file's current set — priority 2
- **Where:** `gui/sample_plate_setup.py:2491-2497, 2702-2708` via
  `2138-2152`.
- **What:** `_current_set` is assigned, then setting the "… all" checkboxes
  fires `_on_table_changed`, which overwrites the loaded rows from the old
  table before the table is loaded.
- **Effect:** a file with one named row and `usaxs_all=False` opened in a
  fresh window ends with the 20 default template rows under the loaded set's
  name. "Save HDF5" then writes that into the file.
- **Verified:** run.
- **Fix:** block signals on the three checkboxes while setting them.

### P6. "… all" flags drift from the checkboxes; per-row choices get wiped — priority 2
- **Where:** `gui/sample_plate_setup.py:2138-2147, 2197, 2258-2260, 2275-2276,
  2462, 2562`.
- **What (a):** `_on_global_check` re-applies all three columns on any toggle:
  untick "USAXS all", tick USAXS on two rows, untick "SAXS all" → the USAXS
  ticks are cleared.
- **What (b):** export reads the flags from the `SampleSet`, but new sets get
  the dataclass defaults (all True) and only the rows are synced: untick
  "SAXS all", "Create New Set", tick SAXS on one row → `saxsExp` is emitted
  for every row.
- **Verified:** run.
- **Fix:** touch only the column whose box changed; copy the checkbox states
  into the set wherever a set is created, saved or exported.

### P7. Positions saved in the Beamline Survey are lost if the table is touched — priority 2
- **Where:** `gui/sample_plate_setup.py:1701-1714, 2150-2152, 2743-2744`.
- **What:** the non-modal dialog writes only into `_current_set.rows`; any
  table edit or timing change overwrites that from the stale table. Typing the
  next sample's name during a survey is the natural workflow.
- **Verified:** run (emulated).
- **Fix:** have the dialog emit `(row, sx, sy)` and write the table cells
  immediately. Note the dialog's row spinner is 0-based and the table header
  1-based.

### P8. Paste with a trailing newline blanks the next row's name — priority 2
- **Where:** `gui/sample_plate_setup.py:1164-1182`.
- **What:** `text.split("\n")` yields a final empty string for clipboard text
  from Excel or LibreOffice; the loop writes it into the following row.
- **Verified:** run.
- **Fix:** `splitlines()` and skip blank lines.

### P9. Smaller items — priority 3
- A set name that is empty or contains `/` breaks HDF5 save; the empty name
  fails after the file was truncated. None of the file slots has a
  `try/except`, so a bad file gives a console traceback and no dialog. Run.
- "Save Set" and "Save HDF5" rewrite the file without the timing and hook
  groups (`:2230-2238, 2517-2524`). Read.
- "Default sample thickness" has no effect; export uses the constant 1.0
  (`:1945-1949` vs `:623-687`). Read.
- A plate click with no row selected overwrites the last row ("Set row -1").
  Run.
- Hook suffixes and the set name go into the `.mac` as typed (quotes and
  spaces pass through); `check_for_blanks` looks at the first exported set
  only.

---

## S — Scan viewer and Tiled client

### S1. Closing the window during a request aborts the process — priority 2
- **Where:** `gui/scan_viewer/main_window.py:372-383`.
- **What:** `closeEvent` waits 3 s; one request can block for the 10 s
  timeout, and `ServerCheckJob` has no cancel.
- **Effect:** start `matilda-scans` off the beamline network and close within
  about 7 s: `QThread: Destroyed while thread is still running`, exit 134.
- **Verified:** run.
- **Fix:** wait for timeout plus a margin, or use a short connect timeout.

### S2. A run first seen while running stays "running" under auto-refresh — priority 2
- **Where:** `gui/scan_viewer/main_window.py:193-196`; `run_table.py:76-88`.
- **What:** auto-refresh and `merge_runs` only consider uids not already in
  the table, so a stored summary with `exit_status=None` is never replaced.
- **Effect:** a tune in progress when a search lands is never checked,
  downloaded or plotted until a manual Refresh.
- **Verified:** run.
- **Fix:** replace known runs whose stored summary is unfinished.

### S3. Cancel during a refresh is not honoured — priority 2
- **Where:** `gui/scan_viewer/main_window.py:262-278`.
- **What:** `_pending_fetch` is set while the job runs and neither
  `_on_cancel` nor `_on_failed` clears it, so `_on_job_finished` starts a new
  job for everything not yet downloaded. A server failure mid-download shows
  two error dialogs.
- **Verified:** run.
- **Fix:** clear `_pending_fetch` in `_on_cancel` and `_on_failed`.

### S4. Runs without usable data are re-requested on every checkbox change — priority 3
- **Where:** `gui/scan_viewer/main_window.py:207-226, 282-285`.
- **What:** a run for which `fetch_scan` returned None stays "missing", as do
  runs declined in the "Many downloads" dialog; any later click starts a job
  for all of them. Needless load on the beamline server.
- **Verified:** run.
- **Fix:** keep a set of uids already attempted, cleared on manual Refresh.

### S5. `list_columns` asks for `page[limit]=500` — priority 3, unverified
- **Where:** `matilda/tiled_client.py:450-451`.
- **What:** the fixture was recorded with 300 and the module caps searches at
  `MAX_PAGE = 250`. If the server rejects 500, the fallback used when a
  configured `x_field` / `y_field` is missing never works. The test uses a
  fake session that ignores the parameter.
- **Verified:** not verified; needs one request against the server.

### S6. Smaller items — priority 3
- Paginated search can return the same run twice if a run starts between two
  page requests (`tiled_client.py:399-406`). Read.
- One non-finite point gives a false "bad" verdict: `peak_metrics` gets the
  raw arrays (`scan_analysis.py:395`). A missing or NaN stored `success`
  becomes True (`:393`). Run.
- A session file containing `null` or `[]` stops the viewer from starting
  (`main_window.py:355-370`). Read.
- The CSV export's first comment line contains a comma, so plain
  `pandas.read_csv` fails without `comment="#"`; the docs say it loads
  directly (`scan_data.py:515, 551`). Read.

---

## Needs a check at the beamline

| Item | Question |
|---|---|
| P4 | Does Bluesky reset the guard slits at scan start, or does the editor have to? |
| S5 | Does the Tiled server accept `page[limit]=500` on the data endpoint? |
| M7 | How do alarm severities look on the real PVs used by the instrument checks? |
| D11 | Is `DISPLAY` present in the systemd user environment on `usaxscontrol`? |

## Questions for you, not findings

- **`fixOversubtractedData`** (`convertSWAXS.py:275-282`) lifts the whole
  calibrated SAXS/WAXS curve by 1.1×|min| when any bin is negative and records
  nothing in provenance. It looks intentional, but one negative outlier bin
  shifts an absolute-scale curve without trace. Worth a sasnote key at least.
- **Blank matching across sibling folders** (`findProperBlankScan`) relies on
  scan numbers never restarting within one user folder.
- **R1 and Igor.** Fixing the 10⁶ factor changes the Abel smoothing width and
  therefore desmeared I(Q) for scaler step scans. It should be validated
  against Igor on a known sample before release.

## Checked and found sound

- Calibration algebra (K factor, Omega factor, slit length, MSAXS correction,
  mu and per-gram modes), Qmin index bookkeeping, blank cache versioning and
  the counting-chain check.
- FX4 support: sliver merge, range indexing, current sigma, chain detection.
- Abel and GP desmearing cores; Lake iteration does not mutate its inputs.
- SWAXS: unsigned detector data promoted before subtraction, integrator cache
  key covers geometry and wavelength, fixtures reduce without zero or NaN
  bins.
- Daemon loop isolation: no reachable exception kills `main()`. Tracker and
  retry arithmetic are correct. Tiled time windows use epoch seconds.
- All h5py opens use `with`. Raw groups are protected by
  `_nxcansas_entry_name`.
- MCP: originals unchanged after 14 copy-mode runs (MD5), tags restricted,
  symlinks resolved, output folders checked against roots. Nothing written to
  stdout. Tool schemas match signatures.
- Provenance keys are written to both entries and none was renamed.
- Instrument checks: no write path exists, pyepics import is lazy, thresholds
  and override merge are correct.
- GUI parameter wiring: every key from the four tabs maps onto a real
  converter keyword with matching units; overrides are `None` when unticked.
- Sample-plate templates and the command-file column order match Igor.
- Tiled client throttle, error mapping and pagination termination; peak
  statistics on degenerate input; Qt shim exports.
- Packaging: all six entry points resolve; the PySide6 `<6.8` pin agrees
  between `pyproject.toml` and `environment.yml`.

## Not assessed

- Numerical agreement with Igor Irena (no Igor reference output was used).
- Anything against the live Tiled server or live EPICS.
- Windows file locking between GUI thread and worker; behaviour under PyQt6.
- The hard-coded mask columns and year split in `_build_mask`, and the
  Nika → Fit2D tilt convention in `supportNikaFunctions.py`.
- What pynika and pyirena do internally on partial failure.

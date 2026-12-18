# USAXS Instrument Status Guide

> Moved from aievaluator (`instructions/`) on 2026-12-18 when its checks were
> ported into `matilda.instrument`. Reference material: PV names and values
> may change after recommissioning; the checks themselves read their PVs and
> limits from `matilda/instrument/usaxs_12ide.json`, not from this file.

## Overview
This document captures knowledge about the USAXS instrument status for AI evaluation.
It will be updated as instrument-specific details are provided.

## Instrument States

### Operational States
- **Ready**: Instrument aligned, beam on, ready for measurements
- **Measuring**: Scan in progress
- **Idle**: Between measurements, beam on
- **Setup**: Changing samples, adjusting optics
- **Down**: Not operational (hardware issue, beam off, maintenance)

## Key Status Indicators

### Beam Status
- Beam current (storage ring): should be > 0 mA for beam on
- Beam shutter status: open/closed
- Monochromator energy: verify correct energy for experiment

### Motor Status
- Check motors are not at limits
- Verify positions are within expected ranges
- Check for motor faults or disabled states

### Detector Status
- Check detector is responsive
- Verify count rates are reasonable (not saturated, not too low)
- Check detector temperature if applicable

### Sample Environment
- Temperature controllers (if in use)
- Flow systems
- Any special sample environment equipment

## Common Problems and Indicators

### No beam
- Storage ring current = 0
- Shutter closed unexpectedly
- Monochromator off

### Instrument not aligned
- Crystal rocking curves not optimized
- Intensity lower than expected
- Recent tune scans show no clear peak, very broad FWHM, or peak at scan edge
  → check `matilda-instrument tunes --hours 1` (or the scan viewer, `matilda-scans`)

## Tune Scans

The USAXS instrument re-aligns itself every 5–10 minutes by running short
Bluesky scans that fit a peak in a single motor. These scans are stored in the
Tiled catalog `usaxs_MongoDB` and can be inspected with `matilda-instrument tunes`
or the scan viewer (`matilda-scans`).

### Automated tunes (run every cycle)
- **`tune_mr`** — monochromator R rocking curve (mono crystal alignment)
- **`tune_ar`** — analyzer R rocking curve (analyzer crystal alignment)
- **`tune_a2rp`** — second-analyzer R piezo tune (fine analyzer alignment)

### Manual tunes (run on demand)
- **`tune_dx`** — sample/detector X
- **`tune_dy`** — sample/detector Y
- **`find_ar`** — coarse analyzer R search (used when `tune_ar` cannot find a peak)

### Reading the `matilda-instrument tunes` output
Each scan (one row, or one object with `--json`) has:

| field | meaning |
|---|---|
| `exit_status` | `success` if Bluesky finished the plan; any other value is `bad`. |
| `center` | the instrument's centroid (apstools `lineup2`: sum(x·y)/sum(y)), the value the tune moves to. |
| `fwhm` | full width at half-max, in motor units. |
| `snr` | (peak − edge median) / edge spread, using the outer 20% of points. |
| `max_y` | peak height. |
| `verdict` | `good`, `bad`, or `unknown` (no usable data). |
| `verdict_reason` | non-empty when `verdict != good`; which threshold failed. |
| `source` | `computed` here, or `stored` when the run carries its own `signal_stats` (apstools >= 1.7.10). |

### What "bad" means operationally
- `exit_status != success` → scan aborted or crashed; check Bluesky / IOC.
- `snr < 5` → no peak above noise; beam may be lost or motor at wrong position.
- `fwhm > 0.5 × scan_range` → no clear peak shape; likely flat or noisy data.
- Peak within 5% of scan edge → motor was tuning over the wrong window; the
  tune range or `initial_position` needs to be re-centered.

### Typical good values *(to be filled in from experience)*
- `tune_ar` FWHM: ~_TBD_ µrad
- `tune_mr` FWHM: ~_TBD_ µrad
- `tune_a2rp` FWHM: ~_TBD_ piezo units
- `tune_dx` / `tune_dy` FWHM: depends on slit/beam size


### Detector issues
- Count rates at limits (0 or max)
- Detector timeout errors

## Notes
- Populate with specific PV names and threshold values
- Add typical good values for each parameter
- Document known failure modes

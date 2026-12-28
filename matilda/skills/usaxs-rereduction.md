<!-- DRAFT 2026-12-18, written from Matilda's docs and code; to be reviewed by JIL.
     Review checklist: plans/mcp_server.md §16 (L6). -->

# Re-reducing USAXS / SAXS / WAXS data — what changes what

Use with Matilda's MCP tools (`matilda_inspect_file`, `matilda_find_blanks`,
`matilda_describe_parameters`, `matilda_reduce`, `matilda_compare_reductions`)
and the `matilda-usage` skill for how to work with the user.

## Two kinds of request

- **Routine** (most of them): the user knows what they want — another
  desmearing method, a corrected thickness, a transmission or Qmin override,
  a different blank. Map it to parameters, confirm, reduce, compare. Do not
  second-guess a clear request; do report objective problems (an
  incompatible blank, too few points, a warning in the result).
- **Diagnosis**: the user says a curve "looks wrong". Inspect the file's
  provenance first, work out the likely cause from the table below, explain
  it, and propose one change at a time.

## Routine requests → parameters

| The user says | Parameter(s) |
|---|---|
| "The sample is 1.2 mm thick" | `thickness` (mm); per sample in `per_file_parameters` |
| "The transmission measurement is bad, use 0.85" | `transmission_override` (0–1) |
| "Thickness is unknown / it is a powder" | `use_mu` + `mu` (1/cm; thickness = −ln T / μ), and for powders `per_gram` + `density` (g/cm³) → intensity in cm²/g |
| "Use Lake desmearing" / "compare with the old Irena results" | `desmear_method: "lake"` |
| "The desmeared curve is too noisy" | `desmear_method: "abel"` with `abel_auto_smooth: false` and a larger `abel_smooth_w`, or `desmear_method: "gp"` |
| "Cut the low-Q data below 2e-4" | `qmin_override` (Å⁻¹) |
| "Keep more (or less) low-Q data" | `minQMinFindRatio` (default 1.05; lower keeps more points, which may then be dominated by the blank) |
| "More / fewer points" | `npts` (fly scans, SAXS) |
| "Use blank X" | `blank_path`, after `matilda_find_blanks` shows it is compatible |
| "How much dose did the sample get? It is ZrO2" | `sample_formula` (and `sample_density`, bulk g/cm³, used when T > 0.98). Changes only the dose provenance, not I(Q). Without a formula the dose assumes water, says so, and is flagged a lower bound when the sample absorbs much more than water |

`matilda_describe_parameters(technique)` lists every parameter with its
default and allowed values; anything not given keeps its default.

## What each setting does to the data

- **Thickness.** Absolute intensity is divided by the thickness: a 2×
  thicker value halves I(Q) at every Q; the shape does not change. The raw
  file keeps the measured value; the override is recorded in the reduced
  entry.
- **Transmission** — differs between techniques:
  - *USAXS*: the blank is subtracted using the **peak-to-peak**
    transmission (ratio of the sample's and the blank's rocking-curve
    peaks, `PeakToPeakTransmission`). The **diode** transmission — the one
    `transmission_override` replaces — enters as
    `MSAXSCorrection = T_diode / T_peak-to-peak`, which divides the final
    intensity. So in USAXS an override changes the absolute scale (and the
    thickness in μ mode), not the subtraction.
  - *SAXS/WAXS*: the sample image is divided by the diode transmission
    before the blank is subtracted. A transmission error there turns into
    over- or under-subtraction, mostly at high Q where sample and blank are
    similar.
- **μ mode.** Thickness comes from −ln(T)/μ, so the transmission now also
  sets the thickness. It needs 0 < T < 1; otherwise Matilda falls back to
  the file's thickness and warns.
- **Qmin.** Below the automatic Qmin the sample hardly differs from the
  blank (the direct-beam rocking curve dominates). The automatic choice uses
  `minQMinFindRatio`; `qmin_override` cuts at a fixed Q — an emergency
  measure to salvage data when the low-Q subtraction went wrong.
- **Desmearing (USAXS only).** The measured curve is slit-smeared (SMR); the
  desmeared curve is derived from it.
  - `abel` (default): analytical truncated-Abel inversion with an automatic
    smoothing width chosen against the data's errors. If the width lands
    near its floor (`abel_smooth_w` ≈ 0.002 in the provenance) the automatic
    choice failed and the result is as noisy as Lake.
  - `lake`: Matilda's and Irena's historical iterative method. Good on
    strong data; amplifies noise and makes spikes or negative values on
    weak or over-subtracted data.
  - `lake_smooth`, `gp` (Gaussian process; stays smooth and positive on weak
    data, `gp_kernel` `matern32` is the safe choice, `rbf` erases real
    peaks), `gp_lake_mean`.
  - High-Q extrapolation: `extrap_method` and `extrap_qstart` (default
    0.15 Å⁻¹) set how the curve is continued beyond the data; if the
    desmeared high-Q end bends or oscillates, move `extrap_qstart` into a
    region that really follows the chosen form.
  - Features as narrow as the slit length (sharp form-factor minima, narrow
    peaks) cannot be desmeared reliably by any method. Fit the slit-smeared
    data instead: pyIrena's `pyirena_ctrl_open_dataset(file,
    use_slit_smeared=True)`.
- **SAXS / WAXS**: no desmearing; thickness, transmission, μ mode, per gram
  and `npts` work as above.

## Diagnosis: symptom → likely cause → check → change

| Symptom | Likely cause | Check (in the provenance) | Change |
|---|---|---|---|
| High Q drops, goes negative, or is cut short (over-subtraction) | Blank too strong for this sample (wrong blank, different cell or window); SAXS/WAXS: transmission too low | `blank_file`; SAXS/WAXS `transmission_used` vs `transmission_measured`; `matilda_find_blanks` | Another blank; SAXS/WAXS `transmission_override` only if the measurement was bad |
| High Q flattens into a background too high | Blank too weak; SAXS/WAXS: transmission too high | as above | as above |
| Whole curve higher or lower by a constant factor | Thickness wrong; μ or per-gram mode used unintentionally; USAXS: diode transmission wrong | `thickness_used` vs `thickness_file`, `mu_mode`, `per_gram`; USAXS `transmission_used`, `MSAXSCorrection` | `thickness`, switch the mode, or USAXS `transmission_override` |
| Low-Q upturn, step or spike near the first points | Blank's rocking curve not fully subtracted; Qmin too low | `qmin_used`, `calculated_qmin` | `qmin_override` higher, or `minQMinFindRatio` higher |
| Desmeared curve noisy or spiky where SMR looks fine | Lake on weak data; Abel width failed | `desmear_method`, `abel_smooth_w`, `abel_chi2` | `abel` with a larger width, or `gp` |
| Desmeared high-Q end bends or oscillates | Extrapolation region | `desmear_extrap_method`, `desmear_extrap_qstart` | `extrap_qstart`, `extrap_method` |
| Reduction refused: counting chain or technique | Blank from the other counting chain (FX4 vs scaler) or the other USAXS kind (fly vs step scan) | `matilda_find_blanks` problems | A blank of the same kind and chain |

Problems re-reduction cannot fix — say so instead of trying parameters:
the sample moved or the beam was lost during the scan, saturation, strong
multiple scattering in a thick sample (USAXS: multiple scattering
broadens the rocking curve, so the peak-to-peak transmission falls below
the diode transmission and `MSAXSCorrection` moves away from 1; ask the
user or staff), a sample that simply scatters too weakly.

## Blanks: what is settled and what is not

Settled — `matilda_find_blanks` reports these as problems or warnings:
same technique (fly and step scans do not mix), same counting chain, same
X-ray energy, for SAXS/WAXS the same detector distance.

Not settled: which of several valid blanks is the right one (before or
after the sample, how far apart in time, same cell or window). Give the user
the facts — `minutes_from_sample`, `daemon_choice`, `used_now` — and let
them choose. Two naming mistakes users make:

- A blank without "blank" in its name is never found automatically. It can
  still be used with an explicit `blank_path`.
- A *sample* with "blank" in its name is treated as a blank and is never
  calibrated. Re-reduction cannot change that; tell the user (the file needs
  renaming by staff).

## When not to re-reduce

- There is no concrete reason, or the curve is fine.
- The problem is in the measurement (see above).
- To make a curve "look nicer" without the user knowing what was changed
  and why.

## Report every re-reduction

What was changed, why (the note), the effect (`matilda_compare_reductions`:
overall ratio and where in Q it changed), any warnings, and where the copy
is (`<folder>_rereduced/`).

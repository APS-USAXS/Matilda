# USAXS Scattering Simulator — User Guide

> Other guides: [matilda-gui.md](matilda-gui.md) |
> [configuration.md](configuration.md) | [installation.md](installation.md)

## Overview

The scattering simulator (`matilda-simulate`) answers a question you have
before beamtime: *what will my sample look like on the instrument?* You give
it two things:

- **a blank**, which describes the instrument: X-ray energy, geometry, slit
  length, flux and calibration;
- **a model of your sample's scattering on absolute scale** (cm⁻¹): a pyIrena
  Modeling or Unified fit result, or an earlier measurement of a similar sample.

For a given thickness and transmission, it shows the predicted sample curve
next to the measured blank on the usual log-log plot. It also tells you:

- over what Q range the sample will rise above the blank;
- where the reduction will start (Qmin);
- the transmission and optimum thickness, from the composition;
- whether multiple scattering is likely.

It works for USAXS (fly and step scans, Si 220 and Si 440), SAXS and WAXS.
The blank decides which; you don't choose a technique.

It replaces the Igor tool *Calculate scattering from model*
(`IN3M_CalculateDataFromModel`). It also corrects it. The Igor formula divided
the scattering by the transmission and divided the flat background by it too,
so its predictions were wrong whenever T < 1.

![Scattering simulator: USAXS blank (black) and the predicted sample (red), model on the right axis](figures/scattering-simulator.png)

---

## Launching

```bash
conda activate matilda
matilda-simulate          # or the "USAXS scattering simulator" button in matilda-gui
```

The simulator only reads files. It never writes into a blank or a model file.

---

## Step by step

### 1. Instrument (blank)

- **Reference blank**: blanks shipped with Matilda for the current
  instrument setups (for example USAXS at 21 keV with Si 220). Use these to
  plan when you have no blank files of your own. The list shows when each one
  was measured.
- **Blank file**: any raw blank scan, either a USAXS fly or step scan
  (`.h5`) or a SAXS or WAXS frame (`.hdf`). Use this for other energies, other
  detector distances, or a blank staff sent you.

The line under the selector shows what the blank brings: technique, energy,
USAXS slit length, scan or exposure time, and when it was measured. For USAXS
you can override the slit length; normally leave it alone. The blank computes
it the same way the reduction does.

### 2. Model (absolute scale)

Open a file and choose the curve:

| File | Curves offered |
|---|---|
| pyIrena results (Modeling, Unified fit, Size distribution, SAXS morphology, Fractals, Carbon fit) | the model; for a slit-smeared fit, also the pinhole (`_ideal`) model |
| Matilda reduced file | the desmeared I(Q) and the slit-smeared (SMR) I(Q) |
| any NXcanSAS file | every `SASdata` I(Q) |
| ASCII, 2 or 3 columns (Q, I, σ) | the one curve; choose the Q unit (1/Å or 1/nm) |

The tool picks a **pinhole** curve when there is one and smears it with
the blank's slit length. A slit-smeared curve is used for USAXS only when its
slit length matches the blank's (within 2 %), and never for SAXS/WAXS.

The intensity must be on **absolute scale**: cm⁻¹, or cm²/g together with
the sample density. A curve in arbitrary units is refused. An ASCII file
records no units, so it is taken as cm⁻¹ and the summary reminds you.

When the model is a Matilda reduced measurement, its thickness and
transmission are filled in for you.

> **Getting a model.** Build the model of your system in pyIrena
> (Modeling, or Unified fit to similar data) and save it. Calculate it over a
> **wide Q range**, down to ~1e-5 1/Å for USAXS. The multiple-scattering
> estimate and the low-Q prediction only cover the Q range the model has.
> The simulator has no built-in models on purpose: you should think about what
> your sample is.

### 3. Sample

- **Thickness** in mm.
- **Transmission**, either entered, or **from composition**: a formula
  (`SiO2`, `C8H8`, `H2O`) or a material name (`kapton`), plus the
  **density in the beam**. For a powder that is the packing density, not the
  crystal density. T = exp(−μ·d) is computed at the blank's energy. The
  summary then also gives μ and the optimum thickness 1/μ, where the scattered
  signal (∝ d·e^(−μd)) is largest. The formula and density are used in
  both modes: with an entered T they still give μ, the optimum thickness and
  the dose.
- **Blank in a container or solvent** (for example water in an NMR tube): the
  reduction measures your sample *relative to the blank*. Then T means the
  sample's transmission divided by the blank's, which is close to 1 for a
  dilute sample in the blank's solvent. The model is the scattering above the
  solvent. Enter T directly; "from composition" gives the absolute T of the
  whole sample and is wrong here. The notes of the water reference blanks say
  this.
- **Exposure** (optional): the sample's exposure (SAXS/WAXS) or scan time
  (USAXS). It changes the predicted uncertainties and the dose.
- **Flat background** (optional): the flat instrument background E, in the
  blank's intensity units. The sample does not attenuate it (see
  [How it works](#how-it-works)). Empty takes it from the blank: for USAXS the
  mean of its last 6 points, for SAXS/WAXS 0. Enter 0 to switch it off. Enter
  0 also when the model is an earlier reduced measurement of an absorbing
  sample, because that measurement already contains it.

### 4. View

- **As measured** (default): the blank and the predicted sample in instrument
  units, as the instrument records them. For USAXS that is the R curve: a
  thicker or more absorbing sample lowers the rocking-curve peak to
  T × the blank's. The model is on the right axis in cm⁻¹. The prediction is
  dashed where it depends on extending the model beyond its Q range, for
  smearing.
- **Reduced**: the I(Q) the reduction will produce, ± the predicted σ.
  For USAXS it is slit smeared (SMR) and starts at the predicted reduction Qmin.
  The Q range where the signal exceeds 2σ is shaded.
- **Combined USAXS + SAXS + WAXS (Q coverage)**: the same sample on the
  blank's *companions*, the same blank on the other instruments. For a
  reference blank those are the reference blanks with the same name
  (`usaxs_21keV_air` → `saxs_21keV_air`, `waxs_21keV_air`). For a blank file
  they are the same file name in the sibling `_usaxs` / `_saxs` / `_waxs`
  folders; another scan number is not guessed.
  - The plot draws the model, thick in each instrument's colour where that
    instrument will see the sample, on a tint of its Q range.
  - The summary lists each instrument's range and dose.
  - It shows at a glance whether USAXS and SAXS overlap enough to merge.
  - Exposure applies only to the selected instrument; the others use their
    own blank's.
- **Error bars**: show the predicted uncertainties.

![Combined view: where USAXS (red) and SAXS (green) see the sample; WAXS sees nothing](figures/simulator-combined.png)

**Export CSV…** writes both views with a header (blank, model, thickness,
T). **Save image…** saves the plot.

**pyIrena template…** writes a pyIrena *model-data* file: a Q grid with a
placeholder I = 1, pyIrena's own "model input" format. Its Q range covers
the blank (in the combined view, all instruments). For USAXS it starts at
half the rocking-curve width, low enough for the multiple-scattering
estimate, and it ends far enough above Qmax for the slit smearing. Open it in
pyIrena Modeling, calculate your model, save, and load the same file here as
the model. The placeholder curve is never offered as a model. Right-clicking the plot also offers a
JPEG export.

---

## Reading the summary

| Line | Meaning |
|---|---|
| **Sample** | Thickness and transmission used; from composition also μ and the optimum thickness 1/μ. |
| **Multiple scattering** | Probability that a photon scatters once in the sample, P = 1 − exp(−Σ·d), with Σ = (λ²/2π)·∫ I(q)·q dq. It is red above 10 %, and the thickness for 10 % is given. Above 10 % the USAXS data need the multiple-scattering (MSAXS) correction and become unreliable; use a thinner sample. See the limits below. |
| **Dose** | Radiation dose of this measurement, by the method the reduction uses ([radiation-dose.md](radiation-dose.md)). The flux comes from the blank's I0 ion chamber, the beam size and exposure from its scan. The composition is yours: water when empty, marked "water assumed". Older blanks without the ion-chamber current give the dose per 10¹² ph/mm² instead. With T near 1 (e.g. relative to a water blank) and formula + density, the dose uses the T that the composition gives. |
| **Flat background** | E and where it comes from, the flat excess it leaves in the reduced data (1/cm), and the Q above which that excess exceeds the model. Shown for USAXS, or when you entered E. |
| **Q range** | USAXS: the Qmin the reduction will find, by the same rule the reduction uses. Then the Q range where the predicted signal exceeds 2σ of the subtraction. |
| **Sample / blank** | Median ratio (sample / T) / blank per Q decade. Values near 1 mean the sample cannot be told from the blank there. |
| **Warnings** | The model doesn't cover the blank's Q range; the model is extrapolated; the entered T disagrees with the composition; and so on. |

---

## How it works

The forward model is the inverse of Matilda's reduction, plus the flat
instrument background:

    S(Q) = T · [ B(Q) + K · d · Ĩ(Q) ] + (1 − T) · E

| | USAXS | SAXS / WAXS |
|---|---|---|
| S, B | sample and blank R curves | sample and blank raw 1-D integrations (at the blank's monitor) |
| K | blank peak × (diode size / SDD) × FWHM [rad] | I0_blank × (pixel² / SDD²) / I_scaling |
| Ĩ | the model slit-smeared with dQl = ½·(4π/λ)·sin(diode / 2·SDD) | the model as is |

d is in cm and T is the sample transmission.

E is the flat instrument background. It is the part of the blank that does
not come from X-rays through the sample: the USAXS photodiode's electronic
background left after the dark-current subtraction. The sample does not
attenuate it, so it stays at T = 0. Multiplying the blank by T scales it down
by T, and the (1 − T)·E term puts it back. For a highly absorbing sample this
floor dominates at high Q.

The reduction does not remove E. It leaves a flat excess
E·(1 − T)/(T·K·d) in the reduced I(Q), which the predicted reduced curve
shows. The summary gives its size and the Q above which it exceeds the
sample's scattering. The default E (mean of the blank's last 6 points) is an
upper bound, because those points also hold some X-ray background that the
sample does attenuate.

Everything instrument-specific
(λ, FWHM, peak height, Q grid, slit length) comes from the blank. That is why
fly and step scans, Si 220 and Si 440, and SAXS and WAXS all work with no
switch.

Outside the model's Q range: below its Qmin the model is taken as zero, so
the prediction there is a lower bound. Above its Qmax, a power law extends it
only as far as the smearing needs; nothing is predicted beyond that.

The uncertainty is an estimate. The variance is taken proportional to the
signal and to 1/exposure, scaled from the blank's own uncertainty. It is not a
detector noise model.

### How well it predicts

Take a reduced TestData sample, use it as the model with its own thickness
and transmission, and the simulator reproduces the raw curve that was
actually measured:

![Measured vs predicted raw curves, USAXS fly scan and SAXS](figures/simulator-closure.png)

- **USAXS:** desmeared, then re-smeared here. Measured / predicted is
  1.000–1.004 (median per Q decade), and the predicted Qmin falls within one
  point of the reduction's.
- **SAXS and WAXS:** no smearing involved, so the agreement is exact.

Fed back through the USAXS reduction, a prediction returns the model to 1e-6.
This holds for both Si 220 and Si 440. Details:
[`plans/scattering_simulator.md`](../plans/scattering_simulator.md) §11.

---

## For AI agents (MCP)

The same predictions are available to agents through Matilda's MCP server:
`matilda_list_reference_blanks()` and `matilda_simulate(blank, model_path,
thickness_mm, ...)`. Both are read-only. The `experiment-planning` skill
tells the agent how to use them, and never to invent a model or a
composition. See [mcp.md](mcp.md).

---

## Limits

- **Multiple scattering is a lower bound, not yet validated on data.** It
  only integrates over the model's Q range. When the model still rises steeply
  at its lowest Q (slope steeper than −2), most of the scattering lies below
  that range and the real value can be much larger. The summary says so.
  Extend the model to lower Q.
- The prediction itself does not include multiple scattering (no broadening
  of the USAXS peak). Trust it only when P is small.
- The energy is the blank's. To plan at another energy, load a blank
  measured at that energy.
- The sample is assumed homogeneous and fully in the beam.
- The prediction is only as good as the blank: a blank from an older
  instrument state predicts that state.

---

## Reference blanks (staff)

Reference blanks are small JSON files in `matilda/simulate/reference_blanks/`,
shipped with Matilda. Shipped now, all from the 2026-12 setup at 21 keV:
USAXS, SAXS and WAXS each with an **air** blank (`*_21keV_air`) and a
**water-in-NMR-tube** blank (`*_21keV_water_NMR_tube`). Replace them whenever instrument performance changes:

```bash
python scripts/make_reference_blank.py /path/to/HeaterBlank_0060.h5 \
    --id usaxs_21keV_Si220 --notes "USAXS fly scan, 21 keV, Si 220, 2026-12 setup"
```

The script keeps the USAXS rocking-curve region whole and thins the rest to
about 600 points (30–45 kB). It records the source file and the measurement
date, which users see in the list.

To add or override blanks without a Matilda release, put JSON files in a
folder and name it in `~/.matilda/config.json`:

```json
{ "reference_blanks_dir": "/APSshare/usaxs/reference_blanks" }
```

A file there wins over a shipped one with the same name.

<!-- DRAFT 2026-12-29, written from plans/scattering_simulator.md and the simulator code;
     to be reviewed by JIL. -->

# Planning a USAXS / SAXS / WAXS measurement — will my sample work?

Use with Matilda's planning tools, `matilda_list_reference_blanks` and
`matilda_simulate`, both read-only. They answer questions before a sample is
measured: *Will USAXS see it? From what Q? Is 1 mm too thick? What
transmission?* The same thing is the `matilda-simulate` GUI (the "USAXS
scattering simulator" button in `matilda-gui`); point users there when they
want to explore by hand.

## What the tool needs, and what you must not invent

1. **A model of the sample's scattering on absolute scale** (cm⁻¹). It comes
   from the user's own work, typically a pyIrena **Modeling** or **Unified
   fit** result file, or a reduced measurement of a similar sample. **Never
   invent a model**, and never build one from a textbook guess of the
   system. If the user has none, say that the prediction needs one, that
   pyIrena Modeling makes it, and stop. The point is that the user thinks
   about their scattering system. A model in arbitrary units is refused
   (`MODEL_UNUSABLE`).
2. **A blank**, which is the instrument. `matilda_list_reference_blanks()`
   lists the ones shipped for the current setups (technique, energy, date
   measured). A raw blank scan file works too, for another energy, detector
   distance or an older setup. Mention the blank's `date`: a reference blank
   stands for the instrument as it was then.
3. **Thickness**, and the **transmission**: either the user's number, or
   their sample's **formula and density in the beam** (for a powder the
   packing density, not the crystal's). Ask; do not guess a composition. A
   reduced measurement used as the model brings its own T, scaled to the
   new thickness, and the result's `notes` say so.
   **Container or solvent blanks** (e.g. `*_water_NMR_tube`): T is relative
   to the blank, close to 1 for a dilute sample in the blank's solvent, and
   the model is the scattering above the solvent. Pass `transmission`, not
   a formula, which would give the absolute T of the whole sample. Read the
   blank's `notes`.

## Workflow

```
matilda_list_reference_blanks()                     # pick by technique and energy
matilda_simulate(blank="<id or blank file>", model_path="<model file>",
                 thickness_mm=1.0, formula="SiO2", density=0.6)
```

- One call per instrument: run it with a USAXS blank and with a SAXS blank
  to see which technique covers which Q range. USAXS reaches roughly
  1e-4–0.3 Å⁻¹ and SAXS roughly 0.01–1; the result's `blank.q_range` gives
  the exact range.
- If the file holds several curves, the result's `available_curves` lists
  them. The default is a pinhole model, which Matilda slit-smears itself for
  USAXS. Choose another with `model_curve`. A slit-smeared curve is only
  usable with a USAXS blank of the same slit length.
- To compare thicknesses, call again with another `thickness_mm`. With a
  formula, T follows automatically.
- `companions=true` gives the same sample on the other instruments in one
  call, each with its `q_range`, `ratio_by_decade` and `dose`. Use it for
  "which technique covers what". Point out gaps: if USAXS's `signal_end_q`
  is below SAXS's `signal_start_q`, there is no overlap to merge the two on.

## Reading the result

| Field | Tell the user |
|---|---|
| `q_range.signal_start_q` / `signal_end_q` | The Q range where the sample stands above the blank by more than 2σ, i.e. the usable data. `null` means not distinguishable from the blank: thicker sample, more contrast, or longer exposure |
| `q_range.reduction_qmin` (USAXS) | Where the reduction will start, by the same rule it uses on real data |
| `flat_background` | Flat instrument background E (USAXS; the sample does not attenuate it). `reduced_excess_per_cm` is the flat level it adds to the reduced I(Q); above `crossover_q` it exceeds the sample's scattering. That matters for strongly absorbing samples: a thinner sample lowers it. Leave the `flat_background` argument unset unless the user gives a value, or set it to 0 when the model is a reduced measurement of an absorbing sample, because that already contains it |
| `ratio_by_decade` | (sample / T) / blank per Q decade. Near 1 means only blank there; ≫ 1 means strong signal |
| `sample.transmission`, `mu_per_cm`, `optimum_thickness_mm` | T used; with a formula also μ and 1/μ, the thickness of maximum signal. Far thinner than 1/μ is weak but clean; much thicker loses signal to absorption |
| `multiple_scattering` | `scattering_probability` over the model's Q range. Above 10 % (`exceeds_limit`), suggest `thickness_for_limit_mm` or less: USAXS data then need the MSAXS correction and get unreliable. If `dominated_by_low_q` is true, the number is a **lower bound** and the real one may be much larger; say so, and suggest extending the model to lower Q |
| `dose` | Radiation dose of this measurement (`text`, `dose_Gy`, `dose_reported_as`). Water is assumed without a formula; say so. Add the instruments up for a USAXS + SAXS + WAXS sequence |
| `curves` | Decimated curves for a plot: `as_measured` (blank and predicted sample in instrument units) and `reduced` (predicted I(Q) ± σ in cm⁻¹) |
| `warnings`, `notes` | Quote them: model not covering the blank's Q range, extrapolation, T disagreeing with the composition, tabulated density used |

Report the numbers with their limits. The uncertainty is an estimate,
and the prediction assumes a homogeneous sample with no multiple scattering.
The low-Q part below the model's Qmin is a lower bound (the model is taken
as zero there).

## Example

> *User:* Here is my Unified fit of the silica dispersion (`silica_uf.h5`).
> Will USAXS work in a 2 mm capillary? It is ~5 vol % SiO2 in water.

1. Ask for the density in the beam if the user gave none. For 5 vol % silica
   in water it is about 1.06 g/cm³, but let the user confirm. The formula
   of the mixture is the user's call too (water dominates; `H2O` is a fair
   first answer, said as an assumption).
2. `matilda_list_reference_blanks()` → a USAXS blank at the planned energy.
3. `matilda_simulate(blank=..., model_path="silica_uf.h5", thickness_mm=2,
   formula="H2O", density=1.06)`.
4. Answer in a few lines. T and 1/μ below are what H2O at 1.06 g/cm³ gives at
   21 keV; the Q range and scattering probability are illustrative, so take
   them from the result: "T ≈ 0.86. Signal from 1.2e-4 to 0.05 Å⁻¹, so the
   particle peak region is well covered. Multiple scattering 3 % (lower
   bound: the model still rises at its lowest Q). 2 mm is fine; 1/μ is 13 mm,
   so absorption is not the limit." Offer to compare 1 mm.

## Conventions

Q in Å⁻¹, intensity in cm⁻¹, thickness in mm, density in g/cm³, energy in
keV. Use Irena/Matilda terms: blank, slit-smeared (SMR), desmeared, Qmin,
transmission.

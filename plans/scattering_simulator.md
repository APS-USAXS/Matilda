# USAXS scattering simulator: predict a measurement from a model (port of Igor `IN3M_CalculateDataFromModel`)

Status: **M1–M5 done 2026-12-29 on branch `feature/scattering-simulator`; results in
§11–15.** Flat instrument background term added 2026-12-30 (D10, §16). Open: P_s validation on a strongly multiply-scattering dataset; validation of the flat background term on a strongly absorbing sample (§16); pyIrena-side
markers for the two vendored modules; AIDA installing the skill; release (0.5.0). Waiting on JIL: the first reference blanks, and a strongly
multiply-scattering USAXS dataset to validate P_s (§11).

| Date | Change |
|---|---|
| 2026-12-29 | First draft. Igor tool read (`SAXS_IgorCode/User Procedures/Indra 2/IN3_CalcScattering.ipf` v1.2); Matilda USAXS and SAXS/WAXS calibration read; pyIrena surveyed for reusable modules. |
| 2026-12-30 | D10 (JIL): flat instrument background E, not attenuated by the sample, put back as (1 − T)·E. D1 amended: Igor's `flat/T` term was right in intent, wrong in form (§16). |
| 2026-12-29 | JIL decisions D1–D9. Igor formula rejected as wrong (D1). As-measured plot is the default (D2). New reference blanks come from JIL, and arbitrary blank files are supported (D4). No built-in quick models: models come from pyIrena Modeling / Unified fit on absolute scale (D6), so inline-array models were dropped from the MCP as well. Name: "USAXS scattering simulator" (D7). |
| 2026-12-29 | M2: GUI, launcher button, user guide with closure figure (§12). |
| 2026-12-29 | M5: dose, pyIrena template, combined USAXS + SAXS + WAXS view (§15). |
| 2026-12-29 | M4: six reference blanks from JIL (21 keV, air and water in NMR tube; USAXS, SAXS, WAXS), §14. |
| 2026-12-29 | M3: MCP tools `matilda_list_reference_blanks`, `matilda_simulate`, skill `experiment-planning` (§13). |
| 2026-12-29 | D4 distribution decided (JIL): reference blanks ship as JSON inside the package, as Igor did, plus any blank file the user picks. M1 implemented and validated (§11). P_s validation is still open: TestSet has no strongly multiply-scattering sample. |

**Goal.** A user (or an agent) has a model of their sample's scattering in absolute units (cm⁻¹),
or an earlier measurement of a similar sample. They want to know, before beamtime, what USAXS,
SAXS or WAXS will record for a given thickness and transmission (or composition and density). They
want to know whether it will be above the blank, over what Q range, whether multiple scattering
will be a problem, and what dose the sample will take. They load a **blank**, which carries the
instrument (energy, geometry, slit length, flux and calibration), and a **model**. The tool shows
the measured blank next to the predicted sample on the usual log-log plot.

**Principle.** The forward model is the **exact algebraic inverse of Matilda's own reduction**,
not a new calculation. If you feed the predicted sample curve back through `calibrateAndSubtractFlyscan` /
`calibrateAD2DData` with the same blank, you get back the (smeared) model. That inverse is the
validation criterion (§7). Everything instrument-specific comes from the blank, so the same code
covers fly scans and step scans, Si 220 and Si 440, and SAXS and WAXS.

---

## 1. What the Igor tool does (v1.2, 10/2025)

- Panel: pick a model or data curve (Indra `DSM`/`SMR` or any Irena model), pick an energy from a
  **built-in list of blanks** (`21keV`, `28keV`, `24keV_440`; USAXS `SMR` only, 272-point binned R
  curves stored as code). Enter T, thickness and slit length, with a "smear the model" checkbox.
- Math (`IN3M_CalculateScattering`):

      Ω = PDsize/SDD · FWHM_blank[rad]              PDsize = 5, SDD = 1000 hard-coded
      K = max(BlankR) · Ω · d[cm]
      I_s = interp(model onto blank Q); 0 below model Qmin, NaN above model Qmax
      I_s = slit-smear(I_s, slitLength)              IR1B_SmearData
      flat = mean(BlankR, last 6 points)
      R_calc = I_s · K / T + BlankR + flat / T

- Slit length is a per-energy constant (0.0266 / 0.0355 / 0.0305 Å⁻¹). The FWHM comes from a per-energy
  table. The plot shows the blank R, the predicted R (left axis) and the model in cm⁻¹ (right axis).
- SBUSAXS and the older energies were removed in v1.1.

Three things in it are wrong against Matilda's reduction and are **not** ported as written (D1):
the 1/T on the scattering term (more absorption predicts more scattering), the form of the `flat/T`
term, and the hard-coded PDsize/SDD. The flat term itself is needed (D10, §16): the blank's flat
electronic background is not attenuated by the sample, but the correct term is `(1 − T)·flat`
added to `T·BlankR`, not `flat/T` added to an unscaled `BlankR`.

## 2. The forward model (one equation for all techniques)

Both Matilda reductions have the form `I_abs = (S/T − B) / (K·d)` once the sample and blank are
at the same monitor. The forward model is therefore

    S(Q) = T · [ B(Q) + K · d · Ĩ(Q) ] + (1 − T) · E

E is the flat instrument background: the part of the blank that does not come from X-rays through
the sample, so the sample does not attenuate it (D10, §16). Without it (E = 0) this is the exact
inverse of the reduction. With it, the reduction of S returns Ĩ + E·(1 − T)/(T·K·d), and that is
what the simulator shows as the predicted reduced data.

| | USAXS (fly or step, Si 220 or 440) | SAXS / WAXS |
|---|---|---|
| S, B | sample and blank R curve (arb.), `BlankData["Intensity"]` | sample and blank 1-D raw integration (pyFAI, solid-angle corrected), `reduceADData(useRawData=True)` |
| K (per cm) | `BL_PeakMax · (UPDsize/SDD) · radians(FWHM_blank)` = `Kfactor / d_cm` in `calibrateAndSubtractFlyscan` | `I0_blank · (pixel²/SDD²) / I_scaling`, the inverse of `preFactor` in `calibrateAD2DData` |
| Ĩ | model **slit-smeared** with `slitLength = ½·(4π/λ)·sin(UPDsize/(2·SDD))` | model as is (pinhole) |
| T | sample transmission (`T_pp = T_meas`, i.e. no MSAXS) | sample transmission |
| sample monitor | same as blank | same as blank; exposure time t_s scales S by t_s/t_b (affects errors only, §4) |

Notes:
- The equation is linear in I, so integrating in 1-D instead of 2-D changes nothing for SAXS/WAXS
  (same mask, same solid-angle correction).
- USAXS Q runs through zero (rocking-curve peak). The model is evaluated at |Q| and shown only
  for Q > 0, as in Igor.
- Si 220 vs Si 440 and fly vs step differ only in the blank: λ, FWHM, peak height, Q grid and
  slit length all come from it. No geometry switch is needed.
- **Slit length always comes from the blank** (wavelength, `UPDsize`, `detector_distance`): it
  reproduces Igor's 0.0266 Å⁻¹ at 21 keV exactly. It can still be overridden in the GUI.

## 3. What the code reuses

| Need | Existing piece | Change |
|---|---|---|
| USAXS blank R curve, peak max, FWHM, λ | `getBlankFlyscan`, `getBlankStepscan` (supportFunctions / convertUSAXS) | **Split** each into a pure `compute…` function and the existing caching wrapper, so the simulator never writes into a blank file (§6). Numbers unchanged by construction |
| USAXS Qmin the reduction would find | inline block in `calibrateAndSubtractFlyscan` (IntRatio, QCorrection, FWHM index) | **Extract** `find_usaxs_qmin_index(...)` and call it from both places: the "predicted Qmin" is then exactly what the reduction will do |
| SAXS/WAXS blank 1-D, I0, I_scaling, pixel, SDD | `importADData` (read-only), `reduceADData`, `_correction_factor`; monitor/chain selection inline in `calibrateAD2DData` | **Extract** the monitor and transmission-diode selection into `_monitor_terms(raw)`, shared by both |
| Slit smearing | Matilda `desmearing.smearIntensityArray` (no extrapolation); pyIrena `core/smearing.py` `smear_curve(q, I, slit_length, extrapolation=...)` (numpy + scipy.sparse, Igor IR1B_SmearData port) | **Vendor pyIrena's `smearing.py`** byte-identical (add to `sync_dose_modules.py` `MODULES`, or a sibling sync script). One smearing implementation across the ecosystem, with the high-Q extrapolation smearing needs |
| Transmission from formula + density + thickness | `dose/radiation_dose_tables.py`: `resolve_material`, `partial_densities`, `mu_chantler` | none: `T = exp(−μ·d)` at the blank's energy |
| Dose of the planned measurement | `dose/sample_dose.py`: `read_raw_dose_inputs(h5, technique)` (flux from the I0 ion chamber, beam size, exposure), `compute_dose(...)` | none for file blanks. Reference blanks store the same `RawDoseInputs` fields |
| Model curves in files | `hdf5code.readMyNXcanSAS` / `scan_info.read_reduced_curve` (Matilda DSM and SMR), `hdf5code.readGenericNXcanSAS` | new `list_model_curves()` adds pyIrena result groups (§5) |
| Technique of the blank | `technique_detector.detect_technique` | none |
| Ratio per Q decade | `compare._ratio_by_decade` | reuse |
| Plot | `gui/data_reduction/sas_plot.py` (`make_sas_plot`, `plot_iq_data`, `plot_iq_model`, `draw_error_bars`, `set_robust_y_range`, JPEG export); dual axis as in `GraphPanel` | small `DualAxisSASPlot` helper in `sas_plot.py`; `GraphPanel` untouched |
| Buttons, Qt, launcher | `raised_buttons.set_role`, `gui/_qt.py`, `launcher.TOOLS` | one `TOOLS` entry |
| MCP plumbing | `mcp/_mcp_common.py` (error decorator, `PathPolicy`) | two new tools (§8) |

No new dependency: numpy, scipy, h5py, xraydb and pyqtgraph are already in use.

## 4. Diagnostics (improvements over Igor)

All of these are computed in the core and shown in a summary box in the GUI. The MCP returns them as fields.

1. **Transmission from composition.** Formula (or xraydb material name) plus density gives μ at the
   blank's energy, then T for the entered thickness. The box also shows **optimum thickness 1/μ** (the
   maximum of d·e^(−μd)) and T at that thickness. With no composition, the user enters T as in Igor.
2. **Multiple-scattering check.** The scattering probability is `P_s = 1 − exp(−Σ_s·d)`, with
   `Σ_s = (λ²/2π)·∫ I(q)·q dq` over the pinhole model (a lower bound, since it covers the model's
   Q range only). Warn above 10 % ("USAXS will need the MSAXS correction; reduction becomes
   unreliable"), and give the thickness at which P_s = 10 %. This is the commonest reason USAXS
   samples fail, and Igor does not check it.
3. **Predicted usable Q range.**
   - *Qmin*: from `find_usaxs_qmin` applied to the predicted ratio (B + K·d·Ĩ)/B, with the reduction's
     own `minQMinFindRatio`. For SAXS/WAXS, where the model starts.
   - *Signal end*: the last Q where (S/T − B) exceeds 2 σ of the difference (or a ratio
     threshold; D8).
   - The sample/blank ratio per Q decade (the `compare.py` table).
4. **Predicted uncertainties (estimate).** Assume the variance scales with the signal and with
   1/time: `σ_S² ≈ (S/B)·σ_B²·(t_b/t_s)`, then `σ_I = √(σ_S²/T² + σ_B²)/(K·d)`. This drives the
   "reduced" view (§6) and the signal-end criterion. Documented as an estimate, not a noise model.
5. **Dose.** The planned measurement's dose comes from the blank's flux (I0 ion chamber), beam area and
   exposure, using the sample's composition, density and thickness. It uses the same tiers and
   `dose_*` meaning as the reduction (`docs/radiation-dose.md`). "This USAXS + SAXS + WAXS
   sequence delivers ≈ X kGy" is useful for radiation-sensitive samples.
6. **Model coverage.** The plot shows where the model was extrapolated for smearing (dashed) and
   flags where the blank's Q range is not covered at all (e.g. WAXS with a USAXS-range model).

## 5. Inputs

**Blank** (`load_instrument_blank(source) -> InstrumentBlank`), one of:
- a raw USAXS blank file (fly or step): a current `entry/blankData` cache is read **read-only**,
  otherwise the blank is computed in memory;
- a raw SAXS or WAXS blank file: read-only import, 1-D integration and monitor terms;
- a **reference blank** (D4), for users who prepare at home without blank files and for agents:
  current instrument setups only, refreshed when performance changes;
- **any blank file the user picks** (D4). This is how you get other energies, other SDDs, or an
  older instrument state. It is the same loader as the raw-file cases above;
- *(optional)* a reduced USAXS sample file: `Blank_data` + `Kfactor`/`thickness` + `dQl` hold
  everything needed (`K = Kfactor/d_cm`). This is cheap to add; SAXS/WAXS reduced files lack I0_blank,
  so it does not work for them.

`InstrumentBlank` (core dataclass): technique, energy_keV, wavelength, Q, B, σ_B, K_per_cm,
slit_length (USAXS), exposure_s, `RawDoseInputs` fields (flux, beam size), chain, source
(file path or reference id), date. `from_dict()` defaults every field (house rule).

**Model** (`list_model_curves(path)` → choices; `load_model_curve(path, curve_id) -> ModelCurve`):
- Matilda reduced: desmeared entry (pinhole) and `_SMR` entry (smeared, `dQl`);
- generic NXcanSAS `sasdata` (a scalar `dQl` > 0 means smeared);
- pyIrena results, from a small table mirroring pyIrena `io/schema.py` `TOOL_REGISTRY`:
  `unified_fit_results/intensity_model`, `sizes_results/intensity_model[_ideal]`,
  `modeling_results/model_I[_ideal]` (+`model_q`), `simple_fit_results/I_model`,
  `saxs_morph_results/model_I`, `fractals_results/intensity/*`, `waxs_peakfit_results/I_fit`.
  A group with `data_is_slit_smeared` + `slit_length` holds a smeared main curve and a pinhole `*_ideal` curve;
- two- or three-column ASCII (Q, I[, σ]), with a Q-unit choice (D5).

There are **no built-in models** (D6). The user brings a model of their scattering system, typically
a pyIrena Modeling or Unified fit result on absolute scale. This is deliberate: it forces the user to
think about the system.

Default choice: a pinhole curve (smeared by us with the blank's slit length). A smeared curve is
used for USAXS only when its slit length matches the blank's within 2 %, and never for
SAXS/WAXS. Units: cm⁻¹ as is; cm²/g needs a density; anything else (arb.) is refused with a
"not on absolute scale" message. A Matilda-reduced model file **prefills thickness and T** from
its `sassample` / `sastransmission_spectrum`.

**Sample:** thickness [mm]; T entered, *or* formula + density giving T (§4.1); exposure time
(SAXS/WAXS, default = blank's; USAXS = blank's scan time).

## 6. Where the code goes

```
matilda/simulate/                 headless core: numpy/scipy/h5py, no Qt, no matplotlib
    __init__.py                   public API: simulate(), load_instrument_blank(), list/load_model_curve()
    instrument_blank.py           InstrumentBlank + loaders (raw USAXS, raw SAXS/WAXS, reference, reduced USAXS)
    model_curve.py                ModelCurve + readers (Matilda, generic NXcanSAS, pyIrena groups, ASCII)
    forward.py                    S = T·(B + K·d·Ĩ) + (1−T)·E, extrapolation, errors, Qmin/signal end, P_s → Prediction
    materials.py                  T, μ, optimum thickness at energy (thin wrapper over dose tables)
    smearing.py                   VENDORED from pyIrena core/smearing.py, never edit here
    reference_blanks/             reference-blank folder (D4): JSON extracts and/or raw blank files
matilda/gui/scattering_simulator/  thin GUI (matilda-simulate, window title "USAXS scattering simulator")
scripts/make_reference_blank.py   raw blank → reference JSON (staff, after each energy/geometry change)
```

**Read-only rule.** The simulator never writes into a blank or model file: the MCP is in
copy mode, files on a mounted share may be read-only, and users run it on copies. That is why
`getBlankFlyscan` / `getBlankStepscan` are split into compute + cache. This **touches the
production reduction path**. It is a pure extraction (same functions, same order), guarded by
`test_smoke_reduction.py` and a before/after comparison on `TestData/TestSet`. The
`find_usaxs_qmin` and `_monitor_terms` extractions are handled the same way. Bump nothing in
`REDUCTION_VERSION`: no numbers change.

**GUI** (`matilda-simulate`, launcher button and window title "USAXS scattering simulator"):

```
┌ Instrument (blank) ────────────┐ ┌───────────────────────────────────────────┐
│ ○ Reference [USAXS 21 keV  ▾]  │ │  log-log plot                              │
│ ○ File  [ ...HeaterBlank_0059 ][…]│ │  left:  blank (black, ±σ) + predicted      │
│ USAXS fly · 21.0 keV · SL 0.0266 │ │         sample (red)   — "as measured"     │
├ Model ─────────────────────────┤ │     or  predicted I(Q) ± σ, usable range  │
│ [ ...PU_25C_0061.h5 ][…]       │ │         shaded         — "reduced" view    │
│ curve [desmeared I(Q)       ▾] │ │  right: model, cm⁻¹ (dashed blue)         │
│ ☐ model is slit smeared (auto) │ │  dashed segments = extrapolated            │
├ Sample ────────────────────────┤ └───────────────────────────────────────────┘
│ thickness [1.00] mm            │ ┌ Summary ─────────────────────────────────┐
│ ○ T [0.85]  ○ formula [C8H8] ρ [1.05]│ │ T 0.93 (calc.), μ 0.74 cm⁻¹, 1/μ 13.5 mm │
│ exposure [   ] s (SAXS/WAXS)   │ │ P_s 3 % ✓   Qmin 1.2e-4  signal to 0.08  │
├ View ──────────────────────────┤ │ ratio/decade …   dose ≈ 12 kGy           │
│ ◉ as measured  ○ reduced       │ └──────────────────────────────────────────┘
│ [Export CSV] [JPEG] [pyIrena template]│
└────────────────────────────────┘
```

- Recalculates live on every edit (debounced; one prediction is milliseconds). Loading a blank
  runs in a worker thread (pyFAI integration and fly-scan smoothing take about a second).
- Buttons are coloured with `set_role`. Run `sync_raised_buttons.py` and report drift.
- **"pyIrena template"** writes a pyIrena model-input file (pinhole, Q from the blank's range
  extended by the slit length, `core/model_data.py` format: Q grid, I = 1). The user builds the
  model in pyIrena Modeling on exactly the instrument's range and loads the result back here. That
  closes the loop with pyIrena without Matilda importing it.

## 7. Validation and tests

1. **Round trip (exact).** Use the TestSet fly-scan blank (`HeaterBlank_0059.h5`), the `AirBlank`
   step-scan blank and a synthetic model. Predict S, wrap it in a Sample dict, and run
   `normalizeByTransmission` + `calibrateAndSubtractFlyscan`. This must return the smeared model above
   the predicted Qmin to 1e-6. Do the same for SAXS/WAXS at 1-D level against `calibrateAD2DData`'s `preFactor`.
2. **Closure on real data.** Take the TestSet `PU_25C_*` / `PPOH_*` samples reduced with `HeaterBlank_0059`, use their
   desmeared I(Q), measured thickness and T as the model, and predict the raw sample R curve
   (and the SAXS 1-D). Compare with what was actually measured: within a few % above Qmin. This
   tests the smearing and the K-factor on real data. It is the headline validation and belongs in
   `docs/`.
3. **No Igor cross-check.** Igor's formula is wrong (D1), so Igor is not a reference here. The round
   trip (1) and the closure on real data (2) are the validation.
4. **Multiple scattering, P_s** (results and open validation: §11). Analytic case: for a Guinier curve I = I₀·exp(−q²Rg²/3),
   ∫₀^∞ I q dq = 3I₀/(2Rg²), so Σ_s = 3λ²I₀/(4π·Rg²) (λ and Rg in Å, I₀ in cm⁻¹ → Σ_s in
   cm⁻¹). The numerical integral must match it when the model range covers the Guinier
   region. Check it on real data: TestSet samples with a large MSAXS correction
   (T_meas/T_pp far from 1) must come out with a high P_s. This is how we learn whether §4.2
   works.
5. **Read-only.** Blank and model file bytes and mtime are unchanged after loading.
6. Model readers on `TestData/flyscan.h5` (DSM + SMR) and on a small pyIrena-layout fixture built
   in the test with h5py. Reference-blank JSON round trip. Vendored-copy check via the sync script.
7. Tests need no Tiled and no display. The GUI gets a thin offscreen smoke test, like the
   launcher's.

## 8. MCP

Two read-only tools. They write no files, so no confirmation prompt is needed (unlike `matilda_reduce`):

- `matilda_list_reference_blanks()` → id, technique, energy, slit length, date, notes.
- `matilda_simulate(blank, model_path, thickness_mm, model_curve=None, transmission=None,
  formula=None, density=None, exposure_s=None, n_points=150)`
  - `blank` is a file path (under `PathPolicy`) or a reference id. The model is a file + curve id
    only, typically a pyIrena Modeling / Unified fit result. There are **no inline arrays**: an agent
    must not invent a model (D6). `matilda_list_model_curves(path)` could be added if agents need
    to see the choices first; `matilda_inspect_file` may be enough.
  - Returns `{blank, sample: {thickness_mm, transmission, transmission_source, mu_per_cm,
    optimum_thickness_mm}, multiple_scattering: {probability, warning, thickness_for_10pct_mm},
    q_range: {predicted_qmin, signal_end_q, model_q_range, extrapolated}, ratio_by_decade,
    dose, curves: {Q, blank, sample, I_predicted, I_sigma} (decimated), warnings}`.
  - Errors are the shared `{"error", "code", "suggestion"}`.
- New skill `matilda/skills/experiment-planning.md`. It covers choosing a reference blank by energy (or the
  user's own blank file), getting the model (a pyIrena results file; if there is none, send the
  user to pyIrena Modeling with Matilda's template rather than making one up), reading P_s, Qmin
  and dose, and suggesting thickness. Update `docs/mcp.md` and the AIDA notes.

Expected use: "Here is my Unified fit of the silica dispersion (`silica.h5`). What will USAXS and
SAXS see at 21 keV in a 1 mm cell, and is 1 mm too thick?" The agent calls simulate once per
reference blank and reads off the ranges, P_s and the dose.

## 9. Decisions (JIL, 2026-12-29)

- **D1. Forward formula: Matilda's inverse `S = T·(B + K·d·Ĩ)`, plus the flat term of D10.**
  Igor's `Ĩ·K/T + B + flat/T` is wrong and is not reproduced: no 1/T on the scattering,
  PDsize/SDD from the blank. Predictions differ from Igor for T < 1 by design. *Amended
  2026-12-30:* the original reading of `flat/T` as "the blank's background added twice" was
  wrong. The term is needed, with the factor (1 − T) instead of 1/T (D10).
- **D2. Default plot: as measured,** T·(B + K·d·Ĩ), with no normalisation, so users see what
  transmission does to their signal. The second mode is the reduced I(Q) ± σ view. There is no
  T-normalised view.
- **D3. Model outside its Q range:** zero below model Qmin. Above Qmax, power-law extrapolation
  only as far as smearing needs (Q + slit length), drawn dashed. NaN beyond that.
- **D4. Reference blanks: new ones from JIL,** matching the current instrument setups; the Igor
  curves are not ported. They must be replaced when instrument performance changes, so each one
  records its source file and date, and the GUI and MCP show that date. For a start: a folder
  (`matilda/simulate/reference_blanks/`, overridable by `simulation.reference_blanks_dir` in
  `~/.matilda/config.json`) into which a few blanks are dropped. **Arbitrary blank files** load
  through the same loader (other energies, SDDs, older setups).
  - *Format:* the loader reads raw blank files directly. `scripts/make_reference_blank.py`
    extracts a small JSON (Q, B, σ_B, K, slit length, energy, dose inputs, source, date) for
    shipping, since raw SAXS/WAXS frames are megabytes each. The folder accepts both.
  - *Distribution (decided 2026-12-29):* a few JSON blanks ship **inside the package**, so the
    tool always works, as in Igor. Any blank file can still be loaded (at the beamline, or one
    staff send to a user). The site folder (`reference_blanks_dir`) covers updates between
    releases.
- **D5. ASCII models: yes,** two or three columns with a Q-unit choice.
- **D6. No built-in quick models.** Models come from pyIrena Modeling / Unified fit (or a
  measurement) on absolute scale; the user has to think about the scattering system. For the
  same reason the MCP takes model files only, never inline arrays (§8).
- **D7. Name: "USAXS scattering simulator"** (window title, launcher button). It is guaranteed for
  this instrument only, for now. Console script `matilda-simulate`, package `matilda/simulate/`.
- **D8. Uncertainty estimate in v1,** labelled as an estimate (§4.4). The signal end is 2 σ of the
  difference.
- **D9. Reduction-path extractions approved** (blank compute/cache split, `find_usaxs_qmin`,
  `_monitor_terms`). They must be pure extractions with no change in numbers: smoke test plus a
  before/after comparison on TestSet.
- **D10. Flat instrument background (JIL, 2026-12-30): `S = T·(B + K·d·Ĩ) + (1 − T)·E`.**
  Part of the blank is not X-rays through the sample: on highly absorbing samples the high-Q
  floor dominates. E defaults to the mean of the blank's last 6 points for USAXS (Igor's
  `flat`) and to 0 for SAXS/WAXS. It can be overridden (`flat_background`, 0 switches it off).
  Simulator only: the reduction is not changed (§16).

## 10. Milestones

| | Scope | Done when |
|---|---|---|
| M1 | Core: `InstrumentBlank` loaders (raw USAXS fly/step, raw SAXS/WAXS), `ModelCurve` readers (Matilda, generic, pyIrena), vendored smearing, forward model, diagnostics §4.1–4.4 and 4.6; reduction-path extractions (D9) | round trip + closure tests pass; smoke test unchanged |
| M2 | GUI `matilda-simulate`, launcher entry, `docs/scattering-simulator.md`, CLAUDE.md map rows | usable on TestSet; closure plot in the docs |
| M3 | MCP tools + skill + `docs/mcp.md` | an agent answers the silica example end to end |
| M4 | Reference-blank folder + `make_reference_blank.py` + config key; JIL's first blanks dropped in; distribution decision (D4) | the tool works with no files but a model |
| M5 | Extras: dose (§4.5), pyIrena template export, combined USAXS + SAXS + WAXS view (one model, three blanks, the predicted reduced curve over the full range with each instrument's usable range) | as agreed |

Version: a minor bump (new user tool) when M2 lands, tagged as usual.

## 11. M1 results (2026-12-29)

**Code.**
- `matilda/simulate/`: `instrument_blank.py`, `model_curve.py`, `forward.py` (`prepare` +
  `predict`, `simulate`), `materials.py`, and `smearing.py` (a byte-identical pyIrena copy).
- `scripts/make_reference_blank.py`: JSON of 30–45 kB. It keeps the rocking-curve region whole
  and decimates the rest in log Q. On the TestSet blanks the decimated blank gives the same
  predicted Qmin and signal end as the full one.
- New site key `reference_blanks_dir`.
- `tests/test_simulate.py` (28 tests), plus the simulator modules added to
  `tests/test_headless_core.py`.

**Reduction-path extractions (D9).**
- `computeBlankFlyscan` and `computeBlankStepscan` (+ `readCachedBlank`),
  `find_usaxs_qmin_index` and `convertSWAXS._monitor_terms`.
- Eight reductions (TestSet + FX4Set: fly, step, SAXS, WAXS) dumped to 311 arrays before and
  after: **bit-for-bit identical**. Full suite 617 passed (was 581).

**Found on the way.** `detect_technique` recognised fly scans only by folder name: its content
markers (`/entry/data/AR_start`, `upd2`) are in no file. A fly-scan blank copied anywhere
else was "Unknown". It is now also detected by the `/entry/flyScan` group, checked after the
step-scan marker, so step-scan detection and the daemon's step/fly split are unchanged.

**Validation (§7).**

| Check | Result |
|---|---|
| Round trip through `calibrateAndSubtractFlyscan`, fly-scan blank (Si 220, 21 keV) and step-scan blank (Si 440, 24 keV) | smeared model returned to 1e-6; MSAXS = 1, Kfactor, slit length and **Qmin identical** to the reduction's |
| Closure, fly scan `PU_25C_orig_0061` + `HeaterBlank_0060` (desmeared → re-smeared → raw R) | measured/predicted median 1.0005 (Qmin–1e-3), 1.0008 (1e-3–1e-2), 1.0036 (1e-2–0.1); predicted Qmin 1.032e-4 vs actual 1.003e-4 |
| Closure, FX4 step scan `GC_SRM3600_0044` + `Blank_0043` | 0.9996, 1.0040 |
| Closure, SAXS (TestSet) and WAXS (FX4) | 1.0000 in every decade (no smearing, so an exact check of K and the monitor terms) |
| Guinier Σ_s closed form | 1e-4 |
| Read-only (fly, step, SAXS blank) | file bytes and mtime unchanged |

The TestSet `SRM3607_*` step scans cannot be used for closure: the sample curve lies at or
below its air blank at every Q (negative above 0.01 Å⁻¹), so the reduction lives on the
negative-intensity lift.

**Multiple scattering: not validated yet.** The test was 1 − T_pp/T_meas (the beam scattered out
of the rocking-curve peak) against P_s from each sample's own desmeared I(Q), on six TestSet
fly scans:
- Measured 2–7 %; P_s over the model range 0.05–1 %.
- Extending the model below its Qmin by its low-Q power law, down to the FWHM in Q, does not fix
  it. Moving the cut-off from q_res to q_res/2 changes P_s up to 20×: the desmeared low-Q slopes
  are −5 to −6.6, steeper than Porod, likely a desmearing edge effect.
- The "measured" 5 % of PPOH_225C_3 (shallow curve, peak not broadened) is most likely
  transmission-diode systematics, not multiple scattering. These samples are simply not
  multiply scattering.

So P_s stays the model-range number (the integral is exact; Guinier test). There is now a
warning when the model's low-Q slope is steeper than −2, because q·I(q) still rises there and the
true P_s can be far larger. **To validate, we need a USAXS dataset with strong multiple scattering**
(T_pp ≪ T_meas, broadened peak, e.g. the T_pp = 0.055 case in the `calibrateAndSubtractFlyscan`
comment).

**pyIrena side (not done here).** pyIrena's `core/smearing.py` has no `__version__` or
"edit only pyIrena's copy" note, and no sync script lists it. Matilda's copy is guarded by
`test_vendored_smearing_is_pyirena_copy` when a pyIrena checkout sits next to the repo. To do in
pyIrena: add both markers and a `Matilda/matilda/simulate` target (a sibling of
`sync_dose_modules.py`), then refresh the copy.


## 12. M2 results (2026-12-29)

- `matilda/gui/scattering_simulator/`: `main_window.py` (controls, live recompute, session),
  `plot_panel.py` (two views on the shared `sas_plot` helpers, right axis as in
  `graph_panel`), `__init__.py` (`main`).
  - The blank loads in a `QThread`. `prepare()` reruns only when the blank, slit length,
    model or cm²/g density changes; thickness, T, formula and exposure only rerun `predict()`.
  - Errors go to the summary box and the status bar, never to modal dialogs.
- Launcher `TOOLS` entry "USAXS scattering simulator"; console script `matilda-simulate`.
  `QRadioButton` and `QButtonGroup` were added to `gui/_qt.py`. No raised-button drift
  (sync check, v0.5.0).
- Core change: the predicted reduced USAXS data (`reduced_*`) start at the predicted reduction
  Qmin. Below it the reduction keeps nothing, and the screenshot showed meaningless error
  bars there.
- Core addition: `matilda/simulate/export.py` (`write_prediction_csv`), for the GUI and later
  the MCP.
- `docs/scattering-simulator.md` (user guide, staff section on reference blanks),
  `docs/figures/scattering-simulator.png` and `docs/figures/simulator-closure.png`
  (measured vs predicted raw curves, USAXS and SAXS).
- `tests/test_simulator_gui.py`, offscreen, 7 tests:
  - full workflow with a real blank and model, the prefill, both views, CSV export, and
    files unchanged;
  - composition and a bad formula;
  - errors that open no dialog;
  - session round trip;
  - threaded load;
  - reference blanks from the site folder, and the fallback when none are installed.
- Full suite 629 passed.
- Seen while testing: with composition alone (C3H6O, 1.1 g/cm³), the TestSet SAXS sample
  PU_25C gives T = 0.9464; the reduction measured 0.9461.
- Not done (M5 as planned): dose, pyIrena template export, combined USAXS + SAXS + WAXS
  view. The version bump to 0.5.0 is waiting on the release decision.


## 13. M3 results (2026-12-29)

- `matilda/mcp/tools.py`: `list_reference_blanks()` and `simulate(...)`, in the new
  `TOOL_GROUPS["plan"]`. `server.py` registers `matilda_list_reference_blanks` and
  `matilda_simulate` and adds a PLANNING paragraph to `INSTRUCTIONS`.
- Departures from §8:
  - `matilda_list_model_curves` is not a separate tool. `matilda_simulate` returns
    `available_curves`, and a bad `model_curve` gives `MODEL_UNUSABLE` with the choices in
    the suggestion.
  - A Matilda-reduced model file supplies T when neither `transmission` nor `formula` is
    given, scaled to the requested thickness by Beer-Lambert (T^(d/d₀)), labelled
    `transmission_source: "model file"`. This answers "what if it were thicker?" directly.
- New error codes: `MODEL_UNUSABLE` and `TRANSMISSION_NEEDED` (its suggestion: ask the user,
  never guess a composition). The blank goes through `PathPolicy` unless it is a reference id.
- Skill `matilda/skills/experiment-planning.md` (draft, for JIL's review); a pointer in
  `matilda-usage.md`. The drift guard checks it names only existing tools, and a test checks
  the "never invent a model" rule is in it.
- Tests: 8 new in `tests/test_mcp.py`:
  - reference listing;
  - blank file + reduced model with T from the model file;
  - reference blank + formula;
  - error codes;
  - data-root confinement;
  - a call through FastMCP;
  - the skill rule.
- **Verified over stdio** with the mcp 1.30 client against `python -m matilda.mcp.server`, with
  `MATILDA_DATA_ROOT` set:
  - 11 tools listed and the instructions sent;
  - USAXS and SAXS predictions on TestSet copies, about 7 kB each at 30 points;
  - `PATH_OUTSIDE_ROOT` outside the root.
- Not done (outside Matilda): AIDA's `aida mcp add-matilda` installs `matilda-usage` and
  `usaxs-rereduction` only. Adding `experiment-planning` is an AIDA change.


## 14. M4 results (2026-12-29)

- **The six reference blanks** in `matilda/simulate/reference_blanks/`:
  - 21 keV, 2026-12 setup, FX4 chain.
  - From the Gopesh (water in NMR tube, scan 0104, 2026-12-21) and Myers (air, scans
    0422 / 0420, 2026-12-06) folders.
  - Ids `{usaxs,saxs,waxs}_21keV_{air,water_NMR_tube}`, 31–44 kB each.
  - Made with `scripts/make_reference_blank.py`. The source files were checked byte-identical
    before and after. Each JSON stores only the source file's name.
- **Container blanks.** The water-in-tube USAXS blank has about half the K of the air blank (the
  tube and water absorb). With such a blank, T and the model are relative to it: T near 1 for a
  dilute sample in water, model = scattering above water. "From composition" gives the
  absolute T and is wrong there. This is said in the blanks' notes, the user guide and the
  skill. A later option: let the composition T be divided by the blank's own transmission when
  the blank's composition is known.
- **First real model:** JIL's pyIrena Modeling file (`model_data.h5`, a model-data template
  with the Modeling result saved in it). The template's placeholder SASdata (I = 1 cm⁻¹) was
  offered as a curve; it is now skipped, recognised by pyIrena's root attribute
  `pyirena_model_data`.
  - Results with this model: USAXS signal from about 6.3e-4 to 0.03 Å⁻¹ (peak sample/blank
    about 1.35). SAXS is barely above the blank. WAXS gets nothing (the model ends at
    0.29 Å⁻¹).
- **GUI** starts with the first reference blank loaded.
- **Tests:** shipped blanks load, match their ids, and carry no local paths; the template
  curve is skipped. Full suite 640 passed.


## 15. M5 results (2026-12-29)

**Dose (§4.5).** `forward.planned_dose()` runs the reduction's own `dose.sample_dose.compute_dose`.
Inputs:
- the blank's `RawDoseInputs`: beam size, I0 ion-chamber charge, scan or exposure time;
- the planned T and thickness;
- the user's formula and density, with water assumed and marked when there are none.

The blank's own composition is cleared. A planned exposure scales the I0 charge and the time
(same beam). With the shipped blanks and 2 mm water at 21 keV:
- USAXS 90 s: 15 kGy;
- SAXS 20 s: 2.5 kGy;
- water-tube USAXS with relative T = 0.99: 9.3 kGy. The dose module's theory path uses the T
  from formula + density, so a container blank does not make the dose vanish.

Older scaler-chain blanks (no I0 current) give the dose per 10¹² ph/mm². Also in
`Prediction.summary()["dose"]` (with `text`), the GUI summary, and the MCP result.

**pyIrena template.**
- Code: `simulate/template.py`, with `template_spec(blanks)` and `write_pyirena_template(path,
  spec)`. pyIrena's `core/model_data.py` is vendored byte-identically (`ModelDataSpec`: grid,
  placeholder, spec JSON), like `smearing.py`. The file layout mirrors pyIrena's writer (JIL's
  `model_data.h5` was the reference).
- Grid: pinhole, log. For USAXS it starts at half the FWHM in Q, so the multiple-scattering
  integral reaches the rocking-curve region. It ends at (Qmax² + dQl²)^½, so no smearing
  extrapolation is needed. 75 points per decade, ends rounded to 2 digits.
- **Verified in pyIrena's own environment:** `is_model_data_file` is True, `read_model_data_spec`
  returns the spec, and `list_nxcansas_datasets` / `readGenericNXcanSAS` read the data, for a
  USAXS-only and a USAXS + SAXS + WAXS template.
- A template never overwrites a non-template file. Its placeholder curve is not offered as a
  model.

**Combined view.**
- `instrument_blank.companion_blanks()`: for reference ids, same suffix; for files, the same
  file name in the sibling `_usaxs` / `_saxs` / `_waxs` folders (no guessing of other scan
  numbers). In the Myers folder this finds `AirBlank_0422.hdf` for SAXS, not the 0420 JIL
  named, because only an exact match is used.
- `combined.combined_predictions()` takes injectable loader and preparer (the GUI caches
  both). Exposure applies to the selected instrument only. A failing companion carries its
  error.
- GUI view "Combined USAXS + SAXS + WAXS (Q coverage)": the model, thick in each
  instrument's colour where it sees the sample, on a tint of its Q range; one summary line
  per instrument with range and dose. MCP: `companions=true`.
- With JIL's Modeling model at 2 mm on the air blanks: USAXS 4.5e-4–0.044 Å⁻¹, SAXS
  0.062–0.083, WAXS nothing. The gap between USAXS and SAXS, with no overlap to merge on, is
  exactly what the view is for.

**Also fixed / changed.**
- Formula and density are used with an entered T (μ, optimum thickness, dose). A formula
  without a density is then a warning, not an error.
- The T-vs-composition warning now names the container-blank case.
- `SimulatorPlot.clear()` resets the view limits. Limits from the as-measured view clamped the
  combined view's range by 3.7 decades.

**Tests:** 648 passed (vendored copy, template layout and Q coverage, dose scaling and
composition handling, companions, combined predictions, GUI combined view + template, MCP
companions).

**Still open:**
- P_s validation on a strongly multiply-scattering dataset.
- pyIrena: `__version__` and the do-not-edit note in `core/smearing.py` and
  `core/model_data.py`, plus a sync script targeting `Matilda/matilda/simulate`.
- AIDA: install `experiment-planning`.
- Release: version 0.5.0 and tag.

## 16. Flat instrument background (D10, 2026-12-30)

**Why.** Scaling the whole blank by T also scales the part of it that does not come from
X-rays through the sample. That part is still there at T = 0. JIL sees it on highly absorbing
samples, where the high-Q background starts to dominate. Igor's `flat/T` was an attempt at this
correction, with the wrong factor.

**Derivation.** Write the blank as B = B_x + E, with B_x the X-rays through the sample position
(T attenuates them) and E flat and not attenuated. Then

    S = T·(B_x + K·d·Ĩ) + E = T·(B + K·d·Ĩ) + (1 − T)·E

T·B removes the fraction (1 − T) of E; the term puts it back. As T → 0, S → E. Adding T·E would
give S → 0, and Igor's `B + flat/T` grows without bound.

**What E is in Matilda's R.** The R curve is already dark-subtracted per gain range,
R = (UPD − upd_bkg)/I0. So E is what is left after that:
- error in the dark-current estimate;
- the constant `_fixNegativeFlyIntensities` adds (FX4), or the 1e-11·max floor (older chain);
- stray radiation that never passes through the sample.

**Default and its limits.** USAXS: mean of the blank's last 6 points with Q > 0 (Igor's
`flat`), clipped at 0. That is an **upper bound**: those points also hold X-ray parasitic
scattering, which T does attenuate. For a container blank they also hold the solvent's
scattering (21 keV reference blanks: air 1.6e-6, water in NMR tube 5.4e-6, peaks 2e3 and 1e3).
SAXS/WAXS: 0, as the photon-counting detectors have no dark current. `flat_background`
overrides it in `predict`, the MCP and the GUI ("Flat background", empty = from the blank).
Companions in the combined view always use their own blank's default.

**The reduction is not changed.** `calibrateAndSubtractFlyscan` computes (S/T − B)/(K·d), so
real data from an absorbing sample carry a flat excess E·(1 − T)/(T·K·d) in I(Q). Fits absorb
it in their flat background. The simulator shows the predicted reduced data with this excess,
reports it (`flat_excess_per_cm`), and gives the Q above which it exceeds the model
(`flat_crossover_q`, with a warning when that is inside the detected signal range). Signal
detection (`signal_start_q` / `signal_end_q`) compares the model alone with σ: the excess is
background, not signal. Subtracting E in the reduction would be a change in production numbers
and is a separate decision: `plans/usaxs_flat_background.md`.

**Size.** 21 keV air reference blank, T = 0.1, d = 1 mm: (1 − T)·E = 1.45e-6, against
T·B = 2.8e-7 at Q = 0.1 Å⁻¹, about 5 times more. In the reduced data the excess is 1.7 cm⁻¹.

**Validation.**
- Round trip (§7.1): still exact with E > 0. The reduction of the predicted S returns
  Ĩ + E·(1 − T)/(T·K·d) to 1e-6 (fly Si 220, step Si 440).
- New tests: S → E as T → 0; the term vanishes at T = 1; SAXS/WAXS default 0; the crossover
  warning; validation of an entered E.
- **The closure on real data (§7.2) cannot test E.** A reduced measurement used as the model
  already contains its own excess, so E = 0 closes by construction. PU_25C (T = 0.94): with E
  from the blank tail, measured/predicted in the top decade (0.1–0.3 Å⁻¹) falls from 1.002 to
  0.970. The excess is counted twice. `predict` warns when the model is measured data and E > 0.
- **Open:** validate E on a strongly absorbing USAXS sample. Compare its measured high-Q R with
  T·B + (1 − T)·E, then decide whether the 6-point tail mean is good enough, or whether E should
  come from a dark (shutter-closed) measurement.

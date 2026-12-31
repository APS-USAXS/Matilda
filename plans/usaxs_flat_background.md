# USAXS flat instrument background: what the sample does not attenuate (Matilda + Igor)

Status: **Draft for JIL review, 2026-12-30. Nothing implemented in either reduction.** Only the
scattering simulator has the term so far (`plans/scattering_simulator.md` D10, §16). Every
decision in §9 is open. This changes a procedure that Igor Indra has used for 25+ years, so
JIL decides each step. See §11 before writing any code.

| Date | Change |
|---|---|
| 2026-12-30 | First draft, from a Claude Code session with JIL. It started from the simulator fix (D10 there), then moved on to the reduction. Covers the physics, an inventory of the current code (Matilda and Igor IN3/IN4), first numbers from TestData, ways to measure E, proposed changes and phases. Open decisions in §9, open questions in §10. |

**Scope.** USAXS only, fly scans and step scans, both counting chains (scaler/Femto and FX4).
SAXS and WAXS are out of scope. JIL: their background is all X-rays, so T scales it correctly.
Their photon-counting detectors also have no dark current.

**Problem in one line.** The reduction divides the sample's R curve by T. That also divides the
part of R that is not X-rays through the sample. So every USAXS reduction carries a flat excess
that depends on T, and samples with different T end up with different flat backgrounds.

---

## 1. Why now

- The issue has been known for about 25 years. The usual argument for leaving it was that every
  model has a flat background anyway, and this just adds a little more to it.
- JIL now sees it cause real problems:
  - When transmission varies across a series, the flat background varies with it.
  - That **breaks merging**: the USAXS/SAXS flat offsets disagree.
  - **Users interpret a reduction artefact as science**, for example a "trend" in the high-Q
    background across a T series.
- It gets worse the more the sample absorbs. On strongly absorbing samples the high-Q floor
  dominates the data.

## 2. The physics

Split each measured R curve into the X-rays that pass the sample position (T attenuates them)
and a flat part E (T does not attenuate it):

```
blank:   R_b = B_x + E_b
sample:  R_s = T·(B_x + K·d·I) + E_s
```

The current reduction (Matilda and Igor IN3) computes

```
SMR_now = (R_s/T − R_b) / (K·d)  =  I  +  (E_s/T − E_b) / (K·d)
```

- With E_s = E_b = E, the excess is **E·(1 − T)/(T·K·d)**. It is 0 at T = 1 and grows without
  bound as T → 0.
- The correct reduction is

  ```
  SMR = [ (R_s − E_s)/T − (R_b − E_b) ] / (K·d·MSAXS)
  ```

  T here is whatever R is divided by:
  - Matilda and Igor IN3: T_pp, the peak-to-peak transmission.
  - Igor IN4: the pin-diode T (§5.2).

  MSAXS stays where it is.
- E is **not a constant in R units.** R = (UPD − dark)/I0, so an electronic residual current ε
  gives E = ε/I0. That differs per scan whenever I0 differs: beam size, energy, slits, ring
  current, and time since the dark was measured.
- E may have **either sign**. A negative R at high Q, which is what triggers the
  negative-intensity lifts (§4), means the dark was over-subtracted.

### What E physically is (candidates, to be sorted out by measurement, §6)

1. **Electronic residual after the dark subtraction.** Dark-current error per range, drift
   between the dark measurement and the scan, offsets. Only the most sensitive range matters:
   that is where the diode sits at high Q.
2. **Constants the code adds itself** (the lifts and the floor, §4). These are not physical but
   act the same way.
3. **Stray radiation that never passes through the sample** (hutch background, halo around the
   sample). The size is unknown.

Two more mechanisms show the same T-dependent signature but are **not** a constant E:

4. **Harmonics.** Any harmonic content (3E₀) is attenuated by T(3E₀) ≫ T(E₀). For an absorbing
   sample it is relatively enhanced and survives the division by T. This depends on the
   harmonic rejection in front of the instrument. Open question Q3.
5. **Sample fluorescence.** It grows like the absorbed fraction (1 − T) and is not in the blank.
   The analyzer should reject it (wrong energy for the Bragg angle). Probably small, but it
   cannot be ruled out without a measurement.

What the X-ray parasitic scattering does is fine as it is. Air before or after the sample, the
analyzer's diffuse scattering of the transmitted beam, and slit scattering of the transmitted
beam are all attenuated by T. The current reduction treats them correctly.

## 3. First numbers

**TestData, scaler fly scans, PU/PPOH series against `HeaterBlank_0060`.**
- K·d = 7.19e-12.
- The blank's R tail (last 6 points) is 1.75e-12, i.e. **0.24 cm⁻¹ in SMR units**.
- The SMR median at Q > 0.1 Å⁻¹ is 0.10–0.26 cm⁻¹.
- If the whole tail were E (upper bound), the excess would be 0.24·(1/T − 1) cm⁻¹:

| T | Excess (upper bound, cm⁻¹) | Compared with the high-Q signal (0.10–0.26) |
|---|---|---|
| 0.92 (these samples) | 0.02 | 10–20 % |
| 0.5 | 0.24 | about equal |
| 0.2 | 1.0 | several times larger |

**21 keV reference blanks (simulator).** Tails: air 1.6e-6, water in NMR tube 5.4e-6 (FX4
units; peaks 2e3 and 1e3). The water tube's tail includes the water's own scattering, so the
tail mean overestimates E even more there.

**Negative-intensity lifts on TestData.** They did **not** fire on these files (T ≈ 0.9, R
stays positive). Their size on real absorbing samples is unmeasured. That is part of phase 1.

To reproduce:
- Run `processFlyscan` on copies of the TestData files.
- Read `CalibratedData["Kfactor"]`, `["PeakToPeakTransmission"]` and `["SMR_Int"]`.
- Read `BlankData["Intensity"][-6:]`.
- To see whether a lift fired, wrap `supportFunctions._fixNegativeFlyIntensities`.
- The session's scripts were in `/tmp` and are gone. They were about 30 lines each.

## 4. Inventory: Matilda (USAXS path)

Fly and step scans share `calibrateAndSubtractFlyscan`. Line numbers are as of 2026-12-30
(v0.5.0).

| Step | Where | What it does with respect to E |
|---|---|---|
| R, FX4 fly | `supportFunctions._calculatePD_FlyFX4` (~1000; R at 1040) | R = (UPD − upd_bkg[range])/I0. The FX4 file records the range **once, after the scan** (`upd_lurange`), so that range's dark is subtracted everywhere. That is right at high Q, where the diode ends. No lift here |
| R, scaler fly | `_calculatePD_FlyScaler` (~1070; R at 1162) | R = ((UPD − t·upd_bkg[range])/(f·gain)) / (I0/I0gain) |
| **Lift on R, scaler fly** | `_fixNegativeFlyIntensities` (1050), called at 1164 | If min(R[20 %:]) < 0: R += 1.1·\|min\| + 3e-11·max. A data-dependent constant; differs for blank and sample; later divided by T |
| Smoothing | `smooth_r_data` (1391) | Scaler: averages **ln R** (biased low near zero; R ≤ 0 is dropped and interpolated), then floors R at 1e-11·max (1530). FX4: linear averaging, then the lift **after** smoothing (1524) |
| R, step scans | `convertUSAXS._CorrectUPDStepFX4` (584), `_CorrectUPDGainsStepScaler` (607) | Dark subtracted per point and range. No lift at R level |
| Normalise by T | `normalizeByTransmission` (644) | R_s / T_pp, with T_pp = peak_s / peak_b. E_s goes along with it |
| Blank interpolation | `subtract_data` (1555) | Log interpolation of the blank, with a local offset when the blank goes ≤ 0 (port of `IN2G_LogInterpolateIntensity`). Already safe for signed data |
| Qmin | `find_usaxs_qmin_index` (661), from `IntRatio = (R_s/T)/B` | E matters only at high Q, so Qmin should not move. Verify |
| **Lift on SMR** | `calibrateAndSubtractFlyscan` (742–746) | If min(SMR[half:]) < 0: SMR += 1.1·\|min\| + 3e-11·max (Igor `IN3_FixNegativeIntensities`). A second data-dependent constant |
| Calibration | 818–821 | SMR /= K·d·MSAXS |
| Blank cache | `readCachedBlank` (487), `computeBlankFlyscan` (539) | The blank R is cached in the blank file. A computed E_b would need caching too (cache layout and version) |
| Simulator | `simulate/forward.py` | **Done:** S = T·(B + K·d·Ĩ) + (1 − T)·E, with E defaulting to the blank's 6-point tail mean (D10 there). Predicted reduced data include E·(1−T)/(T·K·d) |

Downstream consumers of the flat level: pyIrena `merge_data` (fits scale + flat offset; the
daemon runs it via `conda run`), pyIrena fits (flat background parameter), DataReporter, Igor
Irena.

## 5. Inventory: Igor (`SAXS_IgorCode/User Procedures/Indra 2/`)

### 5.1 IN3, the classic Indra reduction (used at home by users)

| Step | Where | Notes |
|---|---|---|
| R from UPD | `IN3_Rwave.ipf` `IN3_CalculateRWaveIntensity` (407) | FX4: Bkg5 for the single range. Scaler: Bkg1..5 per range (`PD_Intensity = (USAXS_PD − MeasTime·Bkg[range])/(VToF·gain)/((Monitor − I0AmpDark·t)/I0gain)`) |
| **Lift on PD, scaler** | `IN3_Rwave.ipf:549` `IN3_FixNegativeIntensities(PD_Intensity)` | Constants `Indra_PDIntBackFixScaleVmin = 1.1`, `…Vmax = 0.3e-10` (`IN3_Main.ipf:57–58`). Minimum over the second half of the points |
| Lift after smoothing, FX4 | `IN3_Rwave.ipf:266`, in `IN3_SmoothRData` (98) | Same as Matilda's FX4 path |
| Normalise by T | `IN3_SupportFnct.ipf:193` | `R_Int = PD_Intensity / SampleTransmissionPeakToPeak` (T_pp from `IN3_Rwave.ipf:335` and `IN3_SupportFnct.ipf:132`) |
| SMR | `IN3_SupportFnct.ipf:367–369` and 410–412 | `SMR_Int = (R_Int − BlankInterp)/(Kfactor·MSAXSCorLocal)`, then `SMR_Int −= SubtractFlatBackground`, then **`IN3_FixNegativeIntensities(SMR_Int)`** |
| DSM | `IN3_SupportFnct.ipf:473–474`, 517–518 | `DSM_Int −= SubtractFlatBackground`, then the lift again |
| Manual knob | `SubtractFlatBackground` (panel `IN3_Main.ipf:355`, globals 1014) | A user-entered constant in cm⁻¹, **blind to T**. This is the 25-year workaround |

### 5.2 IN4, the beamline reduction panel (v0.7, "beta use at the beamline")

| Step | Where | Notes |
|---|---|---|
| R | `IN4_Calculations.ipf` `IN4_CalculateRWaveIntensity` (27) | Lift on PD at line 138 |
| Normalise by T | `IN4_CopyBlankAndCorrectTransm` (346), line 380 | **R / T_pin** (measured pin-diode T), not T_pp. The E term must use the same T as the division |
| SMR | `IN4_SubtractSampleAndBlank` (395), ~440–454 | `SubtractFlatBackground` commented out (448); lift on SMR at 449 |
| Lift | `IN4_FixNegativeIntensities` (1396) | A copy of the IN3 function |

### 5.3 Igor simulator

`IN3_CalcScattering.ipf` `IN3M_CalculateScattering` (221): `R_calc = I·K/T + BlankR + flat/T`.
It should become `R_calc = T·(BlankR + K·d·I_smeared) + (1 − T)·flat` (scattering_simulator.md
D1/D10). This change is independent of everything else here and can go first.

## 6. How to measure E

E cannot be found from a single scan: a flat E and the sample's own flat scattering are
degenerate. Options:

| # | Method | Measures | Cost | Notes |
|---|---|---|---|---|
| M1 | **Opaque-absorber scan.** Thick W/Pb plate at the sample position (T = 0), a normal fly scan | E(Q) directly: electronic, stray radiation, everything that does not pass the sample | One scan per configuration, beamtime | **Reference measurement.** It defines E exactly as the correction needs it. Shows whether E is flat in Q |
| M2 | **Partial absorber.** Blank, then blank + thick polished Si wafer (no SAXS) with known T_a ≈ 0.05–0.2 | E = (R_abs − T_a·R_blank)/(1 − T_a) | Two scans | Also tests linearity, and the harmonic question (Q3) if done at two T_a |
| M3 | **Archived blanks, I0 regression** | In R, the X-ray background is independent of I0; the electronic part goes as 1/I0. Regress tail R against 1/I0 over many blanks of one configuration: slope = ε (current), intercept = X-ray parasitic | No beamtime | Tells what fraction of the tail is electronic and how stable ε is day to day. Needs a spread of I0 (beam sizes, slits). Script to be written (phase 1) |
| M4 | **Per-scan dark.** End each fly scan with a few seconds shutter-closed at the final (most sensitive) range | ε per scan, fresh | Bluesky plan change (not Matilda) | The best routine source if ε drifts. Compare it with the existing `upd_bkg` |
| M5 | Existing `upd_bkg`/`upd_bkgErr` | The dark that is already subtracted | none | E is its *error*. `upd_bkgErr` gives the expected scale of E; compare it with M1/M3 |

Suggested route: M3 and M1 once, to learn what E is. Then M4, or a per-configuration ε, for
routine use. The choice depends on how stable ε turns out to be (Q1).

## 7. Proposed changes

### 7.1 Matilda reduction

1. **Diagnostic first (no change to numbers).** For every USAXS reduction, compute and record:
   - the upper bound U = B_tail·(1/T − 1)/(K·d) [cm⁻¹], with B_tail the blank's 6-point tail
     mean and T the one R was divided by;
   - the R-level and SMR-level lift constants, if any were applied;
   - a warning when U is a large fraction of the SMR at high Q.

   New `sasnote` keys (add only, never rename; names to be approved, D6).
2. **Keep R signed, remove the lifts** (D3):
   - drop `_fixNegativeFlyIntensities` on R (scaler 1164; FX4 after smoothing 1524) and the SMR
     lift (742–746);
   - drop the 1e-11·max floor (1530);
   - scaler smoothing in ln R would have to become linear, as FX4 already is.

   `subtract_data` already handles a blank ≤ 0. Check that desmearing (all methods), rebinning,
   plotting and the downstream tools accept negative high-Q points.
3. **Subtract E before the division by T** (D1, D2):

   ```
   R_s ← R_s − E_s ;  R_b ← R_b − E_b ;  then the existing path
   ```

   - E = ε/I0 per scan, with ε from the chosen source.
   - Propagate σ_E.
   - Cache E_b with the blank.
   - Record E_s, E_b, the source, and the excess removed (in cm⁻¹) in `sasnote`.
4. **Daemon default** (D4): off, until validated on a real T series. Then decide.
5. **Validation:**
   - Old vs new on a series with varying T (same material at several thicknesses is ideal): the
     high-Q flat should become independent of T.
   - The USAXS/SAXS merge offset should shrink.
   - `test_smoke_reduction.py` and the simulator round trip must still pass, the round trip with
     E subtracted on both sides.

### 7.2 Igor

The same steps, applied in IN3 and IN4 together, so that Matilda and Igor still validate against
each other:

- the diagnostic in the wave notes;
- remove the lifts (`IN3_Rwave.ipf:549`, `:266`; `IN3_SupportFnct.ipf:369, 412, 474, 518`;
  `IN4_Calculations.ipf:138, 449`);
- subtract E before the T division (IN3 at `IN3_SupportFnct.ipf:193`; IN4 at
  `IN4_Calculations.ipf:380`, where T is the pin-diode T);
- keep `SubtractFlatBackground` as a manual knob for compatibility and old experiments, but no
  longer as the fix (D7);
- separately, the simulator fix (§5.3).

Igor conventions apply (`SAXS_IgorCode/CLAUDE.md`, skills `/igor-*`).

## 8. Phases

| Phase | Content | Changes numbers? |
|---|---|---|
| P0 | Igor simulator fix (§5.3). Matilda simulator already done | Simulator only |
| P1 | Diagnostic in Matilda (and Igor wave notes); M3 script on archived blanks; measure M1 (and M2) at the beamline | No |
| P2 | Decide what E is and where it comes from (D1, D2) from the P1 data | No |
| P3 | Remove the lifts and keep R signed (Matilda + Igor), behind an option; validate | Yes, high-Q points only |
| P4 | Subtract E (Matilda + Igor), behind an option; validate on T series and merges | Yes |
| P5 | Decide defaults (daemon, GUI, Igor); version bump; CHANGELOG; user-facing note | Yes |

P3 and P4 could also be combined. P3 alone already removes the random constants.

## 9. Decisions (open; JIL)

- **D1. What E is made of, and its source:** per-scan dark (M4), per-configuration ε (M1/M3),
  the blank's tail with a fraction, or a combination.
- **D2. Units and scaling:** E as a current ε normalised by each scan's I0 (proposed), or as a
  constant in R.
- **D3. Remove the negative-intensity lifts** (R and SMR) and the 1e-11 floor: yes/no, and in
  which phase.
- **D4. Default in the daemon and GUI** once implemented, and whether old data get re-reduced.
- **D5. Igor scope:** IN3, IN4 or both; and whether Igor and Matilda change in lockstep (the
  house rule says results validate against Igor).
- **D6. `sasnote` key names** for the diagnostic and the correction.
- **D7. Fate of `SubtractFlatBackground`** in Igor (keep as a manual extra / hide / remove).
- **D8. Is this also needed for SAXS/WAXS?** JIL: no (all X-ray background). Recorded here so it
  is not reopened without new evidence.

## 10. Open questions (for JIL)

- **Q1.** How and when is `upd_bkg` measured, on each chain? (Sequence program
  `usxLAX:pd01:seq02` / `usxFX4:FX4:seq01`; shutter closed? how long? once per session or
  before each scan?) This decides whether M4 is needed.
- **Q2.** Is stray radiation that bypasses the sample plausible at a measurable level, or is E
  expected to be purely electronic?
- **Q3.** Harmonic rejection in front of USAXS at 12-ID-E (mirrors, detuning)? If harmonics
  pass, absorbing samples enhance them. They look like E but scale with T(3E₀), not as a
  constant.
- **Q4.** Do desmearing and the Irena/pyIrena tools cope with negative high-Q SMR points? Is
  that the original reason for the lifts, besides log interpolation and log smoothing?
- **Q5.** Which archived blanks to use for M3 (configurations, date range, where they live)?
- **Q6.** A good test series for validation: same material, several thicknesses (T from about
  0.9 down to about 0.1)? Does one exist in the archive?

## 11. Notes for the agent picking this up

- **Do not implement any reduction change before JIL has decided the relevant D-items.** This
  is the production reduction on `usaxscontrol` (Matilda `CLAUDE.md`: a bug corrupts live
  beamtime data), and an Igor procedure used for 25+ years. P0 and the P1 diagnostic do not
  change numbers and are the safe first steps, but ask anyway.
- **Origin:** session of 2026-12-30.
  1. Simulator fix first (`plans/scattering_simulator.md` D10/§16; code in
     `matilda/simulate/forward.py`, `blank_flat_background()`, `Prediction.flat_*`).
  2. Then the evaluation of the reduction, which became this document.

  The simulator change was made on `main`, uncommitted at the time of writing. Check
  `git log` / `git status`.
- **Key insight to keep:** the tail of the blank is *not* E. It is X-ray parasitic scattering
  (correctly scaled by T) plus E. The tail mean is only an upper bound. The closure test on
  real data cannot validate E: a reduced measurement already contains its own excess (simulator
  §16).
- **Invariants:**
  - NXcanSAS keys are added, never renamed.
  - Raw data are never modified.
  - Static version in `pyproject.toml`, bumped with the change that earns it.
  - New reduction math needs a test.
  - `test_smoke_reduction.py` must keep passing.
  - pyIrena is called via `conda run`, never imported.
- **Igor repo:** `~/GitHub/SAXS_IgorCode`. Igor Pro 10 conventions in its `CLAUDE.md`; load the
  `/igor-*` skills before editing.
- **Test environment:** `conda run -n matilda python -m pytest`. The base `python` has no scipy.
- **Line numbers in §4/§5 drift.** Search by function name.
- Record JIL's answers in §9/§10 with dates, and add a row to the history table, as the other
  plans in `plans/` do.

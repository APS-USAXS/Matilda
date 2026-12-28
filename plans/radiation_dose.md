# Radiation dose in Matilda (port from pyIrena)

Status: **P0 done in pyIrena 2026-12-27 (branch `fix/todo-items`, not yet merged); M1–M4 done 2026-12-27 (branch `feature/radiation-dose-plan`); M5 open (needs D6, Q2).**

| Date | Change |
|---|---|
| 2026-12-27 | First draft, written from the pyIrena session that built the method. JIL decision: xraydb becomes a Matilda dependency. Open decisions D1–D5 (§7) need JIL before M2/M5. |
| 2026-12-27 | D2, D3, D3b, D5 decided (JIL); new §4b (where each input lives, per format); water default with a guard. Q1–Q3 answered the same day (§7). |
| 2026-12-27 | D1 decided (JIL): flux from the FX4 I0 current through the ion-chamber model of Igor `IonChamber3.3.ipf`. New §4a (Matilda-owned `ion_chamber.py`); absolute dose moves from M5 into M2. New open item D6 (cross-section systematic). |
| 2026-12-27 | M1–M4 implemented (§8). Final key list in §8; `sample_density` parameter added next to `sample_formula`. |

**Principle.** pyIrena owns the method; it is developed and validated there
(`~/GitHub/pyirena/planning/radiation-dose/PLAN.md` §1–§10, NIST checks in
`tests/test_radiation_dose_fluorescence.py`). Matilda carries **byte-identical
copies** of pyIrena's dose modules, kept in step by a sync script (the
`raised_buttons.py` / `_mcp_common.py` pattern), and adds only the adapter that
pulls the inputs out of a reduced sample. No second implementation of the
physics in Matilda.

**Goal.** Every reduced USAXS/SAXS/WAXS measurement records the radiation
dose it delivered to the sample (or the best bound the known inputs allow), in
the reduced entry's provenance, so users and agents can judge radiation damage.

---

## 1. The method in one page (details: pyIrena PLAN)

Mean absorbed dose over the irradiated volume, Möller et al., *IUCrJ* 6,
794–803 (2019), Eq. 10, with (1 − T) corrected to the absorbed fraction:

    D = Φ · E · t · (1 − T) · r / (m · A)        r = (μ_en − μ_esc) / μ_tot

- (1 − T) is attenuation; elastic and Compton photons leave. r ≈ 0.65 for
  water at 21 keV, so the literal Eq. 10 (r = 1) is reported as an **upper
  bound** next to the corrected dose.
- μ_en: Elam photoabsorption + Elam incoherent × Klein–Nishina energy-transfer
  fraction (NIST water within 1.3 %, 8–80 keV).
- μ_esc: fluorescence escaping a flat sample (on by default). Without it a
  thin ZrO₂ sample at 21 keV is overstated 1.8×. Water/organics: < 10⁻⁵.
- m = mass per area in the beam. With a measured T and a known composition,
  m = −ln T / (μ_tot/ρ): independent of packing, right for powders.

**Tiers (what Matilda can report, by what is known):**

| Known | Mass per area | Reported | `method` |
|---|---|---|---|
| formula (density optional) | −ln T / (μ_tot/ρ) | dose + upper bound | `measured_chemistry` |
| density only | ρ·d | upper bound only | `measured_density` |
| nothing | — | energy per volume (J/cm³) only | `measured_volume_only` |

Energy per volume w [J/cm³] is reported in every tier; w/ρ[g/cm³] = kGy.
No density is ever assumed. If T_meas > 0.98, (1 − T) is noise-dominated: a
warning, and with formula + density the core calculates T from theory and
the measured thickness (`method = "theory"`). **Most USAXS samples have
T > 0.98** (TestData/flyscan.h5: T = 0.98644), so formula + density matter.

## 2. What Matilda has, and what it lacks (checked 2026-12-27)

| Input | Where | Notes |
|---|---|---|
| T measured | `CalibratedData` / `MeasuredTransmission`; NXcanSAS `sastransmission_spectrum/T`; `transmission_override` | per technique |
| thickness | `sample/thickness` or the `thickness` override; `use_mu` derives it from T and μ | use `thickness_used` (the value the reduction used) |
| energy | `instrument/monochromator/energy`, `metadata/DCM_energy` | keV |
| density | `entry/sample/density` (NaN when unset); reduction parameter `density` exists for per_gram | optional |
| formula | `entry/sample/chemical_formula` (from December 2026; often empty) | water default, marked (§4b) |
| beam size | USAXS slits, per format in §4b | D2 decided |
| flux, ph/s | **from the I0 ion chamber** (§4a): FX4 `I0_current` in pA, already read for all four formats (fly scan per point, step scan, SAXS/WAXS `metadata_dict["I0_current"]`). Scaler-chain files (before 2026-09-26) have counts + gains only | D1 decided |
| exposure time | per format in §4b; maybe `sample/exposure/xray_exposure_time` | Q1 |

## 3. Step P0 — pyIrena side (done 2026-12-27)

Built in pyIrena (its PLAN §11.1). Two files, both `__version__ = "1.0.0"`,
copied into `matilda/dose/` and **never edited here**:

- `radiation_dose.py`: numpy only. `DoseResult`, `dose_from_attenuation`,
  `dose_from_measurement`, `slab_escape_probability`, `dose_per_fluence`,
  `klein_nishina_energy_transfer_fraction`, `time_to_dose`, `beam_area_mm2`.
- `radiation_dose_tables.py`: numpy + xraydb, with xraydb imported inside the
  functions. It imports `radiation_dose` **relatively**. A material is its
  partial densities `{element: ρ·wᵢ}`. The call the adapter needs:

  ```python
  inp = radiation_dose_tables.measured_dose_inputs(formula, energy_keV, T)
  res = radiation_dose.dose_from_measurement(
      energy_keV=E, transmission_measured=T, thickness_mm=d,
      mu_tot_over_rho=inp["mu_tot_over_rho"],
      mu_en_over_mu_tot=inp["mu_en_over_mu_tot"],
      fluorescence_escape_share=inp["fluorescence_escape_share"],
      density=density_or_None, flux_ph_s=..., area_mm2=..., exposure_s=...)
  ```

  `formula` may be a chemical formula (D and T allowed) or an xraydb
  material name (`"kapton"`). For a name, `inp["tabulated_density"]` is the
  bulk density; whether to use it is D5. Do not use it silently for powders.
- Copy or refresh with `python ~/GitHub/pyirena/scripts/sync_dose_modules.py
  --write --add`; run without flags to check. pyIrena's
  `tests/test_radiation_dose_tables.py` already checks that the pair imports
  standalone without pyirena or periodictable, and checks the §5 golden
  numbers within 2e-4.

## 4a. Flux from the I0 ion chamber (D1, decided 2026-12-27)

Since the 2026-09-26 upgrade the I0 ion chamber is read by an FX4 that reports
the chamber current directly in pA. The chamber is well defined, and Igor
already converts that current to photons/s: `User Procedures/Indra 2/
IonChamber3.3.ipf` in SAXS_IgorCode (menu Analysis → "Ion Chamber (current,
pA)"; `Io_ionChamberCurrent` + `photonFromCurrent` +
`ionChamberGasResponse`). The same calculator exists in EPICS. It is specific
to this instrument, so it lives in Matilda.

**Our chamber (JIL):** 60 mm active length, 17.5 mm dead length before and
after, 1 mil (0.001 in) Kapton window at each end — the Igor defaults — filled
with **dry N₂ at 1 atm**. Careful: the Igor panel's default *gas* is Air
(`gID1 = 4`); the Matilda default must be N₂. There is no Be in the beam. Air
between chamber and sample is ignored (10 cm of air: T = 0.966 at 12 keV,
0.992 at 21 keV, 0.997 at 40 keV); keep it as an optional `air_path_mm`
parameter with default 0.

**Physics (unchanged from Igor):**

    Φ_before = I / (e · E) / R(E)               R = (1 − exp(−μ_ph·L_active)) · μ_ph/W / μ_ph
    Φ_before ×= exp(μ_gas · L_dead1) · exp(μ_kapton · t_kapton1)
    Φ_sample = Φ_before · exp(−μ_gas · (L_dead1 + L_active + L_dead2)) · exp(−μ_kapton · (t_k1 + t_k2))

μ_ph is the photoabsorption part only (McMaster polynomial fits, as in Igor);
μ_gas and μ_kapton are the total μ (photo + coherent + Compton). W(N₂) = 36.3 eV.
The flux on the sample is the flux *after* the chamber; chamber transmission
is 0.963 at 12 keV and 0.990 at 21 keV.

**New Matilda-owned module `matilda/dose/ion_chamber.py`** (numpy only, not
vendored, Igor credited in the docstring):

```python
def flux_from_ion_chamber_current(current_pA, energy_keV, *, gas="N2",
        active_mm=60.0, dead_front_mm=17.5, dead_rear_mm=17.5,
        kapton_front_in=0.001, kapton_rear_in=0.001, air_path_mm=0.0,
        dark_pA=0.0) -> tuple[float, float]        # (before chamber, on sample) ph/s
```

- Port the polynomial coefficients and the `absorb()` mixtures **verbatim**, so
  the numbers match the Igor panel and the EPICS calculator (the staff know
  those numbers). Defaults in `~/.matilda/config.json` (`ion_chamber` block),
  not hard-coded in the reduction.
- Port N₂ (needed) plus He/Ar/air/CO₂ (cheap; the Igor code has them). **Do not
  port the Ar-edge bug:** `ionChamberGasResponse` tests `if (E1>edgeAr)` with
  `E1 = ln(E)` against the Ar K edge in keV (3.202), so for Ar and air fills
  below 24.6 keV it uses the below-edge Ar fit. Compare `energy > 3.202`, as
  `absAr()` does. N₂ does not use that branch, so N₂ numbers are identical
  either way. (For air at 21 keV the Igor response is 0.73× the corrected one,
  so the flux is 1.37× too high — worth fixing in SAXS_IgorCode and checking in
  the EPICS calculator. Not part of this plan.)
- I0 dark current is not recorded; at 10⁴–10⁵ pA it is negligible. Keep
  `dark_pA` as a parameter, default 0.
- Scaler-chain files (before 2026-09-26): Igor's counts path gives
  amps = counts / time / (VtoF · gain). Only do this if the gains in those
  files are trustworthy; otherwise these files get the per-fluence dose only.
  [v1: FX4 only.]

**Golden numbers** (Python port of the Igor code, N₂ and the defaults above,
I = 10⁴ pA). Confirm one row against the Igor panel with N₂ before freezing:

| E keV | Φ before chamber, ph/s | Φ on sample, ph/s |
|---|---|---|
| 12 | 1.39933e10 | 1.34680e10 |
| 17 | 3.07575e10 | 3.02916e10 |
| 21 | 4.99950e10 | 4.95130e10 |
| 24 | 6.80673e10 | 6.75485e10 |
| 28 | 9.72716e10 | 9.66777e10 |
| 40 | 2.22213e11 | 2.21247e11 |

**Number of photons, not mean flux.** Φ is linear in I, so the photons on the
sample are N = Φ(1 pA) × Σ I_i·t_i (the I0 charge). Fly scan: per-point
`I0_current` × `TimeInSec`, which also handles beam decay during the scan.
SAXS/WAXS: mean `I0_current` × exposure time (D3). Dose = per-fluence dose ×
N / A.

**Known systematic (D6).** The Igor model is from older data. Against modern
values it probably gives a flux that is too high:
- McMaster photoabsorption for N is 8–13 % below Elam/Scofield (xraydb) at
  12–40 keV (0.889× at 21 keV), so the flux comes out 9–15 % high.
- W(N₂) = 36.3 eV; the ICRU value for electrons usually quoted is 34.8 eV, a
  further +4 %.
- Compton deposition in the gas is ignored: +0.2 % at 12 keV, +1.8 % at
  21 keV, +6 % at 28 keV and +28 % at 40 keV.

Together that is roughly 1.15–1.2× at 21 keV. This is comparable to the usual
±20 % quoted on dose estimates and does not change any conclusion about
radiation damage. It should still be visible, not hidden.

## 4b. Where each input lives (decided 2026-12-27, checked on real files)

Checked on `pyirena/testData/USAXS2026_12.h5` (December 2026 fly scan, new
`sample` group) and `TestData/FX4Set/` (September 2026 SAXS, WAXS and step
scan).

| Input | Fly scan | Step scan (uascan) | SAXS / WAXS |
|---|---|---|---|
| beam W × H (D2) | `metadata/uslit_h_gap`, `uslit_v_gap` | baseline `usaxs_slit_h_size`, `usaxs_slit_v_size` (`value_start`) | `instrument/aperture/hsize`, `vsize` (= `USAXSslitHap/Vap`) |
| I0 current, pA | `flyScan/I0_current` per point | primary `I0` per point (Sept file: constant, not re-read) | `Metadata/I0_current` (mean) |
| time | Σ `flyScan/channel_time` (or `I0_total · sample_time`) | Σ per-point dwell: `_fx4StepCountTime` (plan_args `count_time` with the dynamic-time thirds; no `seconds` column on FX4) | `control/preset` (= `PresetTime`) |
| I0 charge Q [pA·s] | Σ `I0_total` × `sample_time` (= Σ I0·channel_time) | Σ I0ᵢ·tᵢ | I0_current × preset |
| energy | `instrument/monochromator/energy` | same | same |
| formula, density (D5) | `entry/sample/chemical_formula`, `entry/sample/density` (from December 2026; empty/NaN when unset) | same | same |

- **D2:** the USAXS slits define the beam for every technique (typically
  1 × 1 or 0.8 × 0.8 mm), treated as top-hat: A = W·H. The guard slits are not used.
- **D3b:** the same I0 chamber and the same calculator (§4a) are used for every technique.
- **Photons on the sample:** N = Q × Φ(1 pA) from §4a. Example: the
  December fly scan has Q = 9.49 × 10⁶ pA·s at 21.0 keV, so
  N = 4.70 × 10¹³ photons in 90.5 s on 1.0 × 0.5 mm.
- **Exposure time (Q1, JIL 2026-12-27):** `entry/sample/exposure/xray_exposure_time`
  is the **shutter-open time on the sample for this file**: scan, plus the
  transmission measurement, plus overhead. Use it in every format when
  present and positive: N = mean I0 × xray_exposure_time × Φ(1 pA). For the
  fly scan, mean I0 = Q / Σ channel_time. The per-format times in the table
  are the fallback (older files, NaN), and the fallback is recorded in
  `dose_time_source` (`xray_exposure_time` or `scan_intervals`). Example,
  December fly scan: 99.0 s against 90.5 s, so this dose is 9 % higher than
  the dose from the intervals. M2 must check whether December SAXS/WAXS/step
  files carry the field too.
- `entry/sample/exposure/{dose, dose_units, intensity, wavelength [nm], …}`
  looks like the record of an *external* stimulus (light), not the X-rays.
  Matilda does not write the X-ray dose there; it goes into the reduced
  entry's provenance (§4).

### Composition: water default (D5, JIL 2026-12-27)

`entry/sample/chemical_formula` (+ `density`) is the only place a user enters
sample chemistry, and filling it is the user's choice. **Without a formula,
Matilda uses water (H₂O, ρ = 1.0) and marks it:**
`dose_composition = "H2O"` and `dose_composition_assumed = true`, plus the
text "composition not given; water assumed" in `dose_warnings`.

- This **changes the pyIrena rule** ("never assume water") for Matilda only.
  The reason is that Matilda runs unattended and must always give a number.
  pyIrena's calculator keeps its rule.
- With water assumed and T > 0.98 (most USAXS), the core calculates T for
  water at `thickness_used`. Example, December fly scan (T_meas = 1.010,
  1.44 mm): T = 0.901 for water, **dose ≈ 14 kGy** (upper bound 22 kGy) for
  one 90 s fly scan.
- **The risk is an underestimate for inorganic samples.** With a measured T,
  the mass is −ln T/(μ/ρ). Water's μ/ρ is small, so for a strongly absorbing
  sample the mass comes out too large and the dose too small: about 30×
  too small for ZrO₂ at 21 keV. **Guard:** apparent μ = −ln T_meas/d. If it is
  more than 2× water's μ (ρ = 1), then the sample is not water-like. Flag
  `dose_reported_as = "lower_bound"` and warn that the water assumption
  underestimates the dose about (apparent μ / μ_water)×. The energy per
  volume (J/cm³) involves no assumption; report it in every case.
  (Q3: JIL agreed 2026-12-27.)
- Reading the fields: `chemical_formula` empty or whitespace means none
  given; `density` NaN or ≤ 0 means none given. A given density is used as
  given (theory fallback and upper bound). A formula that does not parse
  becomes a warning, and the water default applies.

## 4. Design — Matilda side

### Package layout

```
matilda/dose/
    __init__.py             Matilda-owned: re-exports the adapter
    radiation_dose.py       VENDORED from pyIrena — never edit here
    radiation_dose_tables.py VENDORED from pyIrena — never edit here
    sample_dose.py          Matilda-owned adapter (below)
```

Headless (invariant 3): no Qt, no matplotlib. `xraydb` is imported lazily
inside `radiation_dose_tables` functions, so a missing/broken xraydb never
stops the daemon from starting; the formula tier then reports a warning and
falls back to the density / volume tier.

### Dependency

`xraydb` (MIT; pure Python + a bundled SQLite database; requires numpy,
scipy, sqlalchemy, platformdirs) in `pyproject.toml` core `dependencies`, with
a comment saying it is for the dose (not on the reduction path). Add to
`environment.yml`. **Install it in the production env on
`usaxscontrol.xray.aps.anl.gov` before deploying** (`docs/service.md`). No
compiled code, so RHEL 8 / GLIBC 2.28 is not an issue; check the
sqlalchemy version the env already has.

### Adapter `sample_dose.py`

```python
def dose_for_sample(Sample: dict, technique: str, *, formula=None, density=None,
                    flux_ph_s=None, exposure_s=None, fluorescence_escape=True) -> dict
```

- Collects T (the value the reduction used, incl. override), `thickness_used`,
  energy, beam area (D2), exposure (D3), flux (D1), formula/density (D5).
- **Always** computes the per-fluence result: `dose_from_measurement(...,
  flux_ph_s=1.0, flux_is_per_mm2=True, exposure_s=1.0)` gives Gy per ph/mm²
  directly; store ×10¹² as "per 10¹² ph/mm²". Needs no flux and no beam
  size, and is exact from measured inputs.
- Absolute dose when the FX4 `I0_current` (§4a) and the beam area (D2) are
  known: photons N from the I0 charge, then dose = per-fluence × N / A, and
  dose rate = dose / exposure.
- Returns a flat dict of provenance keys (below). **Never raises into the
  reduction:** any failure becomes `dose_reason` + a log warning; the reduced
  data are written as before.

### Output — provenance keys (additive, invariant 5)

Written into the reduced entry's `sasprocess/sasnote` by the existing
provenance path; units added to `hdf5code.PROVENANCE_UNITS`. Proposed names
(final list in M3, never renamed after release):

| Key | Unit | |
|---|---|---|
| `dose_method` | — | tier (`measured_chemistry`, …) |
| `dose_per_1e12_ph_mm2` | Gy | corrected; absent below the chemistry tier |
| `dose_upper_per_1e12_ph_mm2` | Gy | Eq. 10 bound; absent in the volume tier |
| `energy_density_per_1e12_ph_mm2` | J/cm3 | every tier |
| `absorbed_share` | — | μ_en−esc / μ_tot |
| `fluorescence_escape_share` | — | |
| `dose_Gy`, `dose_upper_Gy`, `energy_density_J_cm3` | Gy, Gy, J/cm3 | FX4 files with a beam area |
| `dose_rate_Gy_s` | Gy/s | |
| `dose_flux_ph_s`, `dose_photons`, `dose_beam_area_mm2`, `dose_exposure_s` | ph/s, —, mm2, s | inputs used (flux = mean on sample) |
| `dose_flux_model` | — | e.g. `"Igor IonChamber 3.4, N2, 60/17.5/17.5 mm"` |
| `dose_formula` | — | if given |
| `dose_warnings` | — | joined text |
| `dose_reason` | — | why nothing was computed |

The dose does not change I(Q): **no `REDUCTION_VERSION` bump**. A cached
reduction without dose keys is fine; they appear on the next reduction.

## 5. Tests (Matilda)

- The vendored files are the pyIrena files: a Matilda test cannot see
  pyIrena in CI, so the check is pyIrena's sync script (run before release,
  like `raised_buttons`). Matilda's own test: both files import with numpy +
  xraydb only, and `radiation_dose` imports with numpy only.
- Golden numbers from pyIrena (`api.calc_radiation_dose`, 2026-12-27), to
  pin the adapter end to end (21 keV, 1e13 ph/s, 0.64 mm², 1 s):

  | Inputs | `method` | dose_Gy | dose_upper_Gy | energy_density J/cm³ | escape share |
  |---|---|---|---|---|---|
  | H2O, T = 0.93, d = 1 mm | measured_chemistry | 2377.88 | 3659.26 | 2.3914 | 5.8e-7 |
  | density 1.0, T = 0.93, d = 1 mm | measured_density | — | 3680.00 | 3.6800 | — |
  | nothing, T = 0.93, d = 1 mm | measured_volume_only | — | — | 3.6800 | — |
  | ZrO2, T = 0.30, d = 0.05 mm | measured_chemistry | 102139 | 144184 | — | 0.2799 |
  | ZrO2 as above, escape off | measured_chemistry | 141841 | 144184 | — | — |

  Per 10¹² ph/mm²: divide dose_Gy by (1e13 × 1 s / 0.64 mm²) / 1e12 = 15.625.
- Adapter reads TestData/flyscan.h5 (T = 0.98644 → the T > 0.98 warning) and
  TestData/SAXS.hdf (slit keys) without error.
- `ion_chamber.py` reproduces the §4a golden table to 1e-5 relative, and
  N₂ results are unchanged by the Ar-edge fix (only Ar/air move, at < 24.6 keV).
- A dose failure (bad formula, xraydb missing — monkeypatch the import)
  leaves the reduction result identical and writes `dose_reason`.
- Provenance keys round-trip through `saveNXcanSAS` / `readMyNXcanSAS`;
  `test_smoke_reduction.py` still passes.

## 6. Phases

| Phase | What | Needs |
|---|---|---|
| P0 | pyIrena: `radiation_dose_tables.py`, delegation, sync script | — (pyIrena session) |
| M1 | xraydb dependency, `matilda/dose/` with the two vendored files, import tests | P0 |
| M2 | `ion_chamber.py` (§4a) + `sample_dose.py` adapter (§4b inputs, water default + guard): per-fluence and absolute dose; golden-number tests | P0 merged |
| M3 | Provenance keys in the reduced entry (daemon, GUI worker, MCP re-reduction all via `reduce.py`); `sample_formula` reduction parameter | M2 |
| M4 | Show it: reduction GUI results panel; MCP reduction summary (`matilda/mcp/tools.py`); `docs/` page | M3 |
| M5 | Running total per sample across USAXS/SAXS/WAXS (Q2 identity); optionally scaler-chain flux; revisit D6 | D6 |

Update `CLAUDE.md` §2 (new `matilda/dose/` row) and §4 when M1 lands;
CHANGELOG per phase.

## 7. Decisions

Decided (JIL, 2026-12-27): xraydb is a Matilda dependency; the method,
defaults and tiers are pyIrena's (fluorescence escape on, no assumed water
density, corrected dose headline with the Eq. 10 bound beside it).
**D1 decided:** flux from the FX4 I0 current through the Igor ion-chamber
model (§4a): N₂ at 1 atm, 60 mm active length, 17.5 mm dead length at each
end, 1 mil Kapton windows, no Be, air ignored.

**D2, D3, D3b, D5 decided** (JIL, 2026-12-27): see §4b. In short: the USAXS
slits give the beam for all techniques; the same I0 chamber is used
everywhere; the times come from per-format fields; the formula comes from
`entry/sample`, with water as the marked default.

Answered / still open (recommendation in brackets):

- **D4 Running total (JIL: wanted).** Sum per sample across USAXS + SAXS +
  WAXS. Needs a sample identity across files (Q2). [Per measurement in M3,
  total in M5.]
- **Q1 answered:** `xray_exposure_time` is the per-file shutter-open time;
  use it in every format, with the per-format times as the fallback (§4b).
- **Q2 answered:** same sample = name with the technique suffix
  (`_USAXS`, `_SAXS`, `_WAXS`) and the scan number stripped, in the same
  data folder, with the sample position as a check. Used for the D4 total (M5).
- **Q3 answered:** yes. Flag `lower_bound` when the apparent μ is more than
  2× water's μ (§4b).
- **D6 Cross-section systematic (§4a).** Keep the Igor model verbatim (it
  matches Igor/EPICS; flux probably 15–20 % high at 21 keV), or update to
  Elam photoabsorption + W = 34.8 eV + Compton deposition? [Verbatim for v1,
  with `dose_flux_model` recorded. Decide with a check: the Si photodiode at
  the blank's peak, or a calibrated diode.]

## 8. Progress

### 2026-12-27 — M1–M4 done

- **M1.** `xraydb>=4.5` in core `dependencies` (commented) and
  `environment.yml`. `matilda/dose/` holds the two vendored files (v1.0.0,
  copied by `sync_dose_modules.py --write --add` from pyIrena
  `fix/todo-items`; re-run the check once that branch is merged).
  `dose` is in the headless-subpackage guard of `tests/test_gui_qt_shim.py`.
- **M2.** `ion_chamber.py` reproduces the §4a golden table to < 3e-6
  (the table's own rounding). Ar-edge fix tested: N₂ unchanged, air at
  21 keV moves by the expected 1.37×. `sample_dose.py` reads §4b inputs
  from the raw file (read-only, opened after the converter closes its r+
  handle) and reproduces the §5 golden numbers within 2e-4 (H₂O 2377.92 Gy
  vs 2377.88; xraydb 4.6.2 here vs 4.5.8 in pyIrena's env).
- **M3.** All three converters call `add_dose_to_sample` just before
  `saveNXcanSAS`, so daemon, GUI and MCP all get it. New reduction
  parameters `sample_formula` and `sample_density` (all techniques).
  Units in `hdf5code.PROVENANCE_UNITS`. `ion_chamber` block in
  `config.py`; dict-valued config keys now merge per sub-key.
- **M4.** GUI status line (`dose 17.4 kGy (upper 26.8 kGy), water
  assumed`, warnings in the tooltip); MCP `matilda_reduce` results get a
  `dose` summary dict, `matilda_list_files` a one-line `dose`;
  `docs/radiation-dose.md`, `docs/configuration.md`, `docs/service.md`,
  `docs/mcp.md`, `docs/architecture.md`, re-reduction skill row.
- Tests: `tests/test_dose.py` (34 tests, incl. a real FX4 fly-scan
  reduction, the HDF5 round trip with units, and a forced dose failure
  that leaves I(Q) bit-identical).

**Final provenance keys (frozen from the first release that ships them):**
`dose_method`, `dose_Gy`, `dose_upper_Gy`, `dose_rate_Gy_s`,
`energy_density_J_cm3`, `dose_per_1e12_ph_mm2`,
`dose_upper_per_1e12_ph_mm2`, `energy_density_per_1e12_ph_mm2`,
`dose_reported_as` (`estimate` | `upper_bound` | `lower_bound`),
`dose_composition`, `dose_composition_assumed`, `dose_density`,
`dose_transmission`, `absorbed_share`, `fluorescence_escape_share`,
`dose_flux_ph_s`, `dose_photons`, `dose_beam_area_mm2`, `dose_exposure_s`,
`dose_time_source`, `dose_flux_model`, `dose_module_version`,
`dose_warnings`, `dose_reason`.

**Deviations from §4, with reasons:**

- `dose_formula` dropped: `dose_composition` + `dose_composition_assumed`
  (§4b) say the same and also cover the water default.
- `sample_density` added: the existing `density` parameter is the
  solid-frame density for `per_gram`, and the GUI always sends it (2.2) even
  when per_gram is off. The dose needs the bulk density in the beam.
- Added `dose_transmission` (on the theory path it differs from
  `transmission_used`), `dose_density`, `dose_module_version`.
- On the theory path (T_meas > 0.98) the fluorescence escape is computed
  with the calculated T. `measured_dose_inputs` alone would skip it for
  T ≥ 1, overstating the dose of a thin heavy sample by up to ~1.8×.
- xraydb's "Elam < 500 eV" UserWarning (light-element fluorescence lines)
  is silenced inside the dose call to keep the daemon log clean.

**Observed on the test files:**

- September 2026 SAXS/WAXS files carry `entry/sample/density = 1.0` as a
  writer placeholder (as do `concentration`, `volume_fraction`). It is read
  as given; with no formula it equals the water default, so no harm. With a
  formula and the placeholder, only the theory path (T > 0.98) uses it, and
  for a thin sample the dose there hardly depends on ρ. Worth making the
  SAXS/WAXS writers write NaN when unset, as the December fly scan does.
- December fly scan (`USAXS2026_12.h5`): N = 5.14e13 photons in 99.0 s
  (`xray_exposure_time`), dose 15.4 kGy (upper 23.7 kGy), water assumed,
  theory T = 0.901. With the scan intervals (90.5 s) it would be 14.1 kGy.

**Still open:**

- Confirm one §4a golden row against the Igor panel with N₂ (not done here;
  the numbers come from the Python port only).
- Check whether December SAXS/WAXS/step files carry
  `entry/sample/exposure/xray_exposure_time` (no such files in TestData).
- Install xraydb in the production env on usaxscontrol before deploying.
- Formula / bulk-density entry fields in the reduction GUI (the parameters
  exist; the GUI does not set them yet).
- M5: per-sample running total (Q2 identity), scaler-chain flux, D6.

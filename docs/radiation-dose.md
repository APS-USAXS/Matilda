# Radiation dose per measurement

Every calibrated USAXS, SAXS and WAXS reduction records the X-ray dose that
the measurement delivered to the sample. The daemon, the GUI and the MCP
server all record it, so users and agents can judge possible radiation
damage. The dose does not change I(Q).

The method belongs to pyIrena and is validated there against NIST tables.
Matilda carries byte-identical copies of its two modules and adds only the
code that reads the inputs from a scan file. Design record:
`plans/radiation_dose.md`.

## What is computed

Mean absorbed dose over the irradiated volume (Möller et al., *IUCrJ* 6,
794–803 (2019), Eq. 10, with (1 − T) corrected to the absorbed fraction):

    D = Φ · E · t · (1 − T) · r / (m · A)        r = (μ_en − μ_esc) / μ_tot

- **(1 − T)** is the attenuated fraction. Elastic and Compton photons mostly
  leave the sample, so only the share r ≈ 0.65 (water, 21 keV) is absorbed.
  The literal Eq. 10 (r = 1) is reported next to the dose as an **upper bound**.
- **μ_esc**: fluorescence that escapes through the sample faces is subtracted.
  This matters for heavy elements, up to 1.8× for thin ZrO₂ at 21 keV.
- **m**, the mass per area in the beam, is −ln T / (μ/ρ) when the
  composition is known. It does not depend on packing, so it is right for
  powders.
- **T > 0.98** (most USAXS samples): (1 − T) is dominated by its error, so T
  is calculated from the composition, density and measured thickness instead
  (`dose_method = theory`).

The inputs come from the raw file and from the reduction:

| Input | Fly scan | Step scan | SAXS / WAXS |
|---|---|---|---|
| beam W × H (USAXS slits, top-hat) | `metadata/uslit_h_gap`, `uslit_v_gap` | baseline `usaxs_slit_h_size`, `usaxs_slit_v_size` | `instrument/aperture/hsize`, `vsize` |
| I0 charge Σ I·t | Σ `flyScan/I0_total` × `sample_time` | Σ `data/I0` × dwell time | `Metadata/I0_current` × `control/preset` |
| time | `entry/sample/exposure/xray_exposure_time` when present (shutter open on the sample, transmission included), else the scan time | same | same |
| T, thickness | the values the reduction used (overrides included) | same | same |
| composition | `entry/sample/chemical_formula`, `density`, or the reduction parameters below | same | same |

**Photons on the sample** come from the FX4 I0 current through the ion-chamber
model of Igor's `IonChamber3.3.ipf`, the same calculator as the Igor panel
and EPICS. The model uses N₂ at 1 atm, 60 mm active and 17.5 mm dead length
at each end, and 1 mil Kapton windows (`ion_chamber` in
[configuration.md](configuration.md)). Scaler-chain files (before
2026-09-26) do not record the I0 current, so they get only the dose per
10¹² ph/mm².

## Composition: water unless you say otherwise

The sample's chemistry comes from `entry/sample/chemical_formula` and
`entry/sample/density`, set at the beamline. The reduction parameters
`sample_formula` and `sample_density` override both. A formula may be a
chemical formula (`ZrO2`, `C8H8`, `Ca10(PO4)6(OH)2`; D and T allowed) or
an xraydb material name (`kapton`, `water`). `sample_density` is the **bulk**
density in the beam, packing included. It is not the solid-frame density
used for `per_gram`.

**Without a formula, Matilda assumes water** (ρ = 1) and marks it:
`dose_composition = H2O`, `dose_composition_assumed = 1`, plus "water
assumed" in `dose_warnings`. The daemon runs unattended and must always give
a number. pyIrena's interactive calculator never assumes water.

For a strongly absorbing sample, the water assumption makes the mass in the
beam too large and the dose too small, about 30× too small for ZrO₂ at
21 keV. When the apparent μ (−ln T / d) is more than 2× water's, the dose is
flagged as a **lower bound** (`dose_reported_as = lower_bound`), with a
warning that gives the factor. The energy per volume (J/cm³) involves no
assumption about composition.

## What is written

These keys go into `sasprocess/sasnote` of the reduced entry. They are
added, never renamed, and their units are in the dataset's `units` attribute:

| Key | Unit | Meaning |
|---|---|---|
| `dose_method` | — | `measured_chemistry`, `theory`, `measured_density` or `measured_volume_only` |
| `dose_Gy` | Gy | Absorbed dose of this measurement (FX4 files with a beam size) |
| `dose_upper_Gy` | Gy | Literal Eq. 10 upper bound |
| `dose_rate_Gy_s` | Gy/s | Dose rate |
| `energy_density_J_cm3` | J/cm3 | Absorbed energy per irradiated volume; ÷ ρ [g/cm³] = kGy |
| `dose_per_1e12_ph_mm2` | Gy | Dose per 10¹² ph/mm² (every file; needs no flux) |
| `dose_upper_per_1e12_ph_mm2` | Gy | Upper bound per 10¹² ph/mm² |
| `energy_density_per_1e12_ph_mm2` | J/cm3 | Energy per volume per 10¹² ph/mm² |
| `dose_reported_as` | — | `estimate`, `upper_bound` (no composition tables) or `lower_bound` (water guard) |
| `dose_composition`, `dose_composition_assumed` | — | Formula used; 1 when water was assumed |
| `dose_density` | g/cm3 | Density used (theory path and upper bound) |
| `dose_transmission` | — | T used for (1 − T); differs from `transmission_used` on the theory path |
| `absorbed_share`, `fluorescence_escape_share` | — | r = (μ_en − μ_esc)/μ_tot and μ_esc/μ_en |
| `dose_flux_ph_s`, `dose_photons` | 1/s, — | Mean flux on the sample, photons in `dose_exposure_s` |
| `dose_beam_area_mm2`, `dose_exposure_s` | mm2, s | Beam area and time used |
| `dose_time_source` | — | `xray_exposure_time` or `scan_intervals` |
| `dose_flux_model` | — | e.g. `Igor IonChamber 3.4, N2, 60/17.5/17.5 mm` |
| `dose_module_version` | — | Version of the vendored pyIrena dose method |
| `dose_warnings` | — | Plain-language warnings |
| `dose_reason` | — | Why nothing was computed |

The GUI shows the dose in the status line after each file, with the warnings
in its tooltip. MCP `matilda_reduce` returns a `dose` summary per file, and
`matilda_list_files` returns a one-line `dose` per file.

A failure in the dose calculation never stops a reduction. It writes
`dose_reason`, logs a warning, and leaves I(Q) exactly as it would be
without the dose. Without xraydb, the dose falls back to the tiers that
need no tables (upper bound from the density, or energy per volume).

## Accuracy

- The usual ±20 % on dose estimates applies. This is a physical dose only:
  dose-rate effects, heating and convection are not modelled.
- **The flux is probably 15–20 % high at 21 keV.** The ion-chamber model is
  kept verbatim so that it matches Igor and EPICS. Its McMaster N
  photoabsorption is about 11 % below modern tables, W(N₂) = 36.3 eV is
  used rather than 34.8 eV, and Compton deposition in the gas is ignored.
  This is open item D6 in the plan, to be settled by a check against a
  calibrated diode.
- One deliberate fix to the Igor code: argon and air fills use the correct
  Ar K-edge branch. Igor compares ln(E) with the edge energy, so its flux
  for air at 21 keV is 1.37× too high. N₂ is not affected.

## Maintenance

`matilda/dose/radiation_dose.py` and `radiation_dose_tables.py` are copies.
**Never edit them here.** Edit pyIrena's, bump its `__version__`, run
pyIrena's tests, then:

```bash
python ~/GitHub/pyirena/scripts/sync_dose_modules.py           # check
python ~/GitHub/pyirena/scripts/sync_dose_modules.py --write   # refresh the copies
```

Run the check before every release, as for `raised_buttons.py`.

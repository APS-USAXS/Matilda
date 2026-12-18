# EPICS Process Variables (PVs) Reference

> Moved from aievaluator (`instructions/`) on 2026-12-18 when its checks were
> ported into `matilda.instrument`. Reference material: PV names and values
> may change after recommissioning; the checks themselves read their PVs and
> limits from `matilda/instrument/usaxs_12ide.json`, not from this file.

## SAFETY POLICY

**ALL PV ACCESS IS READ-ONLY.** The instrument is in live user operation.
Never write to any PV without explicit user approval.

## Beamline Context

12-ID is a canted beamline: **B station** and **E station** run simultaneously and independently.
This AI evaluator covers **E station (USAXS)** only. Never monitor or act on B-station PVs.

E station was created by merging two former stations (C and D), so PV prefixes `12idc:` and `12idd:`
still appear in E-station hardware — this is normal.

## PV Prefix Guide

| Prefix | System |
| ------ | ------ |
| `XFD:` | APS global (storage ring) |
| `PA:12ID:` | APS Personnel Safety / shutter interlocks |
| `12ida2:` | A-hutch beamline (monochromator, mirrors, etc.) |
| `12idc:` / `12idd:` | E-station devices (legacy prefix from C+D merge, both now in E station) |
| `12idPyFilter:` | Filter system (non-standard prefix) |
| `usxLAX:` | USAXS instrument IOC (primary) |
| `usxRIO:` | USAXS RIO motor controller |
| `usxAERO:` | USAXS AERO motors |

---

## Storage Ring

| PV | Description | Good value | Notes |
| -- | ----------- | ---------- | ----- |
| `XFD:srCurrent` | APS storage ring beam current | > 1 mA | 0 = no beam |

---

## Shutters and Beam Status

| PV | Description | Good value | Notes |
| -- | ----------- | ---------- | ----- |
| `12ida2:AShtr:Enable` | A shutter enable | 1 | Prerequisite for A shutter to open |
| `PA:12ID:STA_A_BEAMREADY_PL.VAL` | A shutter beam ready (auto-opener) | 1 = open | Canted beamline, opens automatically. If enabled but closed >60s → likely EPS problem, warn user |
| `PA:12ID:STA_C_BEAMREADY_PL.VAL` | E-station shutter beam ready | 1 = open | Experimental hutch shutter for E station |
| `PA:12ID:STA_A_FES_OPEN_PL.VAL` | Front End Shutter (FES) open status | 1 = open | APS front-end shutter |

**Ignored / out of scope:**
`PA:12ID:STAB_SBS_OPEN_PL.VAL` — B station shutter. B and E run concurrently; we never monitor or control B-station PVs.

---

## Undulator (Insertion Device)

| PV | Description | Notes |
| -- | ----------- | ----- |
| `S12ID:USID:EnergySetC.VAL` | Undulator energy setpoint | keV |
| `S12ID:USID:HarmonicValueC` | Undulator harmonic | 1, 3, or 5 |

**Undulator–Monochromator energy matching rules:**

The undulator energy (`S12ID:USID:EnergySetC.VAL`) must be −5 … +100 eV from the monochromator energy
(`12ida2:EnCalc`), i.e. above it, with 5 eV allowed for readback precision. The exact offset depends on
energy and harmonic. If the offset is outside this range, flux will be very low — report to user.

**Harmonic validity rules** (based on monochromator energy):

| Mono energy | Valid harmonics | Notes |
| ----------- | --------------- | ----- |
| < 11 keV | 1 only | |
| 11–24.9 keV | 3 only | Harmonic 5 too high for this energy range |
| ≥ 25 keV | 3 or 5 | Both valid |

If harmonic is inconsistent with energy, or the energy offset is wrong → low flux → warn user.

---

## A-Hutch Optics (Monochromator and Mirror)

| PV | Description | Good value | Notes |
| -- | ----------- | ---------- | ----- |
| `12ida2:EnCalc` | Monochromator energy readback | experiment-specific | keV |
| `12ida2:table1.Y` | Horizontally reflecting mirror stripe position | see notes | mm |
| `12ida2:BK9205B:1:Watts` | Mirror heater power | (nominal) | Watts |

**Mirror stripe interpretation (`12ida2:table1.Y`):**

| Y position | Mirror stripe | Typical energy range |
| ---------- | ------------- | -------------------- |
| ~0 mm | Silicon | ≤ 12 keV (mirror angle 2 mrad) |
| ~+10 mm | Platinum | High energy |
| ~-10 mm | Rhodium | High energy |

---

## Upstream Flux Monitor (Diamond Window Diode on Uniblitz)

Diode mounted on diamond window of Uniblitz shutter → SR570 current amplifier → VSC counter.
This gives upstream flux before the experiment. Useful for diagnosing flux problems.

| PV | Description | Notes |
| -- | ----------- | ----- |
| `usxLAX:vsc:c2_cts1.B` | Diamond window diode counts/sec | Raw VSC counts |
| `12idc:A2sens_num.VAL` | SR570 sensitivity number (0–8) | See table below |
| `12idc:A2sens_unit.VAL` | SR570 sensitivity unit (0–3) | See table below |

**SR570 sensitivity number (`12idc:A2sens_num.VAL`):**

| Value | Multiplier |
| ----- | ---------- |
| 0 | 1 |
| 1 | 2 |
| 2 | 5 |
| 3 | 10 |
| 4 | 20 |
| 5 | 50 |
| 6 | 100 |
| 7 | 200 |
| 8 | 500 |

**SR570 sensitivity unit (`12idc:A2sens_unit.VAL`):**

| Value | Unit |
| ----- | ---- |
| 0 | pA/V |
| 1 | nA/V |
| 2 | uA/V |
| 3 | mA/V |

**Flux normalization:** all count rates are normalized to an equivalent at 200 nA/V:
`normalized = raw_counts × (sensitivity_nA_per_V / 200)`

**Expected values (to be refined with more data — energy-dependent):**

| Setup | Sensitivity | Raw counts/sec | Normalized equiv |
| ----- | ----------- | -------------- | ---------------- |
| Diamond window (current) | 200 nA/V | ~13k | ~13k |
| USAXS large-beam typical | 100–200 nA/V | 80k–130k | 40k–130k |

If normalized flux is unexpectedly low, possible causes (in order to check):
1. Beam off or A/E-station shutter closed
2. Amplifier gain wrong for current beam conditions
3. Undulator/monochromator energy mismatch
4. Filters inserted with too much attenuation
5. Optics problem (mono, mirrors misaligned)

---

## E-Station Fast Shutter

| PV | Description | Good value | Notes |
| -- | ----------- | ---------- | ----- |
| `12idc:uniblitz:shutter:open` | Uniblitz fast shutter open status | 1 = open | Controls beam exposure during data collection |

---

## Filter System

| PV | Description | Good value | Notes |
| -- | ----------- | ---------- | ----- |
| `12idPyFilter:FL1:transmission_RBV` | Filter set transmission readback | 0–1 | Fraction of beam transmitted through filters |

---

## USAXS Instrument Status (usxLAX:)

### Beam / Measurement State

| PV | Description | Good value | Notes |
| -- | ----------- | ---------- | ----- |
| `usxLAX:SAXS:USAXSSAXSMode` | USAXS/SAXS mode selector | mode-dependent | Indicates active measurement mode |
| `usxLAX:dataColInProgress` | Data collection in progress | 0 or 1 | 1 = scan running |
| `usxLAX:blCalc:userCalc1.VAL` | Beam-in-hutch state calculation | nonzero = beam | Used by Bluesky and visualizations to decide if beam is present in hutch |
| `usxLAX:userStringCalc10.VAL` | Shutter status display string | | Human-readable shutter state |
| `usxLAX:allstop` | LAX emergency stop | 0 = normal | 1 = all LAX motors stopped |
| `usxAERO:allstop` | AERO emergency stop | 0 = normal | 1 = all AERO motors stopped |

**Note:** `usxLAX:userCalc4.VAL` is a legacy duplicate of `blCalc:userCalc1.VAL` with slightly different logic; scheduled for removal. Do not rely on it.

### Detector Signals

| PV | Description | Good value | Notes |
| -- | ----------- | ---------- | ----- |
| `usxLAX:USAXS:Q` | USAXS Q value | scan-dependent | Scattering vector (1/Angstrom) |
| `usxLAX:USAXS:I` | USAXS scattered intensity | > 0 during scan | Counts |
| `usxLAX:USAXS:I0` | I0 — incident beam monitor | > 0 with beam | Counts |
| `usxLAX:USAXS:I00` | I00 — secondary beam monitor | > 0 with beam | Counts |
| `usxLAX:USAXS:I000` | I000 — tertiary beam monitor | > 0 with beam | Counts |
| `usxLAX:USAXS:upd` | Upstream photodiode | > 0 with beam | Counts |
| `usxLAX:USAXS:trd` | Transmission diode | > 0 with beam | Counts |

### Amplifier Gains

| PV | Description | Notes |
| -- | ----------- | ----- |
| `usxLAX:pd01:seq01:gain` | PD01 (USAXS Femto Amplifier 300) gain | Auto-ranging |
| `usxLAX:pd01:seq02:reqrange` | PD01 requested range | |
| `usxLAX:pd02:seq01:gain` | PD02 (USAXS Femto Amplifier 200) gain | |
| `usxLAX:pd03:seq01:gain` | PD03 (I0 amplifier) gain | |
| `usxLAX:pd05:seq01:gain` | PD05 (TR diode amplifier) gain | |

### VSC Counter Channels

| PV | Description | Notes |
| -- | ----------- | ----- |
| `usxLAX:vsc:c0_cts1.B` | VSC I0 counts | |
| `usxLAX:vsc:c0_cts1.D` | VSC UPD counts | |
| `usxLAX:vsc:c0_cts2.A` | VSC TRD counts | |

### Monochromator 2nd Crystal Feedback (FBE)

| PV | Description | Notes |
| -- | ----------- | ----- |
| `usxLAX:fbe:omega.OVAL` | 2nd crystal feedback output value | |
| `usxLAX:fbe:omega.DRVL` | Lower drive limit | |
| `usxLAX:fbe:omega.DRVH` | Upper drive limit | |
| `usxLAX:fbe:omega.FBON` | Feedback on/off | Intentionally toggles during data collection — not a status indicator |

**Note:** `usxLAX:fbe:omega` is the monochromator 2nd crystal feedback (should be in a different IOC, not yet moved).
`FBON` switches off during USAXS data collection and back on between geometries — this is normal behavior, not a fault.

### Calibration Reports

| PV | Description | Notes |
| -- | ----------- | ----- |
| `usxLAX:USAXS:CalibrationReport` | USAXS calibration report string | Human-readable |
| `usxLAX:WAXS:CalibrationReport` | WAXS calibration report string | Human-readable |

### IOC Health

| PV | Description | Good value | Notes |
| -- | ----------- | ---------- | ----- |
| `usxLAX:IOC_CPU_LOAD` | USAXS IOC CPU load | < 80% | |
| `usxLAX:bootComplete` | IOC boot completion flag | 1 = done | |

### Environmental Monitoring

| PV | Description | Notes |
| -- | ----------- | ----- |
| `usxLAX:adam1:rtd0.VAL` | Hutch temperature (RTD) | Permanent — always wired |
| `usxLAX:12IDE_temperature` | E-station hutch temperature (alternate) | |
| `usxLAX:12IDE_humidity` | E-station hutch humidity | |
| `usxLAX:adam1:rtd1–5.VAL` | RTD sensors 1–5 | Available for user experiments; not permanently assigned |
| `usxLAX:adam2:tc0–5.VAL` | Thermocouple sensors 0–5 | Available for user experiments; not permanently assigned |

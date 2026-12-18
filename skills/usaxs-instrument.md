# 12-ID-E / USAXS instrument — always-loaded digest

The trimmed digest of the long-form reference in Matilda's
`docs/instrument/*.md` (beamline overview, PV reference, parameter
reference, status guide). Reach for those for anything not covered here: full
PV lists, energy-dependent stage and detector positions, calibration values.
This digest exists so that the results of Matilda's instrument checks can be
read without a lookup on every turn.

Matilda's instrument checks: MCP tools `matilda_instrument_status` (group
`beam`, `energy`, `flux` or `all`) and `matilda_fitness_report`; tune verdicts
in `matilda_list_scans`. Command line: `matilda-instrument check | fitness |
tunes | doctor`. (Moved from aievaluator, which is being retired.)

## Identity and scope

- **12-ID-E**, USAXS (Ultra-Small Angle X-ray Scattering), APS, Argonne.
- 12-ID is **canted**: **B station** and **E station** run simultaneously
  and independently. This covers **E station only** — never reason about,
  monitor, or suggest acting on B-station PVs (e.g.
  `PA:12ID:STAB_SBS_OPEN_PL.VAL`).
- E station was formed by merging former C and D stations, so `12idc:` and
  `12idd:` PV prefixes still appear on E-station hardware. That is normal,
  not a sign of misconfiguration.
- **All PV access is read-only.** The instrument is in live user operation;
  never suggest writing a PV without explicit user approval — even though
  Matilda's checks only ever read.

## Reading a result

- Each finding is `ok`, `problem` (an instrument finding), `info` (reported,
  not judged) or `unreadable` (PV not connected, no value, undecodable).
- Overall `unreachable` means PVs could not be read — a Channel Access or IOC
  problem, **not** "the beam is down". Say so; do not report an instrument
  fault.
- Every finding carries its `limits`; quote them instead of guessing a
  threshold.
- Limits are being revised during commissioning for the next cycle. A
  `problem` right at a limit (e.g. guard-slit X 16.14 mm vs 12–16 mm) may be
  a limit that needs updating rather than an instrument fault — mention that
  possibility.

## PV prefix guide

| Prefix | System |
|---|---|
| `XFD:` | APS global (storage ring) |
| `PA:12ID:` | APS Personnel Safety / shutter interlocks |
| `12ida2:` | A-hutch beamline (monochromator, mirrors, etc.) |
| `12idc:` / `12idd:` | E-station devices (legacy C+D merge prefix) |
| `12idPyFilter:` | Filter system |
| `usxLAX:` | USAXS instrument IOC (primary) |
| `usxRIO:` | USAXS RIO motor controller |
| `usxAERO:` | USAXS AERO motors |

## Energy matching (group `energy`)

The undulator energy must sit −5 … +100 eV from the monochromator energy
(above it; 5 eV allowed for readback precision). Harmonic validity depends on
mono energy:

| Mono energy | Valid harmonics |
|---|---|
| < 11 keV | 1 only |
| 11–24.9 keV | 3 only |
| ≥ 25 keV | 3 or 5 |

Either the offset being out of range or the harmonic being wrong for the
current energy produces the same symptom: **very low flux**, with no other
obvious indicator (shutters open, beam current normal). The energy check
catches this directly instead of leaving it to be inferred from flux alone.

Mirror stripe (`12ida2:table1.Y`) selects the reflecting coating for the
current energy band: |Y| < 3 mm = Silicon (≤ 12 keV), ~+10 mm = Platinum,
~−10 mm = Rhodium (both high-energy). A stripe wrong for the current energy
also degrades flux and quality without a hard fault.

## Flux (group `flux`)

Upstream flux comes from a diamond-window diode read through an SR570
current amplifier into a VSC counter, normalised to a 200 nA/V-equivalent
count rate: `normalized = raw_counts × (sensitivity_nA_per_V / 200)`. The
thresholds (500 near zero, 5 000 low) are placeholders, not calibrated per
energy. If normalised flux is unexpectedly low, check in this order:
beam/shutter state, amplifier gain setting, undulator/mono energy mismatch,
inserted filters, then optics alignment.

## Tune scans

The instrument re-aligns itself every 5–10 minutes via short Bluesky scans,
each fitting a peak in one motor, stored in the `usaxs_MongoDB` Tiled
catalog.

**Automated** (run every cycle): `tune_mr` (mono crystal), `tune_ar`
(analyzer crystal), `tune_a2rp` (fine analyzer piezo).
**Manual** (on demand): `tune_dx`, `tune_dy` (sample/detector position),
`find_ar`, `find_mr`, `find_a2rp` (coarse searches, used when a tune cannot
find a peak).

A scan is `bad` when: `exit_status != success` (aborted/crashed — check
Bluesky/IOC); `snr < 5` (no peak above noise — beam may be lost, or the
motor is at the wrong position); `fwhm` exceeds half the scanned range (no
clear peak shape); or the peak sits within 5% of the scan edge (the tune
window is mis-centred and needs re-centring, not just a re-run). Persistent
bad tunes across a cycle, rather than one-off bad scans, point at alignment
drift or a beam problem rather than statistical noise. `center` is the
instrument's own centroid (apstools `lineup2`), the value the tune moves to.

## Known quirks — do not read these as faults

- `usxLAX:fbe:omega.FBON` (2nd-crystal feedback) intentionally toggles off
  during USAXS data collection and back on between geometries. Not a status
  indicator.
- `usxLAX:userCalc4.VAL` is a legacy duplicate of
  `usxLAX:blCalc:userCalc1.VAL` (beam-in-hutch calc) with slightly different
  logic and is scheduled for removal — prefer `blCalc:userCalc1.VAL`.
- `usxLAX:USAXS:UseSpecificTuneLocation` does not respond; the working PV is
  `usxLAX:UseSpecificTuneLocation` (`1` = yes).
- If `PA:12ID:STA_A_BEAMREADY_PL.VAL` is enabled but stays closed for more
  than ~60 s, that points at an EPS problem worth flagging to the user rather
  than waiting it out.
- Guard slits far out of the beam (X < −100 mm) mean another experiment is
  using the station; at |X| < 5 mm the instrument is looking at the direct
  beam (alignment). Both are reported as `info`, not faults.

## Everything else

Exact PV names and limits for every check live in Matilda's instrument
definition (`matilda/instrument/usaxs_12ide.json`, local changes in
`~/.matilda/instrument.json`); each finding also states its own limits.
Energy-dependent setpoints (crystal centres, stage positions, detector
calibration) and the complete PV reference are in `docs/instrument/*.md`.
For arbitrary PV reads beyond the checks, use the `epics-mcp` server.

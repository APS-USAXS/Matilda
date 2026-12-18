# 12-IDE Beamline Overview

> Moved from aievaluator (`instructions/`) on 2026-12-18 when its checks were
> ported into `matilda.instrument`. Reference material: PV names and values
> may change after recommissioning; the checks themselves read their PVs and
> limits from `matilda/instrument/usaxs_12ide.json`, not from this file.

## Purpose
This document describes the 12-IDE beamline at the Advanced Photon Source (APS) and provides context for AI-assisted status evaluation.

## Beamline Identity
- **Sector**: 12-ID-E
- **Instrument**: USAXS (Ultra-Small Angle X-ray Scattering)
- **Facility**: Advanced Photon Source (APS), Argonne National Laboratory

## Key Subsystems

### X-ray Optics
- Monochromator: selects X-ray energy
- Slits: define beam size
- Mirrors: focus and filter beam

### USAXS Instrument
- Analyzer crystals (Bonse-Hart type)
- Sample stage
- Detector systems

### Hutch and Safety
- Hutch interlocks (PSS - Personnel Safety System)
- Beam shutters (FE shutter, PPS shutter)
- Search buttons and radiation monitors

## EPICS Control System
All beamline components are controlled via EPICS (Experimental Physics and Industrial Control System).
PV (Process Variable) names follow the pattern: `sector:subsystem:component`

## Status Evaluation Goals
1. Check beam availability and quality
2. Verify instrument is ready for measurements
3. Monitor detector health
4. Check safety system interlocks
5. Assess motor positions and limits

## Notes
- Add specific PV names as they are provided
- Add known good/bad value ranges as they are established
- Update with instrument-specific knowledge over time

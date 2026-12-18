# USAXS Instrument Parameters — PV Reference

> Moved from aievaluator (`instructions/`) on 2026-12-18 when its checks were
> ported into `matilda.instrument`. Reference material: PV names and values
> may change after recommissioning; the checks themselves read their PVs and
> limits from `matilda/instrument/usaxs_12ide.json`, not from this file.

Source screen: `/net/s12dserv/xorApps/epics/screens/usaxs/usaxs/usaxs_parameters_all.ui`

Values captured **2026-03-26** — these represent a **21 keV standard USAXS setup**,
the most common operating configuration.

**NOTE:** Many of these values are energy-dependent and change when the X-ray energy
is changed. Values marked with *(energy-dep)* are expected to differ at other energies.
Do not use these as pass/fail thresholds without knowing the current energy.

---

## 1. Scan Parameters (USAXS)

| PV | Description | 21 keV value |
|----|-------------|-------------|
| `usxLAX:USAXS:CountTime` | Count time per point (s) | 0.3 |
| `usxLAX:USAXS:NumPoints` | Number of scan points (step mode) | 300 |
| `usxLAX:USAXS:MinStep` | Minimum angular step (deg) | 2.5e-5 |
| `usxLAX:USAXS:MinStepTraj` | Minimum step for fly scan (deg) | 2.5e-5 |
| `usxLAX:USAXS:StartOffset` | Q start offset (1/Å) | -0.0003 |
| `usxLAX:USAXS:Finish` | Q end value (1/Å) | 0.3 |
| `usxLAX:USAXS:Prescaler_Wait.VAL` | Prescaler wait time (s) | 0.05 |
| `usxLAX:USAXS:UATerm` | UA term (1/Å²) | 1.0 |
| `usxLAX:USAXS:UPDsize` | UPD size parameter | 4.95 |
| `usxLAX:USAXS:Sample_Y_Step.VAL` | Sample Y step between scans (mm) | 0.0 |
| `usxLAX:USAXS:TR_MeasurePinTrans` | Measure pin transmission flag | 1 (yes) |

---

## 2. Fly Scan Parameters (USAXS)

| PV | Description | 21 keV value |
|----|-------------|-------------|
| `usxLAX:USAXS:FS_NumberOfPoints` | Number of fly scan points | 200 |
| `usxLAX:USAXS:FS_ScanTime` | Fly scan duration (s) | 90.0 |
| `usxLAX:USAXS:FS_OrderNumber` | Fly scan order | 1 |
| `usxLAX:USAXS:FS_AmpR1BlockTime` | Amplifier range 1 block time (s) | 0.02 |
| `usxLAX:USAXS:FS_AmpR2BlockTime` | Amplifier range 2 block time (s) | 0.02 |
| `usxLAX:USAXS:FS_AmpR3BlockTime` | Amplifier range 3 block time (s) | 0.03 |
| `usxLAX:USAXS:FS_AmpR4BlockTime` | Amplifier range 4 block time (s) | 0.1 |
| `usxLAX:USAXS:FS_AmpR5BlockTime` | Amplifier range 5 block time (s) | 0.4 |
| `usxLAX:USAXSfly:arMaxSpeed` | AR fly max speed (deg/s) | 0.24581 *(energy-dep)* |
| `usxLAX:USAXSfly:axMaxSpeed` | AX fly max speed (mm/s) | 1.01825 *(energy-dep)* |
| `usxLAX:USAXSfly:dxMaxSpeed` | DX fly max speed (mm/s) | 4.64873 *(energy-dep)* |
| `usxAERO:pm1:NumPulsePositions` | Aerotech PSO pulse count | 8000 |
| `usxAERO:pm1:PulseDir` | PSO pulse direction | 1 (Pos) |
| `usxAERO:pm1:PulseMode` | PSO pulse mode | 1 (Array) |
| `usxLAX:3820:NuseAll` | Scaler NuseAll | 8000 |

---

## 3. Analyzer Crystal Centers  *(energy-dependent)*

These are the AR/MR and ASR/MSR crystal angle centers used for USAXS alignment.
Values shift with energy.

| PV | Description | 21 keV value |
|----|-------------|-------------|
| `usxLAX:USAXS:ARcenter.VAL` | AR crystal center (deg) | 8.848073 |
| `usxLAX:USAXS:MRcenter.VAL` | MR crystal center (deg) | 8.847180 |
| `usxLAX:USAXS:ASRcenter.VAL` | ASR crystal center (deg) | 22.572815 |
| `usxLAX:USAXS:MSRcenter.VAL` | MSR crystal center (deg) | 24.762728 |

---

## 4. Tune Parameters

| PV | Description | 21 keV value |
|----|-------------|-------------|
| `usxLAX:RunPreUSAXStuneNext` | Force tune before next scan | 0 (No) |
| `usxLAX:RunPreUSAXStuneOnQdo` | Auto-tune on CollectData | 1 (Run) |
| `usxLAX:ReqNumScansBetweenTune` | Scans between auto-tunes | 15 |
| `usxLAX:ReqTimeBetweenTune` | Time between auto-tunes (s) | 600 |
| `usxLAX:NumScansFromLastTune` | Scans since last tune | 7 |
| `usxLAX:EPOCHTimeOfLastTune` | Epoch time of last tune | 1773665728 |
| `usxLAX:UseSpecificTuneLocation` | Use specific tune location | 1 (yes) |
| `usxLAX:preUSAXStuneSX` | Tune sample X position (mm) | 170.0 |
| `usxLAX:preUSAXStuneSY` | Tune sample Y position (mm) | 54.5 |
| `usxLAX:USAXS:tune_ar_range` | AR tune range (deg) | 0.0008 *(energy-dep)* |
| `usxLAX:USAXS:tune_mr_range` | MR tune range (deg) | 0.0035 *(energy-dep)* |
| `usxLAX:USAXS:tune_a2rp_range` | A2RP tune range (V) | 6.0 |
| `usxLAX:USAXS:tune_m2rp_range` | M2RP tune range (V) | 7.0 |
| `usxLAX:USAXS:tune_asrp_range` | ASRP tune range (V) | 3.0 |
| `usxLAX:USAXS:tune_msrp_range` | MSRP tune range (V) | 3.0 |
| `usxLAX:USAXS:tune_dx_range` | DX tune range (mm) | 6.0 |
| `usxLAX:USAXS:tune_dy_range` | DY tune range (mm) | 6.0 |

---

## 5. Stage / Mode Positions  *(energy-dependent)*

Positions for moving stages in and out of beam. Values depend on energy
because the diffraction geometry shifts with energy.

### USAXS mode (ax stage — analyzer X)
| PV | Description | 21 keV value |
|----|-------------|-------------|
| `usxLAX:ax_in` | AX in-beam position (mm) | 15.95 |
| `usxLAX:ax_out` | AX parked position (mm) | -265.0 |
| `usxLAX:ay_in.VAL` | AY in-beam position (mm) | 47.0 |
| `usxLAX:SAXS:USAXSSAXSMode` | Current mode | 2 (USAXS in beam) |

### SAXS stage positions
| PV | Description | 21 keV value |
|----|-------------|-------------|
| `usxLAX:SAXS_x_in.VAL` | SAXS X in-beam position (mm) | 15.95 |
| `usxLAX:SAXS_y_in` | SAXS Y in-beam position (mm) | 0.0 |
| `usxLAX:SAXS_y_out` | SAXS Y parked position (mm) | 145.0 |
| `usxLAX:SAXS_z_in` | SAXS Z in-beam position (mm) | -250.0 |
| `usxLAX:SAXS_z_out` | SAXS Z parked position (mm) | -170.0 |

### WAXS stage positions
| PV | Description | 21 keV value |
|----|-------------|-------------|
| `usxLAX:WAXS_x_in` | WAXS X in-beam position (mm) | -395.0 |
| `usxLAX:WAXS_x_out` | WAXS X parked position (mm) | -20.0 |

### Imaging stage positions
| PV | Description | 21 keV value |
|----|-------------|-------------|
| `usxLAX:USAXS_Img:ax_in` | Imaging AX in-beam position (mm) | -305.0 |
| `usxLAX:USAXS_Img:waxs_x_in` | Imaging WAXS X in-beam (mm) | 0.0 |

---

## 6. Detector Positions  *(energy-dependent)*

### USAXS diode detector
| PV | Description | 21 keV value |
|----|-------------|-------------|
| `usxLAX:USAXS:Diode_dx` | USAXS diode X in-beam (mm) | 88.30 |
| `usxLAX:USAXS:Diode_dx.VAL` | USAXS diode DX0 setpoint (mm) | 88.30 |
| `usxLAX:USAXS:Diode_dx_out` | USAXS diode X parked (mm) | 0.0 |
| `usxLAX:USAXS:Diode_dy` | USAXS diode Y position (mm) | -1.044 |
| `usxLAX:USAXS:Diode_dy.VAL` | USAXS diode DY setpoint (mm) | -1.044 |

### CCD / camera
| PV | Description | 21 keV value |
|----|-------------|-------------|
| `usxLAX:USAXS:CCD_dx` | CCD X offset (mm) | 30.34 |
| `usxLAX:USAXS:CCD_dy` | CCD Y offset (mm) | 0.05 |

### Laser
| PV | Description | 21 keV value |
|----|-------------|-------------|
| `usxLAX:USAXS:Laser_dx` | Laser X offset (mm) | -60.3 |
| `usxLAX:USAXS:Laser_dy` | Laser Y offset (mm) | 98.0 |

### BlackFly camera
| PV | Description | 21 keV value |
|----|-------------|-------------|
| `usxLAX:USAXS:BlackFly_dx` | BlackFly X offset (mm) | 0.0 |
| `usxLAX:USAXS:BlackFly_dy` | BlackFly Y offset (mm) | 0.0 |

---

## 7. Geometry / Distances  *(energy-dependent)*

| PV | Description | 21 keV value |
|----|-------------|-------------|
| `usxLAX:USAXS:SDD` | USAXS sample-to-detector distance (mm) | 1082.0 |
| `usxLAX:USAXS:SAD` | USAXS sample-to-analyzer distance (mm) | 237.0 |
| `usxLAX:WavelengthSpread` | Wavelength spread (Δλ/λ) | 8e-5 |

---

## 8. Slit Aperture Setpoints

Stored setpoints for the various slit modes. "ap" = aperture (opening size).

| PV | Description | 21 keV value |
|----|-------------|-------------|
| `usxLAX:USAXS_hslit_ap` | USAXS H slit aperture (mm) | 1.0 |
| `usxLAX:USAXS_vslit_ap` | USAXS V slit aperture (mm) | 1.0 |
| `usxLAX:USAXS_hgslit_ap` | USAXS H guard slit aperture (mm) | 1.2 |
| `usxLAX:USAXS_vgslit_ap` | USAXS V guard slit aperture (mm) | 1.2 |
| `usxLAX:SAXS_hslit_ap` | SAXS H slit aperture (mm) | 0.2 |
| `usxLAX:SAXS_vslit_ap` | SAXS V slit aperture (mm) | 0.8 |
| `usxLAX:SAXS_hgslit_ap` | SAXS H guard slit aperture (mm) | 1.2 |
| `usxLAX:SAXS_vgslit_ap` | SAXS V guard slit aperture (mm) | 1.2 |
| `usxLAX:GSlit1H:size` | Guard slit 1 H size (mm) | 1.2 |
| `usxLAX:GSlit1V:size` | Guard slit 1 V size (mm) | 1.2 |
| `usxLAX:m58:c1:m7.VAL` | Beam defining slit V size setpoint (mm) | 0.800 |
| `usxLAX:m58:c1:m8.VAL` | Beam defining slit H size setpoint (mm) | 0.700 |

---

## 9. Filters

Filters are encoded as integers (number of filter units inserted).
0 = no filter.

| PV | Description | 21 keV value |
|----|-------------|-------------|
| `usxLAX:USAXS:Scan_Al_Filter` | USAXS scan Al filter | 0 |
| `usxLAX:USAXS:Scan_Ti_Filter` | USAXS scan Ti filter | 0 |
| `usxLAX:USAXS:Img_Al_Filter` | Imaging Al filter | 36 |
| `usxLAX:USAXS:Img_Ti_Filter` | Imaging Ti filter | 0 |
| `usxLAX:USAXS:BlackFly_Al_Filter` | BlackFly Al filter | 42 |
| `usxLAX:USAXS:BlackFly_Ti_Filter` | BlackFly Ti filter | 0 |
| `usxLAX:SAXS:Exp_Al_Filter.VAL` | SAXS exposure Al filter | 0 |
| `usxLAX:SAXS:Exp_Ti_Filter.VAL` | SAXS exposure Ti filter | 0 |
| `usxLAX:WAXS:Exp_Al_Filter.VAL` | WAXS exposure Al filter | 0 |
| `usxLAX:WAXS:Exp_Ti_Filter.VAL` | WAXS exposure Ti filter | 0 |

---

## 10. SAXS Detector Calibration

Pilatus 1M detector. Pixel size 0.172 mm.

| PV | Description | 21 keV value |
|----|-------------|-------------|
| `usxLAX:SAXS:Distance` | Sample-to-detector distance (mm) | 517.05 *(energy-dep)* |
| `usxLAX:SAXS:BeamCenterX` | Beam center X (pixels) | 92.6 *(energy-dep)* |
| `usxLAX:SAXS:BeamCenterY` | Beam center Y (pixels) | -6.4 *(energy-dep)* |
| `usxLAX:SAXS:DetectorTiltX` | Detector tilt X (deg) | 1.68 |
| `usxLAX:SAXS:DetectorTiltY` | Detector tilt Y (deg) | 2.72 |
| `usxLAX:SAXS:CalibrationConstant` | Calibration constant | 1.24e-14 |
| `usxLAX:SAXS:PinPixSizeX` | Pixel size X (mm) | 0.172 |
| `usxLAX:SAXS:PinPixSizeY` | Pixel size Y (mm) | 0.172 |
| `usxLAX:SAXS:AcquireTime` | Exposure time (s) | 3.0 |
| `usxLAX:SAXS:NumImages` | Number of images | 1 |
| `usxLAX:SAXS:CalibrationReport` | Calibration report string | pyNika OK: SAXS calibrated 2026-03-14 |

---

## 11. WAXS Detector Calibration

Pilatus 2M detector. Pixel size 0.075 mm.

| PV | Description | 21 keV value |
|----|-------------|-------------|
| `usxLAX:WAXS:Distance` | Sample-to-detector distance (mm) | 420.31 *(energy-dep)* |
| `usxLAX:WAXS:BeamCenterX` | Beam center X (pixels) | 268.3 *(energy-dep)* |
| `usxLAX:WAXS:BeamCenterY` | Beam center Y (pixels) | 2744.9 *(energy-dep)* |
| `usxLAX:WAXS:DetectorTiltX` | Detector tilt X (deg) | -0.072 |
| `usxLAX:WAXS:DetectorTiltY` | Detector tilt Y (deg) | -0.041 |
| `usxLAX:WAXS:CalibrationConstant` | Calibration constant | 1.15e-14 |
| `usxLAX:WAXS:PinPixSizeX` | Pixel size X (mm) | 0.075 |
| `usxLAX:WAXS:PinPixSizeY` | Pixel size Y (mm) | 0.075 |
| `usxLAX:WAXS:AcquireTime` | Exposure time (s) | 3.0 |
| `usxLAX:WAXS:NumImages` | Number of images | 1 |
| `usxLAX:WAXS:detectorChoice` | Detector choice | 1 (Pilatus) |
| `usxLAX:WAXS:CalibrationReport` | Calibration report string | pyNika OK: WAXS calibrated 2026-03-14 |

---

## 12. Radiography / Imaging Parameters

| PV | Description | 21 keV value |
|----|-------------|-------------|
| `usxLAX:USAXS_Img:ScintillatorType` | Scintillator type | LuAG:Ce |
| `usxLAX:USAXS_Img:Magnification` | Objective magnification | 10.0× |
| `usxLAX:USAXS_Img:ImgPixSizeX` | Image pixel size X (mm) | 0.009 |
| `usxLAX:USAXS_Img:ImgPixSizeY` | Image pixel size Y (mm) | 0.009 |
| `usxLAX:USAXS_Img:SampleToScintDistance` | Sample to scintillator (mm) | 45.0 |
| `usxLAX:USAXS_Img:ScintToAnalDistance` | Scintillator to analyzer (mm) | 25.0 |
| `usxLAX:saveFLY2Image` | Save optical image with fly scan | 0 (No) |

---

## 13. Instrument State / Status

| PV | Description | 21 keV value |
|----|-------------|-------------|
| `usxLAX:dataColInProgress` | Data collection in progress | 0 (On = idle) |
| `usxLAX:SAXS:USAXSSAXSMode` | Current operating mode | 2 (USAXS in beam) |
| `usxRIO:femto:model` | Femto amplifier model | DDPCA300 |

---

## Notes

- **`usxLAX:USAXS:UseSpecificTuneLocation`** — not responding (may be a duplicate alias; use `usxLAX:UseSpecificTuneLocation` instead, which reads `1 = yes`)
- **Diode_dx / Diode_dx.VAL** — two PVs for the same value; `.VAL` is the setpoint field
- **ARcenter / MRcenter / ASRcenter / MSRcenter** — the four analyzer crystal Bragg angle centers are the primary energy-dependent alignment parameters. When energy changes, these shift to match the new Bragg angle
- **Calibration reports** note calibration date: both SAXS and WAXS were calibrated 2026-03-14 with AgBehenate/LaB6 standard

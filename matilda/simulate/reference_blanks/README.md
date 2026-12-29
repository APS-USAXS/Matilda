# Reference blanks for the USAXS scattering simulator

Each `*.json` file here is one blank: the blank curve, the calibration
constant K, slit length, energy, dose inputs, and the source file and date. The
simulator offers them by id (the file name without `.json`), so users can
plan without blank files of their own. Any raw blank file can still be loaded
directly, for other energies or setups.

They must match the **current** instrument. Replace them when its
performance changes (new crystals, alignment, detector, energy set):

```bash
python scripts/make_reference_blank.py /path/to/HeaterBlank_0060.h5 \
    --id usaxs_21keV_Si220 --notes "USAXS fly scan, 21 keV, Si 220, 2026-12 setup"
```

A site can add or override blanks without a Matilda release: put JSON files
in the folder named by `reference_blanks_dir` in `~/.matilda/config.json`.
A file there wins over a file here with the same name.

Design: `plans/scattering_simulator.md` (decision D4).

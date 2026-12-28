"""Radiation dose per reduced measurement (matilda/dose, plans/radiation_dose.md §5).

The vendored pyIrena modules are checked against pyIrena by its sync script
(``python ~/GitHub/pyirena/scripts/sync_dose_modules.py``), not here: CI
cannot see pyIrena. These tests pin the Matilda side: imports, the
ion-chamber port, the adapter's golden numbers and file reading, the water
default and its guard, failure handling, and the provenance round trip.
"""

import ast
import math
import os
import shutil
import sys

import h5py
import numpy as np
import pytest

from matilda import config
from matilda.dose import ion_chamber, radiation_dose, sample_dose
from matilda.dose.sample_dose import RawDoseInputs, compute_dose, read_raw_dose_inputs

_DOSE_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                         "matilda", "dose")
IC = dict(sample_dose.ION_CHAMBER_DEFAULTS)


def _top_level_imports(name):
    tree = ast.parse(open(os.path.join(_DOSE_DIR, name), encoding="utf-8").read())
    mods = set()
    for node in tree.body:                      # module level only: lazy imports are fine
        if isinstance(node, ast.Import):
            mods |= {a.name.split(".")[0] for a in node.names}
        elif isinstance(node, ast.ImportFrom) and not node.level:
            mods.add((node.module or "").split(".")[0])
    return mods


# --- vendored modules ------------------------------------------------------------------

def test_vendored_core_imports_numpy_only():
    assert _top_level_imports("radiation_dose.py") <= {"__future__", "math", "dataclasses",
                                                       "numpy"}


def test_vendored_tables_import_xraydb_lazily():
    mods = _top_level_imports("radiation_dose_tables.py")
    assert "xraydb" not in mods
    assert mods <= {"__future__", "functools", "re", "numpy"}


def test_vendored_pair_carries_version_and_do_not_edit_note():
    from matilda.dose import radiation_dose_tables
    for mod in (radiation_dose, radiation_dose_tables):
        assert mod.__version__
        assert "edit only pyirena's copy" in " ".join(mod.__doc__.lower().split())


# --- ion chamber (§4a) -----------------------------------------------------------------

# Python port of the Igor code, N2 and the 12-ID-E defaults, I = 1e4 pA.
ION_CHAMBER_GOLDEN = {
    12: (1.39933e10, 1.34680e10),
    17: (3.07575e10, 3.02916e10),
    21: (4.99950e10, 4.95130e10),
    24: (6.80673e10, 6.75485e10),
    28: (9.72716e10, 9.66777e10),
    40: (2.22213e11, 2.21247e11),
}


@pytest.mark.parametrize("energy", sorted(ION_CHAMBER_GOLDEN))
def test_ion_chamber_golden_numbers(energy):
    before, on_sample = ion_chamber.flux_from_ion_chamber_current(1e4, energy)
    want_before, want_sample = ION_CHAMBER_GOLDEN[energy]
    # the table is rounded to 6 digits
    assert before == pytest.approx(want_before, rel=1e-5)
    assert on_sample == pytest.approx(want_sample, rel=1e-5)


def test_ion_chamber_transmission_and_linearity():
    b, s = ion_chamber.photons_per_pA(21.0)
    assert s / b == pytest.approx(0.990, abs=5e-4)
    assert ion_chamber.flux_from_ion_chamber_current(2e4, 21.0)[1] == pytest.approx(2e4 * s)
    assert ion_chamber.flux_from_ion_chamber_current(5.0, 21.0, dark_pA=5.0) == (0.0, 0.0)
    assert ion_chamber.flux_from_ion_chamber_current(float("nan"), 21.0) == (0.0, 0.0)


def test_ar_edge_fix_moves_only_argon_fills(monkeypatch):
    """Igor compares ln(E) with 3.202 keV: argon below-edge fit up to e^3.202 = 24.6 keV."""
    fixed_n2 = ion_chamber.photons_per_pA(21.0, gas="N2")
    fixed_air = ion_chamber.photons_per_pA(21.0, gas="air")
    fixed_air_30 = ion_chamber.photons_per_pA(30.0, gas="air")
    monkeypatch.setattr(ion_chamber, "AR_K_EDGE_KEV", math.exp(3.202))   # Igor's behaviour
    assert ion_chamber.photons_per_pA(21.0, gas="N2") == fixed_n2
    igor_air = ion_chamber.photons_per_pA(21.0, gas="air")
    # Igor's air response is 0.73x the corrected one, so its flux is 1.37x higher
    assert igor_air[0] / fixed_air[0] == pytest.approx(1.37, abs=0.02)
    assert ion_chamber.photons_per_pA(30.0, gas="air") == pytest.approx(fixed_air_30)


def test_ion_chamber_rejects_bad_input():
    with pytest.raises(ValueError):
        ion_chamber.photons_per_pA(21.0, gas="Xe")
    with pytest.raises(ValueError):
        ion_chamber.photons_per_pA(-1.0)
    with pytest.raises(ValueError):
        ion_chamber.photons_per_pA(21.0, active_mm=0.0)
    assert ion_chamber.describe() == "Igor IonChamber 3.4, N2, 60/17.5/17.5 mm"


# --- adapter golden numbers (§5) -------------------------------------------------------

def _raw(**kw):
    """21 keV, 1e13 ph/s on 0.64 mm² for 1 s, through the ion-chamber model."""
    per_pA = ion_chamber.photons_per_pA(21.0)[1]
    raw = RawDoseInputs(technique="SAXS", chain="FX4", energy_keV=21.0, beam_width_mm=0.8,
                        beam_height_mm=0.8, i0_charge_pA_s=1e13 / per_pA, scan_time_s=1.0)
    for key, value in kw.items():
        setattr(raw, key, value)
    return raw


@pytest.mark.parametrize("formula, T, d, escape, method, dose, upper, w, esc", [
    ("H2O", 0.93, 1.0, True, "measured_chemistry", 2377.88, 3659.26, 2.3914, 5.8e-7),
    ("ZrO2", 0.30, 0.05, True, "measured_chemistry", 102139, 144184, None, 0.2799),
    ("ZrO2", 0.30, 0.05, False, "measured_chemistry", 141841, 144184, None, None),
])
def test_adapter_golden_numbers(formula, T, d, escape, method, dose, upper, w, esc):
    out = compute_dose(_raw(), T, d, formula=formula, fluorescence_escape=escape,
                       ion_chamber_config=IC)
    assert out["dose_method"] == method
    assert out["dose_Gy"] == pytest.approx(dose, rel=2e-4)
    assert out["dose_upper_Gy"] == pytest.approx(upper, rel=2e-4)
    if w is not None:
        assert out["energy_density_J_cm3"] == pytest.approx(w, rel=2e-4)
    if esc is None:
        assert out.get("fluorescence_escape_share") is None
    else:
        assert out["fluorescence_escape_share"] == pytest.approx(esc, rel=0.02)
    # per 1e12 ph/mm²: fluence here is 1e13 / 0.64 = 15.625e12 ph/mm²
    assert out["dose_per_1e12_ph_mm2"] * 15.625 == pytest.approx(out["dose_Gy"], rel=1e-9)
    assert out["dose_flux_ph_s"] == pytest.approx(1e13)
    assert out["dose_composition"] == formula and out["dose_composition_assumed"] is False
    assert out["dose_reported_as"] == "estimate"


def test_tiers_without_xraydb(monkeypatch):
    """xraydb missing: density tier (upper bound) with water's density, else volume only."""
    monkeypatch.setitem(sys.modules, "xraydb", None)          # import xraydb -> ImportError
    out = compute_dose(_raw(), 0.93, 1.0, formula="H2O", density=1.0, ion_chamber_config=IC)
    assert out["dose_method"] == "measured_density"
    assert "dose_Gy" not in out or out["dose_Gy"] is None
    assert out["dose_upper_Gy"] == pytest.approx(3680.00, rel=2e-4)
    assert out["energy_density_J_cm3"] == pytest.approx(3.6800, rel=2e-4)
    assert out["dose_reported_as"] == "upper_bound"
    assert "xraydb not available" in out["dose_warnings"]

    out = compute_dose(_raw(), 0.93, 1.0, formula="H2O", ion_chamber_config=IC)
    assert out["dose_method"] == "measured_volume_only"
    assert out["energy_density_J_cm3"] == pytest.approx(3.6800, rel=2e-4)


# --- water default and guard (§4b, D5) ------------------------------------------------

def test_water_default_is_marked():
    out = compute_dose(_raw(), 0.93, 1.0, ion_chamber_config=IC)
    assert out["dose_composition"] == "H2O"
    assert out["dose_composition_assumed"] is True
    assert out["dose_density"] == 1.0
    assert "water assumed" in out["dose_warnings"]
    assert out["dose_reported_as"] == "estimate"
    assert out["dose_Gy"] == pytest.approx(2377.88, rel=2e-4)


def test_water_guard_flags_absorbing_sample_as_lower_bound():
    # ZrO2-like transmission with no formula: water underestimates the dose
    out = compute_dose(_raw(), 0.30, 0.05, ion_chamber_config=IC)
    assert out["dose_reported_as"] == "lower_bound"
    assert "underestimates the dose" in out["dose_warnings"]
    true = compute_dose(_raw(), 0.30, 0.05, formula="ZrO2", ion_chamber_config=IC)
    assert out["dose_Gy"] < true["dose_Gy"] / 10


def test_bad_formula_falls_back_to_water():
    out = compute_dose(_raw(), 0.93, 1.0, formula="NotAFormula!!", ion_chamber_config=IC)
    assert out["dose_composition"] == "H2O" and out["dose_composition_assumed"] is True
    assert "not usable" in out["dose_warnings"]


def test_high_transmission_uses_theory_with_water():
    out = compute_dose(_raw(), 1.01, 1.44, ion_chamber_config=IC)
    assert out["dose_method"] == "theory"
    assert out["dose_transmission"] == pytest.approx(0.901, abs=1e-3)
    assert "1.01 > 0.98" in out["dose_warnings"]


def test_theory_path_still_subtracts_fluorescence():
    """T_meas > 0.98 with formula and density: escape computed with the calculated T."""
    out = compute_dose(_raw(), 0.99, 0.005, formula="ZrO2", density=5.68, ion_chamber_config=IC)
    assert out["dose_method"] == "theory"
    assert out["fluorescence_escape_share"] > 0.2


def test_no_energy_or_no_slits():
    out = compute_dose(_raw(energy_keV=None), 0.93, 1.0, ion_chamber_config=IC)
    assert out["dose_reason"] and "dose_method" not in out
    out = compute_dose(_raw(beam_width_mm=None), 0.93, 1.0, ion_chamber_config=IC)
    assert out["dose_per_1e12_ph_mm2"] > 0 and "dose_Gy" not in out
    assert "Beam size" in out["dose_warnings"]


def test_time_source_prefers_xray_exposure_time():
    out = compute_dose(_raw(exposure_time_s=2.0), 0.93, 1.0, ion_chamber_config=IC)
    assert out["dose_time_source"] == "xray_exposure_time"
    assert out["dose_exposure_s"] == 2.0
    assert out["dose_Gy"] == pytest.approx(2 * 2377.88, rel=2e-4)
    out = compute_dose(_raw(exposure_time_s=float("nan")), 0.93, 1.0, ion_chamber_config=IC)
    assert out["dose_time_source"] == "scan_intervals"


# --- reading the raw files (§4b) ------------------------------------------------------

def _read(testdata_dir, rel, technique):
    path = os.path.join(testdata_dir, rel)
    if not os.path.isfile(path):
        pytest.skip(f"test file not available: {path}")
    with h5py.File(path, "r") as h5:
        return read_raw_dose_inputs(h5, technique)


def test_read_scaler_flyscan(testdata_dir):
    raw = _read(testdata_dir, "flyscan.h5", "Flyscan")
    assert raw.chain == "scaler"
    assert raw.energy_keV == pytest.approx(21.0, abs=1e-3)
    assert (raw.beam_width_mm, raw.beam_height_mm) == (1.0, 1.0)
    assert raw.formula == ""                      # zero-padded uint8 char array
    assert raw.i0_charge_pA_s is None and "Scaler-chain" in raw.notes[0]
    out = compute_dose(raw, 0.98644, 4.0, ion_chamber_config=IC)
    assert "0.9864 > 0.98" in out["dose_warnings"]
    assert out["dose_per_1e12_ph_mm2"] > 0 and "dose_Gy" not in out


def test_read_fx4_flyscan(testdata_dir):
    raw = _read(testdata_dir, "FX4Set/flyscan/GC_SRM3600_0131.h5", "Flyscan")
    assert raw.chain == "FX4"
    assert raw.i0_charge_pA_s == pytest.approx(2.30595e7, rel=1e-5)
    assert raw.scan_time_s == pytest.approx(85.4697, rel=1e-5)


def test_read_fx4_stepscan(testdata_dir):
    raw = _read(testdata_dir, "FX4Set/usaxs/GC_SRM3600_0044.h5", "StepScan")
    assert raw.chain == "FX4"
    assert raw.beam_width_mm == pytest.approx(1.0002, abs=1e-4)
    assert raw.beam_height_mm == pytest.approx(1.0001, abs=1e-4)
    assert raw.i0_charge_pA_s > 0 and raw.scan_time_s > 0


def test_read_fx4_saxs(testdata_dir):
    raw = _read(testdata_dir, "FX4Set/saxs/GC_SRM3600_0044.hdf", "SAXS")
    assert raw.chain == "FX4"
    assert (raw.beam_width_mm, raw.beam_height_mm) == pytest.approx((0.2, 0.8))
    assert raw.i0_charge_pA_s == pytest.approx(55718.47636872 * 2.0)
    assert raw.scan_time_s == 2.0


def test_read_scaler_saxs(testdata_dir):
    raw = _read(testdata_dir, "SAXS.hdf", "SAXS")
    assert (raw.beam_width_mm, raw.beam_height_mm) == pytest.approx((0.2, 0.8))
    assert raw.i0_charge_pA_s is None


# --- never breaks a reduction ---------------------------------------------------------

def test_dose_provenance_never_raises(tmp_path):
    out = sample_dose.dose_provenance(str(tmp_path), "missing.h5", "Flyscan", {})
    assert set(out) == {"dose_reason"}


def _stage(testdata_dir, tmp_path, *names):
    for name in names:
        src = os.path.join(testdata_dir, "FX4Set", "flyscan", name)
        if not os.path.isfile(src):
            pytest.skip(f"test file not available: {src}")
        shutil.copy(src, tmp_path / name)


def test_reduction_records_dose_and_round_trips(testdata_dir, tmp_path):
    from matilda.hdf5code import PROVENANCE_UNITS, _read_SASprocess
    from matilda.reduce import reduce_file
    _stage(testdata_dir, tmp_path, "GC_SRM3600_0131.h5", "Blank_0130.h5")
    sample = reduce_file(str(tmp_path), "GC_SRM3600_0131.h5", technique="Flyscan",
                         blank=(str(tmp_path), "Blank_0130.h5"),
                         params={"sample_formula": "C", "sample_density": 1.5})
    prov = sample["provenance"]
    assert prov["dose_composition"] == "C" and prov["dose_density"] == 1.5
    assert prov["dose_Gy"] > 0 and prov["dose_flux_model"].startswith("Igor IonChamber")
    with h5py.File(tmp_path / "GC_SRM3600_0131.h5", "r") as h5:
        stored = _read_SASprocess(h5, "entry/GC_SRM3600")
        assert stored["dose_Gy"] == pytest.approx(prov["dose_Gy"])
        assert stored["dose_composition"] == "C"
        note = h5["entry/GC_SRM3600/sasprocess/sasnote"]
        for key in ("dose_Gy", "dose_per_1e12_ph_mm2", "dose_exposure_s"):
            assert note[key].attrs["units"] == PROVENANCE_UNITS[key]
    cached = reduce_file(str(tmp_path), "GC_SRM3600_0131.h5", technique="Flyscan",
                         blank=(str(tmp_path), "Blank_0130.h5"), recalculate=False)
    assert cached["provenance"]["dose_Gy"] == pytest.approx(prov["dose_Gy"])


def test_dose_failure_leaves_reduction_identical(testdata_dir, tmp_path, monkeypatch):
    from matilda.reduce import reduce_file
    _stage(testdata_dir, tmp_path, "GC_SRM3600_0131.h5", "Blank_0130.h5")
    good = reduce_file(str(tmp_path), "GC_SRM3600_0131.h5", technique="Flyscan",
                       blank=(str(tmp_path), "Blank_0130.h5"))

    def boom(*args, **kwargs):
        raise RuntimeError("simulated dose failure")

    monkeypatch.setattr(sample_dose, "read_raw_dose_inputs", boom)
    bad = reduce_file(str(tmp_path), "GC_SRM3600_0131.h5", technique="Flyscan",
                      blank=(str(tmp_path), "Blank_0130.h5"))
    assert "simulated dose failure" in bad["provenance"]["dose_reason"]
    assert "dose_Gy" not in bad["provenance"]
    for key in ("Q", "Intensity", "Error"):
        np.testing.assert_array_equal(bad["CalibratedData"][key], good["CalibratedData"][key])


# --- parameters, config, summary ------------------------------------------------------

def test_dose_parameters_apply_to_every_technique():
    from matilda.reduce import ALL_TECHNIQUES, check_parameters, converter_kwargs
    for technique in ALL_TECHNIQUES:
        clean = check_parameters(technique, {"sample_formula": "ZrO2", "sample_density": 3})
        assert clean == {"sample_formula": "ZrO2", "sample_density": 3.0}
        kw = converter_kwargs(technique, {})
        assert kw["sample_formula"] is None and kw["sample_density"] is None


def test_ion_chamber_config_block_merges_over_defaults(tmp_path, caplog):
    import json
    path = tmp_path / "config.json"
    path.write_text(json.dumps({"ion_chamber": {"gas": "air", "active_mm": "long",
                                                "bogus": 1, "air_path_mm": 100}}))
    cfg = config.load_config(str(path))
    block = cfg["ion_chamber"]
    assert block["gas"] == "air" and block["air_path_mm"] == 100
    assert block["active_mm"] == 60.0                       # wrong type -> default
    assert "bogus" not in block
    assert config.DEFAULTS["ion_chamber"]["gas"] == "N2"     # defaults not aliased
    settings = sample_dose.ion_chamber_settings(cfg)
    assert settings["gas"] == "air" and settings["dead_front_mm"] == 17.5


def test_summary_text():
    assert sample_dose.dose_summary_text({}) is None
    assert sample_dose.dose_summary_text({"dose_reason": "x"}) == "dose not computed"
    text = sample_dose.dose_summary_text({"dose_method": "theory", "dose_Gy": 15399.0,
                                          "dose_upper_Gy": 23697.0,
                                          "dose_composition_assumed": True})
    assert text == "dose 15.4 kGy (upper 23.7 kGy), water assumed"
    text = sample_dose.dose_summary_text({"dose_method": "theory", "dose_Gy": 500.0,
                                          "dose_reported_as": "lower_bound"})
    assert text == "dose ≥ 500 Gy"
    text = sample_dose.dose_summary_text({"dose_method": "theory",
                                          "dose_per_1e12_ph_mm2": 137.0})
    assert text == "dose 137 Gy per 1e12 ph/mm²"

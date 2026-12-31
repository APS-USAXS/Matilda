"""Scattering simulator core (matilda.simulate; plans/scattering_simulator.md §7).

The forward model must be the exact inverse of Matilda's reduction:

* round trip — a predicted USAXS sample curve pushed through
  ``normalizeByTransmission`` + ``calibrateAndSubtractFlyscan`` gives back the
  smeared model plus the flat excess E·(1−T)/(T·K·d) the reduction leaves in
  (fly scan, Si 220, and step scan, Si 440);
* closure on real data — a reduced TestData sample, used as the model with its
  own thickness and transmission, reproduces the sample curve that was
  actually measured (USAXS through desmearing and re-smearing; SAXS/WAXS
  exactly);

plus the multiple-scattering integral (Guinier closed form), transmission
from composition, the model readers, reference blanks and read-only loading.
Every test works on copies; TestData is never written.
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil

import h5py
import numpy as np
import pytest

from matilda.simulate import (
    InstrumentBlank,
    ModelCurve,
    attenuation,
    list_model_curves,
    list_reference_blanks,
    load_instrument_blank,
    load_model_curve,
    prepare,
    scattering_cross_section,
    simulate,
)
from matilda.simulate import instrument_blank as ib
from matilda.simulate.forward import MULTIPLE_SCATTERING_LIMIT, low_q_power_law_slope

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PYIRENA_SMEARING = os.path.join(os.path.dirname(REPO), "pyirena", "pyirena", "core", "smearing.py")

FLY = ("TestSet/FLyscans", "PU_25C_orig_0061.h5", "HeaterBlank_0060.h5")
STEP_SI440 = ("TestSet/StepScans", None, "AirBlank_300pts_0110.h5")
# The TestSet SRM3607 step scans sit at or below their air blank (the reduction
# lives on the negative-intensity lift), so they cannot close; the FX4 glassy
# carbon step scan does.
STEP_FX4 = ("FX4Set/usaxs", "GC_SRM3600_0044.h5", "Blank_0043.h5")
SAXS = ("TestSet/SAXS", "PU_25C_orig_0061.hdf", "HeaterBlank_0060.hdf")
WAXS_FX4 = ("FX4Set/waxs", "GC_SRM3600_0044.hdf", "Blank_0043.hdf")


def _stage(testdata_dir, folder, subdir, *names):
    out = []
    for name in names:
        if name is None:
            continue
        src = os.path.join(testdata_dir, subdir, name)
        if not os.path.isfile(src):
            pytest.skip(f"test file not available: {src}")
        shutil.copy(src, folder / name)
        out.append(str(folder / name))
    return out


def _md5(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def _porod_model(Q=None, porod=3e-8, flat=0.05):
    Q = np.geomspace(2e-5, 1.0, 600) if Q is None else Q
    return ModelCurve(Q=Q, intensity=porod * Q ** -4 + flat, units="1/cm", kind="model",
                      label="test model", curve_id="test")


def _decade_medians(q, ratio, edges):
    out = []
    for lo, hi in zip(edges[:-1], edges[1:], strict=True):
        m = (q >= lo) & (q < hi) & np.isfinite(ratio)
        out.append(float(np.median(ratio[m])) if m.sum() > 3 else None)
    return out


# ---------------------------------------------------------------------------
# vendored smearing
# ---------------------------------------------------------------------------

def test_vendored_smearing_is_pyirena_copy():
    """smearing.py is pyIrena's core/smearing.py, byte for byte (never edit it here)."""
    if not os.path.isfile(PYIRENA_SMEARING):
        pytest.skip("no pyIrena checkout next to this repository")
    ours = os.path.join(REPO, "matilda", "simulate", "smearing.py")
    assert open(ours, "rb").read() == open(PYIRENA_SMEARING, "rb").read(), (
        "matilda/simulate/smearing.py drifted from pyIrena's core/smearing.py; copy "
        "pyIrena's file over it (never edit the Matilda copy).")


def test_smearing_agrees_with_pyirena_smear_curve():
    """The D3 smearing (dense grid + operator) matches pyIrena's smear_curve inside the model."""
    from matilda.simulate.forward import _smear
    from matilda.simulate.smearing import smear_curve
    m = _porod_model()
    q = np.geomspace(1e-4, 0.2, 200)
    ours = _smear(m.Q, m.intensity, q, 0.0288)
    theirs = smear_curve(m.Q, m.intensity, 0.0288)
    ref = np.exp(np.interp(np.log(q), np.log(m.Q), np.log(theirs)))
    np.testing.assert_allclose(ours, ref, rtol=2e-3)


# ---------------------------------------------------------------------------
# blanks: read-only, constants as the reduction computes them
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("case", [FLY, STEP_SI440, SAXS], ids=["fly", "step", "saxs"])
def test_blank_loading_never_writes(testdata_dir, tmp_path, case):
    if case is SAXS:
        pytest.importorskip("pyFAI")
    (path,) = _stage(testdata_dir, tmp_path, case[0], case[2])
    before, mtime = _md5(path), os.path.getmtime(path)
    blank = load_instrument_blank(path)
    assert _md5(path) == before and os.path.getmtime(path) == mtime
    assert blank.k_per_cm > 0 and blank.Q.size > 50
    assert np.all(np.diff(blank.Q) > 0) and np.all(np.isfinite(blank.intensity))


def test_fly_blank_slit_length_is_igor_formula(testdata_dir, tmp_path):
    """dQl = ½·(4π/λ)·sin(UPDsize/(2·SDD)), from the blank (5.8 mm diode, 1070 mm, 21 keV)."""
    (path,) = _stage(testdata_dir, tmp_path, FLY[0], FLY[2])
    blank = load_instrument_blank(path)
    assert blank.technique == "Flyscan"
    assert blank.energy_keV == pytest.approx(21.0, abs=0.01)
    expected = 0.5 * (4 * np.pi / blank.wavelength) * np.sin(5.8 / (2 * 1070.0))
    assert blank.slit_length == pytest.approx(expected, rel=1e-12)


# ---------------------------------------------------------------------------
# round trip through the USAXS reduction (exact)
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("case", [FLY, STEP_SI440], ids=["fly-Si220", "step-Si440"])
def test_usaxs_round_trip_through_reduction(testdata_dir, tmp_path, case):
    from matilda import supportFunctions as sf
    from matilda.convertUSAXS import computeBlankStepscan, importStepScan

    (path,) = _stage(testdata_dir, tmp_path, case[0], case[2])
    folder, name = os.path.split(path)
    if case is FLY:
        raw, bd = sf.importFlyscan(folder, name), sf.computeBlankFlyscan(folder, name)
    else:
        raw, bd = importStepScan(folder, name), computeBlankStepscan(folder, name)
    blank = load_instrument_blank(path)
    T, d = 0.8, 1.5
    pred = simulate(blank, _porod_model(), d, transmission=T)

    md = raw["metadata"]
    blank_data = dict(bd, Q=blank.Q, Intensity=blank.intensity, Error=blank.error)
    sample = {
        "RawData": {"filename": "simulated.h5", "chain": bd["chain"], "sample": {"thickness": d},
                    "metadata": {"trans_pin_counts": T * float(bd["BlTransCounts"]),
                                 "trans_pin_gain": float(bd["BlTransGain"]),
                                 "trans_I0_counts": float(bd["BlI0Counts"]),
                                 "trans_I0_gain": float(bd["BlI0Gain"]),
                                 "detector_distance": md["detector_distance"],
                                 "UPDsize": md["UPDsize"]}},
        "reducedData": {"Q": blank.Q, "Intensity": pred.sample, "Error": pred.sample_error,
                        "FWHM": blank.fwhm_deg, "wavelength": blank.wavelength,
                        "Maximum": T * blank.peak_max},
        "BlankData": blank_data,
    }
    sample["reducedData"].update(sf.normalizeByTransmission(sample))
    cal = sf.calibrateAndSubtractFlyscan(sample)

    assert cal["MSAXSCorrection"] == pytest.approx(1.0, rel=1e-12)
    assert cal["Kfactor"] == pytest.approx(blank.k_per_cm * d * 0.1, rel=1e-12)
    assert cal["slitLength"] == pytest.approx(blank.slit_length, rel=1e-12)
    assert cal["qmin_used"] == pytest.approx(pred.reduction_qmin, rel=1e-12)
    q, got = cal["SMR_Qvec"], cal["SMR_Int"]
    start = blank.Q.size - q.size
    np.testing.assert_array_equal(q, blank.Q[start:])
    assert pred.flat_excess_per_cm > 0                  # the D10 term is exercised
    expected = pred.model_instrument[start:] + pred.flat_excess_per_cm
    ok = np.isfinite(expected)
    np.testing.assert_allclose(np.interp(pred.reduced_Q, q[ok], got[ok]), pred.reduced_I,
                               rtol=1e-6)
    np.testing.assert_allclose(got[ok], expected[ok], rtol=1e-6,
                               atol=1e-9 * np.nanmax(expected))


def test_sample_curve_is_T_times_blank_plus_scattering(testdata_dir, tmp_path):
    """D1/D10: S = T·(B + K·d·Ĩ) + (1−T)·E, no 1/T on the scattering."""
    (path,) = _stage(testdata_dir, tmp_path, FLY[0], FLY[2])
    blank = load_instrument_blank(path)
    pred = simulate(blank, _porod_model(), 2.0, transmission=0.5)
    E = float(np.mean(blank.intensity[blank.Q > 0][-6:]))      # Igor's flat
    assert pred.flat_background == pytest.approx(E, rel=1e-14) and E > 0
    assert pred.flat_background_source == "blank tail"
    expected = 0.5 * (blank.intensity + blank.k_per_cm * 0.2 * pred.model_instrument) + 0.5 * E
    np.testing.assert_allclose(pred.sample, expected, rtol=1e-14)
    off = simulate(blank, _porod_model(), 2.0, transmission=0.5, flat_background=0.0)
    np.testing.assert_allclose(
        off.sample, 0.5 * (blank.intensity + blank.k_per_cm * 0.2 * off.model_instrument),
        rtol=1e-14)
    assert off.flat_excess_per_cm == 0 and off.flat_crossover_q is None


def _flat_usaxs_blank(E=1e-6):
    """Toy USAXS blank: rocking-curve wing that ends on a flat background E."""
    Q = np.concatenate([-np.geomspace(1e-4, 1e-5, 20), np.geomspace(1e-5, 0.3, 400)])
    B = 1e-12 * np.abs(Q) ** -2 + E
    return InstrumentBlank(technique="Flyscan", energy_keV=21.0, wavelength=0.5904, Q=Q,
                           intensity=B, error=0.03 * B, k_per_cm=1e-4, slit_length=0.0266,
                           peak_max=2e3, fwhm_deg=2e-4, exposure_s=90.0, source="toy")


def test_flat_background_is_not_attenuated():
    """D10: as T → 0 the sample curve goes to E, not to 0; reduced data carry E·(1−T)/(T·K·d)."""
    blank, E = _flat_usaxs_blank(), 1e-6
    pred = simulate(blank, _porod_model(), 1.0, transmission=1e-4)
    hi = blank.Q > 0.2
    np.testing.assert_allclose(pred.sample[hi], E, rtol=2e-3)
    assert pred.flat_background == pytest.approx(E, rel=1e-4)      # tail mean ≈ E
    assert pred.flat_excess_per_cm == pytest.approx(
        pred.flat_background * (1 - 1e-4) / (1e-4 * 1e-4 * 0.1), rel=1e-12)
    np.testing.assert_allclose(
        pred.reduced_I, pred.model_instrument[np.isin(blank.Q, pred.reduced_Q)]
        + pred.flat_excess_per_cm, rtol=1e-12)
    # T = 1: the term vanishes whatever E is.
    clear = simulate(blank, _porod_model(), 1.0, transmission=1.0, flat_background=5e-6)
    np.testing.assert_allclose(clear.sample, blank.intensity
                               + blank.k_per_cm * 0.1 * clear.model_instrument, rtol=1e-14)
    assert clear.flat_excess_per_cm == 0


def test_flat_background_crossover_warning_on_absorbing_sample():
    blank = _flat_usaxs_blank(E=1e-5)
    thin = simulate(blank, _porod_model(), 1.0, transmission=0.95)
    dense = simulate(blank, _porod_model(), 1.0, transmission=0.05)
    assert dense.flat_crossover_q is not None
    assert thin.flat_crossover_q is None or thin.flat_crossover_q > dense.flat_crossover_q
    assert any("flat instrument background" in w for w in dense.warnings)
    s = dense.summary()["flat_background"]
    assert s["source"] == "blank tail" and s["crossover_q"] == pytest.approx(
        dense.flat_crossover_q, rel=1e-4)


def test_flat_background_defaults_and_validation():
    """Pinhole SAXS/WAXS: E = 0 by default (photon counting); an entered E is used; E < 0 fails."""
    saxs = simulate(_toy_blank(), _porod_model(), 1.0, transmission=0.5)
    assert saxs.flat_background == 0 and saxs.flat_background_source == "none (pinhole)"
    entered = simulate(_toy_blank(), _porod_model(), 1.0, transmission=0.5,
                       flat_background=1e-3)
    assert entered.flat_background_source == "entered"
    np.testing.assert_allclose(entered.sample - saxs.sample, 0.5 * 1e-3, rtol=1e-9)
    for bad in (-1.0, float("nan")):
        with pytest.raises(ValueError, match="flat background"):
            simulate(_toy_blank(), _porod_model(), 1.0, transmission=0.5, flat_background=bad)


# ---------------------------------------------------------------------------
# closure on real data
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("case", [FLY, STEP_FX4], ids=["fly", "step-FX4"])
def test_usaxs_closure_on_measured_sample(testdata_dir, tmp_path, case):
    """Desmeared I(Q) → simulator → the R curve the instrument actually recorded."""
    from matilda.convertFlyscan import processFlyscan
    from matilda.convertUSAXS import processStepscan

    sample_path, blank_path = _stage(testdata_dir, tmp_path, case[0], case[1], case[2])
    folder, sname = os.path.split(sample_path)
    reducer = processFlyscan if case is FLY else processStepscan
    S = reducer(folder, sname, blankPath=folder, blankFilename=os.path.basename(blank_path),
                recalculateAllData=True)
    cd = S["CalibratedData"]
    blank = load_instrument_blank(blank_path)
    model = load_model_curve(sample_path)
    assert not model.is_smeared                            # the desmeared entry is preferred
    T = min(float(cd["MeasuredTransmission"]), 1.0)        # FX4 commissioning T is > 1
    pred = simulate(blank, model, float(cd["thickness"]), transmission=T)

    # measured R/T_pp = B + K·d·MSAXS·SMR (calibrateAndSubtractFlyscan)
    q = np.asarray(S["reducedData"]["Q"])
    measured = np.asarray(S["reducedData"]["Intensity"])
    good = np.isfinite(pred.sample) & (pred.Q > 0)
    pred_norm = np.interp(q, pred.Q[good], (pred.sample / pred.transmission)[good],
                          left=np.nan, right=np.nan)
    B = np.interp(q, blank.Q, blank.intensity)
    predicted = B + (pred_norm - B) * float(cd["MSAXSCorrection"])
    qmin = float(cd["SMR_Qvec"][0])
    edges = [max(qmin, 1e-4), 1e-3, 1e-2, 0.1] if case is FLY else [qmin, 1e-2, 0.1]
    medians = _decade_medians(q, measured / predicted, edges)
    assert all(m is not None for m in medians)
    assert abs(medians[0] - 1) < 0.01, medians
    assert abs(medians[-1] - 1) < 0.02, medians
    if case is FLY:
        assert abs(medians[1] - 1) < 0.01, medians
        assert pred.reduction_qmin == pytest.approx(qmin, rel=0.05)


@pytest.mark.parametrize("case", [SAXS, WAXS_FX4], ids=["saxs", "waxs-FX4"])
def test_area_detector_closure_is_exact(testdata_dir, tmp_path, case):
    """Calibrated I(Q) → simulator → the raw 1-D the detector recorded (blank's monitor)."""
    pytest.importorskip("pyFAI")
    from matilda.convertSWAXS import _monitor_terms, importADData, process2Ddata

    sample_path, blank_path = _stage(testdata_dir, tmp_path, case[0], case[1], case[2])
    folder, sname = os.path.split(sample_path)
    S = process2Ddata(folder, sname, blankPath=folder,
                      blankFilename=os.path.basename(blank_path), recalculateAllData=True)
    T = float(S["calib2DData"]["transmission"])
    blank = load_instrument_blank(blank_path)
    pred = simulate(blank, load_model_curve(sample_path), float(S["CalibratedData"]["thickness"]),
                    transmission=min(T, 1.0))
    frame, bframe = importADData(folder, sname), importADData(folder, os.path.basename(blank_path))
    md = frame["RawData"]["metadata"]
    a = _monitor_terms(frame, frame["RawData"]["chain"], "pin_ccd_tilt_x" in md)
    b = _monitor_terms(bframe, frame["RawData"]["chain"], "pin_ccd_tilt_x" in md)
    monitor_ratio = (b["I0"] / b["I0gain"]) / (a["I0"] / a["I0gain"])
    q = np.asarray(S["reducedData"]["Q"])
    measured = np.asarray(S["reducedData"]["Intensity"]) * monitor_ratio
    predicted = np.interp(q, pred.Q, pred.sample / pred.transmission * T,
                          left=np.nan, right=np.nan)
    ratio = measured / predicted
    ok = np.isfinite(ratio) & (measured > 0)
    assert ok.sum() > 100
    assert np.median(np.abs(ratio[ok] - 1)) < 1e-4


# ---------------------------------------------------------------------------
# multiple scattering
# ---------------------------------------------------------------------------

def test_scattering_cross_section_guinier_closed_form():
    """Guinier I₀·exp(−q²Rg²/3): ∫ I q dq = 3I₀/(2Rg²), Σ_s = 3λ²I₀/(4π·Rg²)."""
    I0, Rg, lam = 50.0, 200.0, 0.59
    Q = np.geomspace(1e-6, 0.2, 20000)
    sigma = scattering_cross_section(Q, I0 * np.exp(-(Q * Rg) ** 2 / 3), lam)
    assert sigma == pytest.approx(3 * lam ** 2 * I0 / (4 * np.pi * Rg ** 2), rel=1e-4)


def _toy_blank(technique="SAXS"):
    Q = np.geomspace(1e-3, 1.0, 300)
    return InstrumentBlank(technique=technique, energy_keV=21.0, wavelength=0.5904,
                           Q=Q, intensity=1e-2 * Q ** -1, error=1e-4 * Q ** -1,
                           k_per_cm=1e-3, exposure_s=10.0, source="toy")


def test_multiple_scattering_warning_and_limit_thickness():
    blank = _toy_blank()
    Rg, lam = 30.0, blank.wavelength
    Q = np.geomspace(1e-4, 1.0, 2000)
    model = ModelCurve(Q=Q, intensity=2e4 * np.exp(-(Q * Rg) ** 2 / 3), units="1/cm")
    pred = simulate(blank, model, 1.0, transmission=0.9)
    assert pred.scattering_probability > MULTIPLE_SCATTERING_LIMIT
    assert any("multiple scattering" in w for w in pred.warnings)
    p_at_limit = 1 - np.exp(-pred.sigma_s_per_cm * pred.thickness_for_ms_limit_mm * 0.1)
    assert p_at_limit == pytest.approx(MULTIPLE_SCATTERING_LIMIT, rel=1e-9)
    thin = simulate(blank, model, pred.thickness_for_ms_limit_mm * 0.5, transmission=0.9)
    assert not any("multiple scattering" in w for w in thin.warnings)
    assert lam > 0


def test_steep_low_q_model_flags_underestimated_scattering():
    assert low_q_power_law_slope(*_xy(_porod_model())) == pytest.approx(-4.0, abs=0.01)
    pred = simulate(_toy_blank(), _porod_model(), 1.0, transmission=0.9)
    assert pred.low_q_slope < -2
    assert any("rises steeply" in w for w in pred.warnings)


def _xy(m):
    return m.Q, m.intensity


# ---------------------------------------------------------------------------
# model range (D3), units, smeared models
# ---------------------------------------------------------------------------

def test_pinhole_model_zero_below_and_nan_above_its_range():
    blank = _toy_blank()
    Q = np.geomspace(1e-2, 0.3, 100)
    prep = prepare(blank, ModelCurve(Q=Q, intensity=np.ones_like(Q), units="1/cm"))
    low, high = blank.Q < 1e-2, blank.Q > 0.3
    assert np.all(prep.model_instrument[low] == 0)
    assert np.all(np.isnan(prep.model_instrument[high]))
    assert any("lower bound" in w for w in prep.warnings)


def test_units_must_be_absolute():
    blank = _toy_blank()
    Q = np.geomspace(1e-3, 1, 50)
    with pytest.raises(ValueError, match="absolute scale"):
        prepare(blank, ModelCurve(Q=Q, intensity=np.ones_like(Q), units="arb"))
    with pytest.raises(ValueError, match="density"):
        prepare(blank, ModelCurve(Q=Q, intensity=np.ones_like(Q), units="[cm2/g]"))
    per_g = prepare(blank, ModelCurve(Q=Q, intensity=np.ones_like(Q), units="cm2/g"),
                    model_density=2.0)
    assert np.nanmax(per_g.model_instrument) == pytest.approx(2.0)
    no_units = prepare(blank, ModelCurve(Q=Q, intensity=np.ones_like(Q), units=""))
    assert any("assumed" in w for w in no_units.warnings)


def test_smeared_models_are_checked():
    Q = np.geomspace(1e-4, 1, 100)
    smeared = ModelCurve(Q=Q, intensity=Q ** -3, units="1/cm", slit_length=0.0288)
    with pytest.raises(ValueError, match="pinhole"):
        prepare(_toy_blank("SAXS"), smeared)
    usaxs = _toy_blank("Flyscan")
    usaxs.slit_length = 0.02
    with pytest.raises(ValueError, match="slit smeared"):
        prepare(usaxs, smeared)
    usaxs.slit_length = 0.0287
    prep = prepare(usaxs, smeared)                        # within 2 %: used as is
    assert prep.pinhole_Q is None


# ---------------------------------------------------------------------------
# transmission from composition
# ---------------------------------------------------------------------------

def test_water_attenuation_matches_xraydb():
    xraydb = pytest.importorskip("xraydb")
    att = attenuation("H2O", 1.0, 21.0)
    assert att.mu_per_cm == pytest.approx(xraydb.material_mu("H2O", 21000.0, density=1.0),
                                          rel=0.02)
    assert att.transmission(10 / att.mu_per_cm) == pytest.approx(np.exp(-1))
    assert att.optimum_thickness_mm == pytest.approx(10 / att.mu_per_cm)


def test_transmission_from_formula_and_conflict_warning():
    pytest.importorskip("xraydb")
    blank, model = _toy_blank(), _porod_model()
    by_formula = simulate(blank, model, 2.0, formula="H2O", density=1.0)
    assert by_formula.transmission_source == "formula"
    assert by_formula.transmission == pytest.approx(np.exp(-by_formula.mu_per_cm * 0.2))
    entered = simulate(blank, model, 2.0, transmission=0.5, formula="H2O", density=1.0)
    assert entered.transmission == 0.5 and entered.transmission_source == "entered"
    assert any("differs" in w for w in entered.warnings)
    with pytest.raises(ValueError, match="transmission"):
        simulate(blank, model, 2.0)


# ---------------------------------------------------------------------------
# model readers
# ---------------------------------------------------------------------------

def test_matilda_reduced_file_offers_desmeared_and_smr(testdata_dir):
    path = os.path.join(testdata_dir, "flyscan.h5")
    if not os.path.isfile(path):
        pytest.skip("flyscan.h5 not available")
    choices = list_model_curves(path)
    smeared = [c for c in choices if c.is_smeared]
    pinhole = [c for c in choices if not c.is_smeared]
    assert smeared and pinhole and choices[0] in pinhole
    assert smeared[0].slit_length > 0.02
    model = load_model_curve(path)
    assert not model.is_smeared and model.thickness_mm and model.transmission


def test_pyirena_result_groups(tmp_path):
    path = tmp_path / "fit.h5"
    Q = np.geomspace(1e-4, 0.3, 50)
    with h5py.File(path, "w") as f:
        g = f.create_group("entry/modeling_results")
        g.attrs["slit_length"] = 0.0288
        g.attrs["data_is_slit_smeared"] = 1
        g["model_q"] = Q
        g["model_I"] = Q ** -3
        g["model_I_ideal"] = Q ** -4
        u = f.create_group("entry/unified_fit_results")
        u["Q"] = Q
        u["intensity_model"] = 2 * Q ** -4
        u["intensity_model"].attrs["units"] = "1/cm"
    choices = {c.curve_id: c for c in list_model_curves(str(path))}
    assert choices["entry/modeling_results/model_I"].slit_length == pytest.approx(0.0288)
    assert choices["entry/modeling_results/model_I_ideal"].slit_length == 0
    assert choices["entry/unified_fit_results/intensity_model"].kind == "model"
    first = load_model_curve(str(path))
    assert first.kind == "model" and not first.is_smeared
    ideal = load_model_curve(str(path), "entry/modeling_results/model_I_ideal")
    np.testing.assert_allclose(ideal.intensity, Q ** -4)
    with pytest.raises(ValueError, match="no curve"):
        load_model_curve(str(path), "entry/nope")


def test_ascii_model_with_header_and_nm(tmp_path):
    path = tmp_path / "model.dat"
    path.write_text("# my model\nQ I dI\n0.1, 10, 1\n0.2, 5, 0.5\n1.0, 1, 0.1\n-1 2 3\n")
    m = load_model_curve(str(path), q_unit="1/nm")
    np.testing.assert_allclose(m.Q, [0.01, 0.02, 0.1])
    np.testing.assert_allclose(m.intensity, [10, 5, 1])
    assert m.units == "" and m.error is not None


# ---------------------------------------------------------------------------
# reference blanks, summary
# ---------------------------------------------------------------------------

def test_reference_blank_json_round_trip_and_site_folder(tmp_path, monkeypatch):
    blank = _toy_blank()
    blank.notes = "toy setup"
    site = tmp_path / "refs"
    site.mkdir()
    blank.to_json(site / "toy_saxs_21keV.json")
    again = InstrumentBlank.from_json(site / "toy_saxs_21keV.json")
    np.testing.assert_array_equal(again.Q, blank.Q)
    assert again.k_per_cm == blank.k_per_cm and again.notes == "toy setup"

    cfg = tmp_path / "config.json"
    cfg.write_text(json.dumps({"reference_blanks_dir": str(site)}))
    monkeypatch.setenv("MATILDA_CONFIG", str(cfg))
    ids = [row["id"] for row in list_reference_blanks()]
    assert "toy_saxs_21keV" in ids
    loaded = load_instrument_blank("toy_saxs_21keV")
    assert loaded.source_kind == "reference" and loaded.technique == "SAXS"
    with pytest.raises(FileNotFoundError, match="reference"):
        load_instrument_blank("no_such_blank")


def test_reference_json_from_future_is_refused(tmp_path):
    data = _toy_blank().to_dict()
    data["format_version"] = ib.REFERENCE_FORMAT_VERSION + 1
    p = tmp_path / "future.json"
    p.write_text(json.dumps(data))
    with pytest.raises(ValueError, match="Update Matilda"):
        InstrumentBlank.from_json(p)


def test_summary_is_json_and_decimated():
    pred = simulate(_toy_blank(), _porod_model(), 1.0, transmission=0.9, exposure_s=40.0)
    summary = pred.summary(n_points=50)
    json.dumps(summary)
    assert len(summary["curves"]["as_measured"]["Q"]) <= 50
    assert summary["sample"]["transmission"] == pytest.approx(0.9)


def test_longer_exposure_shrinks_uncertainty_only():
    blank, model = _toy_blank(), _porod_model()
    short = simulate(blank, model, 1.0, transmission=0.9)
    long = simulate(blank, model, 1.0, transmission=0.9, exposure_s=4 * blank.exposure_s)
    np.testing.assert_array_equal(short.sample, long.sample)
    assert np.all(long.sample_error <= short.sample_error)
    np.testing.assert_allclose(long.sample_error, short.sample_error / 2, rtol=1e-12)


def test_make_reference_blank_keeps_rocking_curve_and_decimates(testdata_dir, tmp_path):
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "make_reference_blank", os.path.join(REPO, "scripts", "make_reference_blank.py"))
    script = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(script)
    (path,) = _stage(testdata_dir, tmp_path, FLY[0], FLY[2])
    assert script.main([path, "--id", "t_fly", "--out", str(tmp_path), "--max-points", "400"]) == 0
    full = load_instrument_blank(path)
    ref = load_instrument_blank(str(tmp_path / "t_fly.json"))
    assert ref.source_kind == "reference" and ref.source.endswith(".json")
    assert 300 < ref.Q.size <= 420 < full.Q.size
    q_fwhm = 4 * np.pi * np.sin(np.radians(full.fwhm_deg) / 2) / full.wavelength
    core = np.abs(full.Q) <= 5 * q_fwhm
    np.testing.assert_array_equal(ref.Q[np.abs(ref.Q) <= 5 * q_fwhm], full.Q[core])
    assert ref.k_per_cm == full.k_per_cm and ref.slit_length == full.slit_length
    model = _porod_model()
    assert (simulate(ref, model, 1.0, transmission=0.9).reduction_qmin
            == simulate(full, model, 1.0, transmission=0.9).reduction_qmin)


def test_packaged_reference_blanks():
    """Every shipped reference blank loads, matches its id, and leaks no local path."""
    rows = [r for r in list_reference_blanks()
            if os.path.dirname(r["path"]) == str(ib.PACKAGED_REFERENCE_DIR)]
    if not rows:
        pytest.skip("no reference blanks shipped")
    prefix = {"usaxs": ("Flyscan", "StepScan"), "saxs": ("SAXS",), "waxs": ("WAXS",)}
    for row in rows:
        assert "error" not in row, row
        assert row["technique"] in prefix[row["id"].split("_", 1)[0]], row["id"]
        assert row["date"] and row["notes"], row["id"]
        text = open(row["path"], encoding="utf-8").read()
        assert "/Users/" not in text and "/home/" not in text, row["id"]
        blank = load_instrument_blank(row["id"])
        assert blank.k_per_cm > 0 and blank.Q.size > 100
        assert (blank.slit_length > 0) == blank.is_usaxs


def test_pyirena_template_placeholder_is_not_offered(tmp_path):
    """A pyIrena model-data template's SASdata (I = 1) is skipped; its saved model is kept."""
    path = tmp_path / "model_data.h5"
    Q = np.geomspace(1e-4, 1.0, 50)
    with h5py.File(path, "w") as f:
        f.attrs["pyirena_model_data"] = '{"q_min": 0.0001}'
        g = f.create_group("entry/model_data/sasdata")
        g.attrs["canSAS_class"] = "SASdata"
        g["Q"] = Q
        g["I"] = np.ones_like(Q)
        m = f.create_group("entry/modeling_results")
        m["model_q"] = Q
        m["model_I"] = Q ** -3
    ids = [c.curve_id for c in list_model_curves(str(path))]
    assert ids == ["entry/modeling_results/model_I"]


# ---------------------------------------------------------------------------
# M5: pyIrena template, planned dose, combined view
# ---------------------------------------------------------------------------

PYIRENA_MODEL_DATA = os.path.join(os.path.dirname(REPO), "pyirena", "pyirena", "core",
                                  "model_data.py")


def test_vendored_model_data_is_pyirena_copy():
    if not os.path.isfile(PYIRENA_MODEL_DATA):
        pytest.skip("no pyIrena checkout next to this repository")
    ours = os.path.join(REPO, "matilda", "simulate", "model_data.py")
    assert open(ours, "rb").read() == open(PYIRENA_MODEL_DATA, "rb").read()


def _toy_usaxs_blank():
    Q = np.concatenate([-np.geomspace(1e-4, 1e-6, 30), np.geomspace(1e-6, 0.3, 400)])
    return InstrumentBlank(technique="Flyscan", energy_keV=21.0, wavelength=0.5904, Q=Q,
                           intensity=1e-3 / (1 + (Q / 5e-5) ** 4) + 1e-12, error=1e-6 + 0 * Q,
                           k_per_cm=1e-10, slit_length=0.028, peak_max=1e-3,
                           fwhm_deg=0.00046, exposure_s=90.0, source="toy_usaxs")


def test_template_spec_covers_blanks_and_writes_pyirena_layout(tmp_path):
    from matilda.simulate import template_spec, write_pyirena_template
    usaxs, saxs = _toy_usaxs_blank(), _toy_blank()
    spec = template_spec([usaxs, saxs])
    q_fwhm = 4 * np.pi * np.sin(np.radians(usaxs.fwhm_deg) / 2) / usaxs.wavelength
    assert spec.slit_length == 0 and spec.spacing == "log"
    assert spec.q_min <= 0.5 * q_fwhm and spec.q_min >= 0.4 * q_fwhm      # not into the peak
    assert spec.q_max >= max(np.hypot(0.3, 0.028), saxs.Q.max())
    path = write_pyirena_template(tmp_path / "plan.h5", spec)
    with h5py.File(path, "r") as f:
        assert json.loads(f.attrs["pyirena_model_data"]) == spec.to_dict()
        data = f["entry/plan/sasdata"]
        np.testing.assert_array_equal(data["I"][()], 1.0)
        np.testing.assert_allclose(data["Q"][()], spec.q_grid())
        assert data.attrs["canSAS_class"] == "SASdata" and data["I"].attrs["units"] == "1/cm"
    with pytest.raises(ValueError, match="no I\\(Q\\) curve"):          # placeholder never a model
        load_model_curve(str(path))
    write_pyirena_template(path, spec, overwrite=True)                  # a template: may overwrite
    other = tmp_path / "data.h5"
    with h5py.File(other, "w") as f:
        f["x"] = 1
    with pytest.raises(FileExistsError, match="not a pyIrena model-data file"):
        write_pyirena_template(other, spec, overwrite=True)


def test_planned_dose_scales_with_exposure_and_ignores_blank_composition():
    pytest.importorskip("xraydb")
    blank = _toy_blank()
    blank.dose_inputs = {"technique": "SAXS", "chain": "FX4", "energy_keV": 21.0,
                         "beam_width_mm": 0.2, "beam_height_mm": 0.8,
                         "i0_charge_pA_s": 5e4, "scan_time_s": 2.0, "exposure_time_s": None,
                         "formula": "ZrO2", "density": 5.6, "notes": []}
    model = _porod_model()
    base = simulate(blank, model, 1.0, transmission=0.9)
    longer = simulate(blank, model, 1.0, transmission=0.9, exposure_s=20.0)
    assert base.dose["dose_composition"] == "H2O" and base.dose["dose_composition_assumed"]
    assert longer.dose["dose_Gy"] == pytest.approx(10 * base.dose["dose_Gy"], rel=1e-9)
    assert longer.dose["dose_exposure_s"] == pytest.approx(20.0)
    silica = simulate(blank, model, 1.0, formula="SiO2", density=2.2)
    assert silica.dose["dose_composition"] == "SiO2"
    assert "kGy" in silica.summary()["dose"]["text"] or "Gy" in silica.summary()["dose"]["text"]
    assert simulate(_porod_blank_without_dose(), model, 1.0, transmission=0.9).dose is None


def _porod_blank_without_dose():
    b = _toy_blank()
    b.dose_inputs = None
    return b


def test_formula_without_density_is_only_a_warning_when_T_is_given():
    pred = simulate(_toy_blank(), _porod_model(), 1.0, transmission=0.9, formula="SiO2")
    assert pred.transmission == 0.9 and pred.mu_per_cm is None
    assert any("Composition not used" in w for w in pred.warnings)
    with pytest.raises(ValueError, match="Density"):
        simulate(_toy_blank(), _porod_model(), 1.0, formula="SiO2")


def test_companion_files_in_the_beamline_layout(tmp_path):
    from matilda.simulate import companion_blanks
    for folder in ("Exp_usaxs", "Exp_saxs"):
        (tmp_path / folder).mkdir()
    (tmp_path / "Exp_saxs" / "WaterBlank_0104.hdf").write_bytes(b"")
    usaxs = InstrumentBlank(technique="Flyscan", source_kind="file",
                            source=str(tmp_path / "Exp_usaxs" / "WaterBlank_0104.h5"))
    assert companion_blanks(usaxs) == {"saxs": str(tmp_path / "Exp_saxs" / "WaterBlank_0104.hdf")}
    elsewhere = InstrumentBlank(technique="SAXS", source_kind="file",
                                source=str(tmp_path / "random" / "WaterBlank_0104.hdf"))
    assert companion_blanks(elsewhere) == {}


def test_combined_predictions_on_reference_blanks():
    from matilda.simulate import combined_predictions
    refs = {r["id"] for r in list_reference_blanks()}
    if not {"usaxs_21keV_air", "saxs_21keV_air", "waxs_21keV_air"} <= refs:
        pytest.skip("21 keV air reference blanks not shipped")
    model = _porod_model(Q=np.geomspace(2e-5, 6.0, 800))
    results = combined_predictions(load_instrument_blank("saxs_21keV_air"), model, 1.0,
                                   transmission=0.9, exposure_s=99.0)
    assert [r.instrument for r in results] == ["usaxs", "saxs", "waxs"]
    assert all(r.prediction is not None for r in results)
    saxs = results[1].prediction
    assert saxs.dose["dose_exposure_s"] == pytest.approx(99.0)        # exposure: selected only
    assert results[0].prediction.dose["dose_exposure_s"] != pytest.approx(99.0)
    json.dumps([r.summary() for r in results])


def test_flat_background_warns_for_measured_data_model():
    """A reduced measurement already carries its own flat excess: say so (D10)."""
    data = ModelCurve(Q=np.geomspace(2e-5, 1.0, 600), intensity=_porod_model().intensity,
                      units="1/cm", kind="data", label="reduced", curve_id="data")
    pred = simulate(_flat_usaxs_blank(), data, 1.0, transmission=0.5)
    assert any("measured data" in w for w in pred.warnings)
    off = simulate(_flat_usaxs_blank(), data, 1.0, transmission=0.5, flat_background=0.0)
    assert not any("measured data" in w for w in off.warnings)

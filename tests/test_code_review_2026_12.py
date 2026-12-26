"""Regression tests for the December 2026 code review (plans/code_review_2026-12.md).

Each test names the review item it guards.  The converters mutate their input
files, so anything touching TestData works on copies in tmp_path.
"""

import os
import shutil

import numpy as np
import pytest

pytest.importorskip("scipy")
pytest.importorskip("h5py")


def _stage(testdata_dir, tmp_path, subdir, *names):
    for name in names:
        src = os.path.join(testdata_dir, subdir, name)
        if not os.path.isfile(src):
            pytest.skip(f"test file not available: {src}")
        shutil.copy(src, tmp_path / name)


# --------------------------------------------------------------------- R1
def test_r1_shift_amp_gain():
    from matilda.convertUSAXS import _shiftAmpGain
    assert list(_shiftAmpGain([1, 2, 3])) == [1, 1, 2]
    assert _shiftAmpGain([]).size == 0


def test_r1_scaler_step_scan_errors_in_intensity_units(testdata_dir, tmp_path):
    """Scaler step-scan errors were ~1e6 too small (VToFFactor on the error only)."""
    from matilda.convertUSAXS import processStepscan
    _stage(testdata_dir, tmp_path, "TestSet/StepScans",
           "SRM3607_300pts_0097.h5", "AirBlank_300pts_0110.h5")
    S = processStepscan(str(tmp_path), "SRM3607_300pts_0097.h5",
                        blankPath=str(tmp_path), blankFilename="AirBlank_300pts_0110.h5",
                        recalculateAllData=True)
    for I, E in ((S["reducedData"]["Intensity"], S["reducedData"]["Error"]),
                 (S["CalibratedData"]["SMR_Int"], S["CalibratedData"]["SMR_Error"])):
        I = np.asarray(I, float)
        E = np.asarray(E, float)
        ok = np.isfinite(I) & (I != 0)
        rel = np.median(np.abs(E[ok] / I[ok]))
        # Poisson + 1 % model: a fraction of a percent, not 1e-9.
        assert 1e-4 < rel < 0.2


def test_r1_background_error_read_without_time_factor(testdata_dir):
    """The measured dark-current error is used, in counts/s (time applied once)."""
    from matilda.convertUSAXS import importStepScan, createUPDGainsAndBkgErrArrays
    path = os.path.join(testdata_dir, "TestSet/StepScans")
    if not os.path.isfile(os.path.join(path, "SRM3607_300pts_0097.h5")):
        pytest.skip("fixture missing")
    raw = importStepScan(path, "SRM3607_300pts_0097.h5")
    assert raw["Bkg_err_map"]["1e10"] == pytest.approx(42.94, rel=1e-3)
    arrays = createUPDGainsAndBkgErrArrays({"RawData": raw})
    used = set(np.round(arrays["UPD_bkgErr"], 3))
    assert used <= {0.0, round(raw["Bkg_err_map"]["1e10"], 3)}


# --------------------------------------------------------------------- R2
def test_r2_rebin_drops_empty_bins():
    from matilda.supportFunctions import rebin_log_data
    # Dense at both ends, a gap in the middle: some log bins get no point.
    Wx = np.concatenate([np.linspace(1e-3, 2e-3, 300), np.linspace(5e-2, 1e-1, 300)])
    Wy = Wx ** -2
    Ws = 0.01 * Wy
    Wdx = np.full_like(Wx, 1e-5)
    out = rebin_log_data(Wx.copy(), Wy, 200, Wx[1] - Wx[0], Wsdev=Ws, Wxwidth=Wdx)
    qx, qy, *_, sdev, _, width = out
    assert len(qx) < 200
    assert len(qx) == len(qy) == len(sdev) == len(width)
    assert np.all(qx > 0) and np.all(qy > 0)
    assert np.all(np.diff(qx) > 0)


def test_r2_rebin_unchanged_when_no_bin_empty():
    from matilda.supportFunctions import rebin_log_data
    Wx = np.logspace(-3, -1, 2000)
    Wy = Wx ** -3
    out = rebin_log_data(Wx.copy(), Wy, 100, Wx[1] - Wx[0], Wsdev=0.01 * Wy)
    assert len(out[0]) == 100


# --------------------------------------------------------------------- R3
def test_r3_masked_points_get_interpolated_error():
    from matilda.supportFunctions import smooth_r_data
    q = np.linspace(1e-4, 1e-2, 400)
    intensity = 1e3 * q ** -2
    error = 0.05 * intensity
    intensity[200] = np.nan     # masked (dead time)
    error[200] = 0.0
    gains = np.full(q.size, 2.0)
    out = smooth_r_data(intensity.copy(), q, gains, error.copy(),
                        np.full(q.size, 1e6), replaceNans=True)
    e = out["Error"][200]
    assert np.isfinite(out["Intensity"][200])
    assert e == pytest.approx(0.05 * 1e3 * q[200] ** -2, rel=0.05)


# --------------------------------------------------------------------- R4
@pytest.mark.parametrize("value", [0, 0.0, -1.0, None, float("nan")])
def test_r4_unusable_thickness_replaced_by_1mm(value):
    from matilda.supportFunctions import usable_thickness_mm
    t, note = usable_thickness_mm(value, "file")
    assert t == 1.0
    assert note and "1 mm" in note


def test_r4_usable_thickness_kept():
    from matilda.supportFunctions import usable_thickness_mm
    assert usable_thickness_mm(np.float32(0.5)) == (pytest.approx(0.5), None)


def test_r4_zero_thickness_reduces_with_note(testdata_dir, tmp_path):
    """Thickness 0 used to crash Abel; now 1 mm is used and recorded."""
    import h5py
    from matilda.convertFlyscan import processFlyscan
    from matilda.hdf5code import _read_SASprocess
    _stage(testdata_dir, tmp_path, "TestSet/FLyscans",
           "PU_25C_orig_0061.h5", "HeaterBlank_0060.h5")
    S = processFlyscan(str(tmp_path), "PU_25C_orig_0061.h5",
                       blankPath=str(tmp_path), blankFilename="HeaterBlank_0060.h5",
                       recalculateAllData=True, thickness_override=0.0)
    cd = S["CalibratedData"]
    assert np.all(np.isfinite(cd["Intensity"]))
    assert cd["thickness"] == pytest.approx(1.0)
    with h5py.File(tmp_path / "PU_25C_orig_0061.h5", "r") as f:
        prov = _read_SASprocess(f, "entry/PU_25C_orig")
    assert prov.get("thickness_replaced") == 1
    assert "1 mm" in prov.get("thickness_note", "")


# --------------------------------------------------------------------- R5
def _lake_inputs():
    q = np.logspace(-4, -0.5, 300)
    I = 1e-2 * q ** -3.5 + 0.1
    return q, I, 0.02 * I


def test_r5_extend_accepts_numpy_slit_length():
    from matilda.desmearing import extendData
    q, I, E = _lake_inputs()
    _, Ix, _, failed = extendData(q.copy(), I.copy(), E.copy(), np.float32(0.03), 0.1,
                                  "PowerLaw w flat")
    assert not failed and np.all(np.isfinite(Ix))
    extendData(q.copy(), I.copy(), E.copy(), np.array(0.03), 0.1, "flat")


def test_r5_extend_falls_back_on_zero_error():
    from matilda.desmearing import extendData
    q, I, E = _lake_inputs()
    E[-5] = 0.0
    _, Ix, _, failed = extendData(q.copy(), I.copy(), E.copy(), 0.03, 0.1, "Power law")
    assert not failed and np.all(np.isfinite(Ix))


def test_r5_extend_handles_repeated_last_q():
    from matilda.desmearing import extendData
    q, I, E = _lake_inputs()
    q[-1] = q[-2]
    _, Ix, _, failed = extendData(q.copy(), I.copy(), E.copy(), 0.03, 0.1, "flat")
    assert not failed and np.all(np.isfinite(Ix))

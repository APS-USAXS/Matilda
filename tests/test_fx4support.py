"""Tests for FX4 counting-chain detection and the FX4 reduction branches.

The FX4 electrometers replaced the Femto + V/F + Struck chain on 2026-09-26.
Real files of all four formats live in TestData/FX4Set and are reduced
end-to-end by tests/test_smoke_reduction.py.

The synthetic fly scan here complements them: it is built to the
ADconfigs/Flyscan_config/saveFlyData.xml v2.0 layout and is parameterised over
things the real files cannot exercise — a known transmission to recover, and
the variant where the configuration writes no ``/entry/metadata`` group at all
(the state the first deployed v2.0 XML was in, before the comment that
swallowed the group tag was fixed on 2026-09-27).
"""

import h5py
import numpy as np
import pytest

from matilda import fx4support as fx4
from matilda.fx4support import CHAIN_FX4, CHAIN_SCALER


# ── chain detection ──────────────────────────────────────────────────────────

def _write(tmp_path, name, build):
    path = tmp_path / name
    with h5py.File(path, "w") as handle:
        build(handle)
    return path


def test_detect_flyscan_attribute(tmp_path):
    """saveFlyData writes counting_chain as an attribute of program_name."""
    def build(f):
        ds = f.create_dataset("/entry/program_name", data=b"saveFlyData.py")
        ds.attrs["config_version"] = "2.0"
        ds.attrs["counting_chain"] = "FX4"
    with h5py.File(_write(tmp_path, "fly.h5", build)) as f:
        assert fx4.detect_counting_chain(f) == CHAIN_FX4


def test_detect_flyscan_dataset(tmp_path):
    """FX4_data_formats.md documents it as /entry/flyScan/counting_chain."""
    def build(f):
        f.create_dataset("/entry/flyScan/counting_chain", data=b"FX4")
    with h5py.File(_write(tmp_path, "fly2.h5", build)) as f:
        assert fx4.detect_counting_chain(f) == CHAIN_FX4


def test_detect_area_detector(tmp_path):
    def build(f):
        f.create_dataset("/entry/counting_chain", data=np.array([b"FX4"]))
    with h5py.File(_write(tmp_path, "saxs.hdf", build)) as f:
        assert fx4.is_fx4(f)


def test_detect_step_scan(tmp_path):
    def build(f):
        f.create_dataset("/entry/instrument/bluesky/metadata/counting_chain",
                         data=b"FX4")
    with h5py.File(_write(tmp_path, "step.h5", build)) as f:
        assert fx4.detect_counting_chain(f) == CHAIN_FX4


def test_absent_marker_means_scaler(tmp_path):
    """Absent counting_chain -> old chain.  That is the whole test."""
    def build(f):
        ds = f.create_dataset("/entry/program_name", data=b"saveFlyData.py")
        ds.attrs["config_version"] = "1.3"
    with h5py.File(_write(tmp_path, "old.h5", build)) as f:
        assert fx4.detect_counting_chain(f) == CHAIN_SCALER


def test_step_scan_writer_version_is_not_a_chain_marker(tmp_path):
    """program_name@config_version = '1.0' on a step scan is the NeXus
    writer's schema version and did not move with the conversion."""
    def build(f):
        ds = f.create_dataset("/entry/program_name", data=b"NXWriterUascan")
        ds.attrs["config_version"] = "1.0"
        f.create_dataset("/entry/instrument/bluesky/metadata/counting_chain",
                         data=b"FX4")
    with h5py.File(_write(tmp_path, "uascan.h5", build)) as f:
        assert fx4.detect_counting_chain(f) == CHAIN_FX4


# ── helpers ──────────────────────────────────────────────────────────────────

def test_range_indexed_array_scalar_and_per_point():
    table = {0: 1.0, 4: 8.35}
    assert np.allclose(fx4.range_indexed_array(4, table, 3), [8.35] * 3)
    assert np.allclose(fx4.range_indexed_array([0, 4, 2], table, 3),
                       [1.0, 8.35, 0.0])          # 2 not in table -> default
    assert np.allclose(fx4.range_indexed_array(None, table, 2), [0.0, 0.0])


def test_mean_of_samples():
    # 1000 samples of 5 pA sum to 5000
    assert np.allclose(fx4.mean_of_samples([5000.0], [5.0]), [1000.0])
    # undefined division falls back rather than producing inf
    assert np.allclose(fx4.mean_of_samples([1.0], [0.0]), [1.0])


def test_ratio_error_matches_hand_propagation():
    err = fx4.ratio_error([100.0], [1.0], [50.0], [2.0])
    expected = (100 / 50) * np.sqrt((1 / 100) ** 2 + (2 / 50) ** 2)
    assert err[0] == pytest.approx(expected)


def test_ratio_error_is_finite_on_zero_denominator():
    assert fx4.ratio_error([1.0], [1.0], [0.0], [1.0])[0] == 0.0


def test_as_scalar_decodes_bytes_and_unwraps_arrays():
    assert fx4.as_scalar(np.array([b"FX4"])) == "FX4"
    assert fx4.as_scalar(np.array(3.5)) == 3.5
    assert fx4.as_scalar(np.array([])) is None


def test_warn_ring_overflows(caplog):
    fx4.warn_ring_overflows({"ring_overflows": 7}, "sample_0001.h5")
    assert "ring_overflows = 7" in caplog.text
    caplog.clear()
    fx4.warn_ring_overflows({"ring_overflows": 0}, "sample_0001.h5")
    assert caplog.text == ""


# ── synthetic FX4 fly scan ───────────────────────────────────────────────────

AR_CENTER = 8.8439
WAVELENGTH = 0.5904
N_POINTS = 2000
CHANNEL_TIME = 0.05        # s per PSO interval
VALUES_PER_READ = 10       # raw readings the FX4 pre-averages into each value
I0_CURRENT = 5.5e4         # pA, steady monitor
UPD_RANGE = 1              # autoranger range the scan ended on
DARK = {0: 0.0, 1: 0.05, 2: 0.5, 3: 1.2, 4: 8.4}          # pA, per FX4 range
DARK_ERR = {0: 0.0, 1: 0.005, 2: 0.02, 3: 0.04, 4: 0.08}
PEAK_R = 1.0e4             # rocking-curve peak, in R = upd/I0 units
PEAK_WIDTH_DEG = 2.0e-4
Q_WIDTH = 2.0e-4           # 1/A, where the slit-smeared wings roll over


def _synthetic_ar_sweep():
    """AR positions of a fly scan: dense at the peak, sparse at high q.

    The real trajectory varies the stage speed, so the pulse positions are
    not uniform; a uniform sweep would put two points across the 5e-4 deg
    rocking curve and leave the peak fit nothing to work with.
    """
    before = AR_CENTER + np.geomspace(5e-2, 1e-5, 300)
    after = AR_CENTER - np.geomspace(1e-5, 5e-2, N_POINTS - 300)
    return np.concatenate((before, after))       # descending, as on the stage


def _synthetic_fx4_flyscan(path, transmission=1.0, excess=0.0,
                           write_metadata_group=True, trigger_mode=None,
                           trigger_mode_as_attr=False):
    """Write an FX4 fly-scan file matching saveFlyData.xml v2.0.

    *transmission* attenuates the rocking-curve peak (so the sample/blank
    peak-to-peak ratio is meaningful) and *excess* adds sample scattering
    above the blank's slit-smeared wings, which is what the Qmin search in
    calibrateAndSubtractFlyscan looks for.

    *write_metadata_group* False reproduces the deployed configuration, in
    which an over-long XML comment swallows the ``<group name="metadata">``
    tag so every one of those fields lands in ``/entry/flyScan`` instead.

    *trigger_mode* writes ``flyScan/fx4_trigger_mode`` (as an attribute of
    the group when *trigger_mode_as_attr*).  In "Ext. trig." the box records
    one point per pulse position with no extra leading position; otherwise
    (bulb, or no marker) AR_PulsePositions carries one extra leading point.
    """
    ar = _synthetic_ar_sweep()
    dtheta_deg = ar - AR_CENTER
    q = np.abs(4 * np.pi * np.sin(np.radians(dtheta_deg) / 2) / WAVELENGTH)

    R = transmission * PEAK_R * np.exp(-(dtheta_deg / PEAK_WIDTH_DEG) ** 2)
    R = R + 2.0 * (1 + (q / Q_WIDTH) ** 2) ** -1.5        # blank wings
    R = R + excess * (1 + (q / Q_WIDTH) ** 2) ** -1.75    # sample scattering
    upd = R * I0_CURRENT + DARK[UPD_RANGE]
    i0 = np.full(N_POINTS, I0_CURRENT)
    n_samples = CHANNEL_TIME / 1e-3

    with h5py.File(path, "w") as f:
        prog = f.create_dataset("/entry/program_name", data=b"saveFlyData.py")
        prog.attrs["config_version"] = "2.0"
        prog.attrs["counting_chain"] = "FX4"

        fly = f.create_group("/entry/flyScan")
        if trigger_mode is not None and "trig" in trigger_mode.lower():
            # Ext. trig.: point i pairs with AR_PulsePositions[i]
            fly["AR_PulsePositions"] = np.concatenate((ar, np.zeros(500)))
        else:
            # bulb: one extra leading point, then zero padding
            fly["AR_PulsePositions"] = np.concatenate(([ar[0] + 1e-3], ar, np.zeros(500)))
        if trigger_mode is not None:
            if trigger_mode_as_attr:
                fly.attrs["fx4_trigger_mode"] = trigger_mode
            else:
                fly["fx4_trigger_mode"] = trigger_mode.encode()
        fly["upd_current"] = upd
        fly["I0_current"] = i0
        fly["upd_sigma"] = 0.02 * upd
        fly["I0_sigma"] = 0.02 * i0
        fly["upd_total"] = upd * n_samples
        fly["I0_total"] = i0 * n_samples
        fly["channel_time"] = np.full(N_POINTS, CHANNEL_TIME)
        fly["sample_time"] = 1e-3
        fly["values_per_read"] = VALUES_PER_READ
        fly["n_points"] = N_POINTS
        fly["ring_overflows"] = 0
        fly["ring_overflows_I0"] = 0
        fly["upd_lurange"] = UPD_RANGE
        for i in range(5):
            fly[f"upd_bkg{i}"] = DARK[i]
            fly[f"upd_bkgErr{i}"] = DARK_ERR[i]
            fly[f"upd_amp_change_mask_time{i}"] = 0.01

        md = f.create_group("/entry/metadata") if write_metadata_group else fly
        md["detector_distance"] = 1073.0
        md["UPDsize"] = 4.95
        md["AR_center"] = AR_CENTER
        md["timeStamp"] = b"2026-09-27 09:00:00"
        # pA, and no trans_*_gain: saveFlyData.xml v2.0 stopped recording the
        # gains because the FX4 reading is gain-independent.
        md["trans_pin_counts"] = 1.2e7 * transmission
        md["trans_I0_counts"] = 6.6e4

        f["/entry/instrument/source/incident_wavelength"] = WAVELENGTH
        f["/entry/instrument/monochromator/wavelength"] = WAVELENGTH
        f["/entry/instrument/monochromator/energy"] = 21.0
        f["/entry/sample/thickness"] = 1.0
        f["/entry/sample/name"] = b"synthetic"


@pytest.fixture(params=[True, False],
                ids=["with-metadata-group", "metadata-fields-in-flyScan"])
def fx4_flyscan_pair(request, tmp_path):
    """A blank and a scattering sample FX4 fly scan in the same folder."""
    _synthetic_fx4_flyscan(tmp_path / "Blank_0001.h5",
                           write_metadata_group=request.param)
    _synthetic_fx4_flyscan(tmp_path / "Sample_0002.h5", transmission=0.75,
                           excess=4.0, write_metadata_group=request.param)
    return tmp_path


def test_import_fx4_flyscan(fx4_flyscan_pair):
    from matilda.supportFunctions import importFlyscan
    raw = importFlyscan(str(fx4_flyscan_pair), "Sample_0002.h5")
    assert raw["chain"] == CHAIN_FX4
    assert len(raw["ARangles"]) == N_POINTS
    assert np.allclose(raw["TimeInSec"], CHANNEL_TIME)
    # gain-independent chain: I0 gain is exactly 1, not the Femto value
    assert raw["metadata"]["I0Gain"] == 1.0
    assert raw["metadata"]["detector_distance"] == 1073.0
    assert raw["RangeIndex"] == UPD_RANGE


@pytest.mark.parametrize("mode, as_attr", [
    (None, False),              # pre-26.10.151957 file: today's bulb rule
    ("Ext. bulb", False),
    ("Ext. trig.", False),
    ("Ext. Trig.", True),       # attribute form, writer's capitalisation
])
def test_fx4_flyscan_point_position_pairing(tmp_path, mode, as_attr):
    """Every point must land on its own AR position whatever the trigger mode.

    Bulb drops the leading AR position; Ext. trig. keeps it (pairing shifted
    by one) and drops no data point, since the counts match exactly.
    """
    from matilda.supportFunctions import importFlyscan
    _synthetic_fx4_flyscan(tmp_path / "S_0001.h5", trigger_mode=mode,
                           trigger_mode_as_attr=as_attr)
    raw = importFlyscan(str(tmp_path), "S_0001.h5")
    assert len(raw["ARangles"]) == N_POINTS
    assert len(raw["UPD_array"]) == N_POINTS
    assert np.array_equal(raw["ARangles"], _synthetic_ar_sweep())
    assert raw["TriggerMode"] == mode


def test_is_ext_trig_mode():
    from matilda.supportFunctions import is_ext_trig_mode
    for text in ("Ext. trig.", "Ext. Trig.", "ext trig", " EXT.TRIG "):
        assert is_ext_trig_mode(text)
    for text in (None, "", "Ext. bulb", "Free run", "Ext. gate"):
        assert not is_ext_trig_mode(text)


def test_fx4_flyscan_prefers_the_fx4_dark_currents(tmp_path):
    """Femto-era upd_bkg* in /entry/metadata must not win over the FX4 ones.

    Both can be present: /entry/metadata gets usxLAX:pd01:seq02:bkg*, which is
    stale on this chain, while /entry/flyScan gets usxFX4:FX4:seq01:bkg*.
    """
    from matilda.supportFunctions import importFlyscan
    path = tmp_path / "Sample_0002.h5"
    _synthetic_fx4_flyscan(path, write_metadata_group=True)
    with h5py.File(path, "a") as f:
        for i in range(5):
            f[f"/entry/metadata/upd_bkg{i}"] = 1.0e6      # a Femto-era count
        # a field with no FX4 counterpart still comes from /entry/metadata
        assert f["/entry/metadata/UPDsize"][()] == 4.95

    raw = importFlyscan(str(tmp_path), "Sample_0002.h5")
    assert raw["metadata"]["upd_bkg1"] == DARK[1]
    assert raw["metadata"]["UPDsize"] == 4.95


def test_fx4_flyscan_intensity_is_a_plain_current_ratio(fx4_flyscan_pair):
    """I(q) = (upd_current - dark) / I0_current: no gain, no dwell term."""
    from matilda.supportFunctions import importFlyscan, calculatePD_Fly
    Sample = {"RawData": importFlyscan(str(fx4_flyscan_pair), "Sample_0002.h5")}
    reduced = calculatePD_Fly(Sample)
    raw = Sample["RawData"]
    expected = (raw["UPD_array"] - DARK[UPD_RANGE]) / raw["Monitor"]
    assert np.allclose(reduced["Intensity"], expected)
    assert np.allclose(reduced["UPD_gains"], 1.0)


def test_fx4_flyscan_errors_use_the_recorded_sigmas(fx4_flyscan_pair):
    """Per-interval error = electronic floor + shot-like term, through the ratio.

    Written out from the model in docs/fx4-flyscan-uncertainties.md rather than
    by calling fx4support, so a change to the helper cannot pass by itself.
    """
    from matilda.supportFunctions import (importFlyscan, calculatePD_Fly,
                                          calculatePDErrorFly)
    Sample = {"RawData": importFlyscan(str(fx4_flyscan_pair), "Sample_0002.h5")}
    Sample["reducedData"] = calculatePD_Fly(Sample)
    error = calculatePDErrorFly(Sample)["Error"]
    assert np.all(np.isfinite(error))
    assert np.all(error > 0)

    raw = Sample["RawData"]
    upd, i0 = raw["UPD_array"], raw["Monitor"]
    n_reads = CHANNEL_TIME / 1e-3
    dark, dark_err = DARK[UPD_RANGE], DARK_ERR[UPD_RANGE]
    q = fx4.FX4_SHOT_CHARGE_PC
    s_upd2 = ((0.02 * upd) ** 2 / (n_reads * VALUES_PER_READ)
              + q * np.clip(upd - dark, 0, None) / CHANNEL_TIME + dark_err ** 2)
    s_i02 = (0.02 * i0) ** 2 / (n_reads * VALUES_PER_READ) + q * i0 / CHANNEL_TIME
    R = (upd - dark) / i0
    expected = np.sqrt(s_upd2 + R ** 2 * s_i02) / i0
    assert np.allclose(error, expected, rtol=1e-10)


def test_fx4_error_of_a_zero_net_current_is_not_zero(fx4_flyscan_pair):
    """A point sitting exactly on the dark current still has its floor error."""
    from matilda.supportFunctions import (importFlyscan, calculatePD_Fly,
                                          calculatePDErrorFly)
    Sample = {"RawData": importFlyscan(str(fx4_flyscan_pair), "Sample_0002.h5")}
    Sample["RawData"]["UPD_array"][-5:] = DARK[UPD_RANGE]
    Sample["reducedData"] = calculatePD_Fly(Sample)
    error = calculatePDErrorFly(Sample)["Error"]
    assert np.all(error[-5:] > 0)


def test_fx4_flyscan_full_reduction(fx4_flyscan_pair):
    """End to end, including blank subtraction and desmearing."""
    from matilda.convertFlyscan import processFlyscan
    Sample = processFlyscan(str(fx4_flyscan_pair), "Sample_0002.h5",
                            blankPath=str(fx4_flyscan_pair),
                            blankFilename="Blank_0001.h5",
                            recalculateAllData=True)
    calibrated = Sample["CalibratedData"]
    assert calibrated["Q"] is not None
    assert len(calibrated["Q"]) > 50
    assert np.all(np.isfinite(calibrated["Intensity"]))
    assert calibrated["units"] == "[cm2/cm3]"


# ── transmission terms ───────────────────────────────────────────────────────

def test_fx4_missing_transmission_gains_are_not_a_problem(caplog):
    """saveFlyData v2.0 stops recording trans_*_gain — the reading is
    gain-independent, so both gains are 1 and nothing should be warned about."""
    from matilda.supportFunctions import transmissionTerms
    raw = {"chain": CHAIN_FX4, "filename": "GC_SRM3600_0131",
           "metadata": {"trans_pin_counts": 6.624e7, "trans_I0_counts": 2.689e5}}
    with caplog.at_level("WARNING"):
        pin, pin_gain, i0, i0_gain = transmissionTerms(raw)
    assert (pin, pin_gain, i0, i0_gain) == (6.624e7, 1.0, 2.689e5, 1.0)
    assert caplog.text == ""


def test_fx4_ignores_a_non_unity_recorded_gain(caplog):
    from matilda.supportFunctions import transmissionTerms
    raw = {"chain": CHAIN_FX4, "filename": "x_0001",
           "metadata": {"trans_pin_counts": 1e7, "trans_I0_counts": 1e5,
                        "trans_pin_gain": 1e8, "trans_I0_gain": 1.0}}
    with caplog.at_level("WARNING"):
        _, pin_gain, _, i0_gain = transmissionTerms(raw)
    assert (pin_gain, i0_gain) == (1.0, 1.0)
    assert "gain-independent" in caplog.text


def test_missing_transmission_counts_still_warns(caplog):
    from matilda.supportFunctions import transmissionTerms
    raw = {"chain": CHAIN_FX4, "filename": "x_0001",
           "metadata": {"trans_I0_counts": 2.689e5}}
    with caplog.at_level("WARNING"):
        assert transmissionTerms(raw) == (1.0, 1.0, 1.0, 1.0)
    assert "trans_pin_counts" in caplog.text


def test_scaler_chain_still_divides_by_the_gains():
    from matilda.supportFunctions import transmissionTerms
    raw = {"chain": CHAIN_SCALER, "filename": "old_0001",
           "metadata": {"trans_pin_counts": 1e7, "trans_pin_gain": 1e8,
                        "trans_I0_counts": 1e5, "trans_I0_gain": 1e6}}
    assert transmissionTerms(raw) == (1e7, 1e8, 1e5, 1e6)


def test_fx4_flyscan_transmission_survives_the_pipeline(fx4_flyscan_pair):
    """The sample/blank double ratio must recover the simulated transmission."""
    from matilda.convertFlyscan import processFlyscan
    Sample = processFlyscan(str(fx4_flyscan_pair), "Sample_0002.h5",
                            blankPath=str(fx4_flyscan_pair),
                            blankFilename="Blank_0001.h5",
                            recalculateAllData=True)
    assert Sample["CalibratedData"]["MeasuredTransmission"] == pytest.approx(0.75)


def test_fx4_flyscan_errors_are_finite_when_sigma_has_nans(fx4_flyscan_pair):
    """Real FX4 files carry a few NaNs in upd_sigma; a NaN there must not
    become a zero error, which would read as a perfectly known point."""
    from matilda.supportFunctions import (importFlyscan, calculatePD_Fly,
                                          calculatePDErrorFly)
    path = fx4_flyscan_pair / "Sample_0002.h5"
    with h5py.File(path, "a") as f:
        f["/entry/flyScan/upd_sigma"][3:9] = np.nan
    Sample = {"RawData": importFlyscan(str(fx4_flyscan_pair), "Sample_0002.h5")}
    Sample["reducedData"] = calculatePD_Fly(Sample)
    error = calculatePDErrorFly(Sample)["Error"]
    assert np.all(np.isfinite(error))
    assert np.all(error[3:9] > 0)


# ── FX4 step scan ────────────────────────────────────────────────────────────

def test_fx4_step_scan_has_no_gain_or_dwell_term():
    """Guard the property that distinguishes the chains, on source."""
    import inspect
    from matilda import convertUSAXS as cu
    src = inspect.getsource(cu._CorrectUPDStepFX4)
    assert "(UPD_array - Bckg_corr) / Monitor" in src
    assert "AmpGain" not in src


def test_fx4_signal_derived_smoothing_range(fx4_flyscan_pair):
    """Switch 3: the smoothing index must follow the signal, not upd_lurange."""
    from matilda import fx4support
    from matilda.supportFunctions import importFlyscan, calculatePD_Fly
    Sample = {"RawData": importFlyscan(str(fx4_flyscan_pair), "Sample_0002.h5")}
    on = calculatePD_Fly(Sample)["UPD_gainsIndx"]
    saved = fx4support.FX4_SIGNAL_DERIVED_SMOOTHING_RANGE
    try:
        fx4support.FX4_SIGNAL_DERIVED_SMOOTHING_RANGE = False
        off = calculatePD_Fly(Sample)["UPD_gainsIndx"]
    finally:
        fx4support.FX4_SIGNAL_DERIVED_SMOOTHING_RANGE = saved
    # Off: one post-scan range everywhere -> the slowest smoothing time for all.
    assert len(np.unique(off)) == 1
    # On: the bright rocking-curve peak gets a faster range than the tail.
    assert len(np.unique(on)) > 1
    assert on[np.argmax(Sample["RawData"]["UPD_array"])] < on[-1]


def test_signal_derived_range_index_thresholds():
    upd = np.array([2e6, 5e4, 1e3, 100.0, 5.0])
    assert np.allclose(fx4.signal_derived_range_index(upd), [0, 1, 2, 3, 4])


def test_scaler_chain_rebin_untouched_by_fx4_noise_model(tmp_path):
    """The FX4 smoothing-window treatment must not reach the scaler chain."""
    import matilda.supportFunctions as sf
    data = {"RawData": {"chain": CHAIN_SCALER},
            "reducedData": {"Q": np.linspace(0.0002, 0.05, 400),
                            "Intensity": np.linspace(10, 1, 400),
                            "Error": np.full(400, 1.0),
                            # present but must be ignored on this chain
                            "SmoothWindow": np.full(400, 1.0)}}
    out = sf.rebinData(data, num_points=50)
    plain = sf.rebin_QRSdata(data["reducedData"]["Q"],
                             data["reducedData"]["Intensity"],
                             data["reducedData"]["Error"], 50)
    assert np.array_equal(out["Error"], plain[2])


# ── Ext. trig. "sliver" points (firmware fault seen 2026-12-06) ──────────────

def _split_points(mean, total, sigma, channel_time, at, sliver_samples=2, sample_time=1e-3):
    """Split each point in *at* as the firmware does: the interval loses
    *sliver_samples* from its end to a new point inserted right after it.
    Both pieces keep the interval's mean and spread."""
    m, t, s, c = (list(np.asarray(a, dtype=float)) for a in (mean, total, sigma, channel_time))
    for k in sorted(at, reverse=True):
        n = round(t[k] / m[k])
        t[k] = m[k] * (n - sliver_samples)
        c[k] = (n - sliver_samples) * sample_time
        m.insert(k + 1, m[k])
        t.insert(k + 1, m[k] * sliver_samples)
        s.insert(k + 1, s[k])
        c.insert(k + 1, sliver_samples * sample_time)
    return (np.array(v) for v in (m, t, s, c))


def _add_slivers(path, upd_at, i0_at):
    with h5py.File(path, "a") as f:
        fly = f["/entry/flyScan"]
        for cur, tot, sig, at in (("upd_current", "upd_total", "upd_sigma", upd_at),
                                  ("I0_current", "I0_total", "I0_sigma", i0_at)):
            arrays = _split_points(fly[cur][()], fly[tot][()], fly[sig][()],
                                   fly["channel_time"][()], at)
            m, t, s, c = arrays
            for name, data in ((cur, m), (tot, t), (sig, s)):
                del fly[name]
                fly[name] = data
            if cur == "I0_current":              # channel_time follows I0
                del fly["channel_time"]
                fly["channel_time"] = c


def test_find_fx4_slivers():
    n = np.full(200, 50.0)
    n[[0, 37, 38, 120]] = [2, 2, 1, 2]        # incl. a leading and a doubled sliver
    n[150] = np.nan                           # undefined count: never a sliver
    n[60:64] = 110.0                          # slow stretch of the trajectory
    assert fx4.find_fx4_slivers(n).tolist() == [0, 37, 38, 120]


def test_point_sample_counts_has_no_fallback():
    counts = fx4.point_sample_counts([100.0, 0.0, 6.0], [2.0, 0.0, 3.0])
    assert counts[0] == 50 and np.isnan(counts[1]) and counts[2] == 2


def test_merge_fx4_slivers_pools_mean_and_sigma():
    rng = np.random.default_rng(1)
    a, b, c = rng.normal(10, 1, 48), rng.normal(13, 2, 2), rng.normal(11, 1, 50)
    mean = np.array([a.mean(), b.mean(), c.mean()])
    total = np.array([a.sum(), b.sum(), c.sum()])
    sigma = np.array([a.std(), b.std(), c.std()])
    ct = np.array([0.048, 0.002, 0.05])
    m, t, s, extra, k = fx4.merge_fx4_slivers(mean, total, sigma,
                                             extra={"channel_time": ct}, slivers=[1])
    ab = np.concatenate((a, b))
    assert k == 1 and len(m) == 2
    assert np.isclose(m[0], ab.mean()) and np.isclose(t[0], ab.sum())
    assert np.isclose(s[0], ab.std())
    assert np.isclose(m[1], c.mean()) and np.isclose(s[1], c.std())
    assert np.allclose(extra["channel_time"], [0.05, 0.05])


def test_merge_fx4_slivers_leading_point_goes_forward():
    mean = np.array([5.0, 7.0, 7.0])
    total = np.array([10.0, 350.0, 350.0])       # 2, 50, 50 samples
    m, t, _, _, k = fx4.merge_fx4_slivers(mean, total, slivers=[0])
    assert k == 1 and np.allclose(t, [360.0, 350.0]) and np.isclose(m[0], 360.0 / 52)


def test_merge_fx4_slivers_nothing_to_do():
    mean = np.full(20, 3.0)
    total = mean * 50
    m, t, s, extra, k = fx4.merge_fx4_slivers(mean, total)
    assert k == 0 and np.array_equal(m, mean) and s is None and extra == {}


def test_ext_trig_flyscan_slivers_are_merged(tmp_path):
    """Slivers on either box must not move any point off its AR position."""
    from matilda.supportFunctions import importFlyscan
    _synthetic_fx4_flyscan(tmp_path / "S_0001.h5", trigger_mode="Ext. trig.")
    clean = importFlyscan(str(tmp_path), "S_0001.h5")
    _synthetic_fx4_flyscan(tmp_path / "S_0002.h5", trigger_mode="Ext. trig.")
    _add_slivers(tmp_path / "S_0002.h5", upd_at=[0, 250, 251, 1400, 1999], i0_at=[700, 1500])
    raw = importFlyscan(str(tmp_path), "S_0002.h5")

    assert raw["SliversMerged"] == {"UPD": 5, "I0": 2}
    assert len(raw["UPD_array"]) == N_POINTS
    assert np.array_equal(raw["ARangles"], _synthetic_ar_sweep())
    for key in ("UPD_array", "Monitor", "UPD_total", "I0_total", "UPD_sigma",
                "I0_sigma", "TimeInSec"):
        assert np.allclose(raw[key], clean[key]), key


def test_bulb_flyscan_short_points_are_left_alone(tmp_path):
    """Files that are not Ext. trig. must reduce exactly as before."""
    from matilda.supportFunctions import importFlyscan
    _synthetic_fx4_flyscan(tmp_path / "B_0001.h5", trigger_mode="Ext. bulb")
    _add_slivers(tmp_path / "B_0001.h5", upd_at=[300], i0_at=[300])
    raw = importFlyscan(str(tmp_path), "B_0001.h5")
    assert raw["SliversMerged"] == {"UPD": 0, "I0": 0}
    assert len(raw["UPD_array"]) == N_POINTS          # truncated, not merged


REAL_SLIVER_FILE = ("/share1/USAXS_data/2026-12/12_02_ilavsky/data/data_usaxs/"
                    "GC_SRM3600_0377.h5")


@pytest.mark.skipif(not __import__("os").path.exists(REAL_SLIVER_FILE),
                    reason="beamline data not mounted")
def test_real_ext_trig_file_boxes_agree_after_merge():
    """GC_SRM3600_0377: 8000 pulses, UPD 8009 points, I0 8003.  After the
    merge both boxes must agree on (nearly) every interval length."""
    import os
    from matilda.supportFunctions import importFlyscan
    raw = importFlyscan(os.path.dirname(REAL_SLIVER_FILE), os.path.basename(REAL_SLIVER_FILE))
    assert raw["SliversMerged"] == {"UPD": 10, "I0": 4}
    n_upd = fx4.point_sample_counts(raw["UPD_total"], raw["UPD_array"])
    n_i0 = fx4.point_sample_counts(raw["I0_total"], raw["Monitor"])
    assert len(n_upd) == len(n_i0) == 7999
    assert np.mean(np.abs(n_upd - n_i0) <= 1) > 0.99

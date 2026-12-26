# these are support functions for Matilda

import h5py
import numpy as np
import logging
import os
import copy
import re
import pprint as pp
from pathlib import Path


from scipy.interpolate import interp1d
from scipy.optimize import curve_fit
from scipy.optimize import minimize
from .hdf5code import save_dict_to_hdf5, load_dict_from_hdf5, saveNXcanSAS, readMyNXcanSAS, find_matching_groups
# canonical copies of the dict helpers live in hdf5code; re-exported here
# because convertUSAXS/convertSWAXS historically import them from this module
from .hdf5code import read_group_to_dict, filter_nested_dict, USAXS_METADATA_KEYS
from . import fx4support          # the FX4_* switches are read through this
from .fx4support import (CHAIN_FX4, CHAIN_SCALER, FX4_RELATIVE_CURRENT_ERROR,
                         as_scalar, detect_counting_chain, lookup_many,
                         mean_of_samples, merge_fx4_slivers, range_indexed_array,
                         ratio_error, signal_derived_range_index, warn_ring_overflows)

MinQMinFindRatio = 1.05

# CONFIRMED 2026-07-08 (JIL): the flyscan MCA gets a dedicated 1e6 Hz clock
# (mca1 time base); step scans use the Joerger scaler internal 1e7 Hz clock
# (see convertUSAXS).  Both are correct for their geometry — do not unify.
# On the FX4 chain there is no clock to divide by at all: the electrometer
# reports a mean current, so importFlyscan supplies TimeInSec directly.
FLYSCAN_MCA_CLOCK_HZ = 1e6


def empty_calibrated_data():
    """Return the CalibratedData dict used when calibration is not possible
    (no blank provided, or too few points survived subtraction).

    A fresh dict is returned each call so callers can mutate it safely.
    """
    return {"SMR_Qvec": None,
            "SMR_Int": None,
            "SMR_Error": None,
            "SMR_dQ": None,
            "Kfactor": None,
            "OmegaFactor": None,
            "blankname": None,
            "thickness": None,
            "units": "[cm2/cm3]",
            "Intensity": None,
            "Q": None,
            "Error": None,
            "dQ": None,
            "slitLength": None,
            }

# Thickness used when the recorded or requested one is not usable (<= 0, NaN,
# missing).  Same repair as Igor Indra (IN3_CalcScattering: "if
# (SampleThickness <= 0) SampleThickness = 1"): a beamline user gets data on a
# relative scale with a warning instead of a crash.  Recorded in the reduced
# entry as sasnote "thickness_replaced" / "thickness_note".
REPLACEMENT_THICKNESS_MM = 1.0


def usable_thickness_mm(thickness_mm, source="file"):
    """Return a thickness the calibration can divide by, and a note if repaired.

    Args:
        thickness_mm: Sample thickness in mm (from the file or an override).
        source: Where the value came from ("file" or "override"), for the message.

    Returns:
        (thickness_mm, note): *note* is None when the value was usable, else a
        one-line explanation; the thickness is then REPLACEMENT_THICKNESS_MM.
    """
    try:
        value = float(thickness_mm)
    except (TypeError, ValueError):
        value = float("nan")
    if np.isfinite(value) and value > 0:
        return value, None
    note = (f"Sample thickness {thickness_mm!r} mm ({source}) is not usable; "
            f"{REPLACEMENT_THICKNESS_MM:g} mm used instead (Igor convention). "
            "Absolute intensity scale is wrong by the ratio of true to assumed thickness.")
    logging.warning(note)
    return REPLACEMENT_THICKNESS_MM, note


def reduction_provenance(technique, Sample, *, thickness_override=None,
                         transmission_override=None, qmin_override=None,
                         minQMinFindRatio=None, use_mu=False, mu=None,
                         per_gram=False, density=None, desmear_info=None,
                         num_points=None):
    """Collect the reduction provenance that saveNXcanSAS writes to ``sasprocess``.

    Called by the converters after calibration.  Returns a flat dict of
    scalars (None values are skipped when written; units are in
    hdf5code.PROVENANCE_UNITS).  Computed values are taken from
    Sample["CalibratedData"] (USAXS) or Sample["calib2DData"] (SAXS/WAXS),
    so the record states what the reduction actually used, not only what
    was requested.

    Additive only: names here end up in NXcanSAS files read by pyirena,
    DataReporter and Igor Irena.
    """
    cd = Sample.get("CalibratedData") or {}
    c2 = Sample.get("calib2DData") or {}
    raw = Sample.get("RawData") or {}

    def pick(key):
        value = cd.get(key)
        return c2.get(key) if value is None else value

    t_override = (float(transmission_override)
                  if transmission_override is not None and transmission_override > 0 else None)
    q_override = float(qmin_override) if qmin_override is not None and qmin_override > 0 else None
    mu_mode = bool(use_mu and mu is not None and mu > 0)
    transmission_used = cd.get("MeasuredTransmission")
    if transmission_used is None:
        transmission_used = c2.get("transmission")

    prov = {
        "technique": technique,
        "counting_chain": raw.get("chain"),
        "blank_file": pick("blankname"),
        # transmission
        "transmission_used": transmission_used,
        "transmission_measured": pick("transmission_measured"),
        "transmission_override": t_override,
        "transmission_overridden": t_override is not None,
        "PeakToPeakTransmission": cd.get("PeakToPeakTransmission"),
        "MSAXSCorrection": cd.get("MSAXSCorrection"),
        # thickness
        "thickness_used": pick("thickness"),
        "thickness_file": pick("thickness_file"),
        "thickness_override": float(thickness_override) if thickness_override is not None else None,
        # Set when a thickness <= 0 was replaced by 1 mm (usable_thickness_mm).
        "thickness_replaced": bool(pick("thickness_note")),
        "thickness_note": pick("thickness_note"),
        # True only when the override is what the calibration used (in mu mode
        # it is just the fallback for a transmission outside (0, 1)).
        "thickness_overridden": bool(
            thickness_override is not None and pick("thickness") is not None
            and np.isclose(float(pick("thickness")), float(thickness_override))),
        # mu mode: thickness from T and mu
        "mu_mode": mu_mode,
        "mu": float(mu) if mu_mode else None,
        "calculated_mu": pick("calculated_mu"),
        "per_gram": bool(per_gram and density is not None and density > 0),
        "density": float(density) if per_gram and density is not None and density > 0 else None,
        "units": cd.get("units"),
    }
    if technique in ("Flyscan", "StepScan"):
        prov.update({
            "qmin_used": cd.get("qmin_used"),
            "calculated_qmin": cd.get("calculated_qmin"),
            "qmin_override": q_override,
            "qmin_overridden": q_override is not None,
            "minQMinFindRatio": minQMinFindRatio,
            "num_points": num_points,
            "desmeared": bool(desmear_info),
        })
        slivers = raw.get("SliversMerged")
        if slivers:
            prov["fx4_slivers_merged_upd"] = slivers.get("UPD")
            prov["fx4_slivers_merged_i0"] = slivers.get("I0")
        prov.update(desmear_info or {})
    else:
        prov["num_points"] = num_points
        # Constant added to the whole curve when it went negative
        # (convertSWAXS.fixOversubtractedData); intensity units, 0 = none.
        prov["oversubtraction_offset"] = c2.get("oversubtraction_offset")
    return prov


## support stuff here


## importFlyscan loads data from flyscan NX file. It should be same for QR pass as well as for calibrated data processing.
def importFlyscan(path, filename):
    """Read a USAXS fly-scan NeXus file into the RawData dictionary.

    Handles both counting chains (see fx4support):

    * ``scaler`` — Struck 3820 MCS + Femto amplifiers.  mca1 is the 50 MHz
      clock, mca2/mca3 are accumulated I0/UPD counts, and the amplifier gain
      changes recorded in ``changes_DDPCA300_*`` drive the gain lookup and the
      dead-time masking.
    * ``FX4``    — FX4 electrometers.  ``upd_current``/``I0_current`` are
      gain-independent mean picoamps over each PSO interval, so there is no
      gain array and no dwell divisor.  ``upd_sigma``/``I0_sigma`` and
      ``upd_total``/``I0_total`` carry the per-interval statistics used for
      the uncertainties.

    Keys common to both chains: ARangles, TimePerPoint (raw, chain-specific
    units), TimeInSec (always seconds), Monitor, UPD_array, metadata,
    instrument, sample, and ``chain``.
    """
    with h5py.File(os.path.join(path, filename), 'r') as file:
        if detect_counting_chain(file) == CHAIN_FX4:
            return _importFlyscanFX4(file, filename)
        return _importFlyscanScaler(file, filename)


def fx4_flyscan_trigger_mode(fly):
    """Return the FX4 trigger mode recorded in a /entry/flyScan group, or None.

    saveFlyData writes ``fx4_trigger_mode`` (usxFX4:FX4:TriggerMode).  It is
    read as a dataset first and as an attribute of the group second, because
    the plan and the deployed writer disagree on which; files written before
    the 26.10.151957 firmware have neither.
    """
    raw = None
    if 'fx4_trigger_mode' in fly:
        raw = fly['fx4_trigger_mode'][()]
    elif 'fx4_trigger_mode' in fly.attrs:
        raw = fly.attrs['fx4_trigger_mode']
    value = as_scalar(raw) if raw is not None else None
    if value is None:
        return None
    value = str(value).strip()
    return value or None


def is_ext_trig_mode(trigger_mode):
    """True for the FX4 "Ext. trig." mode, tolerant of case, dots and spaces."""
    if not trigger_mode:
        return False
    return re.sub(r'[\s.]', '', str(trigger_mode)).lower() == 'exttrig'


def _importFlyscanFX4(file, filename):
    """Read the FX4 (picoamp) fly-scan layout — see importFlyscan."""
    fly = file['/entry/flyScan']
    # upd_current / I0_current are already means over each PSO interval, so
    # they are used point by point with no gain and no timing correction.
    UPD_array = np.ravel(np.array(fly['upd_current']))
    Monitor = np.ravel(np.array(fly['I0_current']))
    trigger_mode = fx4_flyscan_trigger_mode(fly)

    def _full(name):
        return np.ravel(np.array(fly[name])) if name in fly else None

    UPD_sigma, I0_sigma = _full('upd_sigma'), _full('I0_sigma')
    UPD_total, I0_total = _full('upd_total'), _full('I0_total')
    channel_time = _full('channel_time')

    # Ext. trig. only: fold the firmware's 1-2 sample "sliver" points back into
    # the interval they were split from (fx4support.FX4_SLIVER_FRACTION), per
    # box, before anything is paired with an AR position.  Bulb files and
    # files without the marker are untouched, so they reduce bit-identically.
    slivers_merged = {"UPD": 0, "I0": 0}
    if is_ext_trig_mode(trigger_mode) and UPD_total is not None and I0_total is not None:
        UPD_array, UPD_total, UPD_sigma, _, slivers_merged["UPD"] = merge_fx4_slivers(
            UPD_array, UPD_total, UPD_sigma)
        extra = {} if channel_time is None else {"channel_time": channel_time}
        Monitor, I0_total, I0_sigma, extra, slivers_merged["I0"] = merge_fx4_slivers(
            Monitor, I0_total, I0_sigma, extra=extra)
        channel_time = extra.get("channel_time")
        if any(slivers_merged.values()):
            logging.info(f"{filename}: merged FX4 sliver points (Ext. trig. firmware fault): "
                         f"UPD {slivers_merged['UPD']}, I0 {slivers_merged['I0']}.")
    num_elements = min(len(UPD_array), len(Monitor))

    # AR_PulsePositions is 8k-padded with zeros.  How a point pairs with a
    # position depends on the FX4 trigger mode that wrote the file:
    #
    # * "Ext. bulb" (and every file without fx4_trigger_mode — the firmware
    #   before 26.10.151957): point i pairs with AR_PulsePositions[i+1], i.e.
    #   the leading position is dropped, exactly as on the scaler chain.
    #   Files without the marker must keep reducing bit-identically.
    # * "Ext. trig.": a point runs from rising edge i to rising edge i+1, so
    #   point i pairs with AR_PulsePositions[i] — the pairing shifts by one.
    #   The box records exactly as many points as there are pulse positions,
    #   so there is no junk tail point to drop.
    ARangles = np.ravel(np.array(fly['AR_PulsePositions']))
    if not is_ext_trig_mode(trigger_mode):
        ARangles = ARangles[1:]
    ARangles = np.trim_zeros(ARangles, 'b')
    if len(ARangles) != num_elements:
        logging.info(f"{filename}: FX4 trigger mode {trigger_mode or 'unrecorded (bulb rule)'}: "
                     f"{num_elements} points vs {len(ARangles)} AR positions; "
                     "truncating to the shorter.")
    num_elements = min(num_elements, len(ARangles))

    def _cut(arr):
        return None if arr is None else arr[:num_elements]

    ARangles = ARangles[:num_elements]
    UPD_array = UPD_array[:num_elements]
    Monitor = Monitor[:num_elements]
    UPD_sigma = _cut(UPD_sigma)
    I0_sigma = _cut(I0_sigma)
    UPD_total = _cut(UPD_total)
    I0_total = _cut(I0_total)

    # channel_time is derived by saveFlyData (N = I0_total/I0_current,
    # dt = N * sample_time).  It is a diagnostic, never a normalisation term,
    # but it is the per-point measurement time the smoothing needs.
    sample_time = lookup_many([fly], 'sample_time', 0.0) or 0.0
    TimeInSec = _cut(channel_time)
    if TimeInSec is None or len(TimeInSec) < num_elements:
        samples = mean_of_samples(I0_total, Monitor)
        if samples is not None and sample_time:
            TimeInSec = samples * float(sample_time)
        else:
            logging.warning(f"{filename}: no channel_time and no usable I0_total; "
                            "assuming a uniform 1 ms interval for smoothing only.")
            TimeInSec = np.full(num_elements, 1e-3)
    TimeInSec = np.asarray(TimeInSec, dtype=float)[:num_elements]

    warn_ring_overflows({'ring_overflows': lookup_many([fly], 'ring_overflows'),
                         'ring_overflows_I0': lookup_many([fly], 'ring_overflows_I0')},
                        filename)

    # Metadata.  The FX4 saveFlyData configuration records the counting-chain
    # fields inside /entry/flyScan, and some deployments write no
    # /entry/metadata group at all, so both locations are searched.
    #
    # Precedence matters and differs by field.  /entry/metadata can carry
    # Femto-era copies of upd_bkg* / upd_bkgErr* (from usxLAX:pd01:seq02) that
    # are stale on this chain, so for the counting-chain fields /entry/flyScan
    # (usxFX4:FX4:seq01) wins.  For the geometry and transmission fields there
    # is no FX4 counterpart and /entry/metadata is the real source.
    metadata_group = file['/entry/metadata'] if '/entry/metadata' in file else None
    if metadata_group is None:
        logging.warning(f"{filename}: no /entry/metadata group; reading fly-scan "
                        "metadata from /entry/flyScan instead.")
    chain_fields = ({f'upd_bkg{i}' for i in range(5)}
                    | {f'upd_bkgErr{i}' for i in range(5)}
                    | {f'upd_amp_change_mask_time{i}' for i in range(5)}
                    | {'upd_lurange', 'sample_time', 'values_per_read',
                       'ring_overflows', 'ring_overflows_I0', 'counting_chain'})
    fx4_first = [fly, metadata_group]
    metadata_first = [metadata_group, fly]
    metadata_dict = {}
    for key in USAXS_METADATA_KEYS:
        sources = fx4_first if key in chain_fields else metadata_first
        value = lookup_many(sources, key)
        if value is not None:
            metadata_dict[key] = value
    # FX4 readings are gain-independent: I0 is already pA, so the I0 gain that
    # the scaler chain divided out is exactly 1 here.
    metadata_dict['I0AmpGain'] = 1.0
    metadata_dict['I0Gain'] = 1.0

    # The autoranger's range is recorded once, after the scan — there is no
    # per-point range in the FX4 fly-scan file.  It only selects the dark
    # current, which is why a single value is still useful.
    range_index = lookup_many(fx4_first, 'upd_lurange')

    instrument_dict = filter_nested_dict(read_group_to_dict(file['/entry/instrument']),
                                         ['monochromator', 'source', 'energy',
                                          'wavelength', 'incident_wavelength'])
    sample_dict = read_group_to_dict(file['/entry/sample'])

    check_arrays_same_length(ARangles, TimeInSec, Monitor, UPD_array)
    return {"filename": os.path.splitext(filename)[0],
            "chain": CHAIN_FX4,
            "ARangles": ARangles,
            "TimePerPoint": TimeInSec,      # already seconds on this chain
            "TimeInSec": TimeInSec,
            "Monitor": Monitor,
            "UPD_array": UPD_array,
            "UPD_sigma": UPD_sigma,
            "I0_sigma": I0_sigma,
            "UPD_total": UPD_total,
            "I0_total": I0_total,
            "RangeIndex": range_index,
            "SampleTime": sample_time,
            "TriggerMode": trigger_mode,
            "SliversMerged": slivers_merged,
            "AmpGain": None,
            "Channel": None,
            "VToFFactor": None,
            "AmpReqGain": None,
            "metadata": metadata_dict,
            "instrument": instrument_dict,
            "sample": sample_dict,
            }


def _importFlyscanScaler(file, filename):
    """Read the legacy Struck-scaler (counts) fly-scan layout."""
    #read various data sets
    # mca1/2/3 always contain exactly the number of collected data points — no padding.
    # Use mca1 length as ground truth, then align ARangles to it.
    dataset = file['/entry/flyScan/mca1']
    TimePerPoint = np.ravel(np.array(dataset))
    dataset = file['/entry/flyScan/mca2']
    Monitor = np.ravel(np.array(dataset))
    dataset = file['/entry/flyScan/mca3']
    UPD_array = np.ravel(np.array(dataset))
    num_elements = min(len(TimePerPoint), len(Monitor), len(UPD_array))

    # AR_PulsePositions is always 8k-padded with zeros and has one extra leading point.
    # Strip the leading extra point and trailing zero-padding, then clip to num_elements.
    dataset = file['/entry/flyScan/AR_PulsePositions']
    ARangles = np.ravel(np.array(dataset))
    ARangles = ARangles[1:]                      # skip leading extra point
    ARangles = np.trim_zeros(ARangles, 'b')      # strip trailing zero-padding
    num_elements = min(num_elements, len(ARangles))

    # Trim all arrays to the agreed-upon length
    ARangles     = ARangles[:num_elements]
    TimePerPoint = TimePerPoint[:num_elements]
    Monitor      = Monitor[:num_elements]
    UPD_array    = UPD_array[:num_elements]
    #Arrays for UPD gain changes
    dataset = file['/entry/flyScan/changes_DDPCA300_ampGain']
    AmpGain = np.ravel(np.array(dataset))
    dataset = file['/entry/flyScan/changes_DDPCA300_ampReqGain']
    AmpReqGain = np.ravel(np.array(dataset))
    dataset = file['/entry/flyScan/changes_DDPCA300_mcsChan']
    Channel = np.ravel(np.array(dataset))
    dataset = file['/entry/flyScan/mca_clock_frequency']
    vTof = np.full_like(np.ravel(np.array(dataset)), 1e6, dtype=float)
    #vTof = 1e6  overwrite, the mca_clock_frequency (5e7) value is simply wrong.
    #metadata
    metadata_group = file['/entry/metadata']
    metadata_dict = read_group_to_dict(metadata_group)
    metadata_dict = filter_nested_dict(metadata_dict, USAXS_METADATA_KEYS)
    # we need this key to be there also... COpy of the other one.
    I0Gain=metadata_dict["I0AmpGain"]
    metadata_dict["I0Gain"]=I0Gain
    #Instrument
    keys_to_keep = ['monochromator', 'energy', 'wavelength']
    instrument_group = file['/entry/instrument']
    instrument_dict = read_group_to_dict(instrument_group)
    instrument_dict = filter_nested_dict(instrument_dict, keys_to_keep)
    # sample
    sample_group = file['/entry/sample']
    sample_dict = read_group_to_dict(sample_group)

    # Call the function with your arrays
    check_arrays_same_length(ARangles, TimePerPoint, Monitor, UPD_array)
    # mca1 counts a dedicated 1 MHz clock; TimeInSec is the chain-independent
    # measurement time the rest of the pipeline works in.
    #Package these results into dictionary
    data_dict = {"filename": os.path.splitext(filename)[0],
                "chain": CHAIN_SCALER,
                "ARangles":ARangles,
                "TimePerPoint": TimePerPoint,
                "TimeInSec": TimePerPoint / FLYSCAN_MCA_CLOCK_HZ,
                "Monitor":Monitor,
                "UPD_array": UPD_array,
                "AmpGain": AmpGain,
                "Channel": Channel,
                "VToFFactor": vTof,
                "AmpReqGain": AmpReqGain,
                "metadata": metadata_dict,
                "instrument": instrument_dict,
                "sample": sample_dict,
                }

    return data_dict

# this finds the best blank scan for any scan.
# rules: same folder and order number lower than the sample scan., the closest one. 
def findProperBlankScan(scan_path, scan_filename, ListOfBlanks):
    #logging.info(f"Looking for proper Blanks for to process scan: {scan_filename} in path: {scan_path}")

    sample_base, sample_num, sample_ext = _parse_filename_info(scan_filename)

    selected_blank_path = None
    selected_blank_filename = None

    if sample_base is None or sample_num is None:
        logging.warning(f"Could not parse sample filename: {scan_filename} to find its number. Proceeding without blank.")
    else:
        logging.debug(f"Parsed sample {scan_filename}: base='{sample_base}', num={sample_num}, ext='{sample_ext}'")
        def _user_root(folder):
            # Two levels up groups one user's data.  A folder directly under a
            # drive root (C:\\data, /data) has no such level: fall back to the
            # highest ancestor there is instead of raising IndexError.
            parents = Path(folder).parents
            return parents[min(1, len(parents) - 1)] if len(parents) else Path(folder)

        scan_root = _user_root(scan_path)
        candidate_blanks = []
        for bl_path, bl_filename in ListOfBlanks:
            #if bl_path == scan_path:  # Blank must be in the same path
            if _user_root(bl_path) == scan_root:                  # new setup - they just need to be in the same user folder, not whole. paths  
                blank_base, blank_num, blank_ext = _parse_filename_info(bl_filename)
                if blank_base and blank_num is not None and blank_ext == sample_ext:
                    if blank_num < sample_num:
                        candidate_blanks.append({
                            'path': bl_path,
                            'filename': bl_filename,
                            'number': blank_num
                        })
        
        if candidate_blanks:
            # Sort candidates by their number in descending order to get the largest number < sample_num
            candidate_blanks.sort(key=lambda b: b['number'], reverse=True)
            best_blank = candidate_blanks[0]
            selected_blank_path = best_blank['path']
            selected_blank_filename = best_blank['filename']
            logging.info(f"Found blank for {scan_filename}: {selected_blank_filename} (num: {best_blank['number']}) in path {selected_blank_path}")
        else:
            logging.warning(f"No suitable blank found for sample {scan_filename} (num: {sample_num}) in path '{scan_path}'.")

        # try:
        #     #    processFlyscan(samplePath,samplename,blankPath=blankPath,blankFilename=blankFilename,recalculateAllData=True)
        #     results.append(processFlyscan(path, filename, blankPath=selected_blank_path,blankFilename=selected_blank_filename,recalculateAllData=True))
        # except:
        #     pass
        #     #print("Done processing the Flyscans")
        # Call the imported processFlyscan (singular) which does the actual data reduction
        logging.info(f"Found blank for {scan_filename} , blank name : {selected_blank_filename}")
    return selected_blank_path, selected_blank_filename   

# Version of the reduction cached in a blank file under entry/blankData.  Bump
# it whenever the blank-side reduction changes, so stale caches are recomputed.
# Shared by fly-scan and step-scan blanks (getBlankStepscan in convertUSAXS).
#   2 (2026-11): FX4 noise model, linear smoothing with propagated error,
#                negative-intensity lift moved after smoothing.
#   3 (2026-11): blank records its counting chain ("chain") so a sample is
#                never calibrated against a blank from the other chain;
#                step-scan blanks are versioned too.
#   4 (2026-12): scaler step-scan error fix and fly-scan rebin/mask fixes
#                (see REDUCTION_VERSION 2 in hdf5code).
BLANK_CACHE_VERSION = 4


def loadCachedBlank(hdf_file, location, blankFilename, recalculateAllData=False):
    """Return the blank cached at *location* if it is current, else None.

    A cached blank is reused only when it carries the current
    BLANK_CACHE_VERSION.  When *recalculateAllData* is set, or the cache is
    stale, the group is deleted so the caller recomputes and rewrites it.
    """
    if location not in hdf_file:
        return None
    if recalculateAllData:
        del hdf_file[location]
        logging.info(f"Deleted existing group '{location}' in {blankFilename}.")
        return None
    cached = load_dict_from_hdf5(hdf_file, location)
    try:
        cached_version = int(np.ravel(cached.get("BlankCacheVersion", 0))[0])
    except (TypeError, ValueError, IndexError):
        cached_version = 0
    if cached_version == BLANK_CACHE_VERSION:
        logging.info(f"Used existing Blank data from {blankFilename}")
        return cached
    del hdf_file[location]
    logging.info(f"Cached Blank data in {blankFilename} is version "
                 f"{cached_version}, current is {BLANK_CACHE_VERSION}; recalculating.")
    return None


def checkBlankChain(Sample):
    """Raise if the sample and its blank were counted with different chains.

    The scaler chain gives counts/gain, the FX4 chain gain-independent
    picoamps; subtracting one from the other is meaningless.  convertSWAXS
    makes the same check for area-detector frames.
    """
    chain = Sample["RawData"].get("chain", CHAIN_SCALER)
    blank_chain = Sample["BlankData"].get("chain", CHAIN_SCALER)
    if chain != blank_chain:
        raise ValueError(
            f"{Sample['RawData'].get('filename', '?')} was counted with the {chain} chain "
            f"but the blank {Sample['BlankData'].get('blankname', '?')} with {blank_chain}. "
            "They are not comparable: one is in counts, the other in picoamps.")


def getBlankFlyscan(blankPath, blankFilename, recalculateAllData=False):
      # will reduce the blank linked as input into Igor BL_R_Int 
      # after reducing this first time, data are saved in Nexus file for subsequent use. 
      # We get the BL_QRS and calibration data as result.
    # Open the HDF5 file in read/write mode
    location = 'entry/blankData/'
    Filepath = os.path.join(blankPath, blankFilename)
    with h5py.File(Filepath, 'r+') as hdf_file:
            # Reuse the cached blank only if it was made by this reduction
            # version; otherwise recompute it, so a blank cached before a
            # change to the blank-side reduction is never silently mixed
            # with a sample reduced the new way.
            cached = loadCachedBlank(hdf_file, location, blankFilename, recalculateAllData)
            if cached is not None:
                return cached
            Blank = dict()
            Blank["RawData"]=importFlyscan(blankPath, blankFilename)         #import data
            (BlTransCounts, BlTransGain,
             BlI0Counts, BlI0Gain) = transmissionTerms(Blank['RawData'])
            Blank["BlankData"]= calculatePD_Fly(Blank)                  # Creates Intensity with corrected gains and background subtraction
            Blank["BlankData"].update({"blankname":blankFilename})      # add the name of the blank file
            Blank["BlankData"].update({"BlTransCounts":BlTransCounts})  # add the BlTransCounts
            Blank["BlankData"].update({"BlTransGain":BlTransGain})      # add the BlTransGain
            Blank["BlankData"].update({"BlI0Counts":BlI0Counts})        # add the BlI0Counts
            Blank["BlankData"].update({"BlI0Gain":BlI0Gain})            # add the BlTransGain
            Blank["BlankData"].update(calculatePDErrorFly(Blank, isBlank=True))          # Calculate UPD error, mostly the same as in Igor                
            Blank["BlankData"].update(beamCenterCorrection(Blank,useGauss=0, isBlank=True)) #Beam center correction
            Blank["BlankData"].update(smooth_r_data(Blank["BlankData"]["Intensity"],     #smooth data data
                                                    Blank["BlankData"]["Q"],
                                                    Blank["BlankData"]["UPD_gainsIndx"],    # range INDEX (0-4), not gain values
                                                    Blank["BlankData"]["Error"],
                                                    Blank["RawData"]["TimeInSec"],
                                                    replaceNans=True, time_base=1.0,
                                                    fx4_noise_model=Blank["RawData"].get("chain") == CHAIN_FX4))
            Blank["BlankData"]["BlankCacheVersion"] = BLANK_CACHE_VERSION
            Blank["BlankData"]["chain"] = Blank["RawData"].get("chain", CHAIN_SCALER)
            # we need to return just the BlankData part 
            BlankData=dict()
            BlankData=Blank["BlankData"]
            # Create the group and dataset for the new data inside the hdf5 file for future use. 
            save_dict_to_hdf5(BlankData, location, hdf_file)
            logging.info(f"Appended new Blank data to 'entry/blankData' in {blankFilename}.")
            return BlankData

def transmissionTerms(raw_data):
    """Return (pin_counts, pin_gain, I0_counts, I0_gain) for a USAXS scan.

    Only the ratio (pin/pin_gain)/(I0/I0_gain) is used, in
    calibrateAndSubtractFlyscan, and only relative to the blank's.

    On the FX4 chain the diode and I0 readings are gain-independent picoamps,
    so there is no gain to divide by and ``saveFlyData.xml`` v2.0 stops
    recording ``trans_pin_gain`` / ``trans_I0_gain`` altogether.  Their
    absence is normal, not a problem: both gains are 1 by construction.  (The
    FX4 step-scan writer still emits them, as exactly 1.0.)

    A missing *count* is a real problem — the transmission cannot be measured
    at all — so that falls back to T = 1.0 with a warning.
    """
    metadata_dict = raw_data["metadata"]
    filename = raw_data.get("filename", "?")
    counts = ('trans_pin_counts', 'trans_I0_counts')
    gains = ('trans_pin_gain', 'trans_I0_gain')

    missing_counts = [n for n in counts if metadata_dict.get(n) is None]
    if missing_counts:
        logging.warning(f"{filename}: transmission fields {missing_counts} are missing; "
                        "assuming transmission = 1.0. Absolute calibration and "
                        "the MSAXS correction will be wrong for this scan.")
        return (1.0, 1.0, 1.0, 1.0)

    pin_counts, I0_counts = (float(metadata_dict[n]) for n in counts)

    if raw_data.get("chain") == CHAIN_FX4:
        for name in gains:
            recorded = metadata_dict.get(name)
            if recorded is not None and not np.isclose(float(recorded), 1.0):
                logging.warning(f"{filename}: FX4 scan records {name} = "
                                f"{float(recorded):g}, but FX4 readings are "
                                "gain-independent. Using 1.0.")
        return (pin_counts, 1.0, I0_counts, 1.0)

    missing_gains = [n for n in gains if metadata_dict.get(n) is None]
    if missing_gains:
        logging.warning(f"{filename}: transmission gains {missing_gains} are missing "
                        "on a scaler-chain scan; assuming 1.0. The measured "
                        "transmission will be wrong unless the amplifiers really "
                        "were at unity gain.")
    pin_gain, I0_gain = (float(metadata_dict.get(n, 1.0)) for n in gains)
    return (pin_counts, pin_gain, I0_counts, I0_gain)


def normalizeByTransmission(Sample):
    # This is a simple normalization of the Sample Intensity by transmission. 
    # It will be used for background subtraction.
    PeakIntensitySample = Sample["reducedData"]["Maximum"]
    PeakIntensityBlank = Sample["BlankData"]["Maximum"]
    PeakToPeakTransmission = PeakIntensitySample/PeakIntensityBlank
    #BlankIntensity = Sample["BlankData"]["Intensity"]
    Intensity = Sample["reducedData"]["Intensity"]
    Intensity = Intensity / PeakToPeakTransmission
    Error = Sample["reducedData"]["Error"]
    Error = Error / PeakToPeakTransmission
    result = {"Intensity":Intensity,
            "Error":Error,
            "PeakToPeakTransmission":PeakToPeakTransmission
            }
    return result
    
def calibrateAndSubtractFlyscan(Sample, minQMinFindRatio=1.05, thickness_override=None,
                                 use_mu=False, mu=None, per_gram=False, density=None,
                                 transmission_override=None, qmin_override=None):
    # This is a step where we subtract and calibrate the sample and Blank. 
    Intensity = Sample["reducedData"]["Intensity"]
    BL_Intensity = Sample["BlankData"]["Intensity"]
    Error = Sample["reducedData"]["Error"]
    BL_Error = Sample["BlankData"]["Error"]
    Q = Sample["reducedData"]["Q"]
    BL_Q = Sample["BlankData"]["Q"]

    FWHMSample = Sample["reducedData"]["FWHM"]
    FWHMBlank = Sample["BlankData"]["FWHM"]
    wavelength =  Sample["reducedData"]["wavelength"]
    PeakToPeakTransmission =  Sample["reducedData"]["PeakToPeakTransmission"]
    (SaTransCounts, SaTransGain,
     SaI0Counts, SaI0Gain) = transmissionTerms(Sample['RawData'])
    BlTransCounts = Sample['BlankData']['BlTransCounts']
    BlTransGain = Sample['BlankData']['BlTransGain']
    BlI0Counts = Sample['BlankData']['BlI0Counts']
    BlI0Gain = Sample['BlankData']['BlI0Gain']

    #TODO: remove nans from both sets of arrays here. 
    
    #Intensity and Error are corrected for transmission in normalize by transmission above. 
    SMR_Qvec, SMR_Int, SMR_Error, IntRatio = subtract_data(Q, Intensity,Error, BL_Q, BL_Intensity, BL_Error)
    # Sample's smoothing window (FX4), carried on the SMR grid for rebinData.
    SMR_Window = Sample["reducedData"].get("SmoothWindow")
    if SMR_Window is not None and len(SMR_Window) != len(SMR_Qvec):
        SMR_Window = None
    # we need to fix negative intensities as Igor does in IN3_FixNegativeIntensities
    # use NaN-safe variants: SMR_Int may contain NaNs from masked gain changes
    MaxSMR_Int = np.nanmax(SMR_Int)
    #find min value in SMR_Int for points from half to end
    MinSMR_Int = np.nanmin(SMR_Int[int(len(SMR_Int)/2):])
    #if MinSMR_Int < 0, then we need add to SMR_Int enough to lift it above zero
    ScaleByBackground = 1.1         #this is from Igor code IN3_FixNegativeIntensities
    ScaleByIntMax = 3e-11           #this is from Igor code IN3_FixNegativeIntensities
    if MinSMR_Int < 0:
        AddToSMR_Int = abs(MinSMR_Int) * ScaleByBackground + ScaleByIntMax * MaxSMR_Int
        SMR_Int = SMR_Int + AddToSMR_Int
    # now we needd to select Qmin which makes sense for the instrument resolution and sample scattering
    # find Qmin as the first point where we get above 5% of the background level and larger than instrument resolution
    # IntRatio = Intensity / BL_Intensity, calculated using interpolation in subtract_data function
    # find point where the IntRatio is larger than 1.05 = MinQMinFindRatio, after Q dependent correction

    MeasuredTransmission = ((SaTransCounts/SaTransGain)/(SaI0Counts/SaI0Gain))/((BlTransCounts /BlTransGain )/(BlI0Counts/BlI0Gain))
    transmission_measured = float(MeasuredTransmission)   # before any override (provenance)
    if transmission_override is not None and transmission_override > 0:
        logging.info(f"Using transmission override {transmission_override:.4f} (measured: {MeasuredTransmission:.4f}).")
        MeasuredTransmission = float(transmission_override)
    MSAXSCorrection = MeasuredTransmission / PeakToPeakTransmission
    QminSample = 4*np.pi*np.sin(np.radians(FWHMSample)/2)/wavelength
    QminBlank = 4*np.pi*np.sin(np.radians(FWHMBlank)/2)/wavelength
    indexSample = np.searchsorted(Q, QminSample)+1
    indexBlank = np.searchsorted(Q, QminBlank)+1
    # now we need to reproduce the Q correction for 1.05 from Igor. These are values from there... 
    MaxCorrection = 1
    PowerCorrection = 3
    QCorrection =  1 + MaxCorrection*(abs(QminBlank/SMR_Qvec))**PowerCorrection
    QCorrection = np.where(QCorrection < (MaxCorrection + 1), QCorrection, MaxCorrection + 1)
    IntRatio = IntRatio/ QCorrection  # apply the Q correction to the IntRatio
    #we need to set IntRatio values for points up to indexSample to 1:
    IntRatio[:indexSample] = 1
    #plot the IntRatio
    # plt.plot(SMR_Qvec, IntRatio, linestyle='-')  # You can customize the marker and linestyle
    # plt.title('Plot of IntRatio vs. Q')
    # plt.xlabel('log(Q) [1/A]')
    # plt.xlim((1e-5, 0.0005))
    # plt.show()    
    # # Find the first index where IntRatio > MinQMinFindRatio
    # np.argmax returns the first index of True. If all are False, it returns 0.
    potential_first_index = np.argmax(IntRatio > minQMinFindRatio)
    if IntRatio[potential_first_index] > minQMinFindRatio:
        indexRatio = potential_first_index
        #print(f"First index where IntRatio > {minQMinFindRatio} is {indexRatio} with value {IntRatio[indexRatio]}.")
    else:
        # This means no element in IntRatio was > minQMinFindRatio (argmax returned 0 and IntRatio[0] was not > 1.03)
        indexRatio = len(IntRatio) # Default to end of array if no such point is found
        logging.warning(f"No points found where IntRatio > {minQMinFindRatio}. Defaulting indexRatio to end of array ({indexRatio}).")
        
    auto_largest_value = max(indexSample, indexBlank, indexRatio)
    # Capture the auto-calculated Qmin for display purposes (before any override).
    if auto_largest_value < len(SMR_Qvec):
        calculated_qmin = float(SMR_Qvec[auto_largest_value])
    else:
        calculated_qmin = None

    # Apply Qmin override (user-supplied truncation in 1/A) if provided.
    if qmin_override is not None and qmin_override > 0:
        override_idx = int(np.searchsorted(SMR_Qvec, float(qmin_override)))
        largest_value = override_idx
        auto_txt = f"{calculated_qmin:.4e} 1/A" if calculated_qmin is not None else "not found"
        logging.info(f"Using Qmin override {qmin_override:.4e} 1/A (auto Qmin: {auto_txt}).")
    else:
        largest_value = auto_largest_value
    # Ensure the start_index is within bounds and there's data to slice
    if largest_value < len(SMR_Qvec):
        SMR_Qvec = SMR_Qvec[largest_value:]
        SMR_Int = SMR_Int[largest_value:]
        SMR_Error = SMR_Error[largest_value:]
        if SMR_Window is not None:
            SMR_Window = np.asarray(SMR_Window)[largest_value:]
    else:
        # This case means the calculated start index is at or beyond the end of the array
        logging.warning(f"Calculated start_index_for_data ({largest_value}) is at or beyond array length ({len(SMR_Qvec)}). "
                        "Resulting SMR arrays will be empty. Check Qmin, blank, and IntRatio > 1.03 criteria.")
        SMR_Qvec = np.array([])
        SMR_Int = np.array([])
        SMR_Error = np.array([])
        SMR_Window = None
    qmin_used = float(SMR_Qvec[0]) if len(SMR_Qvec) else None   # provenance
    # now calibration... 
    metadata_dict = Sample["RawData"]["metadata"]
    for key in ('detector_distance', 'UPDsize'):
        if metadata_dict.get(key) is None:
            raise KeyError(
                f"{Sample['RawData'].get('filename', '?')}: '{key}' is missing from the "
                "scan metadata, so the USAXS geometry (slit length, Omega factor) "
                "cannot be computed. For FX4 fly scans check that saveFlyData.xml "
                "still writes the /entry/metadata group.")
    SDD = metadata_dict['detector_distance']
    UPDSize = metadata_dict['UPDsize']
    # Override or file value, repaired to 1 mm when <= 0 (see usable_thickness_mm).
    sample_thickness, thickness_note = usable_thickness_mm(
        thickness_override if thickness_override is not None else Sample["RawData"]["sample"].get('thickness'),
        "override" if thickness_override is not None else "file")
    if use_mu and mu is not None and mu > 0:
        # Calculate thickness from measured transmission: t = -ln(T) / mu
        if MeasuredTransmission > 0 and MeasuredTransmission < 1:
            thickness_cm = -np.log(MeasuredTransmission) / mu
            thickness_note = None     # sample thickness not used
        else:
            logging.warning(f"MeasuredTransmission {MeasuredTransmission:.4f} out of range (0,1) for mu calculation. Falling back to sample thickness.")
            thickness_cm = sample_thickness * 0.1
        thickness = thickness_cm * 10  # store as mm for consistency
    else:
        thickness = sample_thickness
        thickness_cm = thickness * 0.1  # mm to cm
    BLPeakMax = Sample["BlankData"]["Maximum"]
    blankname = Sample["BlankData"]["blankname"]
    #Igor:	variable SlitLength=0.5*((4*pi)/wavelength)*sin(PhotoDiodeSize/(2*SDDistance))
    slitLength = 0.5*((4*np.pi)/wavelength)*np.sin(UPDSize/(2*SDD))
    OmegaFactor= (UPDSize/SDD)*np.radians(FWHMBlank)
    Kfactor=BLPeakMax*OmegaFactor*thickness_cm
    #apply calibration
    SMR_Int =  SMR_Int / (Kfactor*MSAXSCorrection) 
    SMR_Error = SMR_Error/ (Kfactor*MSAXSCorrection) 
    # No "SMR_Error *= PeakToPeakTransmission" here (it was ported from Igor's
    # 2/2014 change).  In Igor that line undoes an extra /SampleTransmission
    # earlier in the same SMR_Error formula; this code divides by
    # PeakToPeakTransmission only once (normalizeByTransmission), so the
    # multiplication shrank the RELATIVE error by T_pp: ~10% on ordinary
    # samples, 18x on a strongly multiple-scattering one (T_pp = 0.055).
    # Per-gram normalization for powder samples
    if per_gram and density is not None and density > 0:
        SMR_Int = SMR_Int / density
        SMR_Error = SMR_Error / density
        intensity_units = "[cm2/g]"
    else:
        intensity_units = "[cm2/cm3]"
    # Compute mu from the (possibly overridden) transmission and the
    # thickness actually used. Useful for display even when not in mu mode.
    if 0 < MeasuredTransmission < 1 and thickness_cm > 0:
        calculated_mu = float(-np.log(MeasuredTransmission) / thickness_cm)
    else:
        calculated_mu = None
    return {"SMR_Qvec":SMR_Qvec,
            "SMR_Int":SMR_Int,
            "SMR_Error":SMR_Error,
            "Kfactor":Kfactor,
            "OmegaFactor":OmegaFactor,
            "blankname":blankname,
            "thickness":thickness,
            "slitLength":slitLength,
            "units":intensity_units,
            "MeasuredTransmission":MeasuredTransmission,
            "MSAXSCorrection":MSAXSCorrection,
            "calculated_mu":calculated_mu,
            "calculated_qmin":calculated_qmin,
            "SMR_SmoothWindow":SMR_Window,
            # provenance only (saveNXcanSAS -> sasprocess); not used in the math
            "transmission_measured":transmission_measured,
            "PeakToPeakTransmission":float(PeakToPeakTransmission),
            "qmin_used":qmin_used,
            "thickness_file":Sample["RawData"]["sample"].get('thickness'),
            "thickness_note":thickness_note,
            }


def calculatePDErrorFly(Sample, isBlank=False):
    """Uncertainty of the normalised fly-scan signal, for either chain."""
    if Sample["RawData"].get("chain") == CHAIN_FX4:
        return _calculatePDErrorFlyFX4(Sample, isBlank=isBlank)
    return _calculatePDErrorFlyScaler(Sample, isBlank=isBlank)


def _calculatePDErrorFlyFX4(Sample, isBlank=False):
    """FX4 fly scan: uncertainty of R = (upd - dark) / I0 for each interval.

    Each channel uses the measured noise model in fx4support.current_sigma
    (electronic floor + shot-like term, both set by signal level only); the
    UPD term is combined in quadrature with the dark current's error and the
    two channels are propagated through the ratio.  When the sigma arrays are
    absent the flat FX4_RELATIVE_CURRENT_ERROR is used instead.

    This is the error of ONE interval.  smooth_r_data and rebin_log_data
    reduce it for the averaging they do; see docs/fx4-flyscan-uncertainties.md.
    """
    raw = Sample["RawData"]
    UPD_array = np.asarray(raw["UPD_array"], dtype=float)
    Monitor = np.asarray(raw["Monitor"], dtype=float)
    block = Sample["BlankData"] if isBlank else Sample["reducedData"]
    updBkg = np.asarray(block.get("UPD_bkg", 0.0), dtype=float)
    updBkgErr = np.asarray(block.get("UPD_bkgErr", 0.0), dtype=float)
    channel_time = np.asarray(raw["TimeInSec"], dtype=float)

    vpr = as_scalar(raw["metadata"].get("values_per_read"))
    try:
        vpr = float(vpr)
    except (TypeError, ValueError):
        vpr = 1.0
    if not vpr >= 1.0:
        # Conservative: without it the floor comes out sqrt(values_per_read)
        # too large, never too small.
        logging.info("FX4 fly scan: no usable values_per_read; the electronic "
                     "noise floor is not reduced for it.")
        vpr = 1.0

    def _sigma(sigma, total, mean, net, label):
        # Flat relative error, used where the electrometer gives us nothing.
        fallback = FX4_RELATIVE_CURRENT_ERROR * np.abs(mean)
        if sigma is None:
            logging.info(f"FX4 fly scan: no {label}; using a flat "
                         f"{FX4_RELATIVE_CURRENT_ERROR:.1%} relative uncertainty.")
            return fallback
        out = fx4support.current_sigma(sigma, total, mean, vpr, net, channel_time)
        # Real files carry a few NaNs in the sigma arrays (seen on the first
        # commissioning fly scans).  Without this they would propagate to a
        # zero error, which reads as an infinitely well known point.
        bad = ~np.isfinite(out)
        if bad.any():
            logging.info(f"FX4 fly scan: {int(bad.sum())} non-finite values in "
                         f"{label}; using the {FX4_RELATIVE_CURRENT_ERROR:.1%} "
                         "relative fallback at those points.")
            out = np.where(bad, fallback, out)
        return out

    sigma_upd = _sigma(raw.get("UPD_sigma"), raw.get("UPD_total"), UPD_array,
                       UPD_array - updBkg, "upd_sigma")
    sigma_i0 = _sigma(raw.get("I0_sigma"), raw.get("I0_total"), Monitor,
                      Monitor, "I0_sigma")
    sigma_upd = np.sqrt(sigma_upd**2 + updBkgErr**2)

    # sigma_R = sqrt(sigma_upd^2 + R^2 sigma_I0^2) / I0.  Same as ratio_error,
    # but written so a net current of exactly zero keeps its error instead of
    # getting none (ratio_error's relative form drops a zero numerator).
    with np.errstate(divide="ignore", invalid="ignore"):
        R = (UPD_array - updBkg) / Monitor
        Error = np.sqrt(sigma_upd**2 + (R * sigma_i0)**2) / np.abs(Monitor)
    Error = np.where(np.isfinite(Error), Error, 0.0)
    return {"Error": Error}


def _calculatePDErrorFlyScaler(Sample, isBlank=False):
    #OK, another incarnation of the error calculations...
    UPD_array = Sample["RawData"]["UPD_array"]
    # USAXS_PD = Sample["reducedData"]["Intensity"]
    MeasTime = Sample["RawData"]["TimeInSec"]    #measurement time in seconds per point
    if isBlank:
        UPD_gains=Sample["BlankData"]["UPD_gains"]
        UPD_bkgErr = Sample["BlankData"]["UPD_bkgErr"]    
    else:
        UPD_gains=Sample["reducedData"]["UPD_gains"]
        UPD_bkgErr = Sample["reducedData"]["UPD_bkgErr"]    

    Monitor = Sample["RawData"]["Monitor"]
    I0Gain=Sample["RawData"]["metadata"]["I0Gain"]
    VToFFactor = Sample["RawData"]["VToFFactor"]                    #this is mca1 frequency, hardwired to 1e6 
    SigmaUSAXSPD=np.sqrt(UPD_array*(1+0.0001*UPD_array))		    #this is our USAXS_PD error estimate, Poisson error + 1% of value
    SigmaPDwDC=np.sqrt(SigmaUSAXSPD**2+(MeasTime*UPD_bkgErr)**2)    #This should include now measured error for background
    SigmaPDwDC=SigmaPDwDC/(VToFFactor*UPD_gains)
    A=(UPD_array)/(VToFFactor[0]*UPD_gains)		                    #without dark current subtraction
    SigmaMonitor= np.sqrt(Monitor)		                            #these calculations were done for 10^6 
    ScaledMonitor = Monitor
    A = np.where(np.isnan(A), 0.0, A)
    SigmaMonitor = np.where(np.isnan(SigmaMonitor), 0.0, SigmaMonitor)
    SigmaPDwDC = np.where(np.isnan(SigmaPDwDC), 0.0, SigmaPDwDC)
    ScaledMonitor = np.where(np.isnan(ScaledMonitor), 0.0, ScaledMonitor)
    SigmaRwave=np.sqrt((A**2 * SigmaMonitor**4)+(SigmaPDwDC**2 * ScaledMonitor**4)+((A**2 + SigmaPDwDC**2) * ScaledMonitor**2 * SigmaMonitor**2))
    SigmaRwave=SigmaRwave/(ScaledMonitor*(ScaledMonitor**2-SigmaMonitor**2))
    SigmaRwave=SigmaRwave * I0Gain			#fix for use of I0 gain here, the numbers were too low due to scaling of PD by I0Gain
    Error=SigmaRwave / 5                    # this is the error in the USAXS data, it is not the same as in Igor, but it is close enough for now
    result = {"Error":Error}
    return result




def _parse_filename_info(filename):
    """
    Parses a filename like 'name_XYZ.ext' to extract base, number, and extension.
    Returns (base_prefix, number_int, extension) or (None, None, None) if parsing fails.
    Example: "Scan_001.h5" -> ("Scan_", 1, ".h5")
    """
    name_part, ext_part = os.path.splitext(filename)
    # Regex to find a base name ending with an underscore, followed by digits
    match = re.match(r'(.*_)([0-9]+)$', name_part)
    if match:
        base_prefix = match.group(1)
        number_str = match.group(2)
        try:
            number_int = int(number_str)
            return base_prefix, number_int, ext_part
        except ValueError:
            # This case should ideally not happen if regex matches digits
            return None, None, None
    return None, None, None

 
def calculatePD_Fly(data_dict):
    """Normalised fly-scan detector signal, for either counting chain."""
    if data_dict["RawData"].get("chain") == CHAIN_FX4:
        return _calculatePD_FlyFX4(data_dict)
    return _calculatePD_FlyScaler(data_dict)


def _calculatePD_FlyFX4(data_dict):
    """FX4 fly scan: I = (upd_current - dark) / I0_current.

    No gain term (the reading is gain-independent) and no dwell term
    (TSMeanValue is already an average over the PSO interval, and both
    electrometers share the same gate).

    The FX4 fly-scan file records the autoranger's range only once, after the
    scan, so there is no per-point range: the dark current for that single
    range is subtracted everywhere, and the amplifier dead-time masking the
    scaler chain did from ``changes_DDPCA300_mcsChan`` has no equivalent here.
    """
    raw = data_dict["RawData"]
    metadata_dict = raw["metadata"]
    UPD_array = raw["UPD_array"]
    Monitor = raw["Monitor"]
    num_elements = UPD_array.size

    bkg_table = {i: metadata_dict[f'upd_bkg{i}']
                 for i in range(5) if f'upd_bkg{i}' in metadata_dict}
    bkgErr_table = {i: metadata_dict[f'upd_bkgErr{i}']
                    for i in range(5) if f'upd_bkgErr{i}' in metadata_dict}
    range_index = raw.get("RangeIndex")
    if range_index is None:
        logging.info("FX4 fly scan: no upd_lurange recorded; no dark-current "
                     "subtraction applied.")
    updBkg = range_indexed_array(range_index, bkg_table, num_elements)
    updBkgErr = range_indexed_array(range_index, bkgErr_table, num_elements)
    # Smoothing range index.  upd_lurange is one post-scan value, so using it
    # directly puts every point on the slowest smoothing time; derive a
    # pseudo-range from the signal level instead (FX4 switch 3).
    if fx4support.FX4_SIGNAL_DERIVED_SMOOTHING_RANGE:
        GainsIndx = signal_derived_range_index(UPD_array)
    else:
        GainsIndx = range_indexed_array(range_index, {i: i for i in range(5)},
                                        num_elements, default=np.nan)

    # No negative-intensity lift here: weak FX4 points scatter around zero, and
    # lifting before smoothing lets one noise spike set the offset.
    # smooth_r_data lifts after averaging instead, when it is still needed.
    PD_Intensity = (UPD_array - updBkg) / Monitor

    return {"Intensity": PD_Intensity,
            "Error": 0.01 * PD_Intensity,   # placeholder, see calculatePDErrorFly
            "UPD_gainsIndx": GainsIndx,
            "UPD_gains": np.ones(num_elements),   # gain-independent chain
            "UPD_bkg": updBkg,
            "UPD_bkgErr": updBkgErr}


def _fixNegativeFlyIntensities(PD_Intensity):
    """Igor IN3_FixNegativeIntensities: lift an over-subtracted background.

    Minimum is taken over the last 80% of the points so the rocking-curve
    peak at the start cannot dominate.  Adds one constant to the whole curve,
    which every model with a flat background absorbs.  On the FX4 chain it is
    applied to SMOOTHED data (see smooth_r_data), so the offset follows the
    real background level rather than the single most extreme noise point.
    """
    startIndex = int(np.round(0.2 * len(PD_Intensity)))
    MinIntensity = np.nanmin(PD_Intensity[startIndex:-1])
    if MinIntensity < 0:
        maxIntensity = np.nanmax(PD_Intensity)
        PD_Intensity = PD_Intensity + 1.1*np.abs(MinIntensity) + 0.3e-10*maxIntensity
        #		WaveIn += Indra_PDIntBackFixScaleVmin * abs(V_min) + MaxValue * Indra_PDIntBackFixScaleVmax
        #Constant Indra_PDIntBackFixScaleVmin     = 1.1
        #Constant Indra_PDIntBackFixScaleVmax     = 0.3e-10
    return PD_Intensity


def _calculatePD_FlyScaler(data_dict):
        # create the gains array and corrects UPD for it.
        # Masks deadtimes and range changes
        # get the needed data from dictionary
    AmpGain = data_dict["RawData"]["AmpGain"]
    AmpReqGain = data_dict["RawData"]["AmpReqGain"]
    Channel = data_dict["RawData"]["Channel"]
    metadata_dict = data_dict["RawData"]["metadata"]
    UPD_array = data_dict["RawData"]["UPD_array"]
    Monitor = data_dict["RawData"]["Monitor"]

    
        # Create Gains arrays - one for requested and one for real
    I0Gain = metadata_dict["I0Gain"]
    num_elements = UPD_array.size
    # Fill defaults with the LAST recorded change of each array.
    # (Former bug: AmpGainReq_array was filled from AmpGain, corrupting the
    # AmpGain == AmpReqGain mask used for gain-change/deadtime masking.)
    AmpGain_array = np.full(num_elements, AmpGain[len(AmpGain)-1])
    AmpGainReq_array = np.full(num_elements, AmpReqGain[len(AmpReqGain)-1])

        # Iterate over the Channel array to get index pairs: AmpGain[i] holds
        # from Channel[i] up to Channel[i+1].  All len(Channel)-1 pairs, so the
        # last transition is filled in too (it used to keep the default).
    n_gain = len(AmpGain_array)
    for i in range(0, len(Channel)-1, 1):
        start_index = int(Channel[i])
        end_index = int(Channel[i + 1])
        if start_index >= n_gain:
            break   # change recorded beyond the (trimmed) data
        end_index = min(end_index, n_gain)

        # Ensure indices are within bounds
        if start_index < 0 or start_index > end_index:
            raise ValueError("Invalid index range in Channel array.")
        
        # Fill the new array with AmpGain and AmpGainReq values between the two indices
        if(start_index!=end_index):
            AmpGain_array[start_index:end_index] = AmpGain[i]    
            AmpGainReq_array[start_index:end_index] = AmpReqGain[i]
        else:
            AmpGain_array[start_index] = AmpGain[i]    
            AmpGainReq_array[start_index] = AmpReqGain[i]

        # Create a new array res with the same shape as AmpGain_array, initialized with NaN
    GainsIndx = np.full(AmpGain_array.shape, np.nan)
    Gains = np.full(AmpGain_array.shape, np.nan)
    updBkg = np.full(AmpGain_array.shape, np.nan)
    updBkgErr = np.full(AmpGain_array.shape, np.nan)

        # Use a boolean mask to find where two arrays agree
    mask = AmpGain_array == AmpGainReq_array

        # Set the values in res where two agree
    GainsIndx[mask] = AmpGain_array[mask]
        #set to Nan also points in channel array that are not in mask
    for i in range(0, len(Channel)-1, 1):
        s = int(Channel[i])
        if 0 <= s < len(GainsIndx):
            GainsIndx[s] = np.nan

        #next, replace the values in Gains array with values looked up from metadata dictionary
        #for now, lets look only for DDPCA300_gain+"gainNumber"
        # also need to create gain measureds background 'upd_bkg0', 'upd_bkg1','upd_bkg2','upd_bkg3', 'upd_bkg4'
    for i in range(0, len(GainsIndx)-1, 1):
        if np.isnan(GainsIndx[i]):
            continue
        gainName = 'DDPCA300_gain'+str(int(GainsIndx[i]))
        Gains[i] = metadata_dict[gainName]
        updBkgName = 'upd_bkg'+str(int(GainsIndx[i]))
        updBkg[i] =  metadata_dict[updBkgName]
        try:
            updBkgErrName = 'upd_bkgErr'+str(int(GainsIndx[i]))
            updBkgErr[i] =  metadata_dict[updBkgErrName]
        except KeyError:
            updBkgErrName = 'upd_bkg_err'+str(int(GainsIndx[i]))     #typo in Flyscan schema below 1.3 (before June 2025)
            updBkgErr[i] =  metadata_dict[updBkgErrName]

        #mask amplifier dead times. This is done by comparing table fo deadtimes from metadata with times after range change.
    Frequency = FLYSCAN_MCA_CLOCK_HZ
    TimeInSec = data_dict["RawData"]["TimeInSec"]
    Totaltime= sum(TimeInSec)
    logging.debug(f"Total measurement time: {Totaltime} s")
    n_pts = len(TimeInSec)
    for i in range(0, len(Channel)-1, 1):
        startPnt = int(Channel[i])
        if startPnt >= n_pts:
            break   # Channel index beyond trimmed data; no more gain changes to mask
        deadtimeName = 'upd_amp_change_mask_time'+str(int(AmpReqGain[i]))
        deadtime = metadata_dict[deadtimeName]
        elapsed = 0
        indx = startPnt
        while elapsed < deadtime and indx < n_pts:
            elapsed += TimeInSec[indx]
            Gains[indx] = np.nan
            indx += 1

        #Correct UPD for gains and monitor counts and amplifier gain. 
        # Frequency=1e6  #this is to keep in sync with Igor code. 
    PD_Intensity = ((UPD_array-TimeInSec*updBkg)/(Frequency*Gains)) / (Monitor/I0Gain)
    # Igor fixes negative intensities here by removing oversubtraction...
    PD_Intensity = _fixNegativeFlyIntensities(PD_Intensity)

    PD_error = 0.01*PD_Intensity   #this is fake error for QR conversion,recalculated in calculatePDerror
    # Igor has code to avoid 0 uncertainties. Not needed here, this is recalculated anyway. 
    
    
    # NOTE (fix for former duplicate-key bug): the dict used to list
    # "UPD_gains" twice, so GainsIndx was silently dropped and downstream
    # smoothing received gain VALUES where it expected the range INDEX.
    #   UPD_gainsIndx — amplifier range index (0-4, from changes_DDPCA300_ampGain),
    #                   NaN at masked points; used by smooth_r_data.
    #   UPD_gains     — actual amplifier gain values (V/A, ~1e4-1e12) looked up
    #                   from DDPCA300_gainN; used by calculatePDErrorFly.
    result = {"Intensity":PD_Intensity,
              "Error":PD_error,
              "UPD_gainsIndx":GainsIndx,
              "UPD_gains":Gains,
              "UPD_bkgErr":updBkgErr}
    return result


def rebinData(data_dict,num_points=200, isSMRData=False):
    # Rebin data to 200+peak area points.
    # FX4 only: pass the smoothing window so a bin's error counts only its
    # independent points (see rebin_QRSdata).  The scaler chain keeps the RMS.
    is_fx4 = data_dict.get("RawData", {}).get("chain") == CHAIN_FX4
    if isSMRData:
        SMR_Int = data_dict["CalibratedData"]["SMR_Int"]
        SMR_Qvec = data_dict["CalibratedData"]["SMR_Qvec"]
        SMR_Error = data_dict["CalibratedData"]["SMR_Error"]
        window = data_dict["CalibratedData"].get("SMR_SmoothWindow") if is_fx4 else None
        SMR_QvecNew, SMR_IntNew, SMR_ErrorNew, SMR_dQ = rebin_QRSdata(SMR_Qvec, SMR_Int,SMR_Error, num_points, smooth_window=window)
        results = {"SMR_Qvec":SMR_QvecNew,
                "SMR_Int":SMR_IntNew,
                "SMR_Error":SMR_ErrorNew,
                "SMR_dQ":SMR_dQ,
                # the window described the un-rebinned grid; it is used up here
                "SMR_SmoothWindow":None,
                }    
    else:
        Q_array = data_dict["reducedData"]["Q"]
        R_array = data_dict["reducedData"]["Intensity"]
        S_array = data_dict["reducedData"]["Error"]
        window = data_dict["reducedData"].get("SmoothWindow") if is_fx4 else None
        # rebin_QRSdata returns 4 values; this branch has no use for dQ.
        Q_arrayNew, R_arrayNew, S_arrayNew, _ = rebin_QRSdata(Q_array, R_array,S_array, num_points, smooth_window=window)
        results = {"Q":Q_arrayNew,
                "Intensity":R_arrayNew,
                "Error":S_arrayNew  
                }
    return results

def _wavelengthFromInstrument(instrument_dict):
    """Incident wavelength in Angstrom from the NXinstrument dictionary.

    The FX4 saveFlyData configuration writes the wavelength once, under
    /entry/instrument/source/incident_wavelength, and hard-links
    monochromator/wavelength to it; older files carry it directly on the
    monochromator.  Energy is the last resort.
    """
    mono = instrument_dict.get("monochromator", {}) if isinstance(instrument_dict, dict) else {}
    source = instrument_dict.get("source", {}) if isinstance(instrument_dict, dict) else {}
    for candidate in (mono.get("wavelength") if isinstance(mono, dict) else None,
                      instrument_dict.get("wavelength"),
                      source.get("incident_wavelength") if isinstance(source, dict) else None):
        if candidate is not None:
            return float(np.ravel(candidate)[0])
    energy = mono.get("energy") if isinstance(mono, dict) else None
    if energy is None:
        energy = instrument_dict.get("energy")
    if energy is not None:
        energy = float(np.ravel(energy)[0])
        if energy > 0:
            logging.warning("No wavelength in the file; deriving it from the "
                            f"monochromator energy ({energy:g} keV).")
            return 12.398419843320026 / energy       # hc in keV.Angstrom
    raise KeyError("Could not find the incident wavelength in the instrument group "
                   "(tried monochromator/wavelength, wavelength, "
                   "source/incident_wavelength, monochromator/energy).")


## Common steps go here
def beamCenterCorrection(data_dict, useGauss=1, isBlank=False):
    # Find Peak center and create Q vector.
    ARangles = data_dict["RawData"]["ARangles"]
    instrument_dict = data_dict["RawData"]["instrument"]
    if isBlank:
        UPD_array = data_dict["BlankData"]["Intensity"]
    else:
        UPD_array = data_dict["reducedData"]["Intensity"]

        #plt.figure(figsize=(6, 12))
        #plt.plot(ARangles, UPD_array, marker='o', linestyle='-')  # You can customize the marker and linestyle
        # Remove NaN values from both xdata and ydata
    nan_mask = ~np.isnan(ARangles) & ~np.isnan(UPD_array)
    xdata_clean = ARangles[nan_mask]
    ydata_clean = UPD_array[nan_mask]
        #plt.plot(xdata_clean, ydata_clean, marker='o', linestyle='-') 
        # Find the threshold for the top ~40% of UPD_array
    threshold = np.max(ydata_clean)/2.3
        #pp.pprint(threshold)
        #print(f"Threshold for the top 40% of UPD_array: {threshold}")
        # Filter the data to only include the top 40%
    mask = ydata_clean >= threshold
    xdata_filtered = xdata_clean[mask]
    ydata_filtered = ydata_clean[mask]
        #plt.plot(xdata_filtered, ydata_filtered, marker='o', linestyle='-')

    
    if useGauss:
        # this thing likely does not work, too many changes later in teh code are not reflcted in useGauss block. 
        # Initial guess for the parameters: amplitude, mean, and standard deviation, 2 fgor d parameter
        initial_guess = [np.max(ydata_filtered), xdata_filtered[np.argmax(ydata_filtered)], 0.0001]
        # Fit the Gaussian function to the filtered data
        popt, _ = curve_fit(gaussian, xdata_filtered, ydata_filtered, p0=initial_guess)
        # Extract the fitted parameters
        amplitude, x0, sigma = popt
        # Calculate the FWHM
        fwhm = 2 * np.abs(np.sqrt(2 * np.log(2)) * sigma)        
        # Calculate the predicted y values using the fitted parameters
        y_pred = gaussian(xdata_filtered, *popt)       
        #usedGauss=1
    else:
        initial_guess = [np.max(ydata_filtered), xdata_filtered[np.argmax(ydata_filtered)], 0.0001, 1.98]
        popt, _ = curve_fit(modifiedGauss, xdata_filtered, ydata_filtered, p0=initial_guess)

        # Extract the fitted parameters
        amplitude, x0, sigma, exponent = popt
        #usedGauss=0

        # Modified Gauss shoudl fit mre or less always, except when peak is Loreizan shape.
        # But, if the fit is too wide, we may want to use Gaussian as that fits same with less parameters. 
        # tested 8-2-2025 and matches Igor code with samples with extreme MSAXS
        # will not likely work for MSAXS with 440!
        # if sigma > 0.0005 :
        #     # Initial guess for the parameters: amplitude, mean, and standard deviation
        #     initial_guess = [np.max(ydata_filtered), xdata_filtered[np.argmax(ydata_filtered)], 0.0007]
        #     # Fit the Gaussian function to the filtered data
        #     popt, _ = curve_fit(gaussian, xdata_filtered, ydata_filtered, p0=initial_guess)
        #     # Extract the fitted parameters
        #     amplitude, x0, sigma = popt
        #     usedGauss=1

      
        # Calculate the FWHM
        half_max = amplitude / 2

        # but next calculation needs to be done over larger q range
        threshold = amplitude / 5   #with small Q range seems to be failing occasionally to find low enough calculated intensity to cross 50%
        mask = ydata_clean >= threshold
        xdata_calc = xdata_clean[mask]
        ydata_calc = ydata_clean[mask]
     
        # Calculate the predicted y values using the fitted parameters
        # if usedGauss :
        #     ydata_calc = gaussian(xdata_calc, *popt)       
        # else :
        ydata_calc = modifiedGauss(xdata_calc, *popt)

        # Find where the array crosses the half maximum
        crossings = np.where((ydata_calc[:-1] < half_max) & (ydata_calc[1:] >= half_max) |
                     (ydata_calc[:-1] >= half_max) & (ydata_calc[1:] < half_max))[0]

        # Calculate fractional crossing indices using linear interpolation
        indices = []
        for i in crossings:
            y1, y2 = ydata_calc[i], ydata_calc[i + 1]
            if y2 != y1:
                fractional_index = i + (half_max - y1) / (y2 - y1)
                indices.append(fractional_index)
                
        # Calculate the FWHM
        if len(indices) >= 2:
            i = int(np.floor(indices[0]))
            y1 = xdata_calc[i]
            y2 = xdata_calc[i+1]
            xdata_calcl = y1 + (indices[0] - i) * (y2 - y1)
            i = int(np.floor(indices[-1]))
            y1 = xdata_calc[i]
            y2 = xdata_calc[i+1]
            xdata_calch = y1 + (indices[-1] - i) * (y2 - y1)           
            fwhm = np.abs(xdata_calch - xdata_calcl)
        elif len(indices) == 1:
            # this is case when due to MSAXS we did not measure low intensity enough at negativev peak side.
            i = int(np.floor(indices[0]))
            y1 = xdata_calc[i]
            y2 = xdata_calc[i+1]
            xdata_calcl = y1 + (indices[0] - i) * (y2 - y1)
            # take 2* distacne of the one crossing we have
            fwhm = np.abs(2*(x0 - xdata_calcl))
        else:
            # something went miserably wrong here. 
            fwhm = np.nan  # FWHM cannot be determined

        # Calculate the residuals
        # if usedGauss :
        #     y_pred = gaussian(xdata_filtered, *popt)       
        #else :
        y_pred = modifiedGauss(xdata_filtered, *popt)

    #use above calculated y_pred to get residuals
    residuals = ydata_filtered - y_pred

        # Calculate the chi-square
        # If you have measurement errors, replace 1 with the variance of ydata_filtered
    chi_square = np.sum((residuals**2) / 1)

        #Make wave vector
    Q_array = np.full(UPD_array.shape, 0)
        #AR_center = metadata_dict["AR_center"]
    wavelength = _wavelengthFromInstrument(instrument_dict)

    Q_array = -1*(4*np.pi*np.sin(np.radians(ARangles-x0)/2)/wavelength)
        #Q_array = (4*np.pi*np.sin(np.radians(ARangles-x0)/2)/wavelength)
        #Q_array_log = np.sign(Q_array)*np.log(np.abs(Q_array))
        #pp.pprint(Q_array)

    results = {"Q":Q_array,
            "Chi-Square":chi_square,
            "Center":x0,
            "Maximum":amplitude,
            "FWHM":fwhm,
            "wavelength":wavelength,    
            }
    return results


def smooth_r_data(intensity, qvector, UPD_gainsIndx, r_error, meas_time,
                  replaceNans=True, time_base=FLYSCAN_MCA_CLOCK_HZ,
                  fx4_noise_model=False):
    """Smooth flyscan R data per amplifier range.

    UPD_gainsIndx is the amplifier RANGE INDEX (0-4, from
    changes_DDPCA300_ampGain on the scaler chain, from upd_lurange on the FX4
    chain; NaN at masked points) — NOT the gain value.  Each range has its own
    minimum smoothing time in rwave_smooth_times.

    *meas_time* is divided by *time_base* to get seconds.  The scaler chain
    passes mca1 clock counts (time_base = 1e6 Hz); the FX4 chain passes
    channel_time, already in seconds, with time_base = 1.

    With *fx4_noise_model* (FX4 chain only; the scaler chain is unchanged):

    * Averages in linear intensity instead of ln(I).  Weak FX4 points scatter
      around zero; ln(I) cannot hold them, and averaging ln(I) of noisy data is
      biased low.
    * Divides the error by sqrt(number of points averaged), and by sqrt(n) of
      the points used in the linear-fit branch (instead of the fixed 1/3).
    * Applies the negative-intensity lift AFTER smoothing, when still needed.

    Returns ``Intensity``, ``Error`` and ``SmoothWindow``: the effective number
    of raw points behind each output point (1 where not smoothed).  rebinData
    uses it to tell how many independent points a bin really holds.
    """
    # Smoothing times for different ranges, indexed by range 0-4
    rwave_smooth_times = [0.02, 0.02, 0.03, 0.1, 0.4]   # these are [in sec] values for USAXS on 4/20/2025

    r_error = np.array(r_error, dtype=float)
    window = np.ones(len(intensity))

    if fx4_noise_model:
        temp_int = np.array(intensity, dtype=float)
    else:
        # Logarithm of intensity
        # Replace negative or zero intensities with NaN before taking log
        intensity_safe = np.where(intensity > 0, intensity, np.nan)
        temp_int = np.log(intensity_safe)
    # for some cases replace nans with interpolated values
    if replaceNans:
        # Create a mask for NaNs
        nan_mask = np.isnan(temp_int)
        if nan_mask.any():
            # Indices of non-NaN values
            x_non_nan = qvector[~nan_mask]
            y_non_nan = temp_int[~nan_mask]
            # Create an interpolation function
            interp_func = interp1d(x_non_nan, y_non_nan, kind='linear', fill_value='extrapolate')
            # Replace NaNs with interpolated values
            temp_int[nan_mask] = interp_func(qvector[nan_mask])
        # Points masked upstream (NaN intensity, e.g. amplifier dead time after
        # a gain change) arrive with a zero error.  Their intensity is
        # interpolated back in above, so give them an interpolated error too
        # (log scale, from the unmasked points); otherwise they re-enter as
        # data with no sample error and pull bin errors down.
        masked = ~np.isfinite(np.asarray(intensity, dtype=float))
        good_err = ~masked & np.isfinite(r_error) & (r_error > 0)
        if masked.any() and np.count_nonzero(good_err) >= 2:
            err_interp = interp1d(qvector[good_err], np.log(r_error[good_err]),
                                  kind='linear', bounds_error=False,
                                  fill_value=(np.log(r_error[good_err][0]),
                                              np.log(r_error[good_err][-1])))
            r_error[masked] = np.exp(err_interp(qvector[masked]))


    smooth_intensity = np.copy(temp_int)
    meas_time_sec = np.asarray(meas_time, dtype=float)/time_base

    def linear_fit(x, a, b):
        return a + b * x
    
    #we need to find i where qvector > 0.0003
    startIndex = find_crossing_index(qvector, 0.0003)
    bad_time_points = 0

    for i in range(startIndex, len(intensity)):
        # 0-based range index mapping (ranges are 0-4 in this code base:
        # DDPCA300_gain0..gain4, upd_bkg0..4).  The previous 1-based mapping
        # never matched because the array held gain VALUES (duplicate-key
        # bug in calculatePD_Fly) — every point got times[4] = 0.4 s.
        # ⚗️ validate smoothing against Igor after this change.
        if UPD_gainsIndx[i] == 0:
            tmp_time = rwave_smooth_times[0]
        elif UPD_gainsIndx[i] == 1:
            tmp_time = rwave_smooth_times[1]
        elif UPD_gainsIndx[i] == 2:
            tmp_time = rwave_smooth_times[2]
        elif UPD_gainsIndx[i] == 3:
            tmp_time = rwave_smooth_times[3]
        else:
            # range 4, or NaN (masked point)
            tmp_time = rwave_smooth_times[4]

        if not (meas_time_sec[i] > 0):
            # zero, negative or NaN dwell time: the window length cannot be
            # computed (inf/NaN -> OverflowError); leave the point unsmoothed.
            bad_time_points += 1
            smooth_intensity[i] = temp_int[i]
        elif meas_time_sec[i] > tmp_time:
            smooth_intensity[i] = temp_int[i]
        else:
            start_points = int(np.ceil(tmp_time / meas_time_sec[i])) + 1
            end_points = start_points

            if (i - start_points) < 0:
                raise ValueError("Bad data, cannot fix this. Likely Flyscan parameters were wrong")

            if i + end_points > len(intensity) - 1:
                end_points = len(intensity) - 1 - i

            if (UPD_gainsIndx[i - start_points] != UPD_gainsIndx[i]) or (UPD_gainsIndx[i + end_points] != UPD_gainsIndx[i]):
                temp_r = temp_int[i - start_points:i + end_points]
                temp_q = qvector[i - start_points:i + end_points]
                n_used = len(temp_r) - int(np.isnan(temp_r).sum())

                if n_used > 5:
                    popt, _ = curve_fit(linear_fit, temp_q, temp_r)
                    smooth_intensity[i] = linear_fit(qvector[i], *popt)
                    if fx4_noise_model:
                        # A straight-line fit evaluated near its centre has
                        # about the error of the mean of the points it used.
                        r_error[i] /= np.sqrt(n_used)
                        window[i] = n_used
                    else:
                        r_error[i] /= 3
                else:
                    smooth_intensity[i] = temp_int[i]
            else:
                temp_r = temp_int[i - start_points:i + end_points + 1]
                temp_q = qvector[i - start_points:i + end_points + 1]
                start_x = temp_q[0]
                end_x = temp_q[-1]
                area = np.trapezoid(temp_r, temp_q)
                smooth_intensity[i] = area / (end_x - start_x)
                if fx4_noise_model:
                    n_eff = _trapezoid_effective_points(len(temp_r))
                    r_error[i] /= np.sqrt(n_eff)
                    window[i] = n_eff

    if bad_time_points:
        logging.warning(f"smooth_r_data: {bad_time_points} points have a non-positive or "
                        "missing measurement time; left unsmoothed.")

    if fx4_noise_model:
        intensity = _fixNegativeFlyIntensities(smooth_intensity)
    else:
        intensity = np.exp(smooth_intensity)
        #occasionally we are running out of number resolution here and we are getting 0 as exp(smooth_value)
        #this is a hack to fix that, the dynamic range o fthe nstrumet is at most 11 decades, so let's fix background to that. 
        MaxInt = np.max(intensity)
        intensity[intensity < MaxInt*1e-11 ] = MaxInt*1e-11
    return  {"Intensity":intensity,
              "Error":r_error,
              "SmoothWindow":window}


def _trapezoid_effective_points(n):
    """Effective number of equally weighted points in an n-point trapezoid mean.

    The trapezoid gives the two end points half weight, so it averages down
    noise like (sum w)^2 / sum w^2 = (n-1)^2 / (n-1.5) points, not n.
    """
    if n < 3:
        return float(max(n, 1))
    return (n - 1) ** 2 / (n - 1.5)

def find_crossing_index(array, target_value):
    for index, value in enumerate(array):
        if value >= target_value:
            return index
    # Fallback: target never crossed — return an int (used as a range() start)
    # at 10% of the array length.
    return int(0.1 * len(array))

# subtract QRS data
def subtract_data(X1, Y1, E1, X2, Y2, E2):
    """
    Interpolates and subtracts the input data sets to return X1, Ydiff, and Esub.

    Parameters:
    X1 (array-like): X1 data points.
    Y1 (array-like): Y1 data points.
    E1 (array-like): Uncertainty in Y1.
    X2 (array-like): X2 data points.
    Y2 (array-like): Y2 data points.
    E2 (array-like): Uncertainty in Y2.

    Returns:
    tuple: (X1, Ydiff, Esub, IntRatio) where
        - X1 is the input X1 data points.
        - Ydiff is the difference between Y1 and interpolated Y2.
        - Esub is the propagated uncertainty.
        - IntRatio is the ratio of Y1 to Y2.
    """    
    # Step 1: Interpolate log(Y2) vs X2 to values of X1
    # we need to do some gymnastics developed in IN2G_LogInterpolateIntensity
    # this offsets intensity high enough that log does not faill.
    # find Y2 minimum
    Y2_min = np.min(Y2)
    #if Y2_min<1e-30, offset whole Y2 by 3*abs(Y2_min)
    offset=0
    if Y2_min<1e-30:
        # +1e-30 also covers Y2_min == 0 exactly, where 3*abs(0) would leave
        # log(0) = -inf below.
        offset =  3*abs(Y2_min) + 1e-30
    
    Y2 = Y2 + offset
    logY2 = np.log(Y2)
    logY2_interp_func = interp1d(X2, logY2, kind='linear', fill_value='extrapolate')
    logY2_interp = logY2_interp_func(X1) #this is the interpolation. 

    # Convert interpolated logY2 back to Y2interp
    Y2_interp = np.exp(logY2_interp)

    #fix the offset, if it was added:
    if offset>0:
        Y2_interp = Y2_interp - offset

    # Step 2: Subtract Y1 - Y2interp to obtain Ydiff and divide to get IntRatio
    Ydiff = Y1 - Y2_interp

    IntRatio = np.abs(Y1 / Y2_interp)  # Calculate the intensity ratio
    
    # Step 3: Linearly interpolate E2 vs X2 to have E2interp vs X1
    E2_interp_func = interp1d(X2, E2, kind='linear', fill_value='extrapolate')
    E2_interp = E2_interp_func(X1)

    # Step 4: Propagate uncertainties for subtraction to obtain Esub
    Esub = np.sqrt(E1**2 + E2_interp**2)

    # Return the three data sets: X1, Ydiff, and Esub
    return X1, Ydiff, Esub, IntRatio

# Function to check if all arrays have the same length
def check_arrays_same_length(*arrays):
    lengths = [arr.size for arr in arrays]  # Get the size of each array
    if len(set(lengths)) != 1:  # Check if all lengths are the same
        raise ValueError("Not all arrays have the same length.")
    #else:
        #print("All arrays have the same length.")

# Gaussian function
def gaussian(x, a, x0, sigma):
    return a * np.exp(-(x - x0)**2 / (2 * sigma**2))

#modified gaussian function, gives better fits to peak profiles. 
def modifiedGauss(xvar, a, x0, sigma, exponent):
    base = np.abs(xvar - np.abs(x0)) / (2 * np.abs(sigma))
    # Diagnostics: check for invalid values
    if np.any(base < 0) or np.any(np.isnan(base)) or np.any(np.isnan(exponent)):
        logging.warning("Warning: Invalid value encountered in base or exponent in modifiedGauss.")
        logging.info(f"Base min: {np.nanmin(base)}, max: {np.nanmax(base)}, sigma: {sigma}, exponent: {exponent}")
    try:
        result =np.abs(a) * np.exp(-np.power(base, np.abs(exponent)))
    except Exception as e:
        logging.warning(f"Exception in modifiedGauss: {e}")
        result = np.full_like(xvar, np.nan)
    return result



# read_group_to_dict and filter_nested_dict live in hdf5code (canonical copies)
# and are re-exported from this module for backwards compatibility (see the
# import at the top of this file).

'''
    Converted by AI from Igor code

    rebin_data() routine will rebin data from Q=0.0002 higher using rebin_log_data(), min step is set to distacne between Q[0] and Q[1]
    
    This routine will rebin data on log scale. It will produce new Wx and Wy with new NumberOfPoints
    If MinStep > 0 it will try to set the values so the minimum step on log scale is MinStep
    optional Wsdev is standard deviation for each Wy value, it will be propagated through - sum(sdev^2)/numpnts in each bin. 
    optional Wxwidth will generate width of each new bin in x. NOTE: the edge is half linear distance between the two points, no log  
    skewing is done for edges. Therefore the width is really half of the distance between p-1 and p+1 points.  
    optional W1-5 will be averaged for each bin , so this is way to propagate other data one may need to. 

    typical min step is tempMinStep= Qvec[1] - Qvec[0], the differecne between the two first points.
    Igor code calling this:
    	tempMinStep=DSM_Qvec[1]-DSM_Qvec[0]
		IN2G_RebinLogData(DSM_Qvec,DSM_Int,FlyScanRebinToPoints,tempMinStep,Wsdev=DSM_Error,Wxwidth=DSM_dQ)
        where DSM input waves are with high number of points, and are returned in place as reduced number of points
'''


def point_spacing_dQ(Q):
    """dQ of un-rebinned data: the spacing to the previous point (first = second).

    This is the dQ rebin_QRSdata has always given the points it leaves
    un-rebinned (Q < 0.0002); fly scans too short to be rebinned use it for
    the whole curve.
    """
    Q = np.asarray(Q, dtype=float)
    dQ = np.zeros(len(Q))
    if len(Q) > 1:
        dQ[1:] = Q[1:] - Q[:-1]
        dQ[0] = dQ[1]
    return dQ


def rebin_QRSdata(Wx, Wy, Ws, NumberOfPoints, smooth_window=None):
    '''
    Rebin data based on the condition Q < 0.0002 and Q > 0.0002.
    This function will split the data into two parts and rebin the second part using logarithmic scaling.
    The first part (Q < 0.0002) will remain unchanged, while the second part (Q > 0.0002) will be rebinned.
    The function will return the merged data from both parts.
    The rebinning is done using the rebin_log_data function, which takes care of the logarithmic scaling.     

    smooth_window (FX4 only): effective number of raw points behind each input
    point, from smooth_r_data.  When given, a bin's error is the RMS of its
    inputs divided by sqrt(max(n / mean window, 1)) -- the number of
    independent points it really holds.  Without it the bin keeps the RMS of
    its inputs, the historical scaler-chain behaviour.
    '''
    Wdx = point_spacing_dQ(Wx)
    # Split arrays based on the condition Q < 0.0002
    mask_less = Wx < 0.0002
    Wx_less = Wx[mask_less]
    Wy_less = Wy[mask_less]
    Ws_less = Ws[mask_less]
    Wdx_less = Wdx[mask_less]

    # Split arrays based on the condition Q >= 0.0002
    # (>= so a point exactly at the threshold is not silently dropped)
    mask_greater = Wx >= 0.0002
    Wx_greater = Wx[mask_greater]
    Wy_greater = Wy[mask_greater]
    Ws_greater = Ws[mask_greater]
    Wdx_greater = Wdx[mask_greater]
    Wwin_greater = None if smooth_window is None else np.asarray(smooth_window, dtype=float)[mask_greater]

    if len(Wx_greater) < 2:
        # Not enough high-Q points to rebin — return the data unchanged.
        logging.warning(f"rebin_QRSdata: only {len(Wx_greater)} points above Q=0.0002; "
                        "skipping rebinning and returning data unchanged.")
        return Wx, Wy, Ws, Wdx

    MinStep = Wx_greater[1] - Wx_greater[0]

    Wx_greater2, Wy_greater2, W1, W2, W3, W4, W5, Ws_greater2, Wxsdev, Wxwidth = rebin_log_data(Wx_greater, Wy_greater, NumberOfPoints, MinStep, Wsdev=Ws_greater, Wxsdev=None, Wxwidth=Wdx_greater, W1=None, W2=None, W3=None, W4=None, W5=None, smooth_window=Wwin_greater)


    Q_merged = np.concatenate((Wx_less, Wx_greater2))
    Intensity_merged = np.concatenate((Wy_less, Wy_greater2))      
    Error_merged = np.concatenate((Ws_less, Ws_greater2))    
    dQ_merged = np.concatenate((Wdx_less, Wxwidth)) 
    # remove Nans form errors as that seems to break stuff latrer
    # Create a mask for NaNs
    nan_mask = np.isnan(Error_merged)
    # Indices of non-NaN values
    x_non_nan = Q_merged[~nan_mask]
    y_non_nan = Error_merged[~nan_mask]
    # Create an interpolation function
    interp_func = interp1d(x_non_nan, y_non_nan, kind='linear', fill_value='extrapolate')
    # Replace NaNs with interpolated values
    Error_merged[nan_mask] = interp_func(Q_merged[nan_mask])   


    return Q_merged, Intensity_merged, Error_merged, dQ_merged



def rebin_log_data(Wx, Wy, NumberOfPoints, MinStep, Wsdev=None, Wxsdev=None, Wxwidth=None, W1=None, W2=None, W3=None, W4=None, W5=None, smooth_window=None):
    # Determine which additional waves need to be calculated
    CalcSdev = Wsdev is not None
    CalcXSdev = Wxsdev is not None
    CalcWidth = Wxwidth is not None
    CalcW1 = W1 is not None
    CalcW2 = W2 is not None
    CalcW3 = W3 is not None
    CalcW4 = W4 is not None
    CalcW5 = W5 is not None

    OldNumPnts = len(Wx)
    if 2 * NumberOfPoints > OldNumPnts:
        logging.warning(f"Rebinning requested to {NumberOfPoints} points, but data has only {OldNumPnts} points. No rebinning will be done.")
        # Return original data if no rebinning is done
        return Wx, Wy, W1, W2, W3, W4, W5, Wsdev, Wxsdev, Wxwidth

    if Wx[0] <= 0:
        Wx[0] = Wx[1] / 2
    CorrectStart = Wx[0]

    if MinStep > 0:
        StartX = find_correct_log_scale_start(Wx[0], Wx[-1], NumberOfPoints, MinStep)
    else:
        StartX = CorrectStart

    EndX = StartX + abs(Wx[-1] - Wx[0])
    isGrowing = Wx[0] < Wx[-1]

    tempNewLogDist = np.zeros(NumberOfPoints)
    tempNewLogDistBinWidth = np.zeros(NumberOfPoints)

    logstartX = np.log10(StartX)
    logendX = np.log10(EndX)
    tempNewLogDist = np.logspace(logstartX, logendX, NumberOfPoints, base=10)
    tempNewLogDist += CorrectStart - StartX

    tempNewLogDistBinWidth[1:-1] = tempNewLogDist[2:] - tempNewLogDist[:-2]
    tempNewLogDistBinWidth[0] = tempNewLogDistBinWidth[1]
    tempNewLogDistBinWidth[-1] = tempNewLogDistBinWidth[-2]

    Rebinned_WvX = np.zeros(NumberOfPoints)
    Rebinned_WvY = np.zeros(NumberOfPoints)
    Rebinned_Wv1 = np.zeros(NumberOfPoints) if CalcW1 else None
    Rebinned_Wv2 = np.zeros(NumberOfPoints) if CalcW2 else None
    Rebinned_Wv3 = np.zeros(NumberOfPoints) if CalcW3 else None
    Rebinned_Wv4 = np.zeros(NumberOfPoints) if CalcW4 else None
    Rebinned_Wv5 = np.zeros(NumberOfPoints) if CalcW5 else None
    Rebinned_Wsdev = np.zeros(NumberOfPoints) if CalcSdev else None
    Rebinned_Wxsdev = np.zeros(NumberOfPoints) if CalcXSdev else None
    Rebinned_Window = np.zeros(NumberOfPoints) if smooth_window is not None else None
    # Input points per output bin; bins that receive none are dropped at the
    # end (as Igor's IN2G_RebinLogData does) instead of leaving a (0, 0) point.
    BinCounts = np.zeros(NumberOfPoints, dtype=int)

    j = 0
    for i in range(NumberOfPoints):
        cntPoints = 0
        BinHighEdge = tempNewLogDist[i] + tempNewLogDistBinWidth[i] / 2
        while j < OldNumPnts and ((Wx[j] < BinHighEdge) if isGrowing else (Wx[j] > BinHighEdge)):
            Rebinned_WvX[i] += Wx[j]
            Rebinned_WvY[i] += Wy[j]
            if CalcW1:
                Rebinned_Wv1[i] += W1[j]
            if CalcW2:
                Rebinned_Wv2[i] += W2[j]
            if CalcW3:
                Rebinned_Wv3[i] += W3[j]
            if CalcW4:
                Rebinned_Wv4[i] += W4[j]
            if CalcW5:
                Rebinned_Wv5[i] += W5[j]
            if CalcSdev:
                Rebinned_Wsdev[i] += Wsdev[j] ** 2
            if CalcXSdev:
                Rebinned_Wxsdev[i] += Wxsdev[j] ** 2
            if Rebinned_Window is not None:
                Rebinned_Window[i] += smooth_window[j]
            cntPoints += 1
            j += 1

        BinCounts[i] = cntPoints
        if cntPoints > 0:
            Rebinned_WvX[i] /= cntPoints
            Rebinned_WvY[i] /= cntPoints
            if CalcW1:
                Rebinned_Wv1[i] /= cntPoints
            if CalcW2:
                Rebinned_Wv2[i] /= cntPoints
            if CalcW3:
                Rebinned_Wv3[i] /= cntPoints
            if CalcW4:
                Rebinned_Wv4[i] /= cntPoints
            if CalcW5:
                Rebinned_Wv5[i] /= cntPoints
            if CalcSdev:
                # RMS of the inputs = error of ONE point.  With smooth_window
                # (FX4) the bin mean is worth n/w independent points: smoothed
                # neighbours share their raw data, so dividing by sqrt(n) would
                # count the smoothing's averaging a second time.  Without it the
                # scaler chain keeps its historical, conservative RMS.
                Rebinned_Wsdev[i] = np.sqrt(Rebinned_Wsdev[i] / cntPoints)
                if Rebinned_Window is not None:
                    mean_window = max(Rebinned_Window[i] / cntPoints, 1.0)
                    Rebinned_Wsdev[i] /= np.sqrt(max(cntPoints / mean_window, 1.0))
            if CalcXSdev:
                Rebinned_Wxsdev[i] = np.sqrt(Rebinned_Wxsdev[i] / cntPoints)

    Wx = Rebinned_WvX
    Wy = Rebinned_WvY

    if CalcW1:
        W1 = Rebinned_Wv1
    if CalcW2:
        W2 = Rebinned_Wv2
    if CalcW3:
        W3 = Rebinned_Wv3
    if CalcW4:
        W4 = Rebinned_Wv4
    if CalcW5:
        W5 = Rebinned_Wv5
    if CalcSdev:
        Wsdev = Rebinned_Wsdev
    if CalcXSdev:
        Wxsdev = Rebinned_Wxsdev
    if CalcWidth:
        Wxwidth = tempNewLogDistBinWidth

    filled = BinCounts > 0
    if not np.all(filled):
        logging.debug(f"rebin_log_data: dropped {int(np.sum(~filled))} empty bin(s) "
                      f"of {NumberOfPoints}.")
        Wx, Wy = Wx[filled], Wy[filled]
        W1, W2, W3, W4, W5, Wsdev, Wxsdev = (
            None if w is None else w[filled] for w in (W1, W2, W3, W4, W5, Wsdev, Wxsdev))
        if CalcWidth:
            Wxwidth = Wxwidth[filled]

    return Wx, Wy, W1, W2, W3, W4, W5, Wsdev, Wxsdev, Wxwidth

def my_find_start_value_func(x1, w):
    """
    Objective function to find the correct start value for logarithmic scaling.

    Parameters:
    - x1: The start value where we need to start with log stepping
    - w: A list or array containing [totalRange, NumSteps, MinStep]

    Returns:
    - The absolute difference between the calculated last minimum step and the desired minimum step
    """
    total_range, num_steps, min_step = w
    last_min_step = 10**(np.log10(x1) + (np.log10(x1 + total_range) - np.log10(x1)) / num_steps) - 10**(np.log10(x1))
    return abs(last_min_step - min_step)

def find_correct_log_scale_start(StartValue, EndValue, NumPoints, MinStep):
    """
    Finds the correct start value for logarithmic scaling using optimization.

    Parameters:
    - StartValue: The initial start value
    - EndValue: The end value
    - NumPoints: The number of points
    - MinStep: The minimum step size

    Returns:
    - The optimal start value for logarithmic scaling
    """
    # Define the parameters for the optimization
    w = [EndValue - StartValue, NumPoints, MinStep]

    # Initial guess for the start value
    x1_initial = StartValue

    # Use scipy.optimize.minimize to find the optimal start value
    result = minimize(my_find_start_value_func, x1_initial, args=(w,), method='L-BFGS-B', bounds=[(1e-10, None)])

    # The optimal start value is in result.x[0]
    return result.x[0]
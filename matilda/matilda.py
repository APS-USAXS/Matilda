#!/usr/bin/env python3
'''
Matilda - USAXS/SAXS/WAXS data processing tool

When run as a script, it will process the data from the last scan and blank scan

User facing functions are defined in this file.

processADscans(ListOfScans, ListOfBlanks,recalculateAllData=recalculateAllData,forceFirstBlank=False) 
    - SAXS or WAXS data, finding the appropriate blank for each.
    - ListOfScans is a list of tuples with path and filename of the scan data
    - ListOfBlanks is a list of tuples with path and filename of the blank data
    - forceFirstBlank set to true will skip Blank selection and use the first blank in the list
    - recalculateAllData set to true will force reprocessing of the data, otherwise it
    - returns a list of dictionaries with the reduced data
    - No plotting, just processing

processFlyscans(ListOfScans, ListOfBlanks,recalculateAllData=recalculateAllData,forceFirstBlank=False)
    - Flyscan data, finding the appropriate blank for each.
    - ListOfScans is a list of tuples with path and filename of the scan data
    - ListOfBlanks is a list of tuples with path and filename of the blank data
    - forceFirstBlank set to true will skip Blank selection and use the first blank in the list
    - recalculateAllData set to true will force reprocessing of the data, otherwise it
    - returns a list of dictionaries with the reduced data
    - No plotting, just processing
    
processStepScans(ListOfScans, ListOfBlanks,recalculateAllData=recalculateAllData,forceFirstBlank=False)
    - Step scan data, finding the appropriate blank for each.
    - ListOfScans is a list of tuples with path and filename of the scan data
    - ListOfBlanks is a list of tuples with path and filename of the blank data
    - forceFirstBlank set to true will skip Blank selection and use the first blank in the list
    - recalculateAllData set to true will force reprocessing of the data, otherwise it
    - returns a list of dictionaries with the reduced data
    - No plotting, just processing

processUSAXSFolder(path)
    - will process (with forced reprocessing) all the scans in the given path (set recalculateAllData=True)
    - assumes USAXS data are in _usaxs folder
    - assumes SAXS data are in _saxs folder
    - assumes WAXS data are in _waxs folder
    - will process each data scan in the folder
    - no plotting, just processing

When run as main, it will process the data from the last 10 scans and blank scan
for each USAXSstep, Flyscan, SAXS, WAXS data types.


TODO: add to each processXYZ option to force Blank if Blanks is only one and avoid checking on order number. 
        This is to enable use for Igor or elsewhere to use different blank than was measured prior experiment. 

'''

import re
import time
import logging
import datetime
from logging.handlers import RotatingFileHandler
import os
import signal
import subprocess
import threading

import h5py


from .readfromtiled import FindLastScanData, FindLastBlankScan, FindLastTuneScans
from .convertFlyscan import processFlyscan
from .convertUSAXS import processStepscan
from .convertSWAXS import process2Ddata
from .convertTune import getTuneResults, TUNE_PLAN_NAMES, NumberOfTunesToShow, NumberOfDaysToLookBackTunes
from .supportFunctions import findProperBlankScan
from .hdf5code import find_matching_groups
from .technique_detector import detect_technique
from .reduce import CLIENT_DAEMON, provenance_for
from .plotData import plotUSAXSResults, plotSWAXSResults, plotTuneResults
from .config import SITE_CONFIG, CONFIG_PROBLEMS, ensure_config_file, config_path, resolve_image_path


# Site settings come from ~/.matilda/config.json (matilda.config); without
# that file the built-in APS 12-ID-E defaults apply.
#
#Path to save live-monitoring images.  The MATILDA_IMAGE_PATH environment
#variable overrides the config; "none" (or null in the config) disables image
#saving entirely (plot functions skip when imagePath is None).
imagePath = resolve_image_path(SITE_CONFIG)

# Conda setup for external tools (pynika, pyirena).
# Full path to the conda executable used at this beamline.
CONDA_EXECUTABLE = SITE_CONFIG['conda_executable']
# Full path to pynika's conda environment (mirrors the pynika-gui launch script).
PYNIKA_CONDA_ENV_PATH = SITE_CONFIG['pynika_conda_env_path']
# Full path to pyirena's conda environment.
PYIRENA_CONDA_ENV_PATH = SITE_CONFIG['pyirena_conda_env_path']

# Name of the per-folder JSON config that triggers pyirena analysis.
_PYIRENA_CONFIG_FILENAME = 'pyirena_config.json'
# Name of the per-experiment JSON config that triggers USAXS+SAXS merging.
_MERGE_CONFIG_FILENAME = 'merge_config.json'
# Suffix appended to the USAXS folder name to form the merged output folder
# (e.g. OPC_usaxs → OPC_usaxs_merged), matching GUI behaviour.
_MERGED_FOLDER_SUFFIX = '_merged'
# Maximum number of entries kept in each per-technique "already processed"
# tracker (calibration, pyirena analysis, merges).  Large enough to cover
# user transitions without growing without bound.
_MAX_TRACKED_FILES = 100
# External-tool jobs (pynika, pyirena analysis, merges) are retried when they
# fail, but at most this many attempts per file per session: a file that
# always fails must not cost a 300 s `conda run` on every polling cycle.
_MAX_TOOL_ATTEMPTS = 3
# Tracker value for a job that succeeded (a failed one stores its attempt count).
_JOB_DONE = None
# Timeout of one external-tool run (pynika, pyirena, merge), seconds.
_TOOL_TIMEOUT_S = 300
# Per-plan reduction tracker size: must exceed the scan look-back window.
_MAX_TRACKED_SCANS = 1000

# Set by SIGTERM (systemctl stop/restart): the daemon finishes the file it is
# writing and exits at the next check instead of dying mid-write (D10).
_STOP = threading.Event()


def _request_stop(signum, frame):
    """SIGTERM handler: first signal asks for a clean stop, a second one forces it."""
    if _STOP.is_set():
        raise KeyboardInterrupt
    logging.info(f"Signal {signum} received; stopping after the current file.")
    _STOP.set()


def _check_stop():
    """Raise KeyboardInterrupt (handled in main) once a stop was requested."""
    if _STOP.is_set():
        raise KeyboardInterrupt


def _kill_process_group(proc):
    """Terminate *proc* and everything it started (conda run's child too)."""
    try:
        if os.name == "posix":
            os.killpg(proc.pid, signal.SIGTERM)
        else:
            proc.terminate()
        proc.wait(timeout=5)
    except (ProcessLookupError, subprocess.TimeoutExpired):
        pass
    except Exception as e:
        logging.debug(f"terminate failed: {e}")
    if proc.poll() is None:
        try:
            if os.name == "posix":
                os.killpg(proc.pid, signal.SIGKILL)
            else:
                proc.kill()
        except ProcessLookupError:
            pass


def _run_tool(cmd, timeout=_TOOL_TIMEOUT_S):
    """Run an external tool; return (returncode, stderr).

    The tool runs in its own process group, so on timeout (or a stop request)
    the Python that ``conda run`` started is killed as well, not only conda
    (D6).  Raises subprocess.TimeoutExpired on timeout and KeyboardInterrupt
    on a stop request.
    """
    kwargs = dict(stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if os.name == "posix":
        kwargs["start_new_session"] = True
    proc = subprocess.Popen(cmd, **kwargs)
    deadline = time.monotonic() + timeout
    while True:
        try:
            _, err = proc.communicate(timeout=1.0)
            return proc.returncode, err or ""
        except subprocess.TimeoutExpired:
            if _STOP.is_set() or time.monotonic() > deadline:
                _kill_process_group(proc)
                try:
                    proc.communicate(timeout=5)
                except Exception:
                    pass
                _check_stop()
                raise subprocess.TimeoutExpired(cmd, timeout)


def _remember_file(tracked, key, maxlen=_MAX_TRACKED_FILES, value=_JOB_DONE):
    """Record *key* in an ordered 'already processed' tracker (dict used as
    an ordered set), evicting the OLDEST entries when the bound is exceeded.

    Plain set.pop() removes an *arbitrary* element — possibly the key just
    added — which could cause files to be re-processed. Dicts preserve
    insertion order, giving proper FIFO eviction.  *value* is _JOB_DONE for
    a finished job, or the number of failed attempts so far.
    """
    tracked.pop(key, None)      # re-insert so the newest entry is evicted last
    tracked[key] = value
    while len(tracked) > maxlen:
        tracked.pop(next(iter(tracked)))


def _job_settled(tracked, key):
    """True when *key* succeeded, or failed _MAX_TOOL_ATTEMPTS times already."""
    if key not in tracked:
        return False
    state = tracked[key]
    return state is _JOB_DONE or state >= _MAX_TOOL_ATTEMPTS


def _record_job(tracked, key, success, label, maxlen=_MAX_TRACKED_FILES):
    """Record the outcome of one attempt (external tool or reduction) for *key*."""
    if success:
        _remember_file(tracked, key, maxlen=maxlen)
        return
    previous = tracked.get(key, 0)
    attempts = (previous if isinstance(previous, int) else 0) + 1
    _remember_file(tracked, key, maxlen=maxlen, value=attempts)
    if attempts >= _MAX_TOOL_ATTEMPTS:
        logging.error(f"{label}: failed {attempts} times; not retrying this session.")


def _has_nxcansas_entry(filepath):
    """True if *filepath* already holds a reduced (NXcanSAS) entry.

    Used to hold a merge back until both partners are reduced.  Any error
    (missing file, file still being written) counts as "not yet".
    """
    try:
        with h5py.File(filepath, 'r') as f:
            return bool(find_matching_groups(
                f, {'canSAS_class': 'SASentry', 'NX_class': 'NXsubentry'},
                {'definition': 'NXcanSAS'}))
    except Exception:
        return False

# Regex pattern to detect AgBehenateLaB6 calibrant files (any capitalisation)
_CALIBRANT_PATTERN = re.compile(r'agbehenatelab6', re.IGNORECASE)

NumberOfDaysToLookBack = SITE_CONFIG['days_to_look_back']  # Number of days to look back for scans
NumberOfDaysToLookBackBlanks = SITE_CONFIG['days_to_look_back_blanks']  # Number of days to look back for blanks
NumberOfImagesInGraphs = SITE_CONFIG['images_in_graphs']  # Number of images to show in the graphs
# How many recent scans per plan the daemon checks for unreduced files each
# cycle (D1).  Never fewer than the plotted ones.
NumberOfScansToCheck = max(SITE_CONFIG['scans_to_check'], NumberOfImagesInGraphs)

#recalculateAllData = False  # Set to True to recalculate all data, False to use existing data
    
def _setup_logging():
    """Configure rotating-file logging for the Matilda service.

    Called from main() so that merely importing this module has no side
    effects (no directory creation, no root-logger reconfiguration —
    important for the GUI and for notebook use).

    Log directory: MATILDA_LOG_DIR env variable if set, otherwise
    ~/.local/share/matilda/log (standard XDG user data location).
    On the beamline service, serv_matilda.sh sets MATILDA_LOG_DIR=/share1/log/matilda.
    """
    default_log_dir = os.path.join(os.path.expanduser("~"), ".local", "share", "matilda", "log")
    log_dir = os.environ.get("MATILDA_LOG_DIR", default_log_dir)
    os.makedirs(log_dir, exist_ok=True)
    log_file = os.path.join(log_dir, 'matilda.log')
    # Rotating log: 1 MB per file, 3 backups → max 4 MB total on disk.
    handler = RotatingFileHandler(log_file, maxBytes=1_000_000, backupCount=3)
    # force=True: an earlier logging call (e.g. at import) may already have
    # installed a stderr handler, which would make basicConfig a no-op and
    # leave matilda.log empty (D8).
    logging.basicConfig(
        handlers=[handler],
        level=logging.INFO,
        #level=logging.DEBUG,
        format='%(asctime)s - %(levelname)s - %(message)s',
        datefmt='%Y-%m-%d %H:%M:%S',
        force=True,
    )


# --- pynika auto-calibration helpers ---

def _runPynikaCalibration(path, filename, instrument_type, calibrated_set):
    """
    Run pynika on a single AgBehenateLaB6 calibrant file to recalibrate the
    instrument geometry and push results to EPICS PVs.

    Parameters
    ----------
    path : str
        Directory containing the HDF5 file.
    filename : str
        HDF5 filename of the calibrant scan.
    instrument_type : str
        'SAXS' or 'WAXS' — passed to pynika --instrument flag.
    calibrated_set : dict
        Bounded FIFO tracker of (path, filename) tuples (see _record_job):
        a success is not repeated, a failure is retried up to
        _MAX_TOOL_ATTEMPTS times this session.
    """
    file_key = (path, filename)
    if _job_settled(calibrated_set, file_key):
        logging.info(f"Pynika calibration already run (or given up) for {filename}, skipping.")
        return

    filepath = os.path.join(path, filename)
    if not os.path.exists(filepath):
        logging.error(f"Calibrant file not found: {filepath}")
        return

    logging.info(f"Running pynika calibration: {filepath} [{instrument_type}]")
    cmd = [CONDA_EXECUTABLE, 'run', '--no-capture-output', '-p', PYNIKA_CONDA_ENV_PATH,
           'pynika', '--file', filepath, '--instrument', instrument_type, '--auto-fit', '--save-to-pvs']
    success = False
    try:
        returncode, stderr = _run_tool(cmd)
        if returncode == 0:
            logging.info(f"Pynika calibration succeeded for {filename}")
            success = True
        else:
            logging.error(
                f"Pynika calibration failed for {filename} "
                f"(exit {returncode}): {stderr.strip()}"
            )
    except subprocess.TimeoutExpired:
        logging.error(f"Pynika calibration timed out for {filename}")
    except Exception as e:
        logging.error(f"Pynika calibration error for {filename}: {e}", exc_info=True)
    _record_job(calibrated_set, file_key, success, f"Pynika calibration of {filename}")


def _newest_calibrant(ListOfScans):
    """Newest AgBehenateLaB6 frame in a newest-first scan list, or None."""
    return next(((p, f) for p, f in ListOfScans if _CALIBRANT_PATTERN.search(f)), None)


def _checkAndRunPynikaCalibration(ListOfScans, instrument_type, calibrated_set):
    """
    Run pynika on the NEWEST 'AgBehenateLaB6' frame (case-insensitive) in the
    newest-first *ListOfScans*, unless it was calibrated already this session,
    before data reduction proceeds.

    Only the newest frame is used: pynika pushes the geometry to EPICS PVs, so
    an older frame (e.g. before an SDD or energy change) must never run after
    a newer one (D3).  Frames present when the daemon starts are marked done
    in main() without running (see _seed_calibrant), so a restart does not
    push old geometry again.
    """
    newest = _newest_calibrant(ListOfScans)
    if newest is not None:
        _runPynikaCalibration(newest[0], newest[1], instrument_type, calibrated_set)


def _seed_calibrant(ListOfScans, instrument_type, calibrated_set):
    """At start-up: mark the newest calibrant frame already present as done.

    It was most likely applied by the previous daemon run; re-running it after
    a restart could overwrite PVs refined since.  Logged, so staff can run
    pynika by hand if the frame arrived while the daemon was down.
    """
    newest = _newest_calibrant(ListOfScans)
    if newest is not None and newest not in calibrated_set:
        _remember_file(calibrated_set, newest)
        logging.info(f"{instrument_type} calibrant {newest[1]} was present at start-up; "
                     "not re-running pynika (run it by hand if it was never applied).")


# --- pyirena auto-analysis helpers ---

def _runPyirenaAnalysis(path, filename, analyzed_set):
    """
    Run pyirena fit_pyirena() on a single reduced data file if
    pyirena_config.json is present in the same folder.

    Parameters
    ----------
    path : str
        Directory containing the reduced HDF5 file.
    filename : str
        HDF5 filename of the reduced scan.
    analyzed_set : dict
        Bounded FIFO tracker of (path, filename) tuples (see _record_job):
        a success is not repeated, a failure is retried up to
        _MAX_TOOL_ATTEMPTS times this session.
    """
    # Blanks are not analyzed.
    if 'blank' in filename.lower():
        return

    file_key = (path, filename)
    if _job_settled(analyzed_set, file_key):
        return

    config_file = os.path.join(path, _PYIRENA_CONFIG_FILENAME)
    if not os.path.isfile(config_file):
        return

    data_file = os.path.join(path, filename)
    if not os.path.exists(data_file):
        logging.error(f"Pyirena: data file not found: {data_file}")
        return

    logging.info(f"Running pyirena analysis: {data_file}")
    # fit_pyirena catches its own errors: it returns None, or a dict whose
    # 'results' hold None (or {'success': False}) for a tool that failed, and
    # the process exits 0 either way.  The snippet turns any failure into a
    # non-zero exit code (D5).
    python_snippet = (
        "import sys; from pyirena.batch import fit_pyirena; "
        f"r = fit_pyirena({data_file!r}, {config_file!r}, "
        "save_to_nexus=True, with_uncertainty=False, n_mc_runs=10); "
        "res = (r.get('results') or {}) if isinstance(r, dict) else {}; "
        "ok = bool(res) and all(v and not (isinstance(v, dict) and v.get('success') is False) "
        "for v in res.values()); "
        "sys.exit(0 if ok else 1)"
    )
    cmd = [CONDA_EXECUTABLE, 'run', '--no-capture-output', '-p', PYIRENA_CONDA_ENV_PATH,
           'python', '-c', python_snippet]
    success = False
    try:
        returncode, stderr = _run_tool(cmd)
        if returncode == 0:
            logging.info(f"Pyirena analysis succeeded for {filename}")
            success = True
        else:
            logging.error(
                f"Pyirena analysis failed for {filename} "
                f"(exit {returncode}): {stderr.strip()}"
            )
    except subprocess.TimeoutExpired:
        logging.error(f"Pyirena analysis timed out for {filename}")
    except Exception as e:
        logging.error(f"Pyirena analysis error for {filename}: {e}", exc_info=True)
    _record_job(analyzed_set, file_key, success, f"Pyirena analysis of {filename}")


def _checkAndRunPyirenaAnalysis(ListOfScans, analyzed_set):
    """
    For each (path, filename) in ListOfScans, run pyirena analysis if
    pyirena_config.json is present in that folder and the file has not
    been analyzed yet this session.  Blank files are skipped automatically.
    """
    for scan_path, scan_filename in ListOfScans:
        _runPyirenaAnalysis(scan_path, scan_filename, analyzed_set)


# --- USAXS+SAXS auto-merge helpers ---

def _extract_sample_key(filename):
    """
    Extract a (prefix, scan_number) key from a data filename.

    The prefix is everything before the first '_' and the scan number is
    the token between the last '_' and the file extension.  Two files
    represent the same sample when both parts match.

    Example: 'Sample1_55C_10min_1234.h5' → ('Sample1', '1234')

    Returns None if the filename does not contain at least one '_'.
    """
    stem = os.path.splitext(filename)[0]  # strip extension
    parts = stem.split('_')
    if len(parts) < 2:
        return None
    return (parts[0], parts[-1])


def _find_matching_partner(path, filename, partner_suffix):
    """
    Given a reduced data file, find the matching file in the partner
    technique folder.

    Parameters
    ----------
    path : str
        Directory of the current file (e.g. '.../data_usaxs').
    filename : str
        Filename of the current reduced scan.
    partner_suffix : str
        Folder suffix of the partner technique ('_usaxs' or '_saxs').

    Returns
    -------
    (partner_path, partner_filename) or None
    """
    key = _extract_sample_key(filename)
    if key is None:
        return None
    prefix, scan_number = key

    parent_dir = os.path.dirname(path)
    # Build partner folder: replace the last _xxx suffix with partner_suffix.
    current_folder_name = os.path.basename(path)
    # Strip the technique suffix (e.g. '_usaxs', '_saxs') from the folder name.
    # The folder name is like 'data_usaxs' or '05_02_UserName_saxs' — the
    # technique suffix is always at the end.
    for suffix in ('_usaxs', '_saxs'):
        if current_folder_name.endswith(suffix):
            base_name = current_folder_name[:-len(suffix)]
            break
    else:
        return None  # folder doesn't follow expected naming

    partner_folder = os.path.join(parent_dir, base_name + partner_suffix)
    if not os.path.isdir(partner_folder):
        return None

    # HDF5 files with the same (prefix, scan number) key.  Listing and
    # comparing keys (instead of a glob pattern) also matches two-part names
    # such as Water_0045, and is safe for '[' or '?' in sample names (D9).
    # Only .h5, .hdf, .hdf5 — exclude images (.jpg, .tiff, etc.).
    try:
        candidates = sorted(os.listdir(partner_folder))
    except OSError:
        return None
    matches = [
        os.path.join(partner_folder, name) for name in candidates
        if os.path.splitext(name)[1].lower() in ('.h5', '.hdf', '.hdf5')
        and _extract_sample_key(name) == (prefix, scan_number)
    ]
    if not matches:
        return None

    if len(matches) > 1:
        # Disambiguate: prefer a partner whose full stem (minus the scan
        # number) matches the sample's stem, since the (prefix, number) key
        # alone can collide (e.g. SampleA_10min_0044 vs SampleA_20min_0044).
        sample_stem = os.path.splitext(filename)[0].rsplit('_', 1)[0]
        preferred = [
            m for m in matches
            if os.path.splitext(os.path.basename(m))[0].rsplit('_', 1)[0] == sample_stem
        ]
        if preferred:
            matches = preferred
        if len(matches) > 1:
            logging.warning(
                f"Multiple partner candidates for {filename}: "
                f"{[os.path.basename(m) for m in matches]}; using {os.path.basename(matches[0])}"
            )

    partner_file = os.path.basename(matches[0])
    return (partner_folder, partner_file)


def _runMergeData(usaxs_path, usaxs_filename, saxs_path, saxs_filename,
                  config_file, merged_set):
    """
    Merge a USAXS+SAXS file pair using pyirena merge_data().

    USAXS is always file1 (lower Q, absolute scale), SAXS is file2
    (higher Q).  The outcome is recorded in *merged_set* (see _record_job):
    a merged pair is not repeated, a failed one is retried up to
    _MAX_TOOL_ATTEMPTS times this session.

    Parameters
    ----------
    usaxs_path, usaxs_filename : str
        Path and filename of the reduced USAXS file.
    saxs_path, saxs_filename : str
        Path and filename of the reduced SAXS file.
    config_file : str
        Full path to the merge_config.json file.
    merged_set : dict
        Bounded FIFO tracker of merge keys (see _record_job).

    Returns
    -------
    bool
        True if the merge succeeded, False otherwise.
    """
    usaxs_file = os.path.join(usaxs_path, usaxs_filename)
    saxs_file = os.path.join(saxs_path, saxs_filename)
    merge_key = (usaxs_file, saxs_file)

    parent_dir = os.path.dirname(usaxs_path)
    output_folder = os.path.join(
        parent_dir, os.path.basename(usaxs_path) + _MERGED_FOLDER_SUFFIX
    )
    logging.info(f"Merging USAXS+SAXS: {usaxs_filename} + {saxs_filename}")
    # merge_data reports failure as None or {'success': False} and exits 0;
    # turn that into a non-zero exit code (D5).
    python_snippet = (
        "import sys; from pyirena.batch import merge_data; "
        f"r = merge_data({usaxs_file!r}, {saxs_file!r}, "
        f"config_file={config_file!r}, "
        f"output_folder={output_folder!r}, "
        "save_to_nexus=True, verbose=True); "
        "sys.exit(0 if (r and (not isinstance(r, dict) or r.get('success'))) else 1)"
    )
    cmd = [CONDA_EXECUTABLE, 'run', '--no-capture-output', '-p',
           PYIRENA_CONDA_ENV_PATH, 'python', '-c', python_snippet]
    success = False
    try:
        # Inside the try, so a permission error counts as an attempt (D12).
        os.makedirs(output_folder, exist_ok=True)
        returncode, stderr = _run_tool(cmd)
        if returncode == 0:
            logging.info(f"Merge succeeded: {usaxs_filename} + {saxs_filename}")
            success = True
        else:
            logging.error(
                f"Merge failed for {usaxs_filename} + {saxs_filename} "
                f"(exit {returncode}): {stderr.strip()}"
            )
    except subprocess.TimeoutExpired:
        logging.error(
            f"Merge timed out for {usaxs_filename} + {saxs_filename}"
        )
    except Exception as e:
        logging.error(
            f"Merge error for {usaxs_filename} + {saxs_filename}: {e}",
            exc_info=True,
        )

    _record_job(merged_set, merge_key, success,
                f"Merge of {usaxs_filename} + {saxs_filename}")

    return success


def _checkAndRunMerge(ListOfScans, technique, merged_set, analyzed_merged_set):
    """
    For each scan in *ListOfScans*, check whether the matching partner
    file (USAXS↔SAXS) exists and a merge_config.json is present.  If
    so, merge the pair and optionally run pyirena analysis on the output.

    Parameters
    ----------
    ListOfScans : list of (path, filename)
        Scans just processed in the current cycle.
    technique : str
        'USAXS' or 'SAXS' — indicates which technique *ListOfScans*
        belongs to.
    merged_set : dict
        Tracks (usaxs_file, saxs_file) pairs already merged this session.
    analyzed_merged_set : dict
        Tracks merged output files already sent to pyirena this session.
    """
    if technique == "USAXS":
        partner_suffix = '_saxs'
    elif technique == "SAXS":
        partner_suffix = '_usaxs'
    else:
        return

    for scan_path, scan_filename in ListOfScans:
        if 'blank' in scan_filename.lower():
            continue

        partner = _find_matching_partner(scan_path, scan_filename,
                                         partner_suffix)
        if partner is None:
            continue
        partner_path, partner_filename = partner

        # Determine which is USAXS and which is SAXS.
        if technique == "USAXS":
            usaxs_path, usaxs_filename = scan_path, scan_filename
            saxs_path, saxs_filename = partner_path, partner_filename
        else:
            saxs_path, saxs_filename = scan_path, scan_filename
            usaxs_path, usaxs_filename = partner_path, partner_filename

        usaxs_file = os.path.join(usaxs_path, usaxs_filename)
        saxs_file = os.path.join(saxs_path, saxs_filename)
        merge_key = (usaxs_file, saxs_file)
        if _job_settled(merged_set, merge_key):
            continue

        # Check for merge_config.json in the parent data folder.
        parent_dir = os.path.dirname(usaxs_path)
        config_file = os.path.join(parent_dir, _MERGE_CONFIG_FILENAME)
        if not os.path.isfile(config_file):
            continue

        # Merge only once both partners are reduced.  The USAXS block runs
        # before the SAXS block in each cycle, so the SAXS partner often is
        # not reduced yet when the USAXS scan arrives; the SAXS block then
        # triggers the merge.  Not an attempt, so nothing is recorded.
        if not (_has_nxcansas_entry(usaxs_file) and _has_nxcansas_entry(saxs_file)):
            logging.info(f"Merge of {usaxs_filename} + {saxs_filename} postponed: "
                         "partner not reduced yet.")
            continue

        success = _runMergeData(usaxs_path, usaxs_filename,
                                saxs_path, saxs_filename,
                                config_file, merged_set)

        if success:
            # Run pyirena analysis on the merged output if config exists.
            merged_folder = os.path.join(
                parent_dir, os.path.basename(usaxs_path) + _MERGED_FOLDER_SUFFIX
            )
            # The merged file is named after the USAXS (file1) input.
            merged_filename = usaxs_filename
            _runPyirenaAnalysis(merged_folder, merged_filename,
                                analyzed_merged_set)


# --- user facing functions ---

def processUSAXSFolder(path):
    """
    Batch-reprocess all USAXS/SAXS/WAXS scans found under a single date folder.

    Intended for offline re-reduction (e.g. from Igor or a notebook) where you
    want to force-recalculate every file regardless of cached results.  Expects
    the standard APS folder layout produced by the Bluesky acquisition system:

        <path>/
            <name>_usaxs/   — USAXS fly-scan and step-scan files (.h5)
            <name>_saxs/    — SAXS area-detector files (.hdf)
            <name>_waxs/    — WAXS area-detector files (.hdf)

    Each sub-folder type is optional; missing ones are skipped with a
    warning.  Files are sorted by the
    trailing scan number embedded in the filename (see extract_number_from_filename).

    Parameters
    ----------
    path : str
        Absolute path to the date/experiment folder that contains the three
        instrument sub-folders.

    Notes
    -----
    * recalculateAllData is forced True — existing cached results are deleted
      and recomputed from raw HDF5 data.
    * No plotting is performed; results are only written back to the HDF5 files.
    * The function silently returns if path does not exist.

    TODO: pynika auto-calibration is not called here (only in the live loop).
    """
    # Get the list of folders in the path folder
    if not os.path.exists(path):
        logging.error(f"The path {path} does not exist.")
        return
    # Locate the per-technique folders; each is optional — missing ones are
    # skipped with a warning instead of crashing (IndexError previously).
    folders = os.listdir(path)
    usaxs_folder = next((folder for folder in folders if folder.endswith('_usaxs')), None)
    saxs_folder = next((folder for folder in folders if folder.endswith('_saxs')), None)
    waxs_folder = next((folder for folder in folders if folder.endswith('_waxs')), None)

    def _list_sorted_files(folder, extension):
        files = os.listdir(os.path.join(path, folder))
        matched = [file for file in files if file.endswith(extension)]
        data_files = sorted(matched, key=extract_number_from_filename)
        blank_files = [file for file in data_files if 'blank' in file.lower()]
        return data_files, blank_files

    if usaxs_folder is not None:
        # A _usaxs folder can hold both fly and step scans; each goes to its
        # own reducer, and a scan is only paired with a blank of its own kind.
        usaxs_path = os.path.join(path, usaxs_folder)
        usaxs_files, usaxs_blanks = _list_sorted_files(usaxs_folder, '.h5')
        is_step = {file: detect_technique(usaxs_path, file) == "StepScan" for file in usaxs_files}
        for label, want_step, processor in (("Flyscans", False, processFlyscans),
                                            ("Step scans", True, processStepscans)):
            ListOfScans = [(usaxs_path, file) for file in usaxs_files if is_step[file] == want_step]
            ListOfBlanks = [(usaxs_path, file) for file in usaxs_blanks if is_step[file] == want_step]
            if ListOfScans:
                logging.info(f"Processing USAXS {label}")
                processor(ListOfScans, ListOfBlanks, recalculateAllData=True)
    else:
        logging.warning(f"No *_usaxs folder found in {path}; skipping USAXS processing.")

    if saxs_folder is not None:
        logging.info("Processing SAXS data")
        saxs_files, saxs_blanks = _list_sorted_files(saxs_folder, '.hdf')
        ListOfScans = [(os.path.join(path, saxs_folder), file) for file in saxs_files]
        ListOfBlanks = [(os.path.join(path, saxs_folder), file) for file in saxs_blanks]
        processADscans(ListOfScans, ListOfBlanks, recalculateAllData=True)
    else:
        logging.warning(f"No *_saxs folder found in {path}; skipping SAXS processing.")

    if waxs_folder is not None:
        logging.info("Processing WAXS data")
        waxs_files, waxs_blanks = _list_sorted_files(waxs_folder, '.hdf')
        ListOfScans = [(os.path.join(path, waxs_folder), file) for file in waxs_files]
        ListOfBlanks = [(os.path.join(path, waxs_folder), file) for file in waxs_blanks]
        processADscans(ListOfScans, ListOfBlanks, recalculateAllData=True)
    else:
        logging.warning(f"No *_waxs folder found in {path}; skipping WAXS processing.")
    



#process list of flyscans, finding the appropriate blank for each.
def processFlyscans(ListOfScans, ListOfBlanks, recalculateAllData=False, forceFirstBlank=False,
                    outcomes=None):
    """
    Processes a list of flyscans, finding the appropriate blank for each.
    The correct blank is in the same path and has the number _XYZ
    that is smaller than the sample's number.
    forceFirstBlank=True will skip Blank selection and use the first blank in the list
    recalculateAllData=True will force reprocessing of the data, otherwise it
    outcomes, when a dict, receives (path, filename) -> result dict, or None
    for a scan that failed (used by the daemon's retry bookkeeping).
    """
    results=[]
    logging.info("Processing of flyscans with blanks")
    if forceFirstBlank and not ListOfBlanks:
        logging.error("forceFirstBlank=True but ListOfBlanks is empty; cannot process any scans.")
        return results
    for scan_path, scan_filename in ListOfScans:
        _check_stop()       # between files only; never mid-write (D10)
        result = None
        try:
            if forceFirstBlank:
                # Use the first blank in the list
                selected_blank_path = ListOfBlanks[0][0]
                selected_blank_filename = ListOfBlanks[0][1]
                #logging.info(f"User forced use of blank path: {selected_blank_path}, filename: {selected_blank_filename}")
            else:
                selected_blank_path, selected_blank_filename   = findProperBlankScan(scan_path, scan_filename, ListOfBlanks)
                 #logging.info(f"Automatically selected blank path: {selected_blank_path}, filename: {selected_blank_filename}")
           
            logging.info(f"Flyscan data processing: path {scan_path}, filename {scan_filename}, blank path {selected_blank_path}, blank filename {selected_blank_filename}")
            result = processFlyscan(scan_path, scan_filename,
                                        blankPath=selected_blank_path,
                                        blankFilename=selected_blank_filename,
                                        recalculateAllData=recalculateAllData,          # recalculateAllData will be True for reprocessing
                                        provenance_extra=provenance_for(CLIENT_DAEMON))
            results.append(result)
        except Exception as e:
            logging.error(f"Error processing scan {scan_filename}: {e}", exc_info=True)
            result = None
        if outcomes is not None:
            outcomes[(scan_path, scan_filename)] = result
    return results


# Process the step scan data files
def processStepscans(ListOfScans, ListOfBlanks, recalculateAllData=False, forceFirstBlank=False,
                     outcomes=None):
    """
    Process a list of USAXS step-scan files, pairing each with an appropriate blank.

    Mirrors processFlyscans() but calls processStepscan() (convertUSAXS module)
    instead of processFlyscan().  The blank-selection logic is identical.

    Parameters
    ----------
    ListOfScans : list of (str, str)
        (path, filename) tuples for step-scan HDF5 files to process.
    ListOfBlanks : list of (str, str)
        (path, filename) tuples for available blank/background measurements.
    recalculateAllData : bool, optional
        When True, delete any cached reduced data and recompute from raw.
        Default False (reuse cached results if present).
    forceFirstBlank : bool, optional
        When True, always pair each scan with ListOfBlanks[0] instead of
        searching for the nearest-preceding blank by scan number.
        Default False.

    Returns
    -------
    list of dict
        One result dictionary per successfully processed scan (same structure
        as returned by processStepscan).  Failed scans are logged and skipped.
    """
    results=[]
    logging.info("Processing of Step scans with blanks")
    if forceFirstBlank and not ListOfBlanks:
        logging.error("forceFirstBlank=True but ListOfBlanks is empty; cannot process any scans.")
        return results
    for scan_path, scan_filename in ListOfScans:
        _check_stop()       # between files only; never mid-write (D10)
        result = None
        try:
            if forceFirstBlank:
                # Use the first blank in the list
                selected_blank_path = ListOfBlanks[0][0]
                selected_blank_filename = ListOfBlanks[0][1]
                #logging.info(f"User forced use of blank path: {selected_blank_path}, filename: {selected_blank_filename}")
            else:
                selected_blank_path, selected_blank_filename   = findProperBlankScan(scan_path, scan_filename, ListOfBlanks)
                 #logging.info(f"Automatically selected blank path: {selected_blank_path}, filename: {selected_blank_filename}")
           
            logging.info(f"Stepscan data processing: path {scan_path}, filename {scan_filename}, blank path {selected_blank_path}, blank filename {selected_blank_filename}")
            result = processStepscan(scan_path, scan_filename,
                                        blankPath=selected_blank_path,
                                        blankFilename=selected_blank_filename,
                                        recalculateAllData=recalculateAllData,          # recalculateAllData will be True for reprocessing
                                        provenance_extra=provenance_for(CLIENT_DAEMON))
            results.append(result)
        except Exception as e:
            logging.error(f"Error processing scan {scan_filename}: {e}", exc_info=True)
            result = None
        if outcomes is not None:
            outcomes[(scan_path, scan_filename)] = result
    return results



#process SAXS/WAXS data, finding the appropriate blank for each.
def processADscans(ListOfScans, ListOfBlanks, recalculateAllData=False, forceFirstBlank=False,
                   outcomes=None):
    """
    Processes a list of SAXS/WAXS data, finding the appropriate blank for each.
    The correct blank is in the same path and has the largest number XYZ
    that is smaller than the sample's number.
    """
    results=[]
    logging.info("Processing of SAXS/WAXS with blanks")
    if forceFirstBlank and not ListOfBlanks:
        logging.error("forceFirstBlank=True but ListOfBlanks is empty; cannot process any scans.")
        return results
    for scan_path, scan_filename in ListOfScans:
        _check_stop()       # between files only; never mid-write (D10)
        result = None
        try:
            if forceFirstBlank:
                # Use the first blank in the list
                selected_blank_path = ListOfBlanks[0][0]
                selected_blank_filename = ListOfBlanks[0][1]
                #logging.info(f"User forced use of blank path: {selected_blank_path}, filename: {selected_blank_filename}")
            else:
                selected_blank_path, selected_blank_filename   = findProperBlankScan(scan_path, scan_filename, ListOfBlanks)
                #logging.info(f"Automatically selected blank path: {selected_blank_path}, filename: {selected_blank_filename}")

            logging.info(f"2D data processing: path {scan_path}, filename {scan_filename}, blank path {selected_blank_path}, blank filename {selected_blank_filename}")
            result = process2Ddata(scan_path, scan_filename,
                                        blankPath=selected_blank_path,
                                        blankFilename=selected_blank_filename,
                                        recalculateAllData=recalculateAllData,          # recalculateAllData will be True for reprocessing
                                        provenance_extra=provenance_for(CLIENT_DAEMON))
            results.append(result)
        except Exception as e:
            logging.error(f"Error processing AD scan {scan_filename}: {e}", exc_info=True)
            result = None
        if outcomes is not None:
            outcomes[(scan_path, scan_filename)] = result
    return results


def extract_number_from_filename(filename):
    """Extract the trailing scan number from a data filename.

    Handles all extensions used at the beamline: .h5 (USAXS flyscans),
    .hdf / .hdf5 (SAXS/WAXS area detector), .nxs.  Returns 0 if no number
    is found so sorted() still works on unexpected names.
    """
    match = re.search(r'_(\d+)\.(?:h5|hdf5?|nxs)$', filename, re.IGNORECASE)
    return int(match.group(1)) if match else 0



class _PlanState:
    """Daemon bookkeeping for one Bluesky plan (Flyscan, uascan, SAXS, WAXS).

    *outcome* maps (path, filename) to _JOB_DONE or the number of failed
    reduction attempts (see _record_job), so a scan that failed is retried on
    the next cycles (D2) and every scan in the look-back window is reduced,
    not only the plotted ones (D1).
    """

    def __init__(self, label):
        self.label = label
        self.last_list = None
        self.outcome = {}
        self.seeded = False


def _reduction_complete(key, result, blanks):
    """True when a reduction result needs no retry.

    A failed scan (None) is retried.  A sample reduced without a blank is
    retried only when the blank query itself came back empty (Tiled
    unreachable); with blanks available but none suitable, it is final.
    """
    if result is None:
        return False
    if 'blank' in key[1].lower() or blanks:
        return True
    calibrated = (result.get("CalibratedData") or {}).get("Intensity")
    return calibrated is not None


def _runPlanCycle(state, plan, processor, plot, *, calibrate=None, analyzed=None,
                  merge_technique=None, merged=None, analyzed_merged=None):
    """One daemon cycle for one plan: reduce, plot, pynika, pyirena, merge.

    Reduces the newest NumberOfImagesInGraphs scans (cached ones are cheap
    reads, needed for the plots) plus every older scan in the window of
    NumberOfScansToCheck that is not settled yet.  The plot, pyirena and
    merge steps each have their own try, so a plot failure no longer skips
    analysis and merging (D7).
    """
    label = state.label
    ListOfScans = [tuple(x) for x in FindLastScanData(plan, NumberOfScansToCheck, NumberOfDaysToLookBack)]
    if not ListOfScans:
        logging.info(f'No new {label} data found')
        return
    newest = ListOfScans[:NumberOfImagesInGraphs]

    if not state.seeded:
        # Start-up: older scans that already hold a reduced entry were handled
        # by the previous daemon run; do not redo them or their analysis.
        # Those without one (e.g. measured while the daemon was down) are reduced.
        for key in ListOfScans[NumberOfImagesInGraphs:]:
            if _has_nxcansas_entry(os.path.join(*key)):
                _remember_file(state.outcome, key, maxlen=_MAX_TRACKED_SCANS)
        if calibrate is not None:
            _seed_calibrant(ListOfScans, calibrate[0], calibrate[1])
        state.seeded = True

    pending = [key for key in ListOfScans if not _job_settled(state.outcome, key)]
    if ListOfScans == state.last_list and not pending:
        logging.info(f'No new {label} data found')
        return
    state.last_list = ListOfScans
    work = newest + [key for key in pending if key not in newest]

    listOfBlanks = FindLastBlankScan(plan, path=None, NumScans=NumberOfImagesInGraphs,
                                     lastNdays=NumberOfDaysToLookBackBlanks)
    logging.info(f'Got list : {work}')
    logging.info(f'Got blank list : {listOfBlanks}')
    if calibrate is not None:
        _checkAndRunPynikaCalibration(ListOfScans, calibrate[0], calibrate[1])

    outcomes = {}
    processor(work, listOfBlanks, outcomes=outcomes)
    for key in work:
        _record_job(state.outcome, key, _reduction_complete(key, outcomes.get(key), listOfBlanks),
                    f"{label} reduction of {key[1]}", maxlen=_MAX_TRACKED_SCANS)

    _check_stop()
    results = [outcomes[key] for key in newest if outcomes.get(key) is not None]
    try:
        plot(results)
    except Exception as e:
        logging.error(f"{label} plot failed: {e}", exc_info=True)

    reduced = [key for key in work if outcomes.get(key) is not None]
    if analyzed is not None:
        try:
            _checkAndRunPyirenaAnalysis(reduced, analyzed)
        except Exception as e:
            logging.error(f"{label} pyirena analysis failed: {e}", exc_info=True)
    if merge_technique is not None:
        try:
            _checkAndRunMerge(reduced, merge_technique, merged, analyzed_merged)
        except Exception as e:
            logging.error(f"{label} merge failed: {e}", exc_info=True)


def main():
    """Entry point for the Matilda service (polling loop, 5 s sleep between cycles).

    Invoked by the ``matilda`` console script installed by pyproject.toml,
    or directly via ``python -m matilda.matilda``.
    """
    _setup_logging()
    # Config problems found at import (before logging was set up) go to the log now (D8).
    for problem in CONFIG_PROBLEMS:
        logging.warning(problem)
    # systemctl stop/restart sends SIGTERM: finish the current file, then exit (D10).
    try:
        signal.signal(signal.SIGTERM, _request_stop)
    except (ValueError, AttributeError):    # not the main thread / no SIGTERM
        pass
    # Give the user a complete file to edit (no-op when it exists or the home
    # folder is read-only).  The values in force were read at import.
    ensure_config_file()
    logging.info(f"Matilda site config: {config_path()} "
                 f"(image path {imagePath}, Tiled catalog {SITE_CONFIG['tiled_catalog']})")
    try:
        flyState = _PlanState("Flyscan")
        stepState = _PlanState("Step scan")
        saxsState = _PlanState("SAXS")
        waxsState = _PlanState("WAXS")
        # Track AgBehenateLaB6 calibrant files already processed by pynika this
        # session.  Ordered dicts used as bounded FIFO sets (see _remember_file).
        # Separate trackers for SAXS and WAXS because files share the same
        # name across detectors but live in different folders.
        calibratedSAXSFiles = dict()
        calibratedWAXSFiles = dict()
        # Track files already submitted to pyirena analysis this session.
        # Separate trackers per technique because each folder has its own config.
        analyzedFlyscanFiles = dict()
        analyzedStepFiles = dict()
        analyzedSAXSFiles = dict()
        analyzedWAXSFiles = dict()
        # Track USAXS+SAXS pairs already merged and merged files already
        # analyzed this session.  Bounded like the trackers above.
        mergedUSAXSSAXSFiles = dict()
        analyzedMergedFiles = dict()
        # Track the uid list of the last-plotted tune scans per plan type so we
        # only re-download and re-plot when a new tune scan appears; a failed
        # attempt is retried up to _MAX_TOOL_ATTEMPTS times.
        listOfTunesOld = {pn: [] for pn in TUNE_PLAN_NAMES}
        tuneFailures = {pn: ([], 0) for pn in TUNE_PLAN_NAMES}
        while True:
            logging.info("New round of processing started at : %s", datetime.datetime.now())

            # Each technique block is isolated: an exception in one (plotting,
            # an unexpected file) is logged and the loop goes on, instead of
            # ending the daemon and relying on systemd to restart it.  Per-scan
            # outcomes are tracked in each _PlanState: a scan that failed is
            # retried (at most _MAX_TOOL_ATTEMPTS times), one that succeeded is
            # not reduced again unless it is among the plotted ones.
            for state, plan, processor, plot, extra in (
                (flyState, "Flyscan", processFlyscans,
                 lambda r: plotUSAXSResults(r, imagePath, isFlyscan=True),
                 dict(analyzed=analyzedFlyscanFiles, merge_technique="USAXS")),
                (stepState, "uascan", processStepscans,
                 lambda r: plotUSAXSResults(r, imagePath, isFlyscan=False),
                 dict(analyzed=analyzedStepFiles, merge_technique="USAXS")),
                (saxsState, "SAXS", processADscans,
                 lambda r: plotSWAXSResults(r, imagePath, isSAXS=True),
                 dict(calibrate=("SAXS", calibratedSAXSFiles), analyzed=analyzedSAXSFiles,
                      merge_technique="SAXS")),
                (waxsState, "WAXS", processADscans,
                 lambda r: plotSWAXSResults(r, imagePath, isSAXS=False),
                 dict(calibrate=("WAXS", calibratedWAXSFiles), analyzed=analyzedWAXSFiles)),
            ):
                _check_stop()
                logging.info(f"Processing the {state.label}s")
                try:
                    _runPlanCycle(state, plan, processor, plot,
                                  merged=mergedUSAXSSAXSFiles,
                                  analyzed_merged=analyzedMergedFiles, **extra)
                except Exception as e:
                    logging.error(f"{state.label} block failed: {e}", exc_info=True)

            # Process live tuning scans (tune_ar, tune_mr, tune_a2rp).
            # These have no HDF5 file; data comes from Tiled only.  Safe against
            # a missing/offline server: FindLastTuneScans returns [] and we skip.
            logging.info("Processing the Tune scans")
            for pn in TUNE_PLAN_NAMES:
                _check_stop()
                uidList = []
                try:
                    tuneMeta = FindLastTuneScans(pn, NumberOfTunesToShow, NumberOfDaysToLookBackTunes)
                    uidList = [m["uid"] for m in tuneMeta]
                    failed_list, attempts = tuneFailures[pn]
                    gave_up = uidList == failed_list and attempts >= _MAX_TOOL_ATTEMPTS
                    if uidList == listOfTunesOld[pn] or len(uidList) == 0 or gave_up:
                        logging.info(f'No new {pn} tune data found')
                        continue
                    results = getTuneResults(pn, NumberOfTunesToShow, NumberOfDaysToLookBackTunes)
                    plotTuneResults(results, imagePath, pn)
                    # Remembered only after a successful plot, so a failure is
                    # retried on the next cycle (D2).
                    listOfTunesOld[pn] = uidList
                    tuneFailures[pn] = ([], 0)
                except Exception as e:
                    failed_list, attempts = tuneFailures[pn]
                    attempts = attempts + 1 if uidList == failed_list else 1
                    tuneFailures[pn] = (uidList, attempts)
                    logging.error(f"Tune block ({pn}) failed (attempt {attempts}): {e}", exc_info=True)

            logging.info('Sleeping for 5 seconds')
            _STOP.wait(5)                   #delay between tries to prevent overload
            _check_stop()
    except KeyboardInterrupt:
            logging.info('Stop requested (signal or keyboard interrupt); exiting.')


if __name__ == "__main__":
    main()

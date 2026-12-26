"""What a scan file says about itself, read cheaply (h5py, no reduction).

Used to judge blanks (``blanks.py``), compare reductions (``compare.py``) and
describe files to the MCP server. Works on all three layouts in use: legacy
fly scans (``/entry/metadata``), Bluesky step scans (``/entry/start_time``,
``/entry/instrument/bluesky/metadata``) and area-detector frames
(``/entry/Metadata``). Every field is None when the file does not carry it;
reading never raises on a malformed file.

Core module: h5py and the standard library only.
"""

from __future__ import annotations

import datetime
import os
from dataclasses import asdict, dataclass, field
from typing import Any

import h5py
import numpy as np

from .fx4support import detect_counting_chain
from .hdf5code import (
    REDUCTION_VERSION,
    _read_SASprocess,
    cached_reduction_version,
    find_matching_groups,
)
from .supportFunctions import _parse_filename_info
from .technique_detector import detect_technique

_NXCANSAS_ATTRS = {"canSAS_class": "SASentry", "NX_class": "NXsubentry"}
_NXCANSAS_ITEMS = {"definition": "NXcanSAS"}

# Where each layout keeps the start time and the sample-to-detector distance.
_TIME_PATHS = ("entry/start_time", "entry/metadata/timeStamp", "entry/Metadata/StartTime")
_SDD_PATHS = ("entry/Metadata/SDD",)            # area detectors only; USAXS diode distance is moot
_TIME_FORMATS = ("%a %b %d %H:%M:%S %Y",)       # old WAXS frames: 'Tue Oct 18 14:16:18 2022'
# Scaler-era WAXS frames carry this start time in EVERY file (an IOC value that
# was never updated); the area detector's own frame time is used instead (M5).
_STALE_TIMES = frozenset({"Tue Oct 18 14:16:18 2022"})
_FRAME_TIME_PATH = "entry/Metadata/NDArrayTimeStamp"     # EPICS epoch seconds
_EPICS_EPOCH_OFFSET_S = 631152000                        # 1990-01-01 minus 1970-01-01, UTC


@dataclass(frozen=True)
class ScanInfo:
    """Facts about one scan file.

    Attributes:
        path, filename: Where it is.
        technique: Flyscan / StepScan / SAXS / WAXS / Unknown.
        scan_number: The number in ``name_0123.ext``, or None.
        sample_name: ``/entry/sample/name``.
        is_blank: The name contains "blank" (Matilda's blank convention).
        time: Start time, ISO format, or None.
        timestamp: Start time as POSIX seconds (local time), or None.
        energy_keV: Monochromator energy.
        counting_chain: ``FX4`` or ``scaler``.
        detector_distance_mm: SAXS/WAXS sample-to-detector distance.
        thickness_mm: Thickness recorded in the raw file.
        reduced: The file holds a Matilda NXcanSAS entry.
        reduction_version: ``matilda_reduction_version`` of that entry.
        reduction_stale: Entry older than the current ``REDUCTION_VERSION``.
        provenance: The entry's ``sasprocess/sasnote`` (who, why, blank used, ...).
    """

    path: str
    filename: str
    technique: str
    scan_number: int | None = None
    sample_name: str | None = None
    is_blank: bool = False
    time: str | None = None
    timestamp: float | None = None
    energy_keV: float | None = None
    counting_chain: str | None = None
    detector_distance_mm: float | None = None
    thickness_mm: float | None = None
    reduced: bool = False
    reduction_version: int | None = None
    reduction_stale: bool | None = None
    provenance: dict[str, Any] = field(default_factory=dict)

    @property
    def full_path(self) -> str:
        return os.path.join(self.path, self.filename)

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


def read_scan_info(path: str, filename: str) -> ScanInfo:
    """Read :class:`ScanInfo` for one file (read-only)."""
    technique = detect_technique(path, filename)
    _, number, _ = _parse_filename_info(filename)
    base = dict(path=path, filename=filename, technique=technique, scan_number=number,
                is_blank="blank" in filename.lower())
    try:
        with h5py.File(os.path.join(path, filename), "r") as f:
            when = _start_time(f)
            entry = reduced_entry(f)
            version = cached_reduction_version(f[entry]) if entry else None
            return ScanInfo(
                **base,
                sample_name=_text(f, "entry/sample/name"),
                time=when.isoformat(timespec="seconds") if when else None,
                timestamp=when.timestamp() if when else None,
                energy_keV=_number(f, "entry/instrument/monochromator/energy"),
                counting_chain=_safe_chain(f),
                detector_distance_mm=(next((_number(f, p) for p in _SDD_PATHS if p in f), None)
                                      if technique in ("SAXS", "WAXS") else None),
                thickness_mm=_number(f, "entry/sample/thickness"),
                reduced=entry is not None,
                reduction_version=version,
                reduction_stale=(version != REDUCTION_VERSION) if entry else None,
                provenance=_read_SASprocess(f, entry) if entry else {},
            )
    except (OSError, KeyError, ValueError, TypeError, AttributeError):
        # TypeError/AttributeError: a group where a dataset is expected; one
        # odd file must not fail a whole folder listing (M8).
        return ScanInfo(**base)


def reduced_entry(h5file: h5py.File, smeared: bool = False) -> str | None:
    """Path of Matilda's NXcanSAS entry: the desmeared one, or ``_SMR`` when ``smeared``.

    SAXS/WAXS files have only the one (non-``_SMR``) entry.
    """
    entries = find_matching_groups(h5file, _NXCANSAS_ATTRS, _NXCANSAS_ITEMS)
    wanted = [e for e in entries if e.endswith("_SMR") == smeared]
    return wanted[0] if wanted else None


def read_reduced_curve(path: str, filename: str, smeared: bool = False) -> dict | None:
    """``{"Q", "I", "Idev", "entry"}`` (numpy arrays, Å⁻¹ and cm⁻¹) of the reduced entry, or None."""
    with h5py.File(os.path.join(path, filename), "r") as f:
        entry = reduced_entry(f, smeared)
        if entry is None or f"{entry}/sasdata/I" not in f:
            return None
        data = f[f"{entry}/sasdata"]
        curve = {"entry": entry,
                 "Q": np.asarray(data["Q"][()], dtype=float).ravel(),
                 "I": np.asarray(data["I"][()], dtype=float).ravel()}
        curve["Idev"] = (np.asarray(data["Idev"][()], dtype=float).ravel() if "Idev" in data
                         else np.full_like(curve["I"], np.nan))
        return curve


def _start_time(f: h5py.File) -> datetime.datetime | None:
    """Start time from the first layout that has one; the frame time for stale WAXS files."""
    text = next((_text(f, p) for p in _TIME_PATHS if p in f), None)
    if text is not None and text.strip() not in _STALE_TIMES:
        return _parse_time(text)
    frame = _number(f, _FRAME_TIME_PATH)
    if frame is not None and frame > 0:
        return datetime.datetime.fromtimestamp(frame + _EPICS_EPOCH_OFFSET_S)
    return None


def _text(f: h5py.File, path: str) -> str | None:
    if path not in f or not isinstance(f[path], h5py.Dataset):
        return None
    value = f[path][()]
    if isinstance(value, np.ndarray):
        if value.size == 0:
            return None
        value = value.ravel()[0]
    if isinstance(value, bytes):
        value = value.decode("utf-8", errors="replace")
    text = str(value).strip()
    return text or None


def _number(f: h5py.File, path: str) -> float | None:
    if path not in f or not isinstance(f[path], h5py.Dataset):
        return None
    try:
        value = float(np.ravel(f[path][()])[0])
    except (TypeError, ValueError, IndexError):
        return None
    return value if np.isfinite(value) else None


def _parse_time(text: str | None) -> datetime.datetime | None:
    if not text:
        return None
    try:
        return datetime.datetime.fromisoformat(text)
    except ValueError:
        pass
    for fmt in _TIME_FORMATS:
        try:
            return datetime.datetime.strptime(text, fmt)
        except ValueError:
            continue
    return None


def _safe_chain(f: h5py.File) -> str | None:
    try:
        return detect_counting_chain(f)
    except Exception:  # noqa: BLE001 - an odd file must not stop the description
        return None

"""Re-reduce scan files for a user without touching the originals (copy mode).

Used by the MCP server's ``matilda_reduce`` (plans/mcp_server.md §3). For each
sample the scan file, and its blank once per output folder, are copied into
a sibling folder and the unchanged converter runs on the copies:

    <user folder>/usaxs/S12_0042.h5                 untouched
    <user folder>/usaxs_rereduced/S12_0042.h5       raw copy + new NXcanSAS entry
    <user folder>/usaxs_rereduced/<tag>/S12_0042.h5 an alternative, kept apart

With ``output_root`` the copies go to ``<output_root>/<folder>_rereduced/...``
instead. File names are kept, so scan-number parsing and pyirena's
``match_merge_files`` work on the copies; repeating a re-reduction overwrites
its own previous copy. In-place reduction (the GUI's behaviour) is a separate
explicit option the caller must allow.

The technique and the automatic blank choice are taken from the *original*
files: older files are recognised by their folder name, which a ``tag``
subfolder does not have.

Every result records who and why (``reduction_client`` = ``matilda-mcp``,
``agent_reduced`` = 1, ``reduction_note``) plus ``source_file`` and what the
original's reduction used (``previous_blank_file``,
``previous_reduction_date``).

Core module: no Qt, no MCP.
"""

from __future__ import annotations

import os
import shutil
import time
from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from .blanks import DEFAULT_ENERGY_TOLERANCE_KEV, check_blank
from .dose import dose_summary
from .reduce import CLIENT_MCP, capture_warnings, check_parameters, reduce_file, resolve_blank
from .scan_info import read_scan_info

REREDUCED_SUFFIX = "_rereduced"
BUSY_SECONDS = 10.0          # a file modified this recently may still be being written
MAX_WARNINGS = 20


@dataclass
class FileResult:
    """Outcome for one sample; ``to_dict`` gives the JSON returned to the agent."""

    source: str
    output: str | None = None
    technique: str | None = None
    status: str = "failed"                 # calibrated | uncalibrated | failed
    blank: dict[str, Any] | None = None
    provenance: dict[str, Any] = field(default_factory=dict)
    dose: dict[str, Any] | None = None     # matilda.dose.dose_summary of the provenance
    q_range: list[float] | None = None
    n_points: int | None = None
    warnings: list[str] = field(default_factory=list)
    error: dict[str, str] | None = None

    def to_dict(self) -> dict[str, Any]:
        return {k: v for k, v in self.__dict__.items()}


def output_folder(source_folder: str, tag: str | None = None,
                  output_root: str | None = None) -> str:
    """Where the copies of files from ``source_folder`` go."""
    name = os.path.basename(os.path.normpath(source_folder)) + REREDUCED_SUFFIX
    parent = output_root or os.path.dirname(os.path.normpath(source_folder))
    folder = os.path.join(parent, name)
    return os.path.join(folder, tag) if tag else folder


def rereduce_file(source: str, note: str, *, blank: str | None = None,
                  params: Mapping[str, Any] | None = None, tag: str | None = None,
                  output_root: str | None = None, in_place: bool = False,
                  mcp_client: str | None = None, check_busy: bool = True,
                  energy_tolerance_keV: float = DEFAULT_ENERGY_TOLERANCE_KEV) -> FileResult:
    """Re-reduce one file; failures are returned in the result, never raised.

    Args:
        source: The original scan file (absolute path).
        note: Why (stored as ``reduction_note``); must not be empty.
        blank: Blank file to use; None = the daemon's rule over the source folder.
        params: Reduction parameters (``matilda.reduce.REDUCTION_PARAMETERS``),
            checked strictly for the file's technique.
        tag: Subfolder name for an alternative re-reduction.
        output_root: Base folder for the copies instead of the source's parent.
        in_place: Reduce the original itself (the caller must have allowed it).
        mcp_client: Client name/version from the MCP handshake, recorded.
        check_busy: Refuse files modified in the last ``BUSY_SECONDS``.
        energy_tolerance_keV: Energy difference that makes a blank warning.

    An explicit blank is checked like a candidate (``blanks.check_blank``):
    a hard incompatibility refuses the run, warnings go into the result.
    """
    result = FileResult(source=source)
    try:
        if not note or not note.strip():
            raise _Fail("NOTE_REQUIRED", "A reason (note) is required for every re-reduction.",
                        "Say why, e.g. 'user asked for desmearing method lake'.")
        folder, name = os.path.split(source)
        if check_busy and time.time() - os.path.getmtime(source) < BUSY_SECONDS:
            raise _Fail("FILE_BUSY", f"{name} was modified seconds ago and may still be "
                        "being written.", "Wait a minute and try again.")
        original = read_scan_info(folder, name)
        result.technique = original.technique
        if original.technique not in ("Flyscan", "StepScan", "SAXS", "WAXS"):
            raise _Fail("UNKNOWN_TECHNIQUE", f"Cannot tell what kind of scan {name} is.",
                        "Only USAXS fly/step scans and SAXS/WAXS frames can be reduced.")
        clean = check_parameters(original.technique, dict(params or {}))
        blank_path, auto, blank_warnings = _choose_blank(original, blank, energy_tolerance_keV)
        result.blank = {"path": blank_path, "auto_selected": auto}

        if in_place:
            target_folder, target_blank = folder, blank_path
        else:
            target_folder = output_folder(folder, tag, output_root)
            os.makedirs(target_folder, exist_ok=True)
            shutil.copy2(source, os.path.join(target_folder, name))
            target_blank = _copy_blank(blank_path, target_folder) if blank_path else None
        result.output = os.path.join(target_folder, name)

        extra = {"source_file": source, "mcp_client": mcp_client,
                 "previous_blank_file": original.provenance.get("blank_file"),
                 "previous_reduction_date": original.provenance.get("date")}
        result.warnings = list(blank_warnings)
        with capture_warnings() as lines:
            try:
                sample = reduce_file(
                    target_folder, name, technique=original.technique,
                    blank=(os.path.dirname(target_blank), os.path.basename(target_blank))
                    if target_blank else (None, None),
                    params=clean, client=CLIENT_MCP, note=note.strip(), extra_provenance=extra)
            finally:                              # keep the converter's warnings on failure too
                result.warnings = (blank_warnings + lines)[:MAX_WARNINGS]
        _summarise(result, sample)
    except _Fail as exc:
        result.error = {"error": exc.message, "code": exc.code, "suggestion": exc.suggestion}
    except ValueError as exc:
        result.error = {"error": str(exc), "code": "BAD_ARGUMENT",
                        "suggestion": "Check the parameters with matilda_describe_parameters."}
    except Exception as exc:  # noqa: BLE001 - one failed file must not stop a batch
        result.error = {"error": f"{type(exc).__name__}: {exc}", "code": "REDUCTION_FAILED",
                        "suggestion": "See warnings; try another blank or check the file."}
    return result


class _Fail(Exception):
    def __init__(self, code: str, message: str, suggestion: str = ""):
        super().__init__(message)
        self.code, self.message, self.suggestion = code, message, suggestion


def _choose_blank(original, blank: str | None,
                  energy_tolerance_keV: float) -> tuple[str | None, bool, list[str]]:
    """(blank path or None, chosen automatically?, warnings about it)."""
    if blank:
        info = read_scan_info(*os.path.split(blank))
        problems, warnings = check_blank(original, info, energy_tolerance_keV)
        if problems:
            raise _Fail("BLANK_INCOMPATIBLE", f"{info.filename}: " + "; ".join(problems),
                        "Pick a compatible blank with matilda_find_blanks.")
        return blank, False, [f"blank: {w}" for w in warnings]
    folder = original.path
    candidates = [(folder, n) for n in sorted(os.listdir(folder))]
    bp, bf, auto = resolve_blank(original.technique, folder, original.filename,
                                 candidates=candidates)
    return (os.path.join(bp, bf), auto, []) if bf else (None, False, [])


def _copy_blank(blank_path: str, target_folder: str) -> str:
    """Copy the blank into the output folder unless an identical copy is there."""
    target = os.path.join(target_folder, os.path.basename(blank_path))
    if os.path.abspath(target) != os.path.abspath(blank_path):
        if not (os.path.exists(target)
                and os.path.getmtime(target) >= os.path.getmtime(blank_path)):
            shutil.copy2(blank_path, target)
    return target


def _summarise(result: FileResult, sample: dict) -> None:
    calibrated = (sample.get("CalibratedData") or {}).get("Intensity") is not None
    result.status = "calibrated" if calibrated else "uncalibrated"
    result.provenance = {k: _json_value(v) for k, v in (sample.get("provenance") or {}).items()
                         if v is not None}
    result.dose = dose_summary(result.provenance)
    if calibrated:
        q = np.asarray(sample["CalibratedData"]["Q"], dtype=float)
        q = q[np.isfinite(q) & (q > 0)]
        if q.size:
            result.q_range = [float(q.min()), float(q.max())]
            result.n_points = int(q.size)


def _json_value(value: Any) -> Any:
    if isinstance(value, np.generic):
        return value.item()
    return value

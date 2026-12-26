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

import h5py
import numpy as np

from .blanks import DEFAULT_ENERGY_TOLERANCE_KEV, check_blank
from .reduce import CLIENT_MCP, capture_warnings, check_parameters, reduce_file, resolve_blank
from .scan_info import read_scan_info

REREDUCED_SUFFIX = "_rereduced"
# Root attribute of every copy: absolute path of the original it was copied
# from.  A copy is reused (or overwritten) only for the same original (M1).
COPY_SOURCE_ATTR = "matilda_copy_source"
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
    q_range: list[float] | None = None
    n_points: int | None = None
    warnings: list[str] = field(default_factory=list)
    error: dict[str, str] | None = None

    def to_dict(self) -> dict[str, Any]:
        return {k: v for k, v in self.__dict__.items()}


def output_folder(source_folder: str, tag: str | None = None,
                  output_root: str | None = None) -> str:
    """Where the copies of files from ``source_folder`` go.

    Raises:
        ValueError: ``tag`` is not a plain folder name (M8: validated here
            too, not only in the MCP tool, so no caller can escape the
            ``_rereduced`` folder).
    """
    if tag is not None and (not tag or tag in (".", "..") or os.sep in tag
                            or (os.altsep and os.altsep in tag) or "/" in tag):
        raise ValueError(f"tag {tag!r} must be a plain folder name")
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
            _copy_checked(source, target_folder, reuse=False)
            target_blank = _copy_checked(blank_path, target_folder) if blank_path else None
        result.output = os.path.join(target_folder, name)

        extra = {"source_file": source, "mcp_client": mcp_client,
                 "blank_source_file": os.path.abspath(blank_path) if blank_path else None,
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
        # Only validation before the converter runs is a bad argument; a
        # ValueError from inside a converter is a reduction failure (M8).
        if result.output is None:
            result.error = {"error": str(exc), "code": "BAD_ARGUMENT",
                            "suggestion": "Check the parameters with matilda_describe_parameters."}
        else:
            result.error = {"error": f"ValueError: {exc}", "code": "REDUCTION_FAILED",
                            "suggestion": "See warnings; try another blank or check the file."}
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
    if not bf:
        return None, False, []
    # The automatic pick is checked like an explicit one (M6), but only
    # warns: it is the same blank the daemon would use.
    path = os.path.join(bp, bf)
    try:
        problems, warnings = check_blank(original, read_scan_info(bp, bf), energy_tolerance_keV)
    except Exception as exc:  # noqa: BLE001 - a check must not block the daemon's own choice
        problems, warnings = [], [f"could not be checked ({exc})"]
    return path, auto, [f"blank: {w}" for w in problems + warnings]


def _copy_source(path: str) -> str | None:
    """The original a copy was made from (COPY_SOURCE_ATTR), or None."""
    try:
        with h5py.File(path, "r") as f:
            value = f.attrs.get(COPY_SOURCE_ATTR)
    except OSError:
        return None
    if isinstance(value, bytes):
        value = value.decode("utf-8", errors="replace")
    return None if value is None else str(value)


def _copy_checked(original: str, target_folder: str, reuse: bool = True) -> str:
    """Copy *original* into *target_folder* and record where the copy came from.

    A file of that name already there is replaced (or, with *reuse*, kept)
    only when it was copied from the same original.  A copy of a DIFFERENT
    original with the same name (scan numbers repeat between folders, and
    with an output root two folders can share one output folder) is never
    used or overwritten: that raises _Fail("NAME_CLASH") asking for a tag
    (M1).  A copy without the attribute (Matilda <= 0.4.0) is replaced.
    """
    original = os.path.abspath(original)
    target = os.path.join(target_folder, os.path.basename(original))
    if os.path.abspath(target) == original:
        return target
    if os.path.exists(target):
        source = _copy_source(target)
        if source is not None and os.path.abspath(source) != original:
            raise _Fail("NAME_CLASH",
                        f"{target} is a copy of {source}, not of {original}.",
                        "Use a tag (a separate subfolder) for this re-reduction.")
        if reuse and source is not None:
            return target
    shutil.copy2(original, target)
    with h5py.File(target, "a") as f:
        f.attrs[COPY_SOURCE_ATTR] = original
    return target


def _summarise(result: FileResult, sample: dict) -> None:
    calibrated = (sample.get("CalibratedData") or {}).get("Intensity") is not None
    result.status = "calibrated" if calibrated else "uncalibrated"
    result.provenance = {k: _json_value(v) for k, v in (sample.get("provenance") or {}).items()
                         if v is not None}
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

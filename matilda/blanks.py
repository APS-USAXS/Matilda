"""Candidate blanks for a sample: facts and hard incompatibilities only.

Which blank is *right* (before or after the sample, how far in time, same
cell...) is a deliberately deferred discussion (plans/mcp_server.md §14).
Until it is settled this module ranks nothing beyond the daemon's existing
rule; it reports what an agent or a person needs to choose:

* **problems** — the reduction would be invalid or fail: a different
  technique (the converters read the blank with the sample's own importer,
  so even USAXS fly and step scans do not mix), or a different counting
  chain (FX4 picoamps vs scaler counts; the converters refuse to mix them).
* **warnings** — probably wrong: a different X-ray energy (beyond the site's
  ``energy_tolerance_keV``), or for SAXS/WAXS a different detector distance.
* **facts** — scan number, start time, minutes from the sample (negative =
  measured before it), whether the daemon's rule would pick it, whether the
  sample's current reduction used it.

Candidates are files whose name contains "blank" (Matilda's convention) in
the sample's folder or the folders given. An explicit blank path may still be
any compatible scan, named or not (``check_blank``).

Core module: h5py via ``scan_info``, no Qt.
"""

from __future__ import annotations

import os
from collections.abc import Iterable
from dataclasses import dataclass, field
from typing import Any

from .reduce import resolve_blank
from .scan_info import ScanInfo, read_scan_info

DEFAULT_ENERGY_TOLERANCE_KEV = 0.005   # = site config energy_tolerance_keV default
DEFAULT_SDD_TOLERANCE_MM = 1.0

_USAXS_EXTENSIONS = (".h5", ".nxs")
_AREA_DETECTOR_EXTENSIONS = (".hdf", ".hdf5")


@dataclass(frozen=True)
class BlankCandidate:
    """One possible blank and how it relates to the sample."""

    info: ScanInfo
    minutes_from_sample: float | None
    daemon_choice: bool = False
    used_now: bool = False
    problems: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    @property
    def compatible(self) -> bool:
        return not self.problems

    def to_dict(self) -> dict[str, Any]:
        i = self.info
        return {
            "path": i.full_path, "filename": i.filename, "technique": i.technique,
            "scan_number": i.scan_number, "time": i.time,
            "minutes_from_sample": self.minutes_from_sample,
            "energy_keV": i.energy_keV, "counting_chain": i.counting_chain,
            "detector_distance_mm": i.detector_distance_mm,
            "daemon_choice": self.daemon_choice, "used_now": self.used_now,
            "compatible": self.compatible, "problems": list(self.problems),
            "warnings": list(self.warnings),
        }


def compatible_techniques(technique: str) -> set[str]:
    """Techniques whose blanks may be used for ``technique``: only its own.

    Fly-scan and step-scan blanks fail in each other's converter (each reads
    the blank with its own importer), so they are not interchangeable.
    """
    return {technique}


def check_blank(sample: ScanInfo, blank: ScanInfo,
                energy_tolerance_keV: float = DEFAULT_ENERGY_TOLERANCE_KEV,
                sdd_tolerance_mm: float = DEFAULT_SDD_TOLERANCE_MM) -> tuple[list[str], list[str]]:
    """(problems, warnings) of using ``blank`` for ``sample``; see the module docstring."""
    problems: list[str] = []
    warnings: list[str] = []
    if os.path.abspath(blank.full_path) == os.path.abspath(sample.full_path):
        problems.append("this is the sample itself")
    if blank.technique not in compatible_techniques(sample.technique):
        problems.append(f"technique {blank.technique} cannot be the blank for {sample.technique}")
    if (sample.counting_chain and blank.counting_chain
            and sample.counting_chain != blank.counting_chain):
        problems.append(f"counting chain {blank.counting_chain} differs from the sample's "
                        f"{sample.counting_chain}; the reduction refuses to mix them")
    if sample.energy_keV is not None and blank.energy_keV is not None:
        difference = abs(blank.energy_keV - sample.energy_keV)
        if difference > energy_tolerance_keV:
            warnings.append(f"X-ray energy {blank.energy_keV:.4f} keV differs from the sample's "
                            f"{sample.energy_keV:.4f} keV by {difference * 1000:.0f} eV")
    if (sample.detector_distance_mm is not None and blank.detector_distance_mm is not None
            and abs(blank.detector_distance_mm - sample.detector_distance_mm) > sdd_tolerance_mm):
        warnings.append(f"detector distance {blank.detector_distance_mm:.1f} mm differs from the "
                        f"sample's {sample.detector_distance_mm:.1f} mm")
    return problems, warnings


def find_blank_candidates(path: str, filename: str,
                          search_folders: Iterable[str] | None = None,
                          energy_tolerance_keV: float = DEFAULT_ENERGY_TOLERANCE_KEV) -> dict:
    """Blanks available for one sample, nearest in time first.

    Args:
        path, filename: The sample.
        search_folders: Folders to search; default the sample's own folder.
        energy_tolerance_keV: Energy difference that triggers a warning.

    Returns:
        ``{"sample": ScanInfo dict, "current_blank": blank_file of its current
        reduction or None, "daemon_choice": filename or None,
        "candidates": [BlankCandidate dicts]}``.
    """
    sample = read_scan_info(path, filename)
    folders = list(search_folders) if search_folders else [path]
    extensions = (_AREA_DETECTOR_EXTENSIONS if sample.technique in ("SAXS", "WAXS")
                  else _USAXS_EXTENSIONS)
    files = []
    for folder in folders:
        try:
            names = sorted(os.listdir(folder))
        except OSError:
            continue
        files += [(folder, n) for n in names
                  if "blank" in n.lower() and n.lower().endswith(extensions)
                  and os.path.abspath(os.path.join(folder, n)) != os.path.abspath(sample.full_path)]
    daemon_folder, daemon_name, auto = resolve_blank(sample.technique, path, filename,
                                                     candidates=files)
    daemon_name = daemon_name if auto else None
    # Compare full paths: scan numbers (and so blank names) repeat between
    # folders (M1).  used_now: the full path when the reduction recorded it
    # (blank_source_file), else the bare name as before.
    daemon_full = (os.path.abspath(os.path.join(daemon_folder, daemon_name))
                   if daemon_name and daemon_folder else None)
    current = sample.provenance.get("blank_file")
    current_full = sample.provenance.get("blank_source_file")
    candidates = []
    for folder, name in files:
        info = read_scan_info(folder, name)
        problems, warnings = check_blank(sample, info, energy_tolerance_keV)
        minutes = (round((info.timestamp - sample.timestamp) / 60.0, 1)
                   if info.timestamp is not None and sample.timestamp is not None else None)
        full = os.path.abspath(os.path.join(folder, name))
        used_now = (full == os.path.abspath(current_full)) if current_full else (name == current)
        candidates.append(BlankCandidate(
            info=info, minutes_from_sample=minutes, daemon_choice=(full == daemon_full),
            used_now=used_now, problems=problems, warnings=warnings))
    candidates.sort(key=lambda c: (abs(c.minutes_from_sample)
                                   if c.minutes_from_sample is not None else float("inf")))
    return {
        "sample": sample.to_dict(),
        "current_blank": current,
        "daemon_choice": daemon_name,
        "candidates": [c.to_dict() for c in candidates],
    }

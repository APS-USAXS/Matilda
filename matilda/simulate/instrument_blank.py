"""The instrument, as a blank measures it: everything the forward model needs.

An :class:`InstrumentBlank` holds the blank curve B(Q) and the calibration
constant K that Matilda's reduction would use with it, so that a sample of
thickness d and transmission T with scattering Ĩ(Q) [cm⁻¹] records

    S(Q) = T · [ B(Q) + K · d · Ĩ(Q) ]        (plans/scattering_simulator.md §2)

Sources (:func:`load_instrument_blank`):

* a raw USAXS blank (fly or step scan, Si 220 or Si 440): the blank R curve,
  peak height and FWHM from the reduction's own blank code
  (``computeBlankFlyscan`` / ``computeBlankStepscan``), K = peak · (UPDsize /
  SDD) · FWHM[rad], slit length ½·(4π/λ)·sin(UPDsize / 2·SDD);
* a raw SAXS or WAXS blank: the raw 1-D integration (``reduceADData``),
  K = I0_blank · (pixel² / SDD²) / I_scaling;
* a reference blank: a JSON extract of one of the above, shipped with Matilda
  (``reference_blanks/``) or found in the folder named by the
  ``reference_blanks_dir`` site setting.

Everything here is read-only: a blank file is never written to, not even the
``entry/blankData`` cache the reduction keeps (a current cache is read if
present, otherwise the blank is reduced in memory).

Core module: numpy + h5py, no Qt, no matplotlib.
"""

from __future__ import annotations

import dataclasses
import datetime
import json
import logging
import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import h5py
import numpy as np

logger = logging.getLogger(__name__)

#: ``hc`` in keV·Å, for energy ↔ wavelength.
HC_KEV_ANGSTROM = 12.398419843320026

#: Techniques as ``technique_detector.detect_technique`` names them.
USAXS_TECHNIQUES = ("Flyscan", "StepScan")
AREA_DETECTOR_TECHNIQUES = ("SAXS", "WAXS")

#: Reference-blank JSON format marker and version (bump on incompatible change).
REFERENCE_FORMAT = "matilda-reference-blank"
REFERENCE_FORMAT_VERSION = 1

#: Folder of the reference blanks shipped with Matilda.
PACKAGED_REFERENCE_DIR = Path(__file__).resolve().parent / "reference_blanks"


@dataclass
class InstrumentBlank:
    """One blank measurement, reduced to what the forward model needs.

    Attributes:
        technique: ``Flyscan``, ``StepScan``, ``SAXS`` or ``WAXS``.
        energy_keV: X-ray energy [keV].
        wavelength: [Å].
        Q: Blank Q grid [1/Å], increasing; USAXS runs through zero.
        intensity: Blank curve B(Q): USAXS R curve [arb.], SAXS/WAXS raw 1-D
            integration (solid-angle corrected counts per pixel).
        error: Uncertainty of B, same units.
        k_per_cm: Calibration constant K: blank units per (cm⁻¹ · cm of sample).
            The reduction's Kfactor is ``k_per_cm · d[cm]`` (USAXS) and
            its preFactor is ``1 / (k_per_cm · d[cm])`` (SAXS/WAXS).
        slit_length: USAXS slit (half-)length dQl [1/Å]; 0 for pinhole data.
        peak_max: USAXS rocking-curve peak height [arb.]; None otherwise.
        fwhm_deg: USAXS rocking-curve FWHM [degrees]; None otherwise.
        exposure_s: Exposure (SAXS/WAXS) or scan time (USAXS) [s], if known.
        chain: Counting chain (``scaler`` or ``FX4``), if known.
        source: File path or reference id the blank came from.
        source_kind: ``file`` or ``reference``.
        date: When the blank was measured (ISO text), if known.
        sample_name: The blank's sample name in its file.
        dose_inputs: ``matilda.dose.RawDoseInputs`` fields of the blank scan
            (flux, beam size, exposure), for the dose of a planned measurement.
        notes: Free text (reference blanks: what setup they represent).
    """

    technique: str = ""
    energy_keV: float = float("nan")
    wavelength: float = float("nan")
    Q: np.ndarray = field(default_factory=lambda: np.zeros(0))
    intensity: np.ndarray = field(default_factory=lambda: np.zeros(0))
    error: np.ndarray = field(default_factory=lambda: np.zeros(0))
    k_per_cm: float = float("nan")
    slit_length: float = 0.0
    peak_max: float | None = None
    fwhm_deg: float | None = None
    exposure_s: float | None = None
    chain: str | None = None
    source: str = ""
    source_kind: str = "file"
    date: str | None = None
    sample_name: str | None = None
    dose_inputs: dict[str, Any] | None = None
    notes: str = ""

    def __post_init__(self) -> None:
        """Keep finite points only, sorted by Q (masked gain changes are NaN)."""
        Q = np.asarray(self.Q, dtype=float).ravel()
        B = np.asarray(self.intensity, dtype=float).ravel()
        E = np.asarray(self.error, dtype=float).ravel()
        if E.size != B.size:
            E = np.full_like(B, np.nan)
        keep = np.isfinite(Q) & np.isfinite(B)
        order = np.argsort(Q[keep], kind="stable")
        self.Q, self.intensity, self.error = Q[keep][order], B[keep][order], E[keep][order]

    @property
    def is_usaxs(self) -> bool:
        """True for a slit-smeared (USAXS) instrument."""
        return self.technique in USAXS_TECHNIQUES

    def describe(self) -> dict[str, Any]:
        """Short JSON-safe description (GUI label, MCP)."""
        q_pos = self.Q[self.Q > 0]
        return {
            "technique": self.technique,
            "energy_keV": _round(self.energy_keV),
            "slit_length": _round(self.slit_length) if self.slit_length > 0 else None,
            "q_range": [_round(q_pos.min()), _round(q_pos.max())] if q_pos.size else None,
            "chain": self.chain,
            "date": self.date,
            "source": self.source,
            "source_kind": self.source_kind,
            "notes": self.notes,
        }

    # -- serialisation --------------------------------------------------------

    def to_dict(self) -> dict[str, Any]:
        """JSON-safe dict (arrays as lists), tagged with the reference format."""
        out: dict[str, Any] = {"format": REFERENCE_FORMAT,
                               "format_version": REFERENCE_FORMAT_VERSION}
        for f in dataclasses.fields(self):
            value = getattr(self, f.name)
            if isinstance(value, np.ndarray):
                value = [None if not np.isfinite(v) else float(v) for v in value]
            elif isinstance(value, (np.floating, np.integer)):
                value = value.item()
            out[f.name] = value
        return out

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> InstrumentBlank:
        """Inverse of :meth:`to_dict`; every field has a default, unknown keys are ignored."""
        names = {f.name for f in dataclasses.fields(cls)}
        kwargs = {k: v for k, v in data.items() if k in names}
        for name in ("Q", "intensity", "error"):
            if name in kwargs:
                kwargs[name] = np.array([np.nan if v is None else v for v in kwargs[name]],
                                        dtype=float)
        return cls(**kwargs)

    def to_json(self, path: str | os.PathLike) -> None:
        """Write the blank as a reference-blank JSON file."""
        Path(path).write_text(json.dumps(self.to_dict(), indent=1), encoding="utf-8")

    @classmethod
    def from_json(cls, path: str | os.PathLike) -> InstrumentBlank:
        """Read a reference-blank JSON file."""
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        if data.get("format") != REFERENCE_FORMAT:
            raise ValueError(f"{path} is not a Matilda reference blank "
                             f"(format = {data.get('format')!r}).")
        if int(data.get("format_version", 0)) > REFERENCE_FORMAT_VERSION:
            raise ValueError(f"{path} has reference-blank format version "
                             f"{data.get('format_version')}; this Matilda reads up to "
                             f"{REFERENCE_FORMAT_VERSION}. Update Matilda.")
        return cls.from_dict(data)


# ---------------------------------------------------------------------------
# Loading
# ---------------------------------------------------------------------------

def load_instrument_blank(source: str) -> InstrumentBlank:
    """Load a blank from a file (raw scan or reference JSON) or a reference id.

    Args:
        source: Path to a raw USAXS/SAXS/WAXS blank or a ``.json`` reference
            blank, or the id of a reference blank (:func:`list_reference_blanks`).

    Raises:
        FileNotFoundError: Neither a file nor a known reference id.
        ValueError: The file is not a usable blank.
    """
    if os.path.isfile(source):
        if source.lower().endswith(".json"):
            blank = InstrumentBlank.from_json(source)
            blank.source, blank.source_kind = os.path.abspath(source), "reference"
            return blank
        return blank_from_scan_file(source)
    refs = _reference_files()
    if source in refs:
        blank = InstrumentBlank.from_json(refs[source])
        blank.source, blank.source_kind = source, "reference"
        return blank
    known = ", ".join(sorted(refs)) or "none installed"
    raise FileNotFoundError(f"'{source}' is neither a file nor a reference blank "
                            f"(reference blanks: {known}).")


def blank_from_scan_file(filepath: str) -> InstrumentBlank:
    """Build an :class:`InstrumentBlank` from a raw blank scan file (read-only)."""
    from ..technique_detector import detect_technique

    path, filename = os.path.split(os.path.abspath(filepath))
    technique = detect_technique(path, filename)
    if technique in USAXS_TECHNIQUES:
        return _usaxs_blank(path, filename, technique)
    if technique in AREA_DETECTOR_TECHNIQUES:
        return _area_detector_blank(path, filename, technique)
    raise ValueError(f"{filename}: not a USAXS, SAXS or WAXS scan (detected: {technique}).")


def _usaxs_blank(path: str, filename: str, technique: str) -> InstrumentBlank:
    from ..supportFunctions import readCachedBlank

    if technique == "Flyscan":
        from ..supportFunctions import computeBlankFlyscan as compute
        from ..supportFunctions import importFlyscan as importer
    else:
        from ..convertUSAXS import computeBlankStepscan as compute
        from ..convertUSAXS import importStepScan as importer

    raw = importer(path, filename)                                   # opens 'r'
    with h5py.File(os.path.join(path, filename), "r") as f:
        cached = readCachedBlank(f)
        dose = _dose_inputs(f, technique)
    bd = cached if cached is not None else compute(path, filename, raw_data=raw)

    md = raw["metadata"]
    for key in ("detector_distance", "UPDsize"):
        if md.get(key) is None:
            raise ValueError(f"{filename}: '{key}' is missing from the scan metadata, so the "
                             "USAXS geometry (slit length, K factor) cannot be computed.")
    sdd, upd = _scalar(md["detector_distance"]), _scalar(md["UPDsize"])
    wavelength = _scalar(bd["wavelength"])
    peak, fwhm = _scalar(bd["Maximum"]), _scalar(bd["FWHM"])
    # Same expressions as calibrateAndSubtractFlyscan (Kfactor / thickness_cm, slitLength).
    k_per_cm = peak * (upd / sdd) * np.radians(fwhm)
    slit_length = 0.5 * ((4 * np.pi) / wavelength) * np.sin(upd / (2 * sdd))
    exposure = None
    if dose:
        exposure = dose.get("scan_time_s") or dose.get("exposure_time_s")
    return InstrumentBlank(
        technique=technique, energy_keV=HC_KEV_ANGSTROM / wavelength, wavelength=wavelength,
        Q=bd["Q"], intensity=bd["Intensity"], error=bd["Error"],
        k_per_cm=float(k_per_cm), slit_length=float(slit_length),
        peak_max=peak, fwhm_deg=fwhm, exposure_s=exposure,
        chain=_text(raw.get("chain")), source=os.path.join(path, filename), source_kind="file",
        date=_text(md.get("timeStamp")), sample_name=_sample_name(raw), dose_inputs=dose)


def _area_detector_blank(path: str, filename: str, technique: str) -> InstrumentBlank:
    from ..convertSWAXS import _correction_factor, _monitor_terms, importADData, reduceADData
    from ..fx4support import CHAIN_SCALER
    from ..scan_info import read_scan_info

    frame = importADData(path, filename)                             # opens 'r'
    reduced = reduceADData(frame, useRawData=True)
    md = frame["RawData"]["metadata"]
    chain = frame["RawData"].get("chain", CHAIN_SCALER)
    terms = _monitor_terms(frame, chain, "pin_ccd_tilt_x" in md)
    i0_blank = float(_scalar(terms["I0"])) / float(_scalar(terms["I0gain"]))
    corr = float(_scalar(_correction_factor(md, chain, filename)))
    det = frame["RawData"]["instrument"]["detector"]
    solid_angle = _scalar(det["x_pixel_size"]) ** 2 / _scalar(det["distance"]) ** 2
    # Inverse of calibrateAD2DData's preFactor = corrFactor / I0s / d / solidAngle, at I0s = I0b.
    k_per_cm = i0_blank * solid_angle / corr

    info = read_scan_info(path, filename)
    energy = info.energy_keV
    if not energy:
        raise ValueError(f"{filename}: no X-ray energy in the file "
                         "(entry/instrument/monochromator/energy).")
    with h5py.File(os.path.join(path, filename), "r") as f:
        dose = _dose_inputs(f, technique)
    exposure = None
    if dose:
        exposure = dose.get("exposure_time_s") or dose.get("scan_time_s")
    return InstrumentBlank(
        technique=technique, energy_keV=float(energy), wavelength=HC_KEV_ANGSTROM / energy,
        Q=reduced["Q"], intensity=reduced["Intensity"], error=reduced["Error"],
        k_per_cm=float(k_per_cm), slit_length=0.0, exposure_s=exposure,
        chain=_text(chain), source=os.path.join(path, filename), source_kind="file",
        date=info.time, sample_name=_text(frame["RawData"].get("samplename")),
        dose_inputs=dose)


def _dose_inputs(h5: h5py.File, technique: str) -> dict[str, Any] | None:
    """RawDoseInputs of the blank scan as a dict; None if they cannot be read."""
    try:
        from ..dose.sample_dose import read_raw_dose_inputs
        return dataclasses.asdict(read_raw_dose_inputs(h5, technique))
    except Exception as exc:          # never fatal: the dose is an extra
        logger.info("Dose inputs of the blank not read: %s", exc)
        return None


# ---------------------------------------------------------------------------
# Reference blanks
# ---------------------------------------------------------------------------

def reference_blank_dirs() -> list[Path]:
    """Folders searched for reference blanks: the site folder first, then the packaged one."""
    from ..config import load_config

    dirs = []
    site = (load_config().get("reference_blanks_dir") or "").strip()
    if site:
        dirs.append(Path(os.path.expanduser(site)))
    dirs.append(PACKAGED_REFERENCE_DIR)
    return dirs


def _reference_files() -> dict[str, Path]:
    """``{id: json path}``; a site blank overrides a packaged one with the same id."""
    found: dict[str, Path] = {}
    for folder in reversed(reference_blank_dirs()):     # packaged first, site overrides
        if folder.is_dir():
            for p in sorted(folder.glob("*.json")):
                found[p.stem] = p
    return found


def list_reference_blanks() -> list[dict[str, Any]]:
    """Describe every reference blank: id plus :meth:`InstrumentBlank.describe` fields.

    A file that cannot be read is listed with an ``error`` instead.
    """
    rows = []
    for ref_id, p in sorted(_reference_files().items()):
        try:
            row = InstrumentBlank.from_json(p).describe()
            row.update(source=ref_id, source_kind="reference")
        except (OSError, ValueError, TypeError) as exc:
            row = {"error": str(exc)}
        rows.append({"id": ref_id, "path": str(p), **row})
    return rows


# ---------------------------------------------------------------------------
# Companions: the same blank on the other instruments
# ---------------------------------------------------------------------------

#: Reference-id prefixes and the folder suffixes of the beamline layout, per instrument.
_INSTRUMENTS = (("usaxs", "_usaxs", ".h5"), ("saxs", "_saxs", ".hdf"), ("waxs", "_waxs", ".hdf"))


def instrument_of(technique: str) -> str:
    """``usaxs``, ``saxs`` or ``waxs`` for a technique name."""
    return "usaxs" if technique in USAXS_TECHNIQUES else technique.lower()


def companion_blanks(blank: InstrumentBlank) -> dict[str, str]:
    """Sources of the same blank on the other instruments, ``{instrument: source}``.

    * A reference blank ``<instrument>_<rest>`` (e.g. ``usaxs_21keV_air``):
      the reference blanks ``saxs_<rest>`` / ``waxs_<rest>`` that exist.
    * A blank file in the beamline layout ``<base>_usaxs/Name_0104.h5``: the
      same file name in ``<base>_saxs/`` and ``<base>_waxs/`` (``.hdf``),
      when it exists. Another scan number is not guessed.

    The blank itself is not included.
    """
    own = instrument_of(blank.technique)
    out: dict[str, str] = {}
    if blank.source_kind == "reference":
        prefix, _, rest = blank.source.partition("_")
        refs = _reference_files()
        if rest and prefix == own:
            for name, _suffix, _ext in _INSTRUMENTS:
                if name != own and f"{name}_{rest}" in refs:
                    out[name] = f"{name}_{rest}"
        return out
    folder, filename = os.path.split(blank.source)
    parent, folder_name = os.path.split(folder)
    stem = os.path.splitext(filename)[0]
    own_suffix = next((s for n, s, _e in _INSTRUMENTS if n == own), None)
    if not own_suffix or not folder_name.lower().endswith(own_suffix):
        return out
    base = folder_name[: -len(own_suffix)]
    for name, suffix, ext in _INSTRUMENTS:
        if name == own:
            continue
        candidate = os.path.join(parent, base + suffix, stem + ext)
        if os.path.isfile(candidate):
            out[name] = candidate
    return out


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def _scalar(value) -> float:
    """First element of a scalar-or-array HDF5 value, as float."""
    return float(np.ravel(np.asarray(value, dtype=float))[0])


def _text(value) -> str | None:
    if value is None:
        return None
    if isinstance(value, np.ndarray):
        value = value.ravel()[0] if value.size else None
        if value is None:
            return None
    if isinstance(value, bytes):
        value = value.decode("utf-8", errors="replace")
    if isinstance(value, datetime.datetime):
        return value.isoformat(timespec="seconds")
    return str(value)


def _sample_name(raw: dict) -> str | None:
    sample = raw.get("sample")
    return _text(sample.get("name")) if isinstance(sample, dict) else None


def _round(value, digits: int = 6):
    if value is None or not np.isfinite(value):
        return None
    return float(f"{float(value):.{digits}g}")

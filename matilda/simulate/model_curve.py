"""Model (or measured) I(Q) curves to simulate, read from the usual files.

Readers (all read-only):

* NXcanSAS ``SASdata`` groups: Matilda's reduced entries (desmeared, and the
  ``_SMR`` slit-smeared one with its scalar ``dQl``), pyIrena-written data and
  any other NXcanSAS file;
* pyIrena result groups holding a model on absolute scale (Modeling, Unified
  fit, Size distribution, ...). The group names mirror pyIrena's
  ``io/schema.py`` ``TOOL_REGISTRY``; a group with ``data_is_slit_smeared`` and
  ``slit_length`` attributes holds a smeared main curve and the pinhole one as
  ``<name>_ideal``;
* plain two- or three-column ASCII (Q, I[, σ]).

There are no built-in models (plans/scattering_simulator.md D6): the user
brings a model of their scattering system.

Core module: numpy + h5py, no Qt, no matplotlib.
"""

from __future__ import annotations

import os
import re
from dataclasses import dataclass
from typing import Any

import h5py
import numpy as np

#: pyIrena result groups with a model I(Q) in 1/cm:
#: (group, Q dataset, model dataset, label). Mirrors pyIrena io/schema.py
#: TOOL_REGISTRY; Simple fits and WAXS peak fit are left out (their models
#: are not on absolute scale there).
PYIRENA_MODEL_GROUPS: tuple[tuple[str, str, str, str], ...] = (
    ("entry/modeling_results", "model_q", "model_I", "pyIrena Modeling model"),
    ("entry/unified_fit_results", "Q", "intensity_model", "pyIrena Unified fit model"),
    ("entry/sizes_results", "Q", "intensity_model", "pyIrena Size distribution model"),
    ("entry/saxs_morph_results", "model_q", "model_I", "pyIrena SAXS morphology model"),
    ("entry/fractals_results", "intensity/Q", "intensity/I_unified",
     "pyIrena Fractals model (Unified)"),
    ("entry/fractals_results", "intensity/Q", "intensity/I_montecarlo",
     "pyIrena Fractals model (Monte Carlo)"),
    ("entry/carbon_fit_results", "Q", "I_model", "pyIrena Carbon fit model"),
)

#: Root attribute of a pyIrena model-data template (pyIrena io/model_data.py
#: MODEL_DATA_ATTR). Its SASdata intensity is a placeholder (1 cm⁻¹), not a
#: measurement or model, so only the model groups saved into it are offered.
PYIRENA_TEMPLATE_ATTR = "pyirena_model_data"

#: Curve id of the single curve in an ASCII file.
ASCII_CURVE_ID = "ascii"

#: Q units accepted for ASCII files (and recognised in HDF5 ``units``).
Q_UNITS = ("1/angstrom", "1/nm")

#: Intensity unit kinds (:func:`intensity_kind`).
PER_VOLUME, PER_MASS = "per_volume", "per_mass"

_HDF5_SIGNATURE = b"\x89HDF\r\n\x1a\n"


@dataclass
class CurveChoice:
    """One curve a file offers (for the GUI combo box and the MCP)."""

    curve_id: str
    label: str
    kind: str                  # "model" or "data"
    slit_length: float         # 0 = pinhole
    n_points: int
    q_min: float
    q_max: float
    units: str

    @property
    def is_smeared(self) -> bool:
        return self.slit_length > 0

    def as_dict(self) -> dict[str, Any]:
        return {"curve_id": self.curve_id, "label": self.label, "kind": self.kind,
                "slit_smeared": self.is_smeared,
                "slit_length": self.slit_length if self.is_smeared else None,
                "n_points": self.n_points, "q_range": [self.q_min, self.q_max],
                "units": self.units}


@dataclass
class ModelCurve:
    """A model or measured I(Q).

    Attributes:
        Q: [1/Å], increasing, > 0.
        intensity: In ``units`` (absolute scale expected: 1/cm or cm²/g).
        error: Uncertainty, or None.
        slit_length: dQl [1/Å] when the curve is slit smeared, else 0.
        units: Intensity units as written in the file ("" when unknown).
        kind: ``model`` or ``data``.
        label, source, curve_id: Where it came from.
        thickness_mm, transmission: Sample values recorded with a Matilda
            reduction (prefill for the simulator), else None.
    """

    Q: np.ndarray
    intensity: np.ndarray
    error: np.ndarray | None = None
    slit_length: float = 0.0
    units: str = ""
    kind: str = "model"
    label: str = ""
    source: str = ""
    curve_id: str = ""
    thickness_mm: float | None = None
    transmission: float | None = None

    @property
    def is_smeared(self) -> bool:
        return self.slit_length > 0


def intensity_kind(units: str | None) -> str | None:
    """``per_volume`` (1/cm), ``per_mass`` (cm²/g), or None (unknown / arbitrary)."""
    if not units:
        return None
    u = re.sub(r"[\s\[\]()]", "", str(units)).lower().replace("^", "").replace("**", "")
    u = u.replace("⁻¹", "-1").replace("²", "2").replace("³", "3")
    if u in ("1/cm", "cm-1", "cm2/cm3", "1/cm1"):
        return PER_VOLUME
    if u in ("cm2/g", "cm2g-1"):
        return PER_MASS
    return None


# ---------------------------------------------------------------------------
# Listing
# ---------------------------------------------------------------------------

def is_hdf5(path: str) -> bool:
    """True when *path* is an HDF5 file (by signature, not extension)."""
    try:
        with open(path, "rb") as fh:
            return fh.read(8) == _HDF5_SIGNATURE
    except OSError:
        return False


def list_model_curves(path: str, q_unit: str = "1/angstrom") -> list[CurveChoice]:
    """Every usable I(Q) curve in *path*, models first.

    Args:
        path: An HDF5 (NXcanSAS / pyIrena) file or a 2–3 column ASCII file.
        q_unit: Q unit of an ASCII file (``1/angstrom`` or ``1/nm``).
    """
    curves = [_choice(c) for c in _read_all(path, q_unit)]
    return sorted(curves, key=_preference)


def load_model_curve(path: str, curve_id: str | None = None,
                     q_unit: str = "1/angstrom") -> ModelCurve:
    """Load one curve; ``curve_id=None`` picks the preferred one.

    Preference: a pinhole model, pinhole data, a smeared model, smeared data.

    Raises:
        ValueError: No usable curve, or *curve_id* not in the file.
    """
    curves = _read_all(path, q_unit)
    if not curves:
        raise ValueError(f"{os.path.basename(path)}: no I(Q) curve found "
                         "(NXcanSAS SASdata, pyIrena model, or Q I [σ] columns).")
    if curve_id is None:
        return min(curves, key=lambda c: _preference(_choice(c)))
    for c in curves:
        if c.curve_id == curve_id:
            return c
    ids = ", ".join(c.curve_id for c in curves)
    raise ValueError(f"{os.path.basename(path)}: no curve '{curve_id}' (available: {ids}).")


def _preference(choice: CurveChoice) -> tuple[int, int]:
    return (int(choice.is_smeared), 0 if choice.kind == "model" else 1)


def _choice(c: ModelCurve) -> CurveChoice:
    return CurveChoice(curve_id=c.curve_id, label=c.label, kind=c.kind,
                       slit_length=float(c.slit_length), n_points=int(c.Q.size),
                       q_min=float(c.Q.min()), q_max=float(c.Q.max()), units=c.units)


def _read_all(path: str, q_unit: str) -> list[ModelCurve]:
    if not os.path.isfile(path):
        raise FileNotFoundError(path)
    if is_hdf5(path):
        with h5py.File(path, "r") as f:
            template = PYIRENA_TEMPLATE_ATTR in f.attrs
            return ([] if template else _nxcansas_curves(f, path)) + _pyirena_curves(f, path)
    return [_ascii_curve(path, q_unit)]


# ---------------------------------------------------------------------------
# NXcanSAS SASdata
# ---------------------------------------------------------------------------

def _nxcansas_curves(f: h5py.File, path: str) -> list[ModelCurve]:
    found: list[ModelCurve] = []

    def visit(name, obj):
        if (isinstance(obj, h5py.Group) and _attr(obj, "canSAS_class") == "SASdata"
                and "I" in obj and "Q" in obj and obj["I"].ndim == 1):
            curve = _sasdata_curve(f, obj, path)
            if curve is not None:
                found.append(curve)

    f.visititems(visit)
    return found


def _sasdata_curve(f: h5py.File, grp: h5py.Group, path: str) -> ModelCurve | None:
    Q = _q_in_angstrom(grp["Q"])
    I = np.asarray(grp["I"][()], dtype=float).ravel()
    E = np.asarray(grp["Idev"][()], dtype=float).ravel() if "Idev" in grp else None
    slit = 0.0
    if "dQl" in grp and grp["dQl"].ndim == 0:
        slit = float(grp["dQl"][()]) * _q_scale(grp["dQl"])
    entry = grp.parent
    entry_name = entry.name.rsplit("/", 1)[-1]
    title = _text_value(entry, "title")
    smeared_txt = f", slit smeared, dQl = {slit:.4g} 1/Å" if slit > 0 else ""
    label = f"{entry_name} ({'desmeared/pinhole' if slit <= 0 else 'data'}{smeared_txt})"
    if title and title != entry_name:
        label = f"{label} — {title}"
    curve = _clean(Q, I, E)
    if curve is None:
        return None
    Q, I, E = curve
    thickness = _number(entry, "sassample/thickness")
    T = _number(entry, "sastransmission_spectrum/T")
    return ModelCurve(Q=Q, intensity=I, error=E, slit_length=slit,
                      units=_attr(grp["I"], "units") or "", kind="data", label=label,
                      source=path, curve_id=grp.name.lstrip("/"),
                      thickness_mm=thickness, transmission=T)


# ---------------------------------------------------------------------------
# pyIrena result groups
# ---------------------------------------------------------------------------

def _pyirena_curves(f: h5py.File, path: str) -> list[ModelCurve]:
    found: list[ModelCurve] = []
    for group, q_name, i_name, label in PYIRENA_MODEL_GROUPS:
        if group not in f or f"{group}/{q_name}" not in f or f"{group}/{i_name}" not in f:
            continue
        grp = f[group]
        slit = float(np.ravel(grp.attrs.get("slit_length", 0.0))[0] or 0.0)
        smeared = bool(np.ravel(grp.attrs.get("data_is_slit_smeared", 0))[0]) and slit > 0
        Q = _q_in_angstrom(grp[q_name])
        variants = [(i_name, slit if smeared else 0.0,
                     f"{label}{f' (slit smeared, dQl = {slit:.4g} 1/Å)' if smeared else ''}")]
        ideal = f"{i_name}_ideal"
        if smeared and ideal in grp:
            variants.append((ideal, 0.0, f"{label} (pinhole)"))
        for name, sl, text in variants:
            ds = grp[name]
            curve = _clean(Q, np.asarray(ds[()], dtype=float).ravel(), None)
            if curve is None:
                continue
            found.append(ModelCurve(Q=curve[0], intensity=curve[1], error=None,
                                    slit_length=sl, units=_attr(ds, "units") or "1/cm",
                                    kind="model", label=text, source=path,
                                    curve_id=f"{group}/{name}"))
    return found


# ---------------------------------------------------------------------------
# ASCII
# ---------------------------------------------------------------------------

def _ascii_curve(path: str, q_unit: str) -> ModelCurve:
    if q_unit not in Q_UNITS:
        raise ValueError(f"q_unit must be one of {Q_UNITS} (got {q_unit!r}).")
    rows = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.split("#", 1)[0].strip()
            if not line:
                continue
            parts = re.split(r"[\s,;]+", line)
            try:
                values = [float(p) for p in parts if p]
            except ValueError:
                continue                         # header or text line
            if len(values) >= 2:
                rows.append(values[:3])
    if len(rows) < 2:
        raise ValueError(f"{os.path.basename(path)}: no 'Q I [σ]' columns found.")
    width = min(len(r) for r in rows)
    data = np.array([r[:width] for r in rows], dtype=float)
    Q = data[:, 0] / (10.0 if q_unit == "1/nm" else 1.0)
    curve = _clean(Q, data[:, 1], data[:, 2] if width >= 3 else None)
    if curve is None:
        raise ValueError(f"{os.path.basename(path)}: fewer than two points with Q > 0 and I > 0.")
    return ModelCurve(Q=curve[0], intensity=curve[1], error=curve[2], slit_length=0.0,
                      units="", kind="model", label=f"{os.path.basename(path)} (ASCII)",
                      source=path, curve_id=ASCII_CURVE_ID)


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------

def _clean(Q, I, E):
    """Finite points with Q > 0 and I > 0, sorted, duplicate Q removed; None if < 2."""
    Q = np.asarray(Q, dtype=float).ravel()
    I = np.asarray(I, dtype=float).ravel()
    n = min(Q.size, I.size)
    Q, I = Q[:n], I[:n]
    E = None if E is None else np.asarray(E, dtype=float).ravel()[:n]
    keep = np.isfinite(Q) & np.isfinite(I) & (Q > 0) & (I > 0)
    Q, I = Q[keep], I[keep]
    E = None if E is None else E[keep]
    Q, idx = np.unique(Q, return_index=True)
    I = I[idx]
    E = None if E is None else E[idx]
    return None if Q.size < 2 else (Q, I, E)


def _q_scale(ds: h5py.Dataset) -> float:
    """Factor to 1/Å from a dataset's ``units`` (1/nm → 0.1)."""
    units = (_attr(ds, "units") or "").replace(" ", "").lower()
    return 0.1 if units in ("1/nm", "nm-1", "nm^-1") else 1.0


def _q_in_angstrom(ds: h5py.Dataset) -> np.ndarray:
    return np.asarray(ds[()], dtype=float).ravel() * _q_scale(ds)


def _attr(obj, name: str) -> str | None:
    value = obj.attrs.get(name)
    if value is None:
        return None
    if isinstance(value, np.ndarray):
        value = value.ravel()[0] if value.size else None
    if isinstance(value, bytes):
        value = value.decode("utf-8", errors="replace")
    return None if value is None else str(value)


def _text_value(grp: h5py.Group, name: str) -> str | None:
    if name not in grp or not isinstance(grp[name], h5py.Dataset):
        return None
    value = grp[name][()]
    if isinstance(value, np.ndarray):
        value = value.ravel()[0] if value.size else None
    if isinstance(value, bytes):
        value = value.decode("utf-8", errors="replace")
    return None if value is None else str(value)


def _number(grp: h5py.Group, name: str) -> float | None:
    if name not in grp or not isinstance(grp[name], h5py.Dataset):
        return None
    try:
        value = float(np.ravel(grp[name][()])[0])
    except (TypeError, ValueError, IndexError):
        return None
    return value if np.isfinite(value) else None

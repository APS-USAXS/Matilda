"""Write a pyIrena model-data template matched to one or more blanks.

The template is pyIrena's "model input" file (``pyirena/io/model_data.py``):
an NXcanSAS file with a placeholder I = 1 cm⁻¹ on a Q grid, marked by the
root attribute ``pyirena_model_data`` (the grid spec as JSON). The user
opens it in pyIrena Modeling, calculates their model on it, saves, and
loads the result back into the simulator. That closes the loop without
Matilda importing pyIrena (plans/scattering_simulator.md §6).

The grid comes from the blank(s) (:func:`template_spec`). It is always
pinhole, because the simulator smears with the blank's own slit length. It
starts low enough for the multiple-scattering integral: for USAXS at half
the rocking-curve FWHM in Q. It ends at Qmax plus the slit length, so the
smearing needs no extrapolation. The grid and placeholder are pyIrena's own
:class:`~matilda.simulate.model_data.ModelDataSpec` (vendored, byte-identical);
the file layout mirrors pyIrena's writer.

Core module: numpy + h5py, no Qt.
"""

from __future__ import annotations

import datetime
import json
import os
from collections.abc import Iterable
from pathlib import Path

import h5py
import numpy as np

from .instrument_blank import InstrumentBlank
from .model_data import MODEL_DATA_ERROR_FRACTION, ModelDataSpec

#: pyIrena's marker attribute (pyirena/io/model_data.py MODEL_DATA_ATTR).
MODEL_DATA_ATTR = "pyirena_model_data"

#: Points per decade of the default grid (pyIrena's own default is 300 over 4 decades).
POINTS_PER_DECADE = 75


def template_spec(blanks: InstrumentBlank | Iterable[InstrumentBlank],
                  n_points: int | None = None) -> ModelDataSpec:
    """Pinhole Q grid covering every blank, ready for the simulator.

    Args:
        blanks: One blank or several (e.g. USAXS + SAXS + WAXS for one template).
        n_points: Number of log-spaced points; None = 75 per decade.
    """
    blanks = [blanks] if isinstance(blanks, InstrumentBlank) else list(blanks)
    if not blanks:
        raise ValueError("At least one blank is needed for a template.")
    lows, highs = [], []
    for b in blanks:
        q = b.Q[b.Q > 0]
        if q.size < 2:
            raise ValueError(f"Blank {b.source}: fewer than two points with Q > 0.")
        low = float(q.min())
        if b.is_usaxs and b.fwhm_deg:
            q_fwhm = 4 * np.pi * np.sin(np.radians(b.fwhm_deg) / 2) / b.wavelength
            low = max(low, 0.5 * q_fwhm)
        lows.append(low)
        highs.append(float(np.hypot(q.max(), b.slit_length)) if b.slit_length > 0
                     else float(q.max()))
    q_min, q_max = _round_down(min(lows)), _round_up(max(highs))
    if n_points is None:
        n_points = int(np.ceil(POINTS_PER_DECADE * np.log10(q_max / q_min))) + 1
    spec = ModelDataSpec(q_min=q_min, q_max=q_max, n_points=int(n_points), spacing="log",
                         slit_length=0.0)
    spec.validate()
    return spec


def write_pyirena_template(path: str | os.PathLike, spec: ModelDataSpec,
                           overwrite: bool = False, note: str = "") -> Path:
    """Write the template; same layout as pyIrena's ``write_model_data_file``.

    Raises:
        FileExistsError: *path* exists and ``overwrite`` is False, or it is
            not a model-data template (never overwritten).
        ValueError: The spec is unusable.
    """
    spec.validate()
    path = Path(path)
    if path.exists():
        if not overwrite:
            raise FileExistsError(f"'{path.name}' already exists in '{path.parent}'.")
        if not _is_template(path):
            raise FileExistsError(f"'{path.name}' is not a pyIrena model-data file; it is "
                                  "never overwritten. Choose another name.")
    name = path.stem
    text = (f"MODEL DATA, not a measurement: {spec.describe()}. I = 1 1/cm placeholder; "
            f"σ = {MODEL_DATA_ERROR_FRACTION:g} × I. Created by the Matilda scattering "
            "simulator to calculate models on.")
    if note:
        text += f" {note}"
    tmp = path.with_name(f".{path.name}.writing.tmp")
    try:
        with h5py.File(tmp, "w") as f:
            f.attrs.update({"default": "entry", "file_name": path.name,
                            "file_time": datetime.datetime.now().isoformat(),
                            "creator": "Matilda", "NeXus_version": "4.3.0",
                            "HDF5_version": h5py.version.hdf5_version,
                            "h5py_version": h5py.version.version,
                            MODEL_DATA_ATTR: json.dumps(spec.to_dict())})
            entry = f.create_group("entry")
            entry.attrs.update({"NX_class": "NXentry", "canSAS_class": "SASentry",
                                "default": name})
            entry["definition"] = "NXsas"
            sub = entry.create_group(name)
            sub.attrs.update({"NX_class": "NXsubentry", "canSAS_class": "SASentry",
                              "default": "sasdata", "title": f"MODEL DATA – {name}"})
            sub["definition"] = "NXcanSAS"
            sub["run"] = "model_data"
            sub["title"] = f"MODEL DATA – {name}"
            data = sub.create_group("sasdata")
            data.attrs.update({"NX_class": "NXdata", "canSAS_class": "SASdata",
                               "signal": "I", "I_axes": "Q"})
            ds = data.create_dataset("I", data=spec.intensity())
            ds.attrs.update({"units": "1/cm", "uncertainties": "Idev",
                             "long_name": "Intensity"})
            ds = data.create_dataset("Q", data=spec.q_grid())
            ds.attrs.update({"units": "1/angstrom", "long_name": "Q"})
            ds = data.create_dataset("Idev", data=spec.uncertainty())
            ds.attrs.update({"units": "1/cm", "long_name": "Uncertainties",
                             "uncertainty_source": "fraction",
                             "uncertainty_method": "fraction",
                             "uncertainty_fraction": float(MODEL_DATA_ERROR_FRACTION),
                             "uncertainty_note": "Model-data placeholder, not measured."})
            notes = entry.create_group("notes")
            notes.attrs["NX_class"] = "NXnote"
            notes["model_data_note"] = text
            sample = entry.create_group("sample")
            sample.attrs.update({"NX_class": "NXsample", "canSAS_class": "SASsample"})
            sample["name"] = name
        os.replace(tmp, path)
    finally:
        if tmp.exists():
            tmp.unlink()
    return path


def _is_template(path: Path) -> bool:
    try:
        with h5py.File(path, "r") as f:
            return MODEL_DATA_ATTR in f.attrs
    except OSError:
        return False


def _round_down(value: float) -> float:
    """Down to 2 significant digits (a readable Qmin that still covers the blank)."""
    exp = int(np.floor(np.log10(value))) - 1
    return float(f"{np.floor(value / 10.0 ** exp)}e{exp}")


def _round_up(value: float) -> float:
    exp = int(np.floor(np.log10(value))) - 1
    return float(f"{np.ceil(value / 10.0 ** exp)}e{exp}")

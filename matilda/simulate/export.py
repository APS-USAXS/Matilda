"""Write a :class:`~matilda.simulate.forward.Prediction` to a CSV file.

Two blocks: the "as measured" curves on the blank's Q grid, then the
predicted reduced I(Q). A ``#`` header records the blank, the model and the
sample inputs, so the file can be read back without the GUI session.

Core module: numpy + csv, no Qt.
"""

from __future__ import annotations

import csv
import datetime
from typing import Any

import numpy as np

from .forward import Prediction


def write_prediction_csv(pred: Prediction, path: str, header: dict[str, Any] | None = None) -> None:
    """Write *pred* to *path* (CSV with ``#`` comment lines).

    Args:
        pred: The prediction.
        path: Output file.
        header: Extra ``key: value`` lines for the header (blank and model source, ...).
    """
    lines = {
        "written": datetime.datetime.now().isoformat(timespec="seconds"),
        "technique": pred.technique,
        "energy_keV": f"{pred.energy_keV:.5g}",
        "thickness_mm": f"{pred.thickness_mm:.5g}",
        "transmission": f"{pred.transmission:.5g} ({pred.transmission_source})",
        "slit_length_1/A": f"{pred.slit_length:.5g}" if pred.slit_length > 0 else "pinhole",
        "flat_background": (f"{pred.flat_background:.5g} ({pred.flat_background_source}); "
                            f"reduced excess {pred.flat_excess_per_cm:.5g} 1/cm"),
        "scattering_probability": ("" if pred.scattering_probability is None
                                   else f"{pred.scattering_probability:.4g}"),
        **(header or {}),
    }
    with open(path, "w", newline="", encoding="utf-8") as fh:
        fh.write("# Matilda USAXS scattering simulator: predicted measurement\n")
        for key, value in lines.items():
            fh.write(f"# {key}: {value}\n")
        for w in pred.warnings:
            fh.write(f"# warning: {w}\n")
        writer = csv.writer(fh)
        fh.write("# as measured (blank's Q grid; "
                 "sample = T*(blank + K*d*model) + (1-T)*flat_background)\n")
        writer.writerow(["Q_1/A", "blank", "blank_sigma", "sample", "sample_sigma",
                         "model_instrument_1/cm", "extrapolated"])
        for row in zip(pred.Q, pred.blank, pred.blank_error, pred.sample, pred.sample_error,
                       pred.model_instrument, pred.extrapolated.astype(int), strict=True):
            writer.writerow(_fmt(row))
        fh.write("# predicted reduced data"
                 + (" (slit smeared)" if pred.slit_length > 0 else "")
                 + " = model + reduced flat excess\n")
        writer.writerow(["Q_1/A", "I_1/cm", "sigma_1/cm", "extrapolated"])
        for row in zip(pred.reduced_Q, pred.reduced_I, pred.reduced_sigma,
                       pred.reduced_extrapolated.astype(int), strict=True):
            writer.writerow(_fmt(row))


def _fmt(row) -> list[str]:
    out = []
    for v in row:
        if isinstance(v, (int, np.integer)):
            out.append(str(int(v)))
        else:
            v = float(v)
            out.append(f"{v:.7g}" if np.isfinite(v) else "")
    return out

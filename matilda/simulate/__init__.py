"""USAXS scattering simulator: predict a measurement from a model.

Port and correction of Igor ``IN3M_CalculateDataFromModel``
(``SAXS_IgorCode/User Procedures/Indra 2/IN3_CalcScattering.ipf``). A blank
supplies the instrument (energy, geometry, slit length, calibration); a model
on absolute scale (pyIrena Modeling / Unified fit, or a measurement) supplies
the sample's scattering; the result is the sample curve the instrument will
record, its usable Q range, and the multiple-scattering risk. Design and
decisions: ``plans/scattering_simulator.md``.

    from matilda.simulate import load_instrument_blank, load_model_curve, simulate
    blank = load_instrument_blank("HeaterBlank_0060.h5")      # or a reference id
    model = load_model_curve("my_unified_fit.h5")             # preferred curve
    pred = simulate(blank, model, thickness_mm=1.0, formula="SiO2", density=0.2)
    pred.summary()

``smearing.py`` and ``model_data.py`` are byte-identical copies of pyIrena's
``core/smearing.py`` and ``core/model_data.py``: never edit them here
(``tests/test_simulate.py`` checks them against a pyIrena checkout when one
is next to this repository).

Headless: numpy, scipy, h5py (xraydb lazily); no Qt, no matplotlib. Read-only:
no blank or model file is ever written.
"""

from .combined import InstrumentResult, combined_predictions
from .forward import (
    MULTIPLE_SCATTERING_LIMIT,
    Prediction,
    PreparedModel,
    blank_flat_background,
    predict,
    prepare,
    scattering_cross_section,
    simulate,
)
from .instrument_blank import (
    InstrumentBlank,
    blank_from_scan_file,
    companion_blanks,
    list_reference_blanks,
    load_instrument_blank,
    reference_blank_dirs,
)
from .materials import Attenuation, attenuation
from .model_curve import CurveChoice, ModelCurve, list_model_curves, load_model_curve
from .template import template_spec, write_pyirena_template

__all__ = [
    "MULTIPLE_SCATTERING_LIMIT", "Attenuation", "CurveChoice", "InstrumentBlank",
    "InstrumentResult", "ModelCurve", "Prediction", "PreparedModel", "attenuation",
    "blank_flat_background", "blank_from_scan_file", "combined_predictions", "companion_blanks", "list_model_curves",
    "list_reference_blanks", "load_instrument_blank", "load_model_curve", "predict", "prepare",
    "reference_blank_dirs", "scattering_cross_section", "simulate", "template_spec",
    "write_pyirena_template",
]

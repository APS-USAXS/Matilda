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

``smearing.py`` is a byte-identical copy of pyIrena's ``core/smearing.py``:
never edit it here (``tests/test_simulate.py`` checks it against a pyIrena
checkout when one is next to this repository).

Headless: numpy, scipy, h5py (xraydb lazily); no Qt, no matplotlib. Read-only:
no blank or model file is ever written.
"""

from .forward import (
    MULTIPLE_SCATTERING_LIMIT,
    Prediction,
    PreparedModel,
    predict,
    prepare,
    scattering_cross_section,
    simulate,
)
from .instrument_blank import (
    InstrumentBlank,
    blank_from_scan_file,
    list_reference_blanks,
    load_instrument_blank,
    reference_blank_dirs,
)
from .materials import Attenuation, attenuation
from .model_curve import CurveChoice, ModelCurve, list_model_curves, load_model_curve

__all__ = [
    "MULTIPLE_SCATTERING_LIMIT", "Attenuation", "CurveChoice", "InstrumentBlank", "ModelCurve",
    "Prediction", "PreparedModel", "attenuation", "blank_from_scan_file", "list_model_curves",
    "list_reference_blanks", "load_instrument_blank", "load_model_curve", "predict", "prepare",
    "reference_blank_dirs", "scattering_cross_section", "simulate",
]

"""Forward model: what a sample will look like on the instrument a blank describes.

    S(Q) = T · [ B(Q) + K · d · Ĩ(Q) ] + (1 − T) · E

S is the sample curve as measured (USAXS R curve, or SAXS/WAXS raw 1-D
integration at the blank's monitor), B the blank, K the blank's calibration
constant (:class:`~matilda.simulate.instrument_blank.InstrumentBlank`), d the
thickness [cm], T the transmission, and Ĩ the model in cm⁻¹, slit-smeared with
the blank's slit length for USAXS. This is the exact inverse of Matilda's
reduction (``calibrateAndSubtractFlyscan``: SMR = (S/T_pp − B)/(K·d·MSAXS),
here T_pp = T and MSAXS = 1; ``calibrateAD2DData``: I = (S/T − B)/(K·d) at
equal monitors). It is **not** Igor ``IN3M_CalculateScattering``, whose
``Ĩ·K/T + B + flat/T`` is wrong (plans/scattering_simulator.md D1).

Flat instrument background (D10): E is the part of the blank that does not
come from X-rays through the sample (USAXS photodiode electronic background
left after the dark-current subtraction, the reduction's negative-intensity
lift), so the sample does not attenuate it. Writing B = B_x + E and
S = T·(B_x + K·d·Ĩ) + E gives the (1 − T)·E term: T·B scales E away, the term
puts it back. At T → 0 the sample curve goes to E, the floor seen on strongly
absorbing samples. The reduction does not remove E, so the predicted reduced
data carry a flat excess E·(1 − T)/(T·K·d) [cm⁻¹] (the round trip stays exact).
E defaults to the mean of the blank's last 6 points for USAXS (Igor's
``flat``; an upper bound, since those points also hold X-ray parasitic
scattering) and to 0 for SAXS/WAXS (photon-counting detectors, no dark
current); ``flat_background`` overrides it.

Two steps, so a GUI can recompute on every edit:

* :func:`prepare` — model onto the blank's grid (smearing; slow part, once per
  blank + model);
* :func:`predict` — S, uncertainties and diagnostics for one thickness and
  transmission (fast).

:func:`simulate` does both.

Model outside its Q range (D3): zero below the model's Qmin; above Qmax a
power law extends the pinhole model only as far as smearing needs
(Q² + dQl²)^½; no prediction beyond Qmax.

Uncertainty estimate (D8): variance taken proportional to the signal and to
1/exposure, scaled from the blank's own uncertainty:
σ_S = σ_B·√(S / (B·r)), r = t_sample / t_blank; the reduced
σ_I = √(σ_S²/T² + σ_B²) / (K·d). An estimate, not a detector noise model.

Multiple scattering: Σ_s = (λ²/2π)·∫ I(q)·q dq over the pinhole model (a
lower bound: only the model's Q range), P_s = 1 − exp(−Σ_s·d). Above 10 % the
USAXS reduction needs the MSAXS correction and becomes unreliable.

Core module: numpy/scipy, no Qt, no matplotlib.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from .instrument_blank import InstrumentBlank
from .model_curve import PER_MASS, PER_VOLUME, ModelCurve, intensity_kind

logger = logging.getLogger(__name__)

#: Scattering probability above which multiple scattering is flagged.
MULTIPLE_SCATTERING_LIMIT = 0.10

#: A smeared model is used for USAXS only if its slit length matches the blank's this closely.
SLIT_LENGTH_TOLERANCE = 0.02

#: Points of the dense log grid the pinhole model is put on before smearing.
SMEARING_GRID_POINTS = 4000

#: Sample/blank ratio threshold of the reduction's automatic Qmin (reduce.py default).
DEFAULT_MIN_RATIO = 1.05

#: Detection threshold of the predicted signal, in predicted σ.
DEFAULT_SIGNAL_SIGMA = 2.0

#: Points at the high-Q end of a USAXS blank averaged into its flat background (Igor's 6).
FLAT_BACKGROUND_POINTS = 6


@dataclass
class PreparedModel:
    """A model put onto a blank's Q grid (output of :func:`prepare`).

    Attributes:
        blank: The instrument.
        model: The curve as loaded.
        model_instrument: Ĩ on ``blank.Q`` [cm⁻¹]: slit smeared for USAXS, at |Q|;
            0 below the model's Qmin, NaN above its Qmax.
        extrapolated: True where Ĩ depends on the power-law extension of the model.
        pinhole_Q, pinhole_I: Pinhole model [1/Å, cm⁻¹] (None when only a smeared
            model was given): the right-axis curve and the multiple-scattering integral.
        warnings: Remarks about the model (units, coverage, smearing).
    """

    blank: InstrumentBlank
    model: ModelCurve
    model_instrument: np.ndarray
    extrapolated: np.ndarray
    pinhole_Q: np.ndarray | None
    pinhole_I: np.ndarray | None
    warnings: list[str] = field(default_factory=list)


@dataclass
class Prediction:
    """One predicted measurement (output of :func:`predict`).

    Arrays on ``Q`` (the blank's grid) are the "as measured" view; arrays
    ``reduced_*`` (Q > 0 where the model is defined, and for USAXS from the
    predicted reduction Qmin up) are the predicted reduced data (slit smeared
    for USAXS): the model plus the flat excess ``flat_excess_per_cm`` the
    reduction leaves in (D10).

    ``flat_background`` is E in blank units, ``flat_background_source`` one of
    "blank tail", "entered" or "none (pinhole)"; ``flat_crossover_q`` the Q
    above which the flat excess exceeds the model (None when it never does).
    """

    technique: str
    energy_keV: float
    thickness_mm: float
    transmission: float
    transmission_source: str           # "entered" or "formula"
    mu_per_cm: float | None
    optimum_thickness_mm: float | None
    k_per_cm: float
    slit_length: float
    Q: np.ndarray
    blank: np.ndarray
    blank_error: np.ndarray
    sample: np.ndarray
    sample_error: np.ndarray
    model_instrument: np.ndarray
    extrapolated: np.ndarray
    reduced_Q: np.ndarray
    reduced_I: np.ndarray
    reduced_sigma: np.ndarray
    reduced_extrapolated: np.ndarray
    pinhole_Q: np.ndarray | None
    pinhole_I: np.ndarray | None
    reduction_qmin: float | None
    signal_start_q: float | None
    signal_end_q: float | None
    sigma_s_per_cm: float | None
    scattering_probability: float | None
    thickness_for_ms_limit_mm: float | None
    low_q_slope: float | None
    ratio_by_decade: list[dict[str, Any]]
    dose: dict[str, Any] | None = None
    warnings: list[str] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)
    flat_background: float = 0.0
    flat_background_source: str = "none (pinhole)"
    flat_excess_per_cm: float = 0.0
    flat_crossover_q: float | None = None

    def summary(self, n_points: int = 150) -> dict[str, Any]:
        """JSON-safe summary with decimated curves (MCP result)."""
        pos = np.flatnonzero((self.Q > 0) & np.isfinite(self.sample))
        idx = _log_indices(self.Q, pos, n_points)
        ridx = _log_indices(self.reduced_Q, np.arange(self.reduced_Q.size), n_points)
        return {
            "sample": {
                "thickness_mm": _r(self.thickness_mm),
                "transmission": _r(self.transmission),
                "transmission_source": self.transmission_source,
                "mu_per_cm": _r(self.mu_per_cm),
                "optimum_thickness_mm": _r(self.optimum_thickness_mm),
            },
            "multiple_scattering": {
                "scattering_probability": _r(self.scattering_probability),
                "sigma_s_per_cm": _r(self.sigma_s_per_cm),
                "limit": MULTIPLE_SCATTERING_LIMIT,
                "exceeds_limit": (None if self.scattering_probability is None
                                  else bool(self.scattering_probability
                                            > MULTIPLE_SCATTERING_LIMIT)),
                "thickness_for_limit_mm": _r(self.thickness_for_ms_limit_mm),
                "low_q_slope": _r(self.low_q_slope),
                "dominated_by_low_q": (None if self.low_q_slope is None
                                       else bool(self.low_q_slope < -2.0)),
                "note": "lower bound: integral over the model's Q range only; when "
                        "dominated_by_low_q, the true value may be much larger",
            },
            "q_range": {
                "reduction_qmin": _r(self.reduction_qmin),
                "signal_start_q": _r(self.signal_start_q),
                "signal_end_q": _r(self.signal_end_q),
                "model_q_range": ([_r(self.pinhole_Q[0]), _r(self.pinhole_Q[-1])]
                                  if self.pinhole_Q is not None else None),
            },
            "flat_background": {
                "E": _r(self.flat_background),
                "source": self.flat_background_source,
                "reduced_excess_per_cm": _r(self.flat_excess_per_cm),
                "crossover_q": _r(self.flat_crossover_q),
                "note": "S = T·(B + K·d·Ĩ) + (1−T)·E: E (blank units) is not attenuated by the "
                        "sample; the reduction leaves E·(1−T)/(T·K·d) in I(Q), included in "
                        "curves.reduced. Above crossover_q it exceeds the model",
            },
            "ratio_by_decade": self.ratio_by_decade,
            "dose": _dose_summary(self.dose),
            "curves": {
                "as_measured": {"Q": _rl(self.Q[idx]), "blank": _rl(self.blank[idx]),
                                "sample": _rl(self.sample[idx]),
                                "sample_sigma": _rl(self.sample_error[idx])},
                "reduced": {"Q": _rl(self.reduced_Q[ridx]), "I": _rl(self.reduced_I[ridx]),
                            "sigma": _rl(self.reduced_sigma[ridx]),
                            "units": "1/cm" + (" (slit smeared)" if self.slit_length > 0 else "")},
            },
            "warnings": list(self.warnings),
            "notes": list(self.notes),
        }


# ---------------------------------------------------------------------------
# prepare
# ---------------------------------------------------------------------------

def prepare(blank: InstrumentBlank, model: ModelCurve,
            model_density: float | None = None) -> PreparedModel:
    """Put *model* on the blank's Q grid (smearing it for USAXS).

    Args:
        blank: The instrument.
        model: The model curve, on absolute scale.
        model_density: Sample density [g/cm³], needed only when the model is
            in cm²/g.

    Raises:
        ValueError: Model not on absolute scale, a smeared model for pinhole
            SAXS/WAXS, or a smeared model whose slit length is not the blank's.
    """
    warnings: list[str] = []
    Q = np.asarray(model.Q, dtype=float)
    I = np.asarray(model.intensity, dtype=float) * _to_per_cm(model, model_density, warnings)
    sl = float(blank.slit_length)

    if model.is_smeared:
        if not blank.is_usaxs:
            raise ValueError(f"{blank.technique} is pinhole data: it needs a pinhole "
                             "(desmeared) model, not a slit-smeared one.")
        if abs(model.slit_length - sl) > SLIT_LENGTH_TOLERANCE * sl:
            raise ValueError(f"The model is slit smeared with dQl = {model.slit_length:.4g} 1/Å "
                             f"but this blank has {sl:.4g} 1/Å. Load the pinhole (desmeared "
                             "or _ideal) model instead; it is smeared here with the blank's "
                             "slit length.")
        warnings.append("The model is already slit smeared: used as is; the multiple-"
                        "scattering estimate needs the pinhole model and is skipped.")

    q_abs = np.abs(blank.Q)
    qmin_m, qmax_m = float(Q[0]), float(Q[-1])
    inside = q_abs <= qmax_m
    model_instrument = np.full(q_abs.shape, np.nan)
    extrapolated = np.zeros(q_abs.shape, dtype=bool)

    if blank.is_usaxs and not model.is_smeared:
        model_instrument[inside] = _smear(Q, I, q_abs[inside], sl)
        q_edge = np.sqrt(max(qmax_m ** 2 - sl ** 2, 0.0))
        extrapolated = inside & (q_abs > q_edge)
    else:
        model_instrument[inside] = _pinhole_on(Q, I, q_abs[inside], extrapolate=False)

    q_pos = q_abs[blank.Q > 0]
    if q_pos.size and qmax_m < q_pos.max():
        warnings.append(f"The model ends at Q = {qmax_m:.3g} 1/Å; nothing is predicted above "
                        f"(the blank reaches {q_pos.max():.3g} 1/Å).")
    if q_pos.size and qmin_m > q_pos.min():
        warnings.append(f"Below the model's Qmin = {qmin_m:.3g} 1/Å the model is taken as "
                        "zero: the prediction there is a lower bound.")
    if extrapolated.any():
        warnings.append(f"Above Q = {np.sqrt(max(qmax_m**2 - sl**2, 0)):.3g} 1/Å the smeared "
                        "curve depends on a power-law extension of the model.")
    pinhole = (None, None) if model.is_smeared else (Q, I)
    return PreparedModel(blank=blank, model=model, model_instrument=model_instrument,
                         extrapolated=extrapolated, pinhole_Q=pinhole[0], pinhole_I=pinhole[1],
                         warnings=warnings)


def _to_per_cm(model: ModelCurve, density: float | None, warnings: list[str]) -> float:
    """Factor that puts the model intensity in cm⁻¹."""
    kind = intensity_kind(model.units)
    if kind == PER_VOLUME:
        return 1.0
    if kind == PER_MASS:
        if not density or density <= 0:
            raise ValueError("The model is in cm²/g; give the sample density (g/cm³) to "
                             "convert it to cm⁻¹.")
        return float(density)
    if not model.units:
        warnings.append("The model file records no intensity units: assumed cm⁻¹ "
                        "(absolute scale).")
        return 1.0
    raise ValueError(f"The model intensity is in '{model.units}', not on absolute scale "
                     "(cm⁻¹ or cm²/g). A prediction needs an absolute-scale model.")


def _pinhole_on(Q: np.ndarray, I: np.ndarray, x: np.ndarray, extrapolate: bool) -> np.ndarray:
    """Model at *x*: 0 below Qmin, log-log interpolation, power law (or NaN) above Qmax."""
    out = np.zeros(x.shape)
    inside = (x >= Q[0]) & (x <= Q[-1])
    out[inside] = np.exp(np.interp(np.log(x[inside]), np.log(Q), np.log(I)))
    above = x > Q[-1]
    if above.any():
        if extrapolate:
            from .smearing import _extrapolate
            out[above] = _extrapolate(x[above], Q, I, float(Q[-1]), "power_law")
        else:
            out[above] = np.nan
    return out


def _smear(Q: np.ndarray, I: np.ndarray, q_target: np.ndarray, slit_length: float) -> np.ndarray:
    """Slit-smear the pinhole model at *q_target* (≥ 0), with the D3 extension.

    The model goes onto a dense log grid (zero below Qmin, power law above
    Qmax up to (Qmax² + dQl²)^½) and is smeared with the vendored pyIrena
    operator (:func:`smearing.build_smearing_matrix`, Lake infinite slit).
    """
    from .smearing import build_smearing_matrix

    if q_target.size == 0:
        return np.zeros(0)
    qu, inverse = np.unique(q_target, return_inverse=True)
    if qu.size < 2:                      # the operator needs two points; pad, then drop
        qu = np.array([qu[0], qu[0] * 1.001 + 1e-12])
    q_hi = np.sqrt(float(qu[-1]) ** 2 + slit_length ** 2) * 1.0001
    qmin = float(Q[0])
    q_ext = np.concatenate([[0.0, qmin * (1 - 1e-7)],
                            np.geomspace(qmin, max(q_hi, Q[-1] * 1.0001), SMEARING_GRID_POINTS)])
    I_ext = _pinhole_on(Q, I, q_ext, extrapolate=True)
    W, _ = build_smearing_matrix(qu, slit_length, q_ext=q_ext)
    return (W @ I_ext)[inverse]


# ---------------------------------------------------------------------------
# predict
# ---------------------------------------------------------------------------

def predict(prepared: PreparedModel, thickness_mm: float, *,
            transmission: float | None = None, formula: str | None = None,
            density: float | None = None, exposure_s: float | None = None,
            min_ratio: float = DEFAULT_MIN_RATIO,
            signal_sigma: float = DEFAULT_SIGNAL_SIGMA,
            flat_background: float | None = None) -> Prediction:
    """Predict the measurement of one sample.

    Args:
        prepared: From :func:`prepare`.
        thickness_mm: Sample thickness [mm].
        transmission: Sample transmission; None = from *formula* and *density*.
        formula, density: Composition and density in the beam [g/cm³]; give
            T from μ at the blank's energy (and μ, 1/μ as information when
            *transmission* is also given).
        exposure_s: Sample exposure (SAXS/WAXS) or scan time [s]; None = the
            blank's. Changes the uncertainties only.
        min_ratio: The reduction's ``minQMinFindRatio`` (USAXS Qmin).
        signal_sigma: Detection threshold in predicted σ.
        flat_background: Flat instrument background E in blank intensity
            units, not attenuated by the sample (D10); None = from the blank
            (:func:`blank_flat_background`), 0 = none.

    Raises:
        ValueError: Bad thickness, transmission or flat background, or
            neither T nor a formula.
    """
    blank = prepared.blank
    if not thickness_mm or thickness_mm <= 0:
        raise ValueError(f"Thickness must be positive (got {thickness_mm} mm).")
    warnings = list(prepared.warnings)
    notes: list[str] = []
    T, T_source, mu, d_opt = _transmission(blank, thickness_mm, transmission, formula,
                                           density, warnings, notes)
    d_cm = thickness_mm * 0.1
    K = blank.k_per_cm
    B, sB = blank.intensity, blank.error
    It = prepared.model_instrument
    E, E_source = _flat_background(blank, flat_background)

    S = T * (B + K * d_cm * It) + (1.0 - T) * E
    flat_excess = E * (1.0 - T) / (T * K * d_cm)      # what the reduction leaves in I(Q)
    if flat_excess > 0 and prepared.model.kind == "data":
        warnings.append(
            "The model is measured data. A reduction of an absorbing sample already holds "
            "that sample's flat instrument background, which the flat background term adds "
            "again at high Q. Set the flat background to 0, or use a fitted model without "
            "its flat background.")

    ratio_t = 1.0
    if exposure_s and blank.exposure_s:
        ratio_t = float(exposure_s) / float(blank.exposure_s)
    elif exposure_s and not blank.exposure_s:
        warnings.append("The blank's exposure time is unknown; the sample exposure is "
                        "ignored for the uncertainties.")
    with np.errstate(invalid="ignore", divide="ignore"):
        scale = np.where(B > 0, S / (B * ratio_t), 1.0 / ratio_t)
        sS = sB * np.sqrt(np.clip(scale, 0, None))
        sigma_I = np.sqrt((sS / T) ** 2 + sB ** 2) / (K * d_cm)
        ratio = (S / T) / B

    reduction_qmin = None
    if blank.is_usaxs and blank.fwhm_deg:
        from ..supportFunctions import find_usaxs_qmin_index
        idx = find_usaxs_qmin_index(blank.Q, np.abs(ratio), blank.fwhm_deg, blank.fwhm_deg,
                                    blank.wavelength, min_ratio)
        reduction_qmin = float(blank.Q[idx]) if idx < blank.Q.size else None
        if reduction_qmin is None:
            warnings.append(f"The sample never exceeds {min_ratio:g}× the blank: the "
                            "reduction would find no Qmin (no usable data).")

    # Predicted reduced data: Q > 0 where the model is defined; for USAXS from the
    # reduction's Qmin up, as the reduction itself discards everything below it.
    pos = (blank.Q > 0) & np.isfinite(It)
    if reduction_qmin is not None:
        pos &= blank.Q >= reduction_qmin
    rQ, r_model, rs = blank.Q[pos], It[pos], sigma_I[pos]
    rI = r_model + flat_excess
    r_ext = prepared.extrapolated[pos]

    # The signal is the sample's scattering; the flat excess is background.
    detect = np.isfinite(rs) & (r_model > signal_sigma * rs)
    signal_start = float(rQ[detect][0]) if detect.any() else None
    signal_end = float(rQ[detect][-1]) if detect.any() else None
    if not detect.any():
        warnings.append(f"The predicted signal does not exceed {signal_sigma:g} σ anywhere: "
                        "the sample would not be distinguishable from the blank.")

    flat_crossover = None
    if flat_excess > 0 and rQ.size:
        above = np.flatnonzero(r_model >= flat_excess)
        if above.size == 0:
            flat_crossover = float(rQ[0])
        elif above[-1] + 1 < rQ.size:
            flat_crossover = float(rQ[above[-1] + 1])
        if flat_crossover is not None and signal_end is not None and flat_crossover < signal_end:
            warnings.append(
                f"Above Q = {flat_crossover:.3g} 1/Å the flat instrument background exceeds the "
                f"sample's scattering: the sample does not attenuate it, so the reduced data "
                f"carry a flat {flat_excess:.3g} 1/cm (E·(1−T)/(T·K·d)) there. Fit it as a flat "
                "background; a thinner or less absorbing sample lowers it.")

    sigma_s = p_s = d_limit = low_q_slope = None
    if prepared.pinhole_Q is not None:
        sigma_s = scattering_cross_section(prepared.pinhole_Q, prepared.pinhole_I,
                                           blank.wavelength)
        low_q_slope = low_q_power_law_slope(prepared.pinhole_Q, prepared.pinhole_I)
        if low_q_slope is not None and low_q_slope < -2.0:
            warnings.append(
                f"The model still rises steeply at its Qmin (slope {low_q_slope:.1f}, steeper "
                "than -2): q·I(q) grows towards lower Q, so most of the scattering may lie "
                "below the model's range and the scattering probability may be much larger "
                "than estimated. Extend the model to lower Q.")
        p_s = float(1.0 - np.exp(-sigma_s * d_cm))
        if sigma_s > 0:
            d_limit = float(-np.log(1.0 - MULTIPLE_SCATTERING_LIMIT) / sigma_s * 10.0)
        if p_s > MULTIPLE_SCATTERING_LIMIT:
            warnings.append(
                f"Scattering probability {100 * p_s:.0f} % exceeds "
                f"{100 * MULTIPLE_SCATTERING_LIMIT:.0f} %: multiple scattering is likely"
                + (" and the USAXS reduction will need the MSAXS correction" if blank.is_usaxs
                   else "") + f". A thickness of {d_limit:.3g} mm or less keeps it under "
                f"{100 * MULTIPLE_SCATTERING_LIMIT:.0f} %.")

    from ..compare import _ratio_by_decade
    finite = (blank.Q > 0) & np.isfinite(ratio)
    by_decade = _ratio_by_decade(blank.Q[finite], ratio[finite])

    return Prediction(
        technique=blank.technique, energy_keV=blank.energy_keV, thickness_mm=float(thickness_mm),
        transmission=T, transmission_source=T_source, mu_per_cm=mu, optimum_thickness_mm=d_opt,
        k_per_cm=K, slit_length=blank.slit_length,
        Q=blank.Q, blank=B, blank_error=sB, sample=S, sample_error=sS,
        model_instrument=It, extrapolated=prepared.extrapolated,
        reduced_Q=rQ, reduced_I=rI, reduced_sigma=rs, reduced_extrapolated=r_ext,
        pinhole_Q=prepared.pinhole_Q, pinhole_I=prepared.pinhole_I,
        reduction_qmin=reduction_qmin, signal_start_q=signal_start, signal_end_q=signal_end,
        sigma_s_per_cm=sigma_s, scattering_probability=p_s, thickness_for_ms_limit_mm=d_limit,
        low_q_slope=low_q_slope, ratio_by_decade=by_decade, warnings=warnings, notes=notes,
        dose=planned_dose(blank, T, thickness_mm, formula, density, exposure_s),
        flat_background=E, flat_background_source=E_source, flat_excess_per_cm=flat_excess,
        flat_crossover_q=flat_crossover)


def simulate(blank: InstrumentBlank, model: ModelCurve, thickness_mm: float, *,
             model_density: float | None = None, **kwargs) -> Prediction:
    """:func:`prepare` + :func:`predict` in one call (keyword arguments as :func:`predict`)."""
    return predict(prepare(blank, model, model_density=model_density), thickness_mm, **kwargs)


def blank_flat_background(blank: InstrumentBlank) -> float:
    """Flat instrument background E of a blank [blank intensity units] (D10).

    USAXS: mean of the last :data:`FLAT_BACKGROUND_POINTS` points (Q > 0,
    finite) of the blank R curve, as Igor's ``flat`` in
    ``IN3M_CalculateScattering``; clipped at 0. An upper bound of the part the
    sample does not attenuate: those points also hold X-ray parasitic
    scattering (and, for a container blank, the solvent's scattering), which
    the sample does attenuate. SAXS/WAXS: 0, as photon-counting detectors have
    no dark current and the blank's tail is X-ray scattering.
    """
    if not blank.is_usaxs:
        return 0.0
    tail = blank.intensity[(blank.Q > 0) & np.isfinite(blank.intensity)][-FLAT_BACKGROUND_POINTS:]
    if tail.size == 0:
        return 0.0
    return max(float(np.mean(tail)), 0.0)


def _flat_background(blank: InstrumentBlank, value: float | None) -> tuple[float, str]:
    """(E, source) for :func:`predict`."""
    if value is None:
        E = blank_flat_background(blank)
        return E, ("blank tail" if blank.is_usaxs else "none (pinhole)")
    E = float(value)
    if not np.isfinite(E) or E < 0:
        raise ValueError(f"The flat background must be ≥ 0, in blank intensity units "
                         f"(got {value}).")
    return E, "entered"


def scattering_cross_section(Q: np.ndarray, I: np.ndarray, wavelength: float) -> float:
    """Total small-angle scattering cross section Σ_s [1/cm] of a pinhole model.

    Σ_s = ∫ dΣ/dΩ dΩ with dΩ = λ²·q·dq / 2π (small angles), i.e.
    (λ²/2π)·∫ I(q)·q dq; λ in Å, q in 1/Å, I in 1/cm. Over the given Q range
    only, so a lower bound of the true total.
    """
    Q = np.asarray(Q, dtype=float)
    I = np.asarray(I, dtype=float)
    trapezoid = getattr(np, "trapezoid", None) or np.trapz      # NumPy 1.x has trapz only
    return float(wavelength ** 2 / (2 * np.pi) * trapezoid(I * Q, Q))


def planned_dose(blank: InstrumentBlank, transmission: float, thickness_mm: float,
                 formula: str | None, density: float | None,
                 exposure_s: float | None) -> dict[str, Any] | None:
    """Radiation dose of the planned measurement: ``dose_*`` keys as the reduction records.

    The same calculation as ``matilda.dose`` does for a reduced measurement
    (docs/radiation-dose.md): flux from the blank's I0 ion-chamber charge, beam
    size and exposure from the blank's scan, composition and density from the
    user (water when none, and marked as assumed). The blank's own composition
    is never used. A planned exposure scales the I0 charge and the time (same
    beam). With T > 0.98, e.g. relative to a container blank, the dose module
    uses the T that formula + density give. Never raises: None when the blank
    has no dose inputs, ``{"dose_reason": ...}`` when the calculation fails.
    """
    if not blank.dose_inputs:
        return None
    try:
        from ..dose.sample_dose import RawDoseInputs, compute_dose

        names = set(RawDoseInputs.__dataclass_fields__)
        raw = RawDoseInputs(**{k: v for k, v in blank.dose_inputs.items() if k in names})
        raw.formula, raw.density, raw.notes = "", None, list(raw.notes or [])
        base_time = raw.exposure_time_s or raw.scan_time_s
        if exposure_s and base_time and raw.i0_charge_pA_s is not None and raw.scan_time_s:
            scale = float(exposure_s) / float(base_time)
            raw.i0_charge_pA_s *= scale
            raw.scan_time_s *= scale
            if raw.exposure_time_s:
                raw.exposure_time_s *= scale
        return compute_dose(raw, transmission, thickness_mm, formula=formula, density=density)
    except Exception as exc:  # noqa: BLE001 - the dose is an extra, never a failure
        logger.info("planned dose not computed: %s", exc)
        return {"dose_reason": f"dose calculation failed: {type(exc).__name__}: {exc}"}


def _dose_summary(dose: dict[str, Any] | None) -> dict[str, Any] | None:
    if not dose:
        return None
    from ..dose.sample_dose import dose_summary, dose_summary_text
    out = dose_summary(dose) or {}
    out["text"] = dose_summary_text(dose)
    return out


def low_q_power_law_slope(Q: np.ndarray, I: np.ndarray) -> float | None:
    """Log-log slope of the model over its first factor of 2 in Q (None if < 3 points).

    Steeper than -2 means q·I(q) still grows towards lower Q, so the scattering
    cross section is dominated by Q below the model's range.
    """
    sel = Q <= 2.0 * Q[0]
    if np.count_nonzero(sel) < 3:
        return None
    return float(np.polyfit(np.log(Q[sel]), np.log(I[sel]), 1)[0])


def _transmission(blank, thickness_mm, transmission, formula, density, warnings, notes):
    """(T, source, μ or None, 1/μ in mm or None)."""
    mu = d_opt = None
    T_formula = None
    att = None
    if formula:
        from .materials import attenuation
        try:
            att = attenuation(formula, density, blank.energy_keV)
        except ValueError as exc:
            if transmission is None:
                raise
            # T was given: the composition is only for μ and the optimum thickness.
            warnings.append(f"Composition not used for μ: {exc}")
            att = None
    if att is not None:
        mu, d_opt = att.mu_per_cm, att.optimum_thickness_mm
        T_formula = att.transmission(thickness_mm)
        notes.extend(att.notes)
        notes.append(f"{att.formula} at {att.density:g} g/cm³, {blank.energy_keV:.4g} keV: "
                     f"μ = {mu:.4g} 1/cm, optimum thickness 1/μ = {d_opt:.3g} mm.")
    if transmission is not None:
        T = float(transmission)
        if not 0 < T <= 1:
            raise ValueError(f"Transmission must be in (0, 1] (got {transmission}).")
        if T_formula is not None and abs(T_formula - T) > 0.02:
            warnings.append(f"The entered transmission {T:.3f} differs from the one the "
                            f"composition gives, {T_formula:.3f}; the entered one is used. "
                            "That is right when T is relative to a container or solvent "
                            "blank; otherwise check the composition and density.")
        return T, "entered", mu, d_opt
    if T_formula is None:
        raise ValueError("Give the sample transmission, or its formula and density.")
    return T_formula, "formula", mu, d_opt


def _log_indices(Q: np.ndarray, candidates: np.ndarray, n: int) -> np.ndarray:
    """At most *n* indices from *candidates*, spread evenly in log Q."""
    if candidates.size <= n:
        return candidates
    q = Q[candidates]
    targets = np.geomspace(q[0], q[-1], n)
    picks = np.unique(np.clip(np.searchsorted(q, targets), 0, q.size - 1))
    return candidates[picks]


def _r(value, digits: int = 5):
    if value is None:
        return None
    value = float(value)
    return float(f"{value:.{digits}g}") if np.isfinite(value) else None


def _rl(values) -> list:
    return [_r(v) for v in np.asarray(values, dtype=float)]

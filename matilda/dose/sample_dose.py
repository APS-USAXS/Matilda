"""Radiation dose for one reduced measurement — Matilda's adapter.

Collects the inputs of the dose from a raw scan file and from the reduction
that just ran, calls pyIrena's dose method (the vendored
:mod:`radiation_dose` / :mod:`radiation_dose_tables`, never edited here), and
returns flat ``dose_*`` provenance keys for ``sasprocess/sasnote``.

Design: plans/radiation_dose.md (§4a flux, §4b inputs, §4 output keys).

What goes in, per format (§4b):

============ ============================== ============================ =====================
input        fly scan                       step scan (uascan)           SAXS / WAXS
============ ============================== ============================ =====================
beam W × H   metadata/uslit_h_gap, _v_gap   baseline usaxs_slit_h/v_size instrument/aperture/
                                                                         hsize, vsize
I0 charge    Σ flyScan/I0_total ·           Σ data/I0 · dwell            Metadata/I0_current ·
             sample_time                    (_fx4StepCountTime)          control/preset
time         xray_exposure_time if > 0, else Σ channel_time / Σ dwell / preset
============ ============================== ============================ =====================

Energy from ``instrument/monochromator/energy``; composition from
``entry/sample/chemical_formula`` and ``density`` (or the ``sample_formula`` /
``sample_density`` reduction parameters). T and thickness are the values the
reduction used (``transmission_used``, ``thickness_used``).

Without a formula Matilda assumes water (ρ = 1) and says so: the daemon runs
unattended and must always give a number (pyIrena's calculator never assumes
water). A sample that absorbs more than twice as strongly as water makes the
water dose a **lower bound** (``dose_reported_as``).

The photon count comes from the FX4 I0 current through the ion-chamber model
(:mod:`ion_chamber`); scaler-chain files (before 2026-09-26) get the dose per
10¹² ph/mm² only.

:func:`dose_provenance` never raises: any failure becomes ``dose_reason`` and a
log warning, and the reduction is written as before.

Core module: numpy + h5py (+ xraydb, lazily, inside radiation_dose_tables).
"""

from __future__ import annotations

import logging
import math
import os
import warnings as _pywarnings
from dataclasses import dataclass, field
from typing import Any

import h5py
import numpy as np

from ..config import DEFAULTS as _CONFIG_DEFAULTS
from . import ion_chamber, radiation_dose

logger = logging.getLogger(__name__)

#: Fluence the per-fluence dose is quoted for [ph/mm²].
PER_FLUENCE = 1e12

#: Assumed composition when the file and the parameters give none.
WATER_FORMULA = "H2O"
WATER_DENSITY = 1.0

#: Apparent μ above this multiple of water's μ: the water dose is a lower bound.
WATER_GUARD_RATIO = 2.0

#: Ion-chamber settings at APS 12-ID-E (plans/radiation_dose.md §4a, D1). The
#: defaults live in matilda/config.py; ~/.matilda/config.json overrides them.
ION_CHAMBER_DEFAULTS: dict[str, Any] = dict(_CONFIG_DEFAULTS["ion_chamber"])

TIME_SOURCE_EXPOSURE = "xray_exposure_time"
TIME_SOURCE_SCAN = "scan_intervals"

_FLY, _STEP = "Flyscan", "StepScan"
_BASELINE = "/entry/instrument/bluesky/streams/baseline/"


# ---------------------------------------------------------------------------
# Reading the raw file
# ---------------------------------------------------------------------------

@dataclass
class RawDoseInputs:
    """What the raw scan file says about the exposure (None = not recorded)."""

    technique: str = ""
    chain: str = ""
    energy_keV: float | None = None
    beam_width_mm: float | None = None
    beam_height_mm: float | None = None
    i0_charge_pA_s: float | None = None      # Σ I0·t over the scan
    scan_time_s: float | None = None         # Σ t over the scan
    exposure_time_s: float | None = None     # entry/sample/exposure/xray_exposure_time
    formula: str = ""
    density: float | None = None
    notes: list[str] = field(default_factory=list)


def _first(value):
    if isinstance(value, np.ndarray):
        if value.size == 0:
            return None
        if value.dtype.kind in "iu" and value.ndim == 1 and value.size > 1:
            return value          # a char array (uint8 string); caller decides
        value = value.ravel()[0]
    return value


def _num(h5: h5py.File, path: str) -> float | None:
    """First element of a numeric dataset as float; None if absent, not finite or text."""
    if path not in h5 or not isinstance(h5[path], h5py.Dataset):
        return None
    try:
        value = np.asarray(h5[path][()], dtype=float).ravel()
    except (TypeError, ValueError):
        return None
    if value.size == 0 or not math.isfinite(value[0]):
        return None
    return float(value[0])


def _array(h5: h5py.File, path: str) -> np.ndarray | None:
    if path not in h5 or not isinstance(h5[path], h5py.Dataset):
        return None
    try:
        return np.ravel(np.asarray(h5[path][()], dtype=float))
    except (TypeError, ValueError):
        return None


def _text(h5: h5py.File, path: str) -> str:
    """A string dataset as stripped text ("" when absent or empty).

    Writers store it as bytes, a 1-element object array, or a zero-padded
    uint8 char array (fly scans before December 2026).
    """
    if path not in h5 or not isinstance(h5[path], h5py.Dataset):
        return ""
    value = _first(h5[path][()])
    if isinstance(value, np.ndarray):          # uint8 char array
        value = bytes(value.astype(np.uint8)).split(b"\0", 1)[0]
    if isinstance(value, (bytes, np.bytes_)):
        value = value.decode("utf-8", errors="replace")
    if value is None:
        return ""
    return str(value).replace("\0", "").strip()


def _positive(value) -> bool:
    try:
        v = float(value)
    except (TypeError, ValueError):
        return False
    return math.isfinite(v) and v > 0


def read_raw_dose_inputs(h5: h5py.File, technique: str) -> RawDoseInputs:
    """Read the exposure facts of one scan from its raw HDF5 file (read-only).

    Args:
        h5: The open scan file.
        technique: ``Flyscan``, ``StepScan``, ``SAXS`` or ``WAXS``.
    """
    from ..fx4support import CHAIN_FX4, detect_counting_chain

    raw = RawDoseInputs(technique=technique, chain=detect_counting_chain(h5))
    raw.energy_keV = (_num(h5, "/entry/instrument/monochromator/energy")
                      or _num(h5, "/entry/metadata/DCM_energy")
                      or _num(h5, "/entry/Metadata/monoE"))
    raw.formula = _text(h5, "/entry/sample/chemical_formula")
    raw.density = _num(h5, "/entry/sample/density")
    raw.exposure_time_s = _num(h5, "/entry/sample/exposure/xray_exposure_time")

    if technique == _FLY:
        raw.beam_width_mm = (_num(h5, "/entry/metadata/uslit_h_gap")
                             or _num(h5, "/entry/flyScan/uslit_h_gap"))
        raw.beam_height_mm = (_num(h5, "/entry/metadata/uslit_v_gap")
                              or _num(h5, "/entry/flyScan/uslit_v_gap"))
    elif technique == _STEP:
        for attr, name in (("beam_width_mm", "usaxs_slit_h_size"),
                           ("beam_height_mm", "usaxs_slit_v_size")):
            value = _num(h5, f"{_BASELINE}{name}/value_start")
            if value is None:
                value = _num(h5, f"{_BASELINE}{name}/value")
            setattr(raw, attr, value)
    else:
        raw.beam_width_mm = (_num(h5, "/entry/instrument/aperture/hsize")
                             or _num(h5, "/entry/Metadata/USAXSslitHap"))
        raw.beam_height_mm = (_num(h5, "/entry/instrument/aperture/vsize")
                              or _num(h5, "/entry/Metadata/USAXSslitVap"))

    if raw.chain != CHAIN_FX4:
        raw.notes.append("Scaler-chain file: the I0 chamber current is not recorded, so "
                         "only the dose per 10^12 ph/mm^2 is reported.")
        return raw

    if technique == _FLY:
        fly = "/entry/flyScan/"
        total = _array(h5, fly + "I0_total")
        sample_time = _num(h5, fly + "sample_time")
        current = _array(h5, fly + "I0_current")
        channel_time = _array(h5, fly + "channel_time")
        if total is not None and _positive(sample_time):
            raw.i0_charge_pA_s = float(np.nansum(total)) * sample_time
        elif current is not None and channel_time is not None:
            n = min(current.size, channel_time.size)
            raw.i0_charge_pA_s = float(np.nansum(current[:n] * channel_time[:n]))
        if channel_time is not None:
            raw.scan_time_s = float(np.nansum(channel_time))
    elif technique == _STEP:
        from ..convertUSAXS import _fx4StepCountTime

        i0 = _array(h5, "/entry/data/I0")
        if i0 is not None and i0.size:
            dwell = np.asarray(_fx4StepCountTime(h5, i0.size), dtype=float)
            raw.i0_charge_pA_s = float(np.nansum(i0 * dwell))
            raw.scan_time_s = float(np.nansum(dwell))
    else:
        current = _num(h5, "/entry/Metadata/I0_current")
        preset = _num(h5, "/entry/control/preset") or _num(h5, "/entry/Metadata/PresetTime")
        if current is not None and _positive(preset):
            raw.i0_charge_pA_s = current * preset
            raw.scan_time_s = preset
    if not (_positive(raw.i0_charge_pA_s) and _positive(raw.scan_time_s)):
        raw.notes.append("No usable I0 current and counting time in the file, so only the "
                         "dose per 10^12 ph/mm^2 is reported.")
        raw.i0_charge_pA_s = raw.scan_time_s = None
    return raw


# ---------------------------------------------------------------------------
# Ion chamber settings
# ---------------------------------------------------------------------------

def ion_chamber_settings(config: dict | None = None) -> dict[str, Any]:
    """Ion-chamber parameters: ION_CHAMBER_DEFAULTS updated with ``config['ion_chamber']``.

    ``config`` defaults to the site configuration (~/.matilda/config.json,
    already validated and merged over the defaults by ``matilda.config``).
    """
    if config is None:
        from ..config import SITE_CONFIG
        config = SITE_CONFIG
    settings = dict(ION_CHAMBER_DEFAULTS)
    settings.update({k: v for k, v in (config.get("ion_chamber") or {}).items()
                     if k in settings})
    return settings


# ---------------------------------------------------------------------------
# The dose
# ---------------------------------------------------------------------------

def _composition(raw: RawDoseInputs, formula: str | None, density: float | None):
    """(formula, density or None, assumed, warnings) from the parameters, the file, or water."""
    warnings: list[str] = []
    given = (formula or "").strip() or raw.formula
    rho = density if _positive(density) else (raw.density if _positive(raw.density) else None)
    if given:
        return given, rho, False, warnings
    warnings.append("Composition not given; water assumed.")
    return WATER_FORMULA, (rho if rho is not None else WATER_DENSITY), True, warnings


def _chemistry(formula: str, energy_keV: float, T: float, rho: float | None,
               d_mm: float | None, fluorescence_escape: bool):
    """radiation_dose_tables.measured_dose_inputs, or raises ValueError / ImportError.

    The fluorescence escape needs the beam's optical depth −ln T. When the
    measured T is above the theory threshold (or ≥ 1), the core calculates T
    from composition, density and thickness instead, so the escape uses that
    same calculated T (it is skipped only when T cannot be calculated either).
    """
    with _pywarnings.catch_warnings():
        # xraydb warns that Elam is unreliable below 500 eV: that only touches
        # the attenuation of light-element fluorescence lines (C, N, O K), which
        # are reabsorbed within micrometres either way. Keep the daemon log clean.
        _pywarnings.filterwarnings("ignore", message="Elam tables can be unreliable",
                                   category=UserWarning)
        return _chemistry_tables(formula, energy_keV, T, rho, d_mm, fluorescence_escape)


def _chemistry_tables(formula, energy_keV, T, rho, d_mm, fluorescence_escape):
    from . import radiation_dose_tables
    chem = radiation_dose_tables.measured_dose_inputs(
        formula, energy_keV, T if 0.0 < T < 1.0 else None,
        fluorescence_escape=fluorescence_escape)
    # Same condition as dose_from_measurement's switch to the theory path.
    theory_path = (math.isfinite(T) and T > radiation_dose.HIGH_TRANSMISSION_WARNING
                   and rho is not None and d_mm is not None)
    if theory_path and fluorescence_escape:
        T_theory = math.exp(-chem["mu_tot_over_rho"] * rho * d_mm * 0.1)
        if 0.0 < T_theory < 1.0:
            chem = radiation_dose_tables.measured_dose_inputs(
                formula, energy_keV, T_theory, fluorescence_escape=True)
    return chem


def compute_dose(raw: RawDoseInputs, transmission: float | None, thickness_mm: float | None, *,
                 formula: str | None = None, density: float | None = None,
                 fluorescence_escape: bool = True,
                 ion_chamber_config: dict[str, Any] | None = None) -> dict[str, Any]:
    """Dose provenance keys from the raw inputs and the reduction's T and thickness.

    Args:
        raw: :func:`read_raw_dose_inputs` result.
        transmission: Transmission the reduction used (incl. an override).
        thickness_mm: Thickness the reduction used [mm].
        formula: Chemical formula (or xraydb material name); overrides the file's.
        density: Bulk density in the beam [g/cm³]; overrides the file's.
        fluorescence_escape: Subtract the fluorescence leaving the sample.
        ion_chamber_config: :func:`ion_chamber_settings` result (site config
            when None).

    Returns:
        Flat dict of ``dose_*`` keys (None values are not written).
    """
    out: dict[str, Any] = {"dose_module_version": radiation_dose.__version__}
    warnings = list(raw.notes)

    E = raw.energy_keV
    if not _positive(E):
        out["dose_reason"] = "X-ray energy not found in the file."
        out["dose_warnings"] = _join(warnings)
        return out
    T = float(transmission) if transmission is not None else float("nan")
    d_mm = float(thickness_mm) if _positive(thickness_mm) else None

    used_formula, rho, assumed, comp_warnings = _composition(raw, formula, density)
    warnings += comp_warnings
    chem = None
    try:
        chem = _chemistry(used_formula, E, T, rho, d_mm, fluorescence_escape)
    except ImportError as exc:
        warnings.append(f"xraydb not available ({exc}); no composition-based dose.")
    except ValueError as exc:
        if assumed:
            warnings.append(f"Water tables failed: {exc}")
        else:
            warnings.append(f"Composition '{used_formula}' not usable ({exc}); water assumed.")
            used_formula, assumed = WATER_FORMULA, True
            rho = rho if rho is not None else WATER_DENSITY
            try:
                chem = _chemistry(used_formula, E, T, rho, d_mm, fluorescence_escape)
            except (ImportError, ValueError) as exc2:
                warnings.append(f"Water tables failed: {exc2}")
    if chem is not None:
        out["dose_composition"] = used_formula
        out["dose_composition_assumed"] = assumed
        out["absorbed_share"] = chem["mu_en_over_mu_tot"]
        out["fluorescence_escape_share"] = chem["fluorescence_escape_share"]
    out["dose_density"] = rho

    chem_kwargs = {} if chem is None else {
        "mu_tot_over_rho": chem["mu_tot_over_rho"],
        "mu_en_over_mu_tot": chem["mu_en_over_mu_tot"],
        "fluorescence_escape_share": chem["fluorescence_escape_share"]}

    # Per fluence: 1 ph/s/mm² for 1 s = 1 ph/mm²; needs no flux and no beam size.
    per = radiation_dose.dose_from_measurement(
        flux_ph_s=1.0, energy_keV=E, exposure_s=1.0, area_mm2=None, flux_is_per_mm2=True,
        transmission_measured=T, thickness_mm=d_mm, density=rho, **chem_kwargs)
    if not per.computed:
        out["dose_reason"] = per.reason
        out["dose_warnings"] = _join(warnings)
        return out
    out["dose_method"] = per.method
    out["dose_transmission"] = per.transmission
    out["dose_per_1e12_ph_mm2"] = _scaled(per.dose_Gy)
    out["dose_upper_per_1e12_ph_mm2"] = _scaled(per.dose_upper_Gy)
    out["energy_density_per_1e12_ph_mm2"] = _scaled(per.energy_density_J_cm3)
    warnings += per.warnings

    reported_as = ("estimate" if per.dose_Gy is not None
                   else "upper_bound" if per.dose_upper_Gy is not None else None)
    if assumed and chem is not None and d_mm is not None and 0.0 < T < 1.0:
        mu_apparent = -math.log(T) / (d_mm * 0.1)
        mu_water = chem["mu_tot_over_rho"] * WATER_DENSITY
        ratio = mu_apparent / mu_water if mu_water > 0 else float("inf")
        if ratio > WATER_GUARD_RATIO:
            reported_as = "lower_bound"
            warnings.append(
                f"Sample absorbs {ratio:.3g}x more than water (apparent mu "
                f"{mu_apparent:.3g} 1/cm): the water assumption underestimates the dose "
                f"about {ratio:.3g}x. Give the chemical formula. The energy per volume "
                f"involves no assumption.")
    out["dose_reported_as"] = reported_as

    # Absolute: photons from the I0 charge through the ion-chamber model.
    if raw.i0_charge_pA_s is not None and raw.scan_time_s is not None:
        settings = ion_chamber_settings() if ion_chamber_config is None else ion_chamber_config
        _absolute(out, warnings, raw, settings, T, d_mm, rho, chem_kwargs)

    out["dose_warnings"] = _join(warnings)
    return out


def _join(warnings: list[str]) -> str | None:
    """Warnings as one text (each is a sentence), duplicates dropped; None when empty."""
    return " ".join(dict.fromkeys(w.strip() for w in warnings if w.strip())) or None


def _scaled(value: float | None) -> float | None:
    return None if value is None else value * PER_FLUENCE


def _absolute(out, warnings, raw, settings, T, d_mm, rho, chem_kwargs) -> None:
    W, H = raw.beam_width_mm, raw.beam_height_mm
    if not (_positive(W) and _positive(H)):
        warnings.append("Beam size (USAXS slits) not found: no absolute dose.")
        return
    area = radiation_dose.beam_area_mm2(W, H)
    chamber = {k: v for k, v in settings.items() if k != "dark_pA"}
    try:
        per_pA = ion_chamber.photons_per_pA(raw.energy_keV, **chamber)[1]
    except (TypeError, ValueError) as exc:
        warnings.append(f"Ion-chamber model failed ({exc}): no absolute dose.")
        return
    mean_pA = raw.i0_charge_pA_s / raw.scan_time_s - float(settings.get("dark_pA") or 0.0)
    if not mean_pA > 0:
        warnings.append("I0 current not above the dark current: no absolute dose.")
        return
    if _positive(raw.exposure_time_s):
        exposure, source = float(raw.exposure_time_s), TIME_SOURCE_EXPOSURE
    else:
        exposure, source = float(raw.scan_time_s), TIME_SOURCE_SCAN
    flux = mean_pA * per_pA
    res = radiation_dose.dose_from_measurement(
        flux_ph_s=flux, energy_keV=raw.energy_keV, exposure_s=exposure, area_mm2=area,
        transmission_measured=T, thickness_mm=d_mm, density=rho, **chem_kwargs)
    if not res.computed:
        warnings.append(f"Absolute dose not computed: {res.reason}")
        return
    out.update({
        "dose_Gy": res.dose_Gy,
        "dose_upper_Gy": res.dose_upper_Gy,
        "energy_density_J_cm3": res.energy_density_J_cm3,
        "dose_rate_Gy_s": res.dose_rate_Gy_s if res.dose_rate_Gy_s is not None
        else res.dose_rate_upper_Gy_s,
        "dose_flux_ph_s": flux,
        "dose_photons": flux * exposure,
        "dose_beam_area_mm2": area,
        "dose_exposure_s": exposure,
        "dose_time_source": source,
        "dose_flux_model": ion_chamber.describe(**chamber),
    })


def dose_provenance(path: str, filename: str, technique: str, provenance: dict, *,
                    formula: str | None = None, density: float | None = None,
                    fluorescence_escape: bool = True) -> dict[str, Any]:
    """Dose keys for a reduction that just ran; never raises.

    Args:
        path, filename: The raw scan file (opened read-only; call this after
            the converter has closed its own handle).
        technique: ``Flyscan``, ``StepScan``, ``SAXS`` or ``WAXS``.
        provenance: The reduction's provenance (``transmission_used``,
            ``thickness_used``).
        formula, density: The ``sample_formula`` / ``sample_density``
            reduction parameters (None = the file's values).
        fluorescence_escape: Subtract escaping fluorescence (default on).

    Returns:
        ``dose_*`` keys to merge into the provenance; on any failure only
        ``dose_reason`` (and a logged warning).
    """
    try:
        with h5py.File(os.path.join(path, filename), "r") as h5:
            raw = read_raw_dose_inputs(h5, technique)
        return compute_dose(raw, provenance.get("transmission_used"),
                            provenance.get("thickness_used"), formula=formula,
                            density=density, fluorescence_escape=fluorescence_escape)
    except Exception as exc:  # noqa: BLE001 - the dose must never break a reduction
        logger.warning(f"{filename}: radiation dose not computed ({type(exc).__name__}: {exc})")
        return {"dose_reason": f"dose calculation failed: {type(exc).__name__}: {exc}"}


def add_dose_to_sample(Sample: dict, path: str, filename: str, *,
                       formula: str | None = None, density: float | None = None) -> None:
    """Merge the dose keys into ``Sample["provenance"]`` when a calibrated result exists.

    Called by the converters just before ``saveNXcanSAS``. A Sample without
    provenance (no blank, blank file, failed calibration) is left untouched.
    """
    prov = Sample.get("provenance")
    if not prov:
        return
    prov.update(dose_provenance(path, filename, prov.get("technique", ""), prov,
                                formula=formula, density=density))


# ---------------------------------------------------------------------------
# One-line summary (GUI status line, MCP listings)
# ---------------------------------------------------------------------------

def _gray(value: float) -> str:
    if value >= 1e6:
        return f"{value / 1e6:.3g} MGy"
    if value >= 1e3:
        return f"{value / 1e3:.3g} kGy"
    return f"{value:.3g} Gy"


def dose_summary(provenance: dict | None) -> dict[str, Any] | None:
    """The few dose keys a person or an agent wants first; None when no dose was recorded."""
    prov = provenance or {}
    if not any(k.startswith("dose_") for k in prov):
        return None
    keys = ("dose_Gy", "dose_upper_Gy", "dose_per_1e12_ph_mm2", "dose_reported_as",
            "dose_method", "dose_composition", "dose_composition_assumed", "dose_exposure_s",
            "dose_reason", "dose_warnings")
    return {k: prov[k] for k in keys if prov.get(k) is not None}


def dose_summary_text(provenance: dict | None) -> str | None:
    """E.g. ``"dose 17.4 kGy (upper 26.8 kGy), water assumed"``; None when nothing recorded."""
    prov = provenance or {}
    if prov.get("dose_reason") and not prov.get("dose_method"):
        return "dose not computed"
    reported = prov.get("dose_reported_as")
    prefix = "dose ≥ " if reported == "lower_bound" else "dose "
    if prov.get("dose_Gy") is not None:
        text = prefix + _gray(float(prov["dose_Gy"]))
        if prov.get("dose_upper_Gy") is not None:
            text += f" (upper {_gray(float(prov['dose_upper_Gy']))})"
    elif prov.get("dose_upper_Gy") is not None:
        text = f"dose ≤ {_gray(float(prov['dose_upper_Gy']))}"
    elif prov.get("dose_per_1e12_ph_mm2") is not None:
        text = prefix + f"{_gray(float(prov['dose_per_1e12_ph_mm2']))} per 1e12 ph/mm²"
    elif prov.get("energy_density_J_cm3") is not None:
        text = f"absorbed energy {float(prov['energy_density_J_cm3']):.3g} J/cm³"
    else:
        return None
    if prov.get("dose_composition_assumed"):
        text += ", water assumed"
    return text

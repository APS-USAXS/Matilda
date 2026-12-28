"""Photon flux from the I0 ion-chamber current (APS 12-ID-E USAXS).

Port of Igor ``IonChamber3.3.ipf`` (SAXS_IgorCode, ``User Procedures/Indra 2``,
version 3.4; Jon Tischler, ORNL, with the current (pA) input of Jan Ilavsky
2026-10). The same calculator runs in EPICS, and the beamline staff know its
numbers, so the polynomial cross-section fits, densities and work functions
are copied **verbatim**: do not "modernise" them here (plans/radiation_dose.md
§4a, decision D6).

Physics (Igor ``photonFromCurrent``, ``Io_ionChamberCurrent``,
``IonChamber_detector``)::

    Φ_before = I / (e·E) / R(E)
    R(E)     = (1 − exp(−μ_ph·L_active)) · Σ(μ_ph,i / W_i) / μ_ph     [1/eV]
    Φ_before ×= exp(μ_gas·L_dead,front) · exp(μ_kapton·t_kapton,front)
    Φ_sample = Φ_before · exp(−μ_gas·(L_front + L_active + L_rear))
                        · exp(−μ_kapton·(t_front + t_rear)) · exp(−μ_air·L_air)

μ_ph is the photoabsorption part only (McMaster-style polynomial fits);
μ_gas, μ_kapton and μ_air are the total μ (photo + coherent + Compton).

One deliberate difference from Igor: ``ionChamberGasResponse`` compares
``ln(E)`` with the Ar K edge in keV (``if (E1>edgeAr)``), so for argon and air
fills below 24.6 keV it uses the below-edge argon fit. Here the energy itself
is compared with 3.202 keV, as Igor's ``absAr()`` does. N₂ (our fill) does not
use that branch, so N₂ results are identical to the Igor panel.

Known systematic (plans/radiation_dose.md §4a, D6): against modern tables
the model probably gives a flux 15–20 % too high at 21 keV (McMaster N
photoabsorption ~11 % low, W(N₂) = 36.3 eV vs 34.8 eV, no Compton deposition).

Matilda-owned (not vendored from pyIrena): the chamber is specific to this
instrument. numpy only.
"""

from __future__ import annotations

import math
from collections.abc import Mapping

# Igor's elementary charge (CODATA 1998), kept so the numbers match the panel.
ELECTRON_CHARGE_C = 1.602176462e-19

#: Ar K edge used by the argon fits [keV].
AR_K_EDGE_KEV = 3.202

#: Model label written to the provenance (``dose_flux_model``).
MODEL_NAME = "Igor IonChamber 3.4"

# Gas ids of the Igor code; names accepted here.
GASES = ("He", "N2", "Ar", "air", "CO2")

# --- polynomial fits ln(σ) = a0 + a1·lnE + a2·lnE² + a3·lnE³  (Igor abs*) -----------
# (photo, coherent, Compton) coefficients and the conversion factor ("conv",
# atomic mass / 0.6022) that turns the fit into a mass coefficient [cm²/g].
_ABS = {
    "H": (1.674,
          (2.44964E+00, -3.34953E+00, -4.71370E-02, 7.09962E-03),
          (-1.19075E-01, -9.37086E-01, -2.00538E-01, 1.06587E-02),
          (-2.15772E+00, 1.32685E+00, -3.05620E-01, 1.85025E-02)),
    "He": (6.647,
           (6.06488E+00, -3.29055E+00, -1.07256E-01, 1.44465E-02),
           (1.04768E+00, -8.51805E-02, -4.03527E-01, 2.69398E-02),
           (-2.56357E+00, 2.02536E+00, -4.48710E-01, 2.79691E-02)),
    "Be": (14.96,
           (9.04511E+00, -2.83487E+00, -2.10021E-01, 2.29526E-02),
           (2.00860E+00, -4.61920E-02, -3.37018E-01, 1.86939E-02),
           (-6.90079E-01, 9.46448E-01, -1.71142E-01, 6.51413E-03)),
    "C": (19.94,
          (1.06879E+01, -2.71400E+00, -2.00530E-01, 2.07248E-02),
          (3.10861E+00, -2.60580E-01, -2.71974E-01, 1.35181E-02),
          (-9.82878E-01, 1.46693E+00, -2.93743E-01, 1.56005E-02)),
    "N": (23.26,
          (1.12765E+01, -2.65400E+00, -2.00445E-01, 2.00765E-02),
          (3.47760E+00, -2.15762E-01, -2.88874E-01, 1.51312E-02),
          (-1.23693E+00, 1.74510E+00, -3.54660E-01, 1.98705E-02)),
    "O": (26.57,
          (1.17130E+01, -2.57229E+00, -2.05893E-01, 1.99244E-02),
          (3.77239E+00, -1.48539E-01, -3.07124E-01, 1.67303E-02),
          (-1.73679E+00, 2.17686E+00, -4.49050E-01, 2.64733E-02)),
}
# Argon: photoabsorption above / below the K edge, then coherent, Compton.
_AR_CONV = 66.32
_AR_PHOTO_ABOVE = (1.39491E+01, -1.82276E+00, -3.28827E-01, 2.74382E-02)
_AR_PHOTO_BELOW = (1.22960E+01, -2.63279E+00, -7.36600E-02, 0.0)
_AR_COH = (5.21079E+00, 1.35618E-01, -3.47214E-01, 1.84333E-02)
_AR_COMPTON = (-6.82105E-01, 1.74279E+00, -3.17646E-01, 1.56467E-02)

# Partial densities [g/cm³] of the absorbers (Igor ``absorb``).
_MATERIALS = {
    "He": {"He": 0.0001785},
    "N2": {"N": 0.00125},
    "Ar": {"Ar": 0.001784},
    "air": {"N": 0.000922, "O": 0.000266, "Ar": 1.66E-5},   # 79 % N2, 20 % O2, 1 % Ar
    "Be": {"Be": 1.848},
    "kapton": {"C": 0.981, "H": 0.037, "O": 0.297, "N": 0.105},  # C22H10O5N2, 1.42 g/cm³
    "CO2": {"C": 0.0005396, "O": 0.0014374},
}


def _fit(a, lnE: float) -> float:
    return math.exp(a[0] + a[1] * lnE + a[2] * lnE**2 + a[3] * lnE**3)


def mass_attenuation(element: str, energy_keV: float) -> float:
    """Total mass attenuation coefficient [cm²/g] of an element (Igor ``absH`` … ``absAr``).

    Elements: H, He, Be, C, N, O, Ar.
    """
    lnE = math.log(energy_keV)
    if element == "Ar":
        photo = _fit(_AR_PHOTO_ABOVE if energy_keV > AR_K_EDGE_KEV else _AR_PHOTO_BELOW, lnE)
        return (photo + _fit(_AR_COH, lnE) + _fit(_AR_COMPTON, lnE)) / _AR_CONV
    conv, a, b, c = _ABS[element]
    return (_fit(a, lnE) + _fit(b, lnE) + _fit(c, lnE)) / conv


def linear_attenuation(material: str, energy_keV: float) -> float:
    """Total linear attenuation coefficient [1/cm] (Igor ``absorb``).

    Materials: He, N2, Ar, air, Be, kapton, CO2 (gases at 1 atm).
    """
    parts = _MATERIALS[material]
    return sum(rho * mass_attenuation(el, energy_keV) for el, rho in parts.items())


def _gas_fill(gas: str | Mapping[str, float]) -> dict[str, float]:
    """Gas fill as ``{gas: partial pressure in atm}``; a name means 1 atm of it."""
    fill = {gas: 1.0} if isinstance(gas, str) else dict(gas)
    if not fill:
        raise ValueError("Empty ion-chamber gas fill.")
    for name, frac in fill.items():
        if name not in GASES:
            raise ValueError(f"Unknown ion-chamber gas {name!r}; one of {GASES}.")
        if not (math.isfinite(float(frac)) and float(frac) > 0):
            raise ValueError(f"Partial pressure of {name} must be positive (got {frac!r}).")
    return {k: float(v) for k, v in fill.items()}


def gas_linear_attenuation(gas: str | Mapping[str, float], energy_keV: float) -> float:
    """Total μ [1/cm] of the fill gas (Igor ``muOfList``)."""
    return sum(frac * linear_attenuation(name, energy_keV)
               for name, frac in _gas_fill(gas).items())


def gas_response(active_cm: float, gas: str | Mapping[str, float], energy_keV: float) -> float:
    """Ion pairs per eV of beam energy entering the active length [1/eV].

    Igor ``ionChamberGasResponse``: (absorbed fraction) / (effective work
    function), from the photoabsorption part of μ only. Work functions:
    He 29.6, N₂ 36.3, Ar 24.4, CO₂ 35.36 eV.
    """
    lnE = math.log(energy_keV)
    conv_he, conv_n = 6.647, 23.26
    ar_photo = _fit(_AR_PHOTO_ABOVE if energy_keV > AR_K_EDGE_KEV else _AR_PHOTO_BELOW, lnE)
    n_photo = _fit(_ABS["N"][1], lnE)
    o_photo = _fit(_ABS["O"][1], lnE)
    photo_sum = 0.0
    work_photo = 0.0
    for name, frac in _gas_fill(gas).items():
        if name == "He":
            terms = [(_fit(_ABS["He"][1], lnE) * 0.0001785 / conv_he, 29.6)]
        elif name == "N2":
            terms = [(n_photo * 0.00125 / conv_n, 36.3)]
        elif name == "Ar":
            terms = [(ar_photo * 0.001784 / _AR_CONV, 24.4)]
        elif name == "air":
            # Igor divides O by convN too ("should use convO here"); kept verbatim.
            terms = [(n_photo * 0.000922 / conv_n, 36.3),
                     (o_photo * 0.000266 / conv_n, 36.3),
                     (ar_photo * 1.66E-5 / _AR_CONV, 24.4)]
        else:  # CO2, same verbatim convN quirk
            mu = (_fit(_ABS["C"][1], lnE) * 0.0005396 + o_photo * 0.0014374) / conv_n
            terms = [(mu, 35.36)]
        for mu_ph, work in terms:
            photo_sum += mu_ph * frac
            work_photo += mu_ph * frac / work
    return (1.0 - math.exp(-photo_sum * active_cm)) * work_photo / photo_sum


def photons_per_pA(energy_keV: float, *, gas: str | Mapping[str, float] = "N2",
                   active_mm: float = 60.0, dead_front_mm: float = 17.5,
                   dead_rear_mm: float = 17.5, kapton_front_in: float = 0.001,
                   kapton_rear_in: float = 0.001, air_path_mm: float = 0.0) -> tuple[float, float]:
    """Flux per pA of net chamber current: (before the chamber, on the sample) [ph/s/pA].

    The flux is linear in the current, so the number of photons on the
    sample is ``photons_per_pA(...)[1] × Σ Iᵢ·tᵢ`` (the I0 charge in pA·s).
    Arguments as :func:`flux_from_ion_chamber_current`.
    """
    E = float(energy_keV)
    if not (math.isfinite(E) and E > 0):
        raise ValueError(f"Energy must be a positive number (got {energy_keV!r}).")
    for name, value in (("active_mm", active_mm), ("dead_front_mm", dead_front_mm),
                        ("dead_rear_mm", dead_rear_mm), ("kapton_front_in", kapton_front_in),
                        ("kapton_rear_in", kapton_rear_in), ("air_path_mm", air_path_mm)):
        if not (math.isfinite(float(value)) and float(value) >= 0):
            raise ValueError(f"{name} must be >= 0 (got {value!r}).")
    if not active_mm > 0:
        raise ValueError("active_mm must be positive.")
    amps = 1e-12
    before = amps / (ELECTRON_CHARGE_C * E * 1000.0) / gas_response(active_mm / 10.0, gas, E)
    mu_gas = gas_linear_attenuation(gas, E)
    mu_kapton = linear_attenuation("kapton", E)
    before *= math.exp(mu_gas * dead_front_mm / 10.0)
    before *= math.exp(mu_kapton * kapton_front_in * 2.54)
    total_gas_cm = (dead_front_mm + active_mm + dead_rear_mm) / 10.0
    on_sample = before * math.exp(-mu_gas * total_gas_cm) \
        * math.exp(-mu_kapton * (kapton_front_in + kapton_rear_in) * 2.54) \
        * math.exp(-linear_attenuation("air", E) * air_path_mm / 10.0)
    return before, on_sample


def flux_from_ion_chamber_current(current_pA: float, energy_keV: float, *,
                                  gas: str | Mapping[str, float] = "N2",
                                  active_mm: float = 60.0, dead_front_mm: float = 17.5,
                                  dead_rear_mm: float = 17.5, kapton_front_in: float = 0.001,
                                  kapton_rear_in: float = 0.001, air_path_mm: float = 0.0,
                                  dark_pA: float = 0.0) -> tuple[float, float]:
    """Photon flux from the mean ion-chamber current (Igor "Ion Chamber (current, pA)").

    Args:
        current_pA: Mean chamber current [pA] (the FX4 ``I0_current``).
        energy_keV: Photon energy [keV].
        gas: Fill gas at 1 atm (``"N2"``, ``"He"``, ``"Ar"``, ``"air"``,
            ``"CO2"``), or a mixture ``{gas: partial pressure in atm}``.
        active_mm: Active (collecting) length [mm].
        dead_front_mm, dead_rear_mm: Dead gas length before / after the
            active region [mm].
        kapton_front_in, kapton_rear_in: Kapton window thicknesses [inch].
        air_path_mm: Air between the chamber and the sample [mm].
        dark_pA: Dark current subtracted from ``current_pA`` [pA].

    Returns:
        ``(flux_before_chamber, flux_on_sample)`` [ph/s]; (0, 0) when the
        net current is not positive (as the Igor panel does).
    """
    net = float(current_pA) - float(dark_pA)
    if not (math.isfinite(net) and net > 0):
        return 0.0, 0.0
    before, on_sample = photons_per_pA(
        energy_keV, gas=gas, active_mm=active_mm, dead_front_mm=dead_front_mm,
        dead_rear_mm=dead_rear_mm, kapton_front_in=kapton_front_in,
        kapton_rear_in=kapton_rear_in, air_path_mm=air_path_mm)
    return net * before, net * on_sample


def describe(*, gas: str | Mapping[str, float] = "N2", active_mm: float = 60.0,
             dead_front_mm: float = 17.5, dead_rear_mm: float = 17.5,
             air_path_mm: float = 0.0, **_ignored) -> str:
    """Short model label for the provenance, e.g. ``"Igor IonChamber 3.4, N2, 60/17.5/17.5 mm"``."""
    fill = gas if isinstance(gas, str) else "+".join(f"{v:g}{k}" for k, v in gas.items())
    text = f"{MODEL_NAME}, {fill}, {active_mm:g}/{dead_front_mm:g}/{dead_rear_mm:g} mm"
    if air_path_mm:
        text += f", air {air_path_mm:g} mm"
    return text

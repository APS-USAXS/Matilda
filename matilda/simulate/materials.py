"""Sample transmission from composition, at the blank's energy.

T = exp(−μ·d), with μ from the Chantler tables through the radiation-dose
tables Matilda already carries (``matilda.dose.radiation_dose_tables``,
vendored from pyIrena; xraydb imported lazily). The optimum thickness for
the scattered signal ∝ d·exp(−μd) is d = 1/μ, where T = 1/e.

Core module: numpy (+ xraydb, lazily), no Qt.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


@dataclass
class Attenuation:
    """Linear attenuation of one sample composition at one energy.

    Attributes:
        mu_per_cm: Linear attenuation coefficient [1/cm].
        density: Density used [g/cm³].
        formula: The formula used (an xraydb material name resolved to its formula).
        notes: Remarks for the user (e.g. a tabulated density was used).
    """

    mu_per_cm: float
    density: float
    formula: str
    notes: list[str] = field(default_factory=list)

    def transmission(self, thickness_mm: float) -> float:
        """T = exp(−μ·d) for a thickness in mm."""
        return float(np.exp(-self.mu_per_cm * thickness_mm * 0.1))

    @property
    def optimum_thickness_mm(self) -> float:
        """1/μ in mm: the thickness that maximises d·exp(−μd)."""
        return float(10.0 / self.mu_per_cm) if self.mu_per_cm > 0 else float("inf")


def attenuation(formula: str, density: float | None, energy_keV: float) -> Attenuation:
    """μ of a sample from its formula (or xraydb material name) and density.

    Args:
        formula: Chemical formula (``"SiO2"``, ``"C8H8"``) or xraydb material
            name (``"kapton"``).
        density: Density of the sample *in the beam* [g/cm³] (a powder's
            packing density, not the crystal's). None is allowed only for an
            xraydb material name, whose tabulated bulk density is then used
            and said so in ``notes``.
        energy_keV: X-ray energy [keV].

    Raises:
        ValueError: Bad formula, missing density, or an energy outside the tables.
    """
    from ..dose.radiation_dose_tables import mu_chantler, partial_densities, resolve_material

    weights, tabulated, used_formula = resolve_material(formula)
    notes: list[str] = []
    if density is None:
        if tabulated is None:
            raise ValueError(f"Density is needed to compute the transmission of {formula!r}.")
        density = tabulated
        notes.append(f"Used the tabulated bulk density of {formula!r}, {tabulated:g} g/cm³; "
                     "a powder or porous sample is less dense.")
    if not density > 0:
        raise ValueError(f"Density must be positive (got {density}).")
    mu = mu_chantler(partial_densities(weights, float(density)), float(energy_keV))
    return Attenuation(mu_per_cm=float(mu), density=float(density), formula=used_formula,
                       notes=notes)

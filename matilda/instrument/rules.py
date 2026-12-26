"""One pure rule per instrument component.

Each rule takes the PV readings, its parameters from the instrument
definition (``rules.<component>`` in ``usaxs_12ide.json``) and a small shared
:class:`Context`, and returns :class:`~matilda.instrument.findings.Finding`
objects. Rules never touch EPICS, so they are tested with plain dicts.

Ported from aievaluator (``checks/beam.py``, ``energy.py``, ``flux.py`` and
``fitness.py``), with the two copies of the beam / energy / flux logic merged
into one and every threshold moved into the definition. Deliberate changes
(plans/instrument_checks.md, decisions D1–D3):

* undulator offset window −5 … +100 eV for every check (aievaluator's
  ``check_energy`` used 0 … 100, its fitness report −5 … 100);
* guard slits out of beam or at the alignment position are ``info``;
* hutch temperature and beam-in-hutch are ``info``;
* a PV that cannot be read gives ``unreadable``, never ``problem``.
"""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from typing import Any

from .findings import INFO, OK, PROBLEM, UNREADABLE, Finding


@dataclass(frozen=True)
class Context:
    """Values more than one rule needs.

    Attributes:
        mono_keV: Monochromator energy, or None when it could not be read.
        sr570: SR570 sensitivity maps from the definition (``sr570``).
    """

    mono_keV: float | None = None
    sr570: Mapping[str, Any] = field(default_factory=dict)


class Readings:
    """PV readings by logical key (``ring_current``, ...), with safe accessors."""

    def __init__(self, by_key: Mapping[str, Mapping[str, Any]]):
        self._by_key = by_key

    def pv(self, key: str) -> str:
        reading = self._by_key.get(key)
        return reading["pv"] if reading else key

    def pvs(self, keys: Sequence[str]) -> tuple[str, ...]:
        return tuple(self.pv(k) for k in keys)

    def problem(self, key: str) -> str | None:
        """Why ``key`` cannot be used as a number, or None when it can."""
        reading = self._by_key.get(key)
        if reading is None:
            return "not read"
        if not reading.get("connected"):
            return reading.get("error") or "not connected"
        if reading.get("error"):
            return reading["error"]
        value = reading.get("value")
        if value is None:
            return "no value"
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            return f"not a number ({value!r})"
        if not math.isfinite(value):
            # NaN passed every "below / above / else OK" rule as OK (M7).
            return f"not a finite number ({value!r})"
        if reading.get("severity") == 3:
            # EPICS INVALID alarm: the last value is not to be trusted (M7).
            return "INVALID alarm"
        return None

    def number(self, key: str) -> float:
        """The value as float; call only after :meth:`problem` returned None."""
        return float(self._by_key[key]["value"])


def _unreadable(r: Readings, component: str, item: str, keys: Sequence[str]) -> Finding | None:
    """An ``unreadable`` finding naming every unusable PV, or None if all are usable."""
    reasons = [f"{r.pv(k)} ({why})" for k in keys if (why := r.problem(k))]
    if not reasons:
        return None
    return Finding(component, item, UNREADABLE, "Cannot read " + ", ".join(reasons),
                   pvs=r.pvs(keys))


def _flag(ok: bool) -> str:
    return OK if ok else PROBLEM


# ---------------------------------------------------------------------------
# Front end
# ---------------------------------------------------------------------------

def ring(r: Readings, p: Mapping, ctx: Context) -> list[Finding]:
    keys = ("ring_current",)
    if f := _unreadable(r, "ring", "current", keys):
        return [f]
    mA, low = r.number("ring_current"), p["min_current_mA"]
    good = mA >= low
    message = (f"Ring current {mA:.2f} mA" if good
               else f"Ring current {mA:.2f} mA is below {low:g} mA; the beam may be off")
    return [Finding("ring", "current", _flag(good), message, round(mA, 3),
                    f">= {low:g} mA", r.pvs(keys))]


def undulator(r: Readings, p: Mapping, ctx: Context) -> list[Finding]:
    findings = []
    keys = ("und_energy",)
    if f := _unreadable(r, "undulator", "energy_setpoint", keys):
        findings.append(f)
        und = None
    else:
        und = r.number("und_energy")
        findings.append(Finding("undulator", "energy_setpoint", INFO,
                                f"Undulator energy setpoint {und:.4f} keV", round(und, 4),
                                pvs=r.pvs(keys)))
    findings.append(_undulator_offset(r, p, ctx, und))
    findings.append(_undulator_harmonic(r, p, ctx))
    return findings


def _undulator_offset(r: Readings, p: Mapping, ctx: Context, und: float | None) -> Finding:
    lo, hi = p["offset_min_eV"], p["offset_max_eV"]
    limits = f"{lo:+g} … {hi:+g} eV above the mono energy"
    pvs = r.pvs(("und_energy", "mono_energy"))
    if und is None or ctx.mono_keV is None:
        missing = "undulator setpoint" if und is None else "mono energy"
        return Finding("undulator", "offset_from_mono", UNREADABLE,
                       f"Offset from mono not checked: {missing} not readable", None, limits, pvs)
    offset = (und - ctx.mono_keV) * 1000.0
    if offset < lo:
        message = (f"Undulator {offset:+.1f} eV from the mono energy, below the mono; "
                   f"energies mismatched, low flux likely")
    elif offset > hi:
        message = (f"Undulator {offset:+.1f} eV above the mono energy, more than {hi:g} eV; "
                   f"undulator may not be tuned to this energy, low flux likely")
    else:
        message = f"Undulator {offset:+.1f} eV from the mono energy"
    return Finding("undulator", "offset_from_mono", _flag(lo <= offset <= hi), message,
                   round(offset, 1), limits, pvs)


def _undulator_harmonic(r: Readings, p: Mapping, ctx: Context) -> Finding:
    keys = ("und_harmonic",)
    if f := _unreadable(r, "undulator", "harmonic", keys):
        return f
    harmonic = int(r.number("und_harmonic"))
    pvs = r.pvs(("und_harmonic", "mono_energy"))
    if ctx.mono_keV is None:
        return Finding("undulator", "harmonic", UNREADABLE,
                       f"Harmonic {harmonic} not checked: mono energy not readable",
                       harmonic, pvs=pvs)
    band = next((b for b in p["harmonic_bands"]
                 if b["below_keV"] is None or ctx.mono_keV < b["below_keV"]), None)
    if band is None:
        return Finding("undulator", "harmonic", UNREADABLE,
                       f"No harmonic band in the instrument definition covers "
                       f"{ctx.mono_keV:.3f} keV", harmonic, pvs=pvs)
    allowed = list(band["allowed"])
    names = " or ".join(str(a) for a in allowed)
    limits = f"harmonic {names} at {ctx.mono_keV:.2f} keV"
    if harmonic in allowed:
        return Finding("undulator", "harmonic", OK,
                       f"Harmonic {harmonic}, correct for {ctx.mono_keV:.2f} keV",
                       harmonic, limits, pvs)
    return Finding("undulator", "harmonic", PROBLEM,
                   f"Harmonic {harmonic} is wrong for {ctx.mono_keV:.2f} keV (expected "
                   f"{names}); low flux likely", harmonic, limits, pvs)


def a_shutter(r: Readings, p: Mapping, ctx: Context) -> list[Finding]:
    findings = []
    enabled = None
    keys = ("a_shutter_enable",)
    if f := _unreadable(r, "a_shutter", "enable", keys):
        findings.append(f)
    else:
        enabled = int(r.number("a_shutter_enable")) == 1
        findings.append(Finding("a_shutter", "enable", _flag(enabled),
                                "A-shutter enabled" if enabled else "A-shutter is disabled",
                                int(r.number("a_shutter_enable")), "1 (enabled)",
                                r.pvs(keys)))
    keys = ("a_shutter_ready",)
    if f := _unreadable(r, "a_shutter", "beam_ready", keys):
        findings.append(f)
    else:
        value = int(r.number("a_shutter_ready"))
        if value == 1:
            message = "A-shutter open (auto-opener, canted beamline)"
        elif enabled:
            message = ("A-shutter enabled but not open; possible EPS problem "
                       "if this persists for more than 60 s")
        else:
            message = "A-shutter not passing beam"
        findings.append(Finding("a_shutter", "beam_ready", _flag(value == 1), message, value,
                                "1 (open)", r.pvs(keys)))
    return findings


def wbs(r: Readings, p: Mapping, ctx: Context) -> list[Finding]:
    """White-beam slits, the first optical element after the A-shutter."""
    findings = []
    keys = ("wbs_h_center", "wbs_v_center")
    if f := _unreadable(r, "wbs", "centers", keys):
        findings.append(f)
    else:
        hc, vc, limit = r.number("wbs_h_center"), r.number("wbs_v_center"), p["center_max_abs_mm"]
        good = abs(hc) <= limit and abs(vc) <= limit
        message = f"Centers H {hc:+.3f} mm, V {vc:+.3f} mm" + ("" if good else "; off axis")
        findings.append(Finding("wbs", "centers", _flag(good), message,
                                {"h_mm": round(hc, 3), "v_mm": round(vc, 3)},
                                f"within ±{limit:g} mm", r.pvs(keys)))
    keys = ("wbs_h_size", "wbs_v_size")
    if f := _unreadable(r, "wbs", "size", keys):
        findings.append(f)
    else:
        hs, vs = r.number("wbs_h_size"), r.number("wbs_v_size")
        size = f"H {hs:.3f} × V {vs:.3f} mm"
        limits = (f"H {p['h_size_min_mm']:g}–{p['h_size_max_mm']:g} mm, "
                  f"V {p['v_size_min_mm']:g}–{p['v_size_max_mm']:g} mm")
        if hs > p["h_size_max_mm"] or vs > p["v_size_max_mm"]:
            status, message = PROBLEM, (f"Size {size} exceeds the heat-load limit; "
                                        f"verify with beamline staff")
        elif hs < p["h_size_min_mm"] or vs < p["v_size_min_mm"]:
            status, message = PROBLEM, f"Size {size} is unusually small; low flux likely"
        else:
            status, message = OK, f"Size {size} (typical USAXS H 0.6 × V 0.8 mm)"
        findings.append(Finding("wbs", "size", status, message,
                                {"h_mm": round(hs, 3), "v_mm": round(vs, 3)}, limits,
                                r.pvs(keys)))
    return findings


def mirror(r: Readings, p: Mapping, ctx: Context) -> list[Finding]:
    """Mirror stripe from the table Y position, checked against the mono energy.

    |Y| < si_half_width_mm → Si (up to si_max_keV); Y at or above +half width →
    Pt; at or below −half width → Rh (both for higher energies).
    """
    keys = ("mirror_y",)
    if f := _unreadable(r, "mirror", "stripe", keys):
        return [f]
    y, half, si_max = r.number("mirror_y"), p["si_half_width_mm"], p["si_max_keV"]
    if abs(y) < half:
        stripe, for_low = "Si", True
    else:
        stripe, for_low = ("Pt" if y > 0 else "Rh"), False
    limits = f"Si (|Y| < {half:g} mm) up to {si_max:g} keV; Pt or Rh above"
    pvs = r.pvs(("mirror_y", "mono_energy"))
    value = {"y_mm": round(y, 2), "stripe": stripe}
    if ctx.mono_keV is None:
        return [Finding("mirror", "stripe", INFO,
                        f"Y {y:.2f} mm → {stripe} stripe (mono energy unknown, not compared)",
                        value, limits, pvs)]
    good = (ctx.mono_keV <= si_max) == for_low
    message = f"Y {y:.2f} mm → {stripe} stripe"
    if not good:
        message += f", which does not match the mono energy {ctx.mono_keV:.2f} keV"
    return [Finding("mirror", "stripe", _flag(good), message, value, limits, pvs)]


def mono(r: Readings, p: Mapping, ctx: Context) -> list[Finding]:
    keys = ("mono_energy",)
    if f := _unreadable(r, "mono", "energy", keys):
        return [f]
    energy = r.number("mono_energy")
    return [Finding("mono", "energy", OK, f"Monochromator energy {energy:.4f} keV",
                    round(energy, 4), pvs=r.pvs(keys))]


def slit3(r: Readings, p: Mapping, ctx: Context) -> list[Finding]:
    """Slit 3, four blades on the way to the hutch: V = top − bottom, H = outboard − inboard."""
    keys = ("slit3_top", "slit3_bottom", "slit3_inboard", "slit3_outboard")
    if f := _unreadable(r, "slit3", "opening", keys):
        return [f]
    top, bottom, inboard, outboard = (r.number(k) for k in keys)
    v, h, low = top - bottom, outboard - inboard, p["min_opening_mm"]
    good = v >= low and h >= low
    size = f"H {h:.3f} × V {v:.3f} mm"
    message = f"Opening {size}" + ("" if good else "; the beam may be clipped")
    value = {"h_mm": round(h, 3), "v_mm": round(v, 3), "top": top, "bottom": bottom,
             "inboard": inboard, "outboard": outboard}
    return [Finding("slit3", "opening", _flag(good), message, value,
                    f">= {low:g} × {low:g} mm", r.pvs(keys))]


def e_shutter(r: Readings, p: Mapping, ctx: Context) -> list[Finding]:
    keys = ("e_shutter_ready",)
    if f := _unreadable(r, "e_shutter", "beam_ready", keys):
        return [f]
    value = int(r.number("e_shutter_ready"))
    message = ("E-hutch shutter open" if value == 1
               else "E-hutch shutter closed; no beam in the experiment hutch")
    return [Finding("e_shutter", "beam_ready", _flag(value == 1), message, value, "1 (open)",
                    r.pvs(keys))]


def flux(r: Readings, p: Mapping, ctx: Context) -> list[Finding]:
    """Upstream diode counts, normalised to the reference SR570 sensitivity."""
    keys = ("flux_counts", "sens_num", "sens_unit")
    if f := _unreadable(r, "flux", "upstream", keys):
        return [f]
    raw = r.number("flux_counts")
    num_raw, unit_raw = int(r.number("sens_num")), int(r.number("sens_unit"))
    sr570 = ctx.sr570
    number = sr570["num_map"].get(str(num_raw))
    unit = sr570["unit_map"].get(str(unit_raw))
    if number is None or unit is None:
        return [Finding("flux", "upstream", UNREADABLE,
                        f"SR570 sensitivity encoding ({num_raw}, {unit_raw}) not recognised",
                        {"raw_counts_per_s": raw}, pvs=r.pvs(keys))]
    unit_label, nA_factor = unit
    reference = sr570["reference_nA_per_V"]
    nA_per_V = number * nA_factor
    normalized = raw * nA_per_V / reference
    no_beam, low = p["no_beam"], p["low_flux"]
    value = {"raw_counts_per_s": round(raw, 1), "sensitivity": f"{number} {unit_label}",
             "normalized_counts_per_s": round(normalized, 1)}
    limits = f">= {low:,.0f} counts/s normalised to {reference:g} nA/V"
    prefix = f"{normalized:,.0f} counts/s normalised ({raw:,.0f} at {number} {unit_label})"
    if normalized < no_beam:
        status, message = PROBLEM, f"Flux near zero, {prefix}: beam off or a shutter closed"
    elif normalized < low:
        status, message = PROBLEM, (f"Flux low, {prefix}: check shutters, undulator/mono "
                                    f"match, amplifier gain or filters")
    else:
        status, message = OK, (f"Flux normal, {prefix} (energy-specific ranges not "
                               f"calibrated yet)")
    return [Finding("flux", "upstream", status, message, value, limits, r.pvs(keys))]


# ---------------------------------------------------------------------------
# USAXS instrument
# ---------------------------------------------------------------------------

def usaxs_slits(r: Readings, p: Mapping, ctx: Context) -> list[Finding]:
    """Beam-defining slits: the beam size entering the USAXS optics."""
    findings = []
    keys = ("usaxs_h_center", "usaxs_v_center")
    if f := _unreadable(r, "usaxs_slits", "centers", keys):
        findings.append(f)
    else:
        hc, vc = r.number("usaxs_h_center"), r.number("usaxs_v_center")
        findings.append(Finding("usaxs_slits", "centers", INFO,
                                f"Centers H {hc:+.3f} mm, V {vc:+.3f} mm",
                                {"h_mm": round(hc, 3), "v_mm": round(vc, 3)},
                                pvs=r.pvs(keys)))
    keys = ("usaxs_h_size", "usaxs_v_size")
    if f := _unreadable(r, "usaxs_slits", "size", keys):
        findings.append(f)
        return findings
    hs, vs = r.number("usaxs_h_size"), r.number("usaxs_v_size")
    size = f"H {hs:.3f} × V {vs:.3f} mm"
    lo, hi = p["min_size_mm"], p["max_size_mm"]
    limits = f"{lo:g}–{hi:g} mm each way"
    if hs < lo or vs < lo:
        status, message = PROBLEM, f"Size {size} is below {lo:g} mm; misconfigured or blocked"
    elif hs > hi or vs > hi:
        status, message = PROBLEM, (f"Size {size} is above {hi:g} mm; verify intent "
                                    f"(radiography opens to about 1.5 mm)")
    else:
        status, message = OK, f"Size {size} ({_usaxs_slit_mode(hs, vs, p)})"
    findings.append(Finding("usaxs_slits", "size", status, message,
                            {"h_mm": round(hs, 3), "v_mm": round(vs, 3)}, limits, r.pvs(keys)))
    return findings


def _usaxs_slit_mode(hs: float, vs: float, p: Mapping) -> str:
    if hs <= p["saxs_max_mm"] and vs <= p["saxs_max_mm"]:
        return "SAXS/WAXS range"
    if p["usaxs_min_mm"] <= hs <= p["usaxs_max_mm"] and p["usaxs_min_mm"] <= vs <= p["usaxs_max_mm"]:
        return "USAXS range"
    if hs > p["usaxs_max_mm"] or vs > p["usaxs_max_mm"]:
        return "radiography / large-beam range"
    return "within the normal range"


def guard_slits(r: Readings, p: Mapping, ctx: Context) -> list[Finding]:
    """Guard slits after the M-stage crystals, before the sample.

    X position: below ``out_of_beam_below_mm`` the instrument is out of the
    beam (other experiments), within ±``alignment_half_width_mm`` it sees the
    direct beam (alignment), ``collect_min_mm``–``collect_max_mm`` is the USAXS
    data-collection position. The first two are ``info`` (decision D2); only a
    position outside all three is a problem.
    """
    findings = []
    keys = ("guard_x_pos",)
    if f := _unreadable(r, "guard_slits", "position", keys):
        findings.append(f)
    else:
        x = r.number("guard_x_pos")
        lo, hi = p["collect_min_mm"], p["collect_max_mm"]
        limits = (f"data collection {lo:g}–{hi:g} mm; alignment within "
                  f"±{p['alignment_half_width_mm']:g} mm; out of beam below "
                  f"{p['out_of_beam_below_mm']:g} mm")
        if x < p["out_of_beam_below_mm"]:
            status, message = INFO, f"X {x:.2f} mm: instrument out of the beam (other experiment)"
        elif abs(x) < p["alignment_half_width_mm"]:
            status, message = INFO, f"X {x:.2f} mm: direct beam / alignment position"
        elif lo <= x <= hi:
            status, message = OK, f"X {x:.2f} mm: USAXS data-collection position"
        else:
            status, message = PROBLEM, f"X {x:.2f} mm is outside every known position"
        findings.append(Finding("guard_slits", "position", status, message, round(x, 3),
                                limits, r.pvs(keys)))
    keys = ("guard_h_size", "guard_v_size")
    if f := _unreadable(r, "guard_slits", "size", keys):
        findings.append(f)
        return findings
    hs, vs = r.number("guard_h_size"), r.number("guard_v_size")
    size = f"H {hs:.3f} × V {vs:.3f} mm"
    lo, hi = p["min_size_mm"], p["max_size_mm"]
    if hs < lo or vs < lo:
        status, message = PROBLEM, f"Size {size} is below {lo:g} mm; may restrict the beam"
    elif hs > hi or vs > hi:
        status, message = PROBLEM, f"Size {size} is above {hi:g} mm; may pass scattered background"
    else:
        status, message = OK, f"Size {size} (typical 1.2 × 1.2 mm)"
    findings.append(Finding("guard_slits", "size", status, message,
                            {"h_mm": round(hs, 3), "v_mm": round(vs, 3)},
                            f"{lo:g}–{hi:g} mm each way", r.pvs(keys)))
    return findings


def hutch(r: Readings, p: Mapping, ctx: Context) -> list[Finding]:
    """Hutch temperature and the beam-in-hutch calculation; reported, not judged (D3)."""
    findings = []
    keys = ("hutch_temp",)
    if f := _unreadable(r, "hutch", "temperature", keys):
        findings.append(f)
    else:
        t = r.number("hutch_temp")
        findings.append(Finding("hutch", "temperature", INFO, f"Hutch temperature {t:.1f} °C",
                                round(t, 2), pvs=r.pvs(keys)))
    keys = ("beam_in_hutch",)
    if f := _unreadable(r, "hutch", "beam_in_hutch", keys):
        findings.append(f)
    else:
        value = r.number("beam_in_hutch")
        message = ("Beam present in the hutch" if value != 0
                   else "Beam not present in the hutch")
        findings.append(Finding("hutch", "beam_in_hutch", INFO, message, value,
                                pvs=r.pvs(keys)))
    return findings

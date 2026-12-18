"""The component registry and the one entry point that runs a check.

``COMPONENTS`` lists the instrument front to back, which is also the report
order. Each component names the PV keys it reads and its rule function. The
quick checks are groups of components, not separate code: ``beam``,
``energy`` and ``flux`` are subsets of ``all`` (the fitness report).

Adding a component: PV entries (and rule parameters) in
``usaxs_12ide.json``, one rule function in ``rules.py``, one line here.

Typical use::

    from matilda.instrument import check
    result = check("beam")            # reads EPICS, returns a StatusResult
    result.status                     # 'ok' | 'problem' | 'unreachable'
"""

from __future__ import annotations

import datetime
from collections.abc import Callable, Iterable, Mapping, Sequence
from dataclasses import dataclass
from typing import Any

from . import rules
from .definition import InstrumentDefinition, load_definition
from .findings import Finding, StatusResult, overall_status
from .rules import Context, Readings

Rule = Callable[[Readings, Mapping, Context], list[Finding]]


@dataclass(frozen=True)
class Component:
    """One part of the instrument.

    Attributes:
        name: Registry name, also the key of its parameters in ``rules``.
        title: Section title in the report.
        pv_keys: Logical PV keys (``pvs`` in the definition) the rule reads.
        rule: The rule function.
        needs_mono: The rule compares against the mono energy, which is then
            read even when the ``mono`` component is not checked.
    """

    name: str
    title: str
    pv_keys: tuple[str, ...]
    rule: Rule
    needs_mono: bool = False


COMPONENTS: tuple[Component, ...] = (
    Component("ring", "APS Storage Ring", ("ring_current",), rules.ring),
    Component("undulator", "Undulator", ("und_energy", "und_harmonic"), rules.undulator,
              needs_mono=True),
    Component("a_shutter", "A-Shutter (Front End)", ("a_shutter_enable", "a_shutter_ready"),
              rules.a_shutter),
    Component("wbs", "White-Beam Slits",
              ("wbs_h_center", "wbs_v_center", "wbs_h_size", "wbs_v_size"), rules.wbs),
    Component("mirror", "Mirror (12-ID-A)", ("mirror_y",), rules.mirror, needs_mono=True),
    Component("mono", "Monochromator", ("mono_energy",), rules.mono),
    Component("slit3", "Slit 3 (Pre-Hutch)",
              ("slit3_top", "slit3_bottom", "slit3_inboard", "slit3_outboard"), rules.slit3),
    Component("e_shutter", "E-Hutch Shutter", ("e_shutter_ready",), rules.e_shutter),
    Component("flux", "Upstream Flux (Diamond-Window Diode)",
              ("flux_counts", "sens_num", "sens_unit"), rules.flux),
    Component("usaxs_slits", "USAXS Beam-Defining Slits",
              ("usaxs_h_center", "usaxs_v_center", "usaxs_h_size", "usaxs_v_size"),
              rules.usaxs_slits),
    Component("guard_slits", "Guard Slits", ("guard_x_pos", "guard_h_size", "guard_v_size"),
              rules.guard_slits),
    Component("hutch", "Hutch Conditions", ("hutch_temp", "beam_in_hutch"), rules.hutch),
)

BY_NAME: dict[str, Component] = {c.name: c for c in COMPONENTS}

GROUPS: dict[str, tuple[str, ...]] = {
    "beam": ("ring", "a_shutter", "e_shutter"),
    "energy": ("undulator", "mirror", "mono"),
    "flux": ("flux",),
    "all": tuple(BY_NAME),
}


def resolve_components(group: str = "all",
                       components: Iterable[str] | None = None) -> tuple[Component, ...]:
    """The components to check, in registry (front-to-back) order.

    Raises:
        ValueError: Unknown group or component name.
    """
    if components is not None:
        names = list(components)
        unknown = [n for n in names if n not in BY_NAME]
        if unknown:
            raise ValueError(f"unknown component(s) {unknown}; choose from {list(BY_NAME)}")
    elif group in GROUPS:
        names = list(GROUPS[group])
    else:
        raise ValueError(f"unknown group {group!r}; choose from {list(GROUPS)}")
    return tuple(c for c in COMPONENTS if c.name in names)


def pv_keys_for(components: Sequence[Component]) -> list[str]:
    """Logical PV keys to read, each once, plus the mono energy when a rule needs it."""
    keys: list[str] = []
    for c in components:
        keys += [k for k in c.pv_keys if k not in keys]
    if any(c.needs_mono for c in components) and "mono_energy" not in keys:
        keys.append("mono_energy")
    return keys


def collect(io: Any, definition: InstrumentDefinition,
            keys: Sequence[str]) -> dict[str, dict]:
    """Read the PVs behind ``keys``; returns ``{key: PvReading}``.

    Uses ``io.read_many`` when the reader has it (``EpicsIO`` does: all PVs
    connect in parallel, so unreachable IOCs cost one timeout, not one per PV).
    """
    pvs = [definition.pv(k) for k in keys]
    if hasattr(io, "read_many"):
        readings = io.read_many(pvs, timeout=definition.ca_timeout_s)
    else:
        readings = [io.read(pv, timeout=definition.ca_timeout_s) for pv in pvs]
    return dict(zip(keys, readings, strict=True))


def evaluate(readings: Mapping[str, Mapping], definition: InstrumentDefinition,
             components: Sequence[Component]) -> list[Finding]:
    """Run the rules of ``components`` on readings (``{key: PvReading}``). Pure."""
    r = Readings(readings)
    mono_keV = None if r.problem("mono_energy") else r.number("mono_energy")
    ctx = Context(mono_keV=mono_keV, sr570=definition.sr570)
    findings: list[Finding] = []
    for c in components:
        findings += c.rule(r, definition.rule(c.name), ctx)
    return findings


def check(group: str = "all", *, components: Iterable[str] | None = None, io: Any = None,
          definition: InstrumentDefinition | None = None) -> StatusResult:
    """Read the instrument and judge it.

    Args:
        group: ``beam``, ``energy``, ``flux`` or ``all`` (the fitness report).
        components: Explicit component names instead of a group.
        io: An object with ``read(pv, timeout=...)`` returning
            ``epics_io.PvReading``; default a new :class:`EpicsIO`, closed
            afterwards. Tests pass a fake.
        definition: Instrument definition; default :func:`load_definition`.

    Without pyepics (or without a Channel Access route) every PV is
    ``unreadable`` and the result is ``unreachable``; the findings carry the
    reason (e.g. the install hint), nothing is raised.

    Raises:
        ValueError: Unknown group or component.
    """
    definition = definition or load_definition()
    chosen = resolve_components(group, components)
    keys = pv_keys_for(chosen)
    owns_io = io is None
    if owns_io:
        from .epics_io import EpicsIO
        io = EpicsIO(timeout=definition.ca_timeout_s)
    try:
        readings = collect(io, definition, keys)
    finally:
        if owns_io:
            io.close()
    findings = evaluate(readings, definition, chosen)
    return StatusResult(
        status=overall_status(findings),
        group="custom" if components is not None else group,
        components=tuple(c.name for c in chosen),
        generated_at=datetime.datetime.now().isoformat(timespec="seconds"),
        findings=tuple(findings),
        readings={reading["pv"]: dict(reading) for reading in readings.values()},
        station=definition.station,
    )

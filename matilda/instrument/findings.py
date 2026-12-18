"""Result model of the instrument checks.

A check produces one :class:`Finding` per judged item (ring current, undulator
offset, guard-slit position, ...) and wraps them in a :class:`StatusResult`.
Findings carry their own limits, so a reader never has to look up the rule
that produced them, and everything converts to plain JSON (``to_dict``).

Finding status:

* ``ok``         — read and within its limits
* ``problem``    — read and outside its limits: an instrument finding
* ``info``       — reported, not judged (hutch temperature, a guard-slit
  position that means "other experiment" or "alignment")
* ``unreadable`` — could not be judged: PV not connected, no value, or a value
  the rule cannot decode. Never an instrument fault.

Overall status: ``problem`` if any finding is a problem; otherwise
``unreachable`` if any is unreadable; otherwise ``ok``. A dead IOC or a
missing Channel Access route therefore never reads as "the beam is down".
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from typing import Any

OK = "ok"
PROBLEM = "problem"
INFO = "info"
UNREADABLE = "unreadable"

OVERALL_OK = "ok"
OVERALL_PROBLEM = "problem"
OVERALL_UNREACHABLE = "unreachable"


@dataclass(frozen=True)
class Finding:
    """One judged (or reported) item.

    Attributes:
        component: Registry name of the component, e.g. ``undulator``.
        item: What was judged, e.g. ``offset_from_mono``.
        status: ``ok`` / ``problem`` / ``info`` / ``unreadable``.
        message: One sentence for a person.
        value: The value(s) judged, JSON-safe (number, string or dict).
        limits: The rule in words, e.g. ``-5 … +100 eV above mono``.
        pvs: The PV names read for this item.
    """

    component: str
    item: str
    status: str
    message: str
    value: Any = None
    limits: str | None = None
    pvs: tuple[str, ...] = ()


@dataclass(frozen=True)
class StatusResult:
    """The outcome of one check.

    Attributes:
        status: ``ok`` / ``problem`` / ``unreachable`` (see module docstring).
        group: The group checked (``beam``, ``energy``, ``flux``, ``all``) or
            ``custom`` for an explicit component list.
        components: Component names checked, in report order.
        generated_at: ISO timestamp (seconds) of the check.
        findings: All findings, in component order.
        readings: Every PV reading taken, keyed by PV name
            (``epics_io.PvReading`` dicts).
        station: The instrument the definition describes.
    """

    status: str
    group: str
    components: tuple[str, ...]
    generated_at: str
    findings: tuple[Finding, ...]
    readings: dict[str, dict] = field(default_factory=dict)
    station: str = ""

    def for_component(self, name: str) -> list[Finding]:
        return [f for f in self.findings if f.component == name]

    @property
    def problems(self) -> list[Finding]:
        return [f for f in self.findings if f.status == PROBLEM]

    def to_dict(self) -> dict[str, Any]:
        """Plain JSON data (lists instead of tuples)."""
        data = asdict(self)
        data["components"] = list(self.components)
        data["findings"] = [dict(f, pvs=list(f["pvs"])) for f in data["findings"]]
        return data


def overall_status(findings: list[Finding] | tuple[Finding, ...]) -> str:
    """``problem`` beats ``unreachable`` beats ``ok``; ``info`` never counts."""
    statuses = {f.status for f in findings}
    if PROBLEM in statuses:
        return OVERALL_PROBLEM
    if UNREADABLE in statuses:
        return OVERALL_UNREACHABLE
    return OVERALL_OK

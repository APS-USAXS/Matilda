"""Instrument status checks for the 12-ID-E USAXS instrument.

Ported from aievaluator (to be retired); design and decisions in
``plans/instrument_checks.md``. Read-only: reads EPICS PVs, never writes them.

Public API::

    from matilda.instrument import check, render_markdown
    result = check("beam")          # or "energy", "flux", "all" (fitness report)
    result.status                   # 'ok' | 'problem' | 'unreachable'
    for f in result.findings: ...   # Finding(component, item, status, message, value, limits, pvs)
    text = render_markdown(result)  # the report; this package never writes files

Core layer: standard library + numpy; pyepics is imported lazily (extra
``matilda[epics]``). Nothing on the reduction path imports this package.
"""

from .definition import DefinitionError, InstrumentDefinition, load_definition
from .findings import Finding, StatusResult
from .report import render_markdown
from .status import BY_NAME, COMPONENTS, GROUPS, check

__all__ = [
    "BY_NAME",
    "COMPONENTS",
    "GROUPS",
    "DefinitionError",
    "Finding",
    "InstrumentDefinition",
    "StatusResult",
    "check",
    "load_definition",
    "render_markdown",
]

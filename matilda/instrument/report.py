"""Markdown rendering of a :class:`~matilda.instrument.findings.StatusResult`.

Pure text: this module never writes a file (decision D5 in
plans/instrument_checks.md). Whoever asks for the report decides where it
goes: a terminal, a redirect, or the AIDA agent saving it into the user's
notes.

Layout follows aievaluator's fitness report: a summary line, one numbered
section per component front to back, and the table of PVs read.
"""

from __future__ import annotations

from .findings import (
    INFO,
    OK,
    OVERALL_OK,
    OVERALL_PROBLEM,
    PROBLEM,
    UNREADABLE,
    Finding,
    StatusResult,
)
from .status import BY_NAME

_MARK = {OK: " ✓", PROBLEM: " **✗**", INFO: "", UNREADABLE: " **?**"}

_SUMMARY = {
    OVERALL_OK: "**OK** — instrument appears ready for beam",
    OVERALL_PROBLEM: "**PROBLEM** — one or more issues detected (marked ✗ below)",
}
_UNREACHABLE = ("**UNREACHABLE** — some PVs could not be read (marked ? below); "
                "this is a connection problem, not an instrument finding")


def render_markdown(result: StatusResult) -> str:
    """The report as Markdown text."""
    title = ("USAXS Instrument Fitness Report" if result.group == "all"
             else f"USAXS Instrument Status — {result.group}")
    lines = [
        f"# {title}",
        "",
        f"*Generated {result.generated_at.replace('T', ' ')}"
        + (f" — {result.station}" if result.station else "") + "*",
        "",
        f"Overall status: {_SUMMARY.get(result.status, _UNREACHABLE)}",
        "",
    ]
    if result.problems:
        lines += ["Problems:", ""]
        lines += [f"- {BY_NAME[f.component].title}: {f.message}" for f in result.problems]
        lines.append("")
    lines += ["---", ""]
    for n, name in enumerate(result.components, start=1):
        lines += [f"## {n}. {BY_NAME[name].title}", ""]
        lines += [_bullet(f) for f in result.for_component(name)]
        lines.append("")
    lines += ["---", "", "### PVs read", ""]
    for pv, reading in result.readings.items():
        value = reading.get("value")
        error = reading.get("error")
        note = f" — **error: {error}**" if error else ""
        lines.append(f"- `{pv}` = {value if value is not None else 'None'}{note}")
    return "\n".join(lines) + "\n"


def _bullet(f: Finding) -> str:
    if f.status == PROBLEM:
        expected = f" (expected {f.limits})" if f.limits else ""
        return f"- **{f.message}**{expected}{_MARK[f.status]}"
    if f.status == UNREADABLE:
        return f"- **{f.message}**{_MARK[f.status]}"
    return f"- {f.message}{_MARK[f.status]}"

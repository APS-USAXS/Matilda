"""One entry point for reducing a single scan file, shared by every front end.

The GUI worker, the MCP server and (later) the ``matilda-reduce`` CLI all
call :func:`reduce_file`; blank selection is :func:`resolve_blank`. Both were
moved here from ``gui/data_reduction/reduction_worker.py`` (plans/mcp_server.md
§2) so headless code can use them without importing ``matilda.gui``
(CLAUDE.md invariant 3). The converters are unchanged: this module only maps
parameters onto them.

``REDUCTION_PARAMETERS`` is the single table of user-facing parameters: name,
type, default, unit, allowed values and the techniques it applies to. The
names are the GUI's parameter names (``thickness``, ``npts``,
``transmission_override``, ...). The defaults are exactly what the GUI worker
passed before, so results do not change.

Provenance: every front end passes a ``client``; :func:`provenance_for`
turns it into ``sasprocess/sasnote`` keys (``reduction_client``,
``agent_reduced``, ``reduction_note``, plus any extras), so a reduced file
always says who produced it, and an agent's reduction is unmistakable.

Core module: no Qt, no matplotlib.
"""

from __future__ import annotations

import contextlib
import math
import logging
from collections.abc import Iterable, Iterator, Mapping
from dataclasses import dataclass, field
from typing import Any

from .technique_detector import detect_technique

logger = logging.getLogger(__name__)

# Techniques as detect_technique() names them.
FLYSCAN, STEPSCAN, SAXS, WAXS = "Flyscan", "StepScan", "SAXS", "WAXS"
USAXS_TECHNIQUES = (FLYSCAN, STEPSCAN)
ALL_TECHNIQUES = (FLYSCAN, STEPSCAN, SAXS, WAXS)

# reduction_client values (sasnote).  Additive: never rename one.
CLIENT_DAEMON = "matilda-daemon"
CLIENT_GUI = "matilda-gui"
CLIENT_MCP = "matilda-mcp"
CLIENT_CLI = "matilda-cli"

BLANK_MODE_AUTO = "auto (nearest preceding)"
BLANK_MODE_MANUAL = "manual"

_NO_DEFAULT = object()


@dataclass(frozen=True)
class ParamSpec:
    """One user-facing reduction parameter.

    Attributes:
        name: Parameter name (the GUI's, also used by the MCP tools).
        kind: ``float``, ``int``, ``bool`` or ``str``.
        default: Default value (None = "use the file's value" / "off").
        techniques: Techniques it applies to.
        doc: One line for a person or an agent.
        unit: Unit, or "".
        choices: Allowed values for ``str`` parameters.
        nullable: Whether None is a valid value.
        defaults_by_technique: Technique-specific defaults (``npts``).
        converter_name: Keyword of the converter function, when different.
        converter_names_by_technique: Technique-specific converter keywords
            (``npts`` is ``num_points`` for processFlyscan).
        minimum, maximum: Allowed range of a number (None = no limit).
        minimum_exclusive: The minimum itself is not allowed (> instead of >=).
        not_nullable_for: Techniques for which None is not allowed even
            though ``nullable`` is set (``npts`` on Flyscan).
    """

    name: str
    kind: str
    default: Any
    techniques: tuple[str, ...]
    doc: str
    unit: str = ""
    choices: tuple[str, ...] = ()
    nullable: bool = False
    defaults_by_technique: Mapping[str, Any] = field(default_factory=dict)
    converter_name: str | None = None
    converter_names_by_technique: Mapping[str, str] = field(default_factory=dict)
    minimum: float | None = None
    maximum: float | None = None
    minimum_exclusive: bool = False
    not_nullable_for: tuple[str, ...] = ()

    def nullable_for(self, technique: str | None) -> bool:
        return self.nullable and technique not in self.not_nullable_for

    def default_for(self, technique: str) -> Any:
        return self.defaults_by_technique.get(technique, self.default)

    def converter_keyword(self, technique: str) -> str:
        return self.converter_names_by_technique.get(
            technique, self.converter_name or self.name)

    def describe(self, technique: str | None = None) -> dict[str, Any]:
        """JSON description, with the default for ``technique`` when given."""
        out = {
            "name": self.name, "type": self.kind, "unit": self.unit, "doc": self.doc,
            "default": self.default_for(technique) if technique else self.default,
            "nullable": self.nullable_for(technique), "choices": list(self.choices),
            "techniques": list(self.techniques),
        }
        if self.minimum is not None:
            out["exclusive_minimum" if self.minimum_exclusive else "minimum"] = self.minimum
        if self.maximum is not None:
            out["maximum"] = self.maximum
        return out


_U = USAXS_TECHNIQUES
_A = ALL_TECHNIQUES

REDUCTION_PARAMETERS: dict[str, ParamSpec] = {p.name: p for p in (
    # --- calibration, all techniques -------------------------------------------------
    ParamSpec("thickness", "float", None, _A,
              "Sample thickness to use instead of the value in the file; None = file's value. "
              "Recorded in the reduced entry only; the raw file is never changed. A value "
              "<= 0 is replaced by 1 mm with a warning (Igor convention), not rejected.",
              unit="mm", nullable=True, converter_name="thickness_override"),
    ParamSpec("transmission_override", "float", None, _A,
              "Transmission to use instead of the measured one; None = measured.",
              nullable=True, minimum=0.0, minimum_exclusive=True, maximum=1.0),
    ParamSpec("use_mu", "bool", False, _A,
              "Calculate the thickness from the transmission and mu (absorption coefficient)."),
    ParamSpec("mu", "float", None, _A,
              "Linear absorption coefficient for use_mu.", unit="1/cm", nullable=True,
              minimum=0.0, minimum_exclusive=True),
    ParamSpec("per_gram", "bool", False, _A,
              "Express intensity per gram (needs density)."),
    ParamSpec("density", "float", None, _A,
              "Sample density for per_gram.", unit="g/cm3", nullable=True,
              minimum=0.0, minimum_exclusive=True),
    # --- Q range / points --------------------------------------------------------------
    ParamSpec("qmin_override", "float", None, _U,
              "Lowest Q kept after blank subtraction; None = found automatically.",
              unit="1/angstrom", nullable=True, minimum=0.0, minimum_exclusive=True),
    ParamSpec("minQMinFindRatio", "float", 1.05, _U,
              "Sample/blank ratio above which data count as signal when Qmin is found "
              "automatically.", minimum=1.0),
    ParamSpec("npts", "int", None, (FLYSCAN, SAXS, WAXS),
              "Number of output points after rebinning; None = all points (SAXS/WAXS).",
              nullable=True, defaults_by_technique={FLYSCAN: 500},
              converter_names_by_technique={FLYSCAN: "num_points"},
              # Same range as the GUI spin boxes; a fly scan is always rebinned.
              minimum=200, maximum=8000, not_nullable_for=(FLYSCAN,)),
    # --- desmearing (USAXS) ------------------------------------------------------------
    ParamSpec("desmear_method", "str", "abel", _U,
              "Slit-desmearing method: abel (truncated Abel, default), lake, lake_smooth, gp "
              "(Huang GP), gp_lake_mean.",
              choices=("abel", "lake", "lake_smooth", "gp", "gp_lake_mean")),
    ParamSpec("desmear_iter", "int", 20, _U,
              "Maximum iterations of the Lake desmearing.", minimum=1, maximum=1000),
    ParamSpec("extrap_method", "str", "PowerLaw w flat", _U,
              "High-Q extrapolation used by desmearing.",
              choices=("PowerLaw w flat", "Power law", "Porod", "flat")),
    ParamSpec("extrap_qstart", "float", 0.15, _U,
              "Q above which the high-Q extrapolation is fitted.", unit="1/angstrom",
              minimum=0.0, minimum_exclusive=True),
    ParamSpec("abel_auto_smooth", "bool", True, _U,
              "Abel: choose the smoothing width automatically (chi-squared against errors)."),
    ParamSpec("abel_smooth_w", "float", 0.05, _U,
              "Abel: smoothing width when abel_auto_smooth is off.", unit="ln(1/angstrom)",
              minimum=0.0, minimum_exclusive=True),
    ParamSpec("abel_num_mc", "int", 20, _U,
              "Abel: Monte-Carlo repeats for the error estimate.", minimum=1, maximum=1000),
    ParamSpec("gp_kernel", "str", "matern32", _U,
              "Huang GP: covariance kernel.", choices=("matern32", "rbf")),
    ParamSpec("gp_length_scale", "float", 0.5, _U,
              "Huang GP: kernel length scale.", unit="decades",
              minimum=0.0, minimum_exclusive=True),
)}

# GUI-only keys that may appear in a parameter dict and are not converter
# parameters (blank selection, the always-on recalculation, the dead azimuth
# controls); ignored by converter_kwargs, rejected by check_parameters.
_GUI_ONLY_KEYS = frozenset({"blank_mode", "recalculateAllData", "az_min", "az_max"})


def parameters_for(technique: str) -> list[ParamSpec]:
    """The parameters that apply to ``technique``, in table order."""
    _check_technique(technique)
    return [p for p in REDUCTION_PARAMETERS.values() if technique in p.techniques]


def check_parameters(technique: str, params: Mapping[str, Any]) -> dict[str, Any]:
    """Validate a parameter dict strictly (for callers such as the MCP server).

    Returns the parameters with ints accepted for floats converted to float.

    Raises:
        ValueError: Unknown name, not applicable to ``technique``, wrong type,
            None where not allowed, or a value outside ``choices``.
    """
    _check_technique(technique)
    clean: dict[str, Any] = {}
    for name, value in params.items():
        spec = REDUCTION_PARAMETERS.get(name)
        if spec is None:
            raise ValueError(f"unknown reduction parameter {name!r}; known: "
                             f"{[p.name for p in parameters_for(technique)]}")
        if technique not in spec.techniques:
            raise ValueError(f"parameter {name!r} does not apply to {technique} "
                             f"(only {', '.join(spec.techniques)})")
        clean[name] = _check_value(spec, value, technique)
    # Cross-checks: a mode switched on without the number it needs used to be
    # ignored silently (M2).
    if clean.get("use_mu") and clean.get("mu") is None:
        raise ValueError("use_mu is true but mu is not given")
    if clean.get("per_gram") and clean.get("density") is None:
        raise ValueError("per_gram is true but density is not given")
    return clean


def converter_kwargs(technique: str, params: Mapping[str, Any] | None) -> dict[str, Any]:
    """Keyword arguments for the technique's converter, defaults filled in.

    Lenient, as the GUI worker was: keys that are not parameters of this
    technique (GUI-only keys, or e.g. ``npts`` for a step scan) are ignored.
    """
    _check_technique(technique)
    params = params or {}
    unknown = set(params) - set(REDUCTION_PARAMETERS) - _GUI_ONLY_KEYS
    if unknown:
        logger.debug(f"converter_kwargs: ignoring unknown parameter(s) {sorted(unknown)}")
    return {spec.converter_keyword(technique): params.get(spec.name, spec.default_for(technique))
            for spec in parameters_for(technique)}


def provenance_for(client: str, note: str | None = None,
                   extra: Mapping[str, Any] | None = None) -> dict[str, Any]:
    """The who-and-why provenance keys written to ``sasprocess/sasnote``.

    ``agent_reduced`` is 1 for the MCP server (an AI agent did it), 0 for
    every other client. None values are not written.
    """
    prov = {"reduction_client": client, "agent_reduced": client == CLIENT_MCP,
            "reduction_note": note}
    prov.update(extra or {})
    return prov


def resolve_blank(technique: str, path: str, filename: str, *,
                  assigned: Mapping[str, tuple[str, str] | None] | None = None,
                  candidates: Iterable[tuple[str, str]] = (),
                  mode: str = BLANK_MODE_AUTO) -> tuple[str | None, str | None, bool]:
    """Choose the blank for one sample.

    1. A blank assigned to this technique (``assigned[technique]``).
    2. In auto mode only: the daemon's rule (``findProperBlankScan``, nearest
       preceding scan in the same user folder) over ``candidates`` whose name
       contains "blank" and whose technique is the sample's.

    Blanks must be the sample's own technique. The GUI used to treat USAXS
    fly-scan and step-scan blanks as interchangeable, but the converters read
    the blank with the sample's importer and fail on the other kind
    (``KeyError`` in both directions, found 2026-12-18), so that fallback
    only ever crashed the reduction.

    Returns:
        (blank_path, blank_filename, auto_selected); (None, None, False) when
        there is no blank.
    """
    from .supportFunctions import findProperBlankScan

    blank = (assigned or {}).get(technique)
    if blank:
        return blank[0], blank[1], False
    if "manual" in mode.lower():
        return None, None, False

    blank_candidates = [(p, f) for p, f in candidates
                        if "blank" in f.lower() and detect_technique(p, f) == technique]
    if blank_candidates:
        bp, bf = findProperBlankScan(path, filename, blank_candidates)
        if bp is not None and bf is not None:
            logger.info(f"Auto-selected blank for {filename}: {bf}")
            return bp, bf, True
    return None, None, False


def reduce_file(path: str, filename: str, *, technique: str | None = None,
                blank: tuple[str | None, str | None] = (None, None),
                params: Mapping[str, Any] | None = None, client: str = CLIENT_GUI,
                note: str | None = None, extra_provenance: Mapping[str, Any] | None = None,
                recalculate: bool = True) -> dict:
    """Reduce one scan file with the technique's converter.

    Args:
        path, filename: The scan file. It is reduced in place: the converter
            writes the NXcanSAS entry into it (raw groups are never changed).
        technique: Flyscan / StepScan / SAXS / WAXS; detected when None.
        blank: (blank_path, blank_filename); (None, None) = no calibration.
        params: Reduction parameters (``REDUCTION_PARAMETERS`` names); missing
            ones take their defaults; GUI-only keys are ignored.
        client: Who asks (``CLIENT_*``), written to the provenance.
        note: Why, written as ``reduction_note`` (required from agents).
        extra_provenance: More provenance keys (e.g. ``source_file``).
        recalculate: Delete cached results and recompute (the GUI and MCP
            always do).

    Returns:
        The converter's Sample dict (RawData, reducedData, CalibratedData,
        provenance, ...).

    Raises:
        ValueError: Unknown technique.
    """
    from .convertFlyscan import processFlyscan
    from .convertSWAXS import process2Ddata
    from .convertUSAXS import processStepscan

    technique = technique or detect_technique(path, filename)
    if technique not in ALL_TECHNIQUES:
        raise ValueError(f"Cannot process file with technique {technique!r}: {path}/{filename}")
    converter = {FLYSCAN: processFlyscan, STEPSCAN: processStepscan,
                 SAXS: process2Ddata, WAXS: process2Ddata}[technique]
    blank_path, blank_filename = blank
    return converter(path, filename, blankPath=blank_path, blankFilename=blank_filename,
                     recalculateAllData=recalculate,
                     provenance_extra=provenance_for(client, note, extra_provenance),
                     **converter_kwargs(technique, params))


@contextlib.contextmanager
def capture_warnings(level: int = logging.WARNING) -> Iterator[list[str]]:
    """Collect log records at ``level`` and above (from any logger) while active.

    The converters report trouble through ``logging``; a caller that has no
    log panel (the MCP server) returns these lines with the result.
    """
    lines: list[str] = []

    class _Collector(logging.Handler):
        def emit(self, record: logging.LogRecord) -> None:
            try:
                lines.append(f"{record.levelname}: {record.getMessage()}")
            except Exception:  # noqa: BLE001 - a bad record must not break a reduction
                pass

    handler = _Collector(level=level)
    root = logging.getLogger()
    root.addHandler(handler)
    try:
        yield lines
    finally:
        root.removeHandler(handler)


def _check_technique(technique: str) -> None:
    if technique not in ALL_TECHNIQUES:
        raise ValueError(f"unknown technique {technique!r}; one of {list(ALL_TECHNIQUES)}")


def _check_range(spec: ParamSpec, value: float) -> None:
    if not math.isfinite(value):
        raise ValueError(f"parameter {spec.name!r} must be a finite number")
    if spec.minimum is not None:
        too_small = value <= spec.minimum if spec.minimum_exclusive else value < spec.minimum
        if too_small:
            relation = ">" if spec.minimum_exclusive else ">="
            raise ValueError(f"parameter {spec.name!r} must be {relation} {spec.minimum}")
    if spec.maximum is not None and value > spec.maximum:
        raise ValueError(f"parameter {spec.name!r} must be <= {spec.maximum}")


def _check_value(spec: ParamSpec, value: Any, technique: str | None = None) -> Any:
    if value is None:
        if spec.nullable_for(technique):
            return None
        raise ValueError(f"parameter {spec.name!r} may not be null"
                         + (f" for {technique}" if spec.nullable else ""))
    if spec.kind == "bool":
        if not isinstance(value, bool):
            raise ValueError(f"parameter {spec.name!r} must be true or false")
        return value
    if spec.kind == "int":
        if isinstance(value, bool) or not isinstance(value, int):
            raise ValueError(f"parameter {spec.name!r} must be an integer")
        _check_range(spec, value)
        return value
    if spec.kind == "float":
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise ValueError(f"parameter {spec.name!r} must be a number")
        _check_range(spec, float(value))
        return float(value)
    if not isinstance(value, str):
        raise ValueError(f"parameter {spec.name!r} must be a string")
    if spec.choices and value not in spec.choices:
        raise ValueError(f"parameter {spec.name!r} must be one of {list(spec.choices)}")
    return value

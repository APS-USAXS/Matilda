"""The instrument definition: PV names and rule parameters for the checks.

The packaged ``usaxs_12ide.json`` (next to this module) holds every PV the
checks read, each once, and every threshold the rules use. A site changes
values with an **override file** that contains only what differs:

* ``MATILDA_INSTRUMENT`` (environment variable) names the override file, else
* ``~/.matilda/instrument.json`` is used when it exists, else
* there is no override and the packaged values apply.

The override is deep-merged over the packaged values. Matilda never writes it,
so it cannot go stale when a packaged default changes (aievaluator seeded a
full copy instead). Following ``matilda.config``: an unknown key or a value of
the wrong type is logged and ignored, keys starting with ``_`` are comments,
and an override that is not valid JSON is logged and skipped. Lists (such as
``harmonic_bands``) are replaced as a whole.

Core module: standard library only.

Example override, raising the low-flux threshold::

    {"_about": "12-ID-E local changes", "rules": {"flux": {"low_flux": 8000}}}
"""

from __future__ import annotations

import copy
import json
import logging
import os
from dataclasses import dataclass, field
from importlib import resources
from typing import Any

logger = logging.getLogger(__name__)

OVERRIDE_ENV_VAR = "MATILDA_INSTRUMENT"
DEFAULT_OVERRIDE_PATH = os.path.join(os.path.expanduser("~"), ".matilda", "instrument.json")
PACKAGED_NAME = "usaxs_12ide.json"


class DefinitionError(Exception):
    """The packaged definition is unusable, or a named override file is missing."""


@dataclass(frozen=True)
class InstrumentDefinition:
    """The effective (packaged + override) instrument definition.

    Attributes:
        raw: The merged definition as plain JSON data.
        override_path: The override file that was applied, or None.
        overridden: Dotted paths of the values the override changed.
        warnings: Override entries that were ignored, and why.
    """

    raw: dict[str, Any]
    override_path: str | None = None
    overridden: tuple[str, ...] = ()
    warnings: tuple[str, ...] = field(default_factory=tuple)

    @property
    def station(self) -> str:
        return str(self.raw.get("station", ""))

    @property
    def ca_timeout_s(self) -> float:
        return float(self.raw["ca_timeout_s"])

    def pv(self, key: str) -> str:
        """The PV name for a logical key such as ``ring_current``."""
        return self.raw["pvs"][key]["pv"]

    def pv_info(self, key: str) -> dict[str, Any]:
        """``{pv, units, description}`` for a logical key."""
        return self.raw["pvs"][key]

    def rule(self, component: str) -> dict[str, Any]:
        """Rule parameters of one component (empty when it has none)."""
        return self.raw["rules"].get(component, {})

    @property
    def sr570(self) -> dict[str, Any]:
        return self.raw["sr570"]


def packaged_definition() -> dict[str, Any]:
    """The packaged definition as loaded from ``usaxs_12ide.json``."""
    try:
        text = resources.files("matilda.instrument").joinpath(PACKAGED_NAME).read_text(
            encoding="utf-8")
        return json.loads(text)
    except (OSError, ValueError) as exc:
        raise DefinitionError(f"packaged instrument definition {PACKAGED_NAME} unusable: {exc}")


def override_path(path: str | os.PathLike | None = None) -> tuple[str | None, bool]:
    """Resolve the override file: (path or None, explicitly requested?).

    An explicit ``path`` or ``MATILDA_INSTRUMENT`` must exist; the default
    ``~/.matilda/instrument.json`` is optional.
    """
    if path is not None:
        return os.fspath(path), True
    if os.environ.get(OVERRIDE_ENV_VAR):
        return os.environ[OVERRIDE_ENV_VAR], True
    if os.path.exists(DEFAULT_OVERRIDE_PATH):
        return DEFAULT_OVERRIDE_PATH, False
    return None, False


def load_definition(path: str | os.PathLike | None = None) -> InstrumentDefinition:
    """Load the packaged definition and apply the override file, if any.

    Args:
        path: Override file to use instead of the environment / default one.

    Raises:
        DefinitionError: The packaged file is unusable, or an explicitly
            named override file (``path`` or ``MATILDA_INSTRUMENT``) does not
            exist.
    """
    base = packaged_definition()
    file, explicit = override_path(path)
    if file is None:
        return InstrumentDefinition(raw=base)
    if not os.path.exists(file):
        if explicit:
            raise DefinitionError(f"instrument override file not found: {file}")
        return InstrumentDefinition(raw=base)
    try:
        with open(file, encoding="utf-8") as f:
            override = json.load(f)
    except (OSError, ValueError) as exc:
        message = f"{file}: not used, cannot read it as JSON ({exc})"
        logger.warning(message)
        return InstrumentDefinition(raw=base, warnings=(message,))
    if not isinstance(override, dict):
        message = f"{file}: not used, the top level must be a JSON object"
        logger.warning(message)
        return InstrumentDefinition(raw=base, warnings=(message,))
    merged, changed, warnings = merge_override(base, override)
    for message in warnings:
        logger.warning(f"{file}: {message}")
    return InstrumentDefinition(raw=merged, override_path=file, overridden=tuple(changed),
                                warnings=tuple(f"{file}: {m}" for m in warnings))


def merge_override(base: dict, override: dict) -> tuple[dict, list[str], list[str]]:
    """Deep-merge ``override`` into a copy of ``base``.

    Returns:
        (merged, changed dotted paths, warnings for ignored entries).
    """
    merged = copy.deepcopy(base)
    changed: list[str] = []
    warnings: list[str] = []
    _merge_into(merged, override, "", changed, warnings)
    return merged, changed, warnings


def _merge_into(target: dict, override: dict, prefix: str,
                changed: list[str], warnings: list[str]) -> None:
    for key, value in override.items():
        if key.startswith("_"):
            continue                                    # comment entries
        where = f"{prefix}{key}"
        if key not in target:
            warnings.append(f"unknown key '{where}' ignored")
            continue
        current = target[key]
        if isinstance(current, dict):
            if isinstance(value, dict):
                _merge_into(current, value, where + ".", changed, warnings)
            else:
                warnings.append(f"'{where}' must be an object; ignored")
            continue
        if not _same_kind(current, value):
            warnings.append(f"'{where}' has the wrong type "
                            f"({type(value).__name__}, expected {type(current).__name__}); ignored")
            continue
        target[key] = float(value) if isinstance(current, float) else value
        changed.append(where)


def _same_kind(current: Any, value: Any) -> bool:
    """Whether ``value`` may replace ``current`` (ints count as floats; bools never as numbers)."""
    if current is None:
        return True
    if isinstance(current, bool) or isinstance(value, bool):
        return isinstance(current, bool) and isinstance(value, bool)
    if isinstance(current, (int, float)):
        return isinstance(value, (int, float))
    return isinstance(value, type(current))

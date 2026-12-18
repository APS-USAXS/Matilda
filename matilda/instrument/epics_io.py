"""EPICS Channel Access reads for the instrument checks.

Ported from aievaluator (``aievaluator/epics_io.py``). Changes: the install
hint, and :meth:`EpicsIO.read_many` connects to all PVs at once with one
shared deadline (aievaluator waited for each PV in turn, see there).

``pyepics`` (and its ``libca`` shared library) is imported lazily, on first
use of :class:`EpicsIO`, so the definition loader, the pure rule functions,
the CLI's ``--help`` and the whole test suite import cleanly on a machine
without EPICS. Install it with ``pip install 'matilda[epics]'`` (or
``conda install -c conda-forge pyepics``).

Which IOCs are reachable is decided by the usual Channel Access environment
(``EPICS_CA_ADDR_LIST``, ``EPICS_CA_AUTO_ADDR_LIST``); it is logged once.

**Every value leaving this module must be JSON-safe.** Readings end up in
CLI ``--json`` output and MCP responses, and a raw pyepics value often is
not: EPICS has no long-string type, so any string over 40 characters comes
back as a CHAR waveform (a numpy ``uint8`` array), and every numeric PV comes
back as a numpy scalar. See :func:`coerce_ca_value`.
"""

from __future__ import annotations

import logging
import math
import os
import time
from typing import Any, TypedDict

logger = logging.getLogger(__name__)

_EPICS_IMPORT_ERROR = (
    "pyepics is not installed. Install it with: pip install 'matilda[epics]' "
    "(or conda install -c conda-forge pyepics)."
)

_epics_module = None
_logged_ca_env = False

# Shortest connection wait read_many gives a PV once the shared deadline has
# passed: enough to pick up a connection that completed meanwhile.
_MIN_CONNECT_WAIT_S = 0.01

# pyepics field-type names (``PV.type``) for CHAR channels, bare and with the
# time_/ctrl_ prefixes pyepics uses depending on how the channel was requested.
CHAR_FIELD_TYPES = frozenset({"char", "time_char", "ctrl_char"})


class PvReading(TypedDict):
    pv: str
    value: Any
    units: str | None
    connected: bool
    timestamp: float | None
    severity: int | None
    status: int | None
    error: str | None


def _get_epics():
    global _epics_module
    if _epics_module is None:
        try:
            import epics
        except ImportError as exc:
            raise RuntimeError(_EPICS_IMPORT_ERROR) from exc
        _epics_module = epics
    return _epics_module


def _empty_reading(pv_name: str) -> PvReading:
    return {
        "pv": pv_name,
        "value": None,
        "units": None,
        "connected": False,
        "timestamp": None,
        "severity": None,
        "status": None,
        "error": None,
    }


def _char_array_to_str(elements: list) -> str:
    """Decode an EPICS CHAR waveform into the string it is holding.

    EPICS has no long-string type, so anything longer than 40 characters --
    a directory path, a sample title, a status message -- is conventionally
    stored as a NUL-terminated CHAR waveform. ``caget -S`` and pyepics'
    ``as_string=True`` both decode it this way, and so must we: the raw
    ``uint8`` array is technically faithful and practically useless
    (``usxLAX:userDir`` reads back as 39 integers rather than
    ``/share1/USAXS_data/2026-09/09_12_Randy``).

    Decoding stops at the first NUL. CHAR is signed in EPICS, so negative
    values are folded back into 0-255 before decoding.
    """
    out = bytearray()
    for raw in elements:
        try:
            code = int(raw) & 0xFF
        except (TypeError, ValueError):
            break
        if code == 0:
            break
        out.append(code)
    return out.decode("utf-8", errors="replace")


def _to_python(value: Any) -> Any:
    """numpy scalar -> Python scalar, numpy array -> list, everything else as-is.

    ``tolist()`` covers both cases (on a 0-d array or a numpy scalar it
    returns a plain Python number), which avoids importing numpy here just
    to isinstance-check against it.
    """
    tolist = getattr(value, "tolist", None)
    return tolist() if callable(tolist) else value


def _json_safe_number(value: Any) -> Any:
    """Replace NaN/+-Inf with None.

    ``json.dumps`` renders these as the bare literals ``NaN``/``Infinity``,
    which are not valid JSON and are rejected by strict parsers -- so one
    undefined reading could make a whole MCP response unparseable. A null
    reads correctly as "no usable value", and every check in this package
    already treats ``value is None`` as an unusable reading.
    """
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def coerce_ca_value(raw: Any, field_type: str | None = None) -> Any:
    """Turn a raw Channel Access value into something JSON-serializable.

    Handles, in order: bytes (-> str), CHAR waveforms (-> str), numpy
    scalars and arrays (-> Python scalars and lists), and non-finite floats
    (-> None). ``field_type`` is pyepics' ``PV.type``; when it is unknown, an
    array of small integers is *not* guessed to be text -- only an explicit
    CHAR type triggers that.

    Enum (mbbi/bo/...) values stay the numeric index they already are: the
    flux rule decodes the SR570 gain by that integer, so silently
    substituting the label would break it. Use ``epics-mcp``'s reading, which
    carries a separate ``enum_string``, when a label is what you want.

    Arrays are returned in full rather than truncated. This shape has no
    ``count``/``truncated`` fields to declare a truncation with, so clipping
    here would be silently lossy; the PVs read here are the ones named in the
    instrument definition. ``epics-mcp`` is the tool for exploratory reads of
    large waveforms -- it has the size policy and the fields to report it.
    """
    if isinstance(raw, (bytes, bytearray)):
        return bytes(raw).split(b"\x00", 1)[0].decode("utf-8", errors="replace")

    native = _to_python(raw)

    if isinstance(native, list):
        if (field_type or "") in CHAR_FIELD_TYPES:
            return _char_array_to_str(native)
        return [_json_safe_number(v) for v in native]

    return _json_safe_number(native)


def _field_type(pv: Any) -> str:
    """pyepics' ``PV.type`` for this channel, or "" if it cannot be read.

    Never worth failing a read over: without it, a CHAR waveform comes back
    as a list of integers instead of a string, which is wrong but not fatal.
    """
    try:
        return getattr(pv, "type", "") or ""
    except Exception:  # noqa: BLE001 -- metadata access can raise on a sick channel
        return ""


class EpicsIO:
    """Read one or more EPICS PVs, matching ``tools/pv_status.py``'s
    ``read_pv()`` result shape.

    Caches ``epics.PV`` objects across calls by default (``cache=True``) so
    a long-lived CLI/MCP-server process reuses CA connections instead of
    reconnecting on every check; pass ``cache=False`` to disconnect after
    every read, matching the original one-shot scripts.
    """

    def __init__(self, timeout: float = 5.0, cache: bool = True) -> None:
        self.timeout = timeout
        self.cache = cache
        self._pvs: dict[str, Any] = {}
        self._log_ca_env_once()

    def _log_ca_env_once(self) -> None:
        global _logged_ca_env
        if _logged_ca_env:
            return
        _logged_ca_env = True
        logger.info(
            "EPICS_CA_ADDR_LIST=%r EPICS_CA_AUTO_ADDR_LIST=%r",
            os.environ.get("EPICS_CA_ADDR_LIST", ""),
            os.environ.get("EPICS_CA_AUTO_ADDR_LIST", ""),
        )

    def _get_pv(self, pv_name: str):
        epics = _get_epics()
        if self.cache and pv_name in self._pvs:
            return self._pvs[pv_name]
        pv = epics.PV(pv_name, connection_timeout=self.timeout)
        if self.cache:
            self._pvs[pv_name] = pv
        return pv

    def read(self, pv_name: str, timeout: float | None = None) -> PvReading:
        """Read a single PV."""
        timeout = self.timeout if timeout is None else timeout
        return self._read(pv_name, None, timeout, timeout)

    def _read(self, pv_name: str, pv: Any, connect_timeout: float, timeout: float) -> PvReading:
        """Read one PV; ``pv`` is an already created ``epics.PV`` or None.

        ``connect_timeout`` is how long to wait for the connection (what is
        left of a shared deadline in :meth:`read_many`); ``timeout`` is the
        configured value, used for the get and in messages.
        """
        result = _empty_reading(pv_name)
        try:
            pv = pv if pv is not None else self._get_pv(pv_name)
            connected = pv.wait_for_connection(timeout=connect_timeout)
            if not connected:
                result["error"] = f"Could not connect to PV '{pv_name}' within {timeout}s"
                return result
            result["connected"] = True
            raw = pv.get(timeout=timeout)
            if raw is None:
                # Connected, but the get itself timed out or returned
                # nothing. That is not a reading of None -- say so, rather
                # than letting a caller mistake it for a real value.
                result["error"] = f"Read of '{pv_name}' returned no value within {timeout}s"
            else:
                result["value"] = coerce_ca_value(raw, _field_type(pv))
            result["units"] = pv.units
            result["severity"] = pv.severity
            result["status"] = pv.status
            if pv.timestamp is not None:
                result["timestamp"] = pv.timestamp
            if not self.cache:
                pv.disconnect()
        except Exception as exc:
            result["error"] = str(exc)
        return result

    def read_many(self, pv_names: list[str], timeout: float | None = None) -> list[PvReading]:
        """Read multiple PVs, in order, connecting to all of them at once.

        Every channel is created before any is waited on, so Channel Access
        searches for them in parallel, and all connection waits share one
        deadline of ``timeout``. Unreachable IOCs therefore cost ``timeout``
        once, not once per PV: aievaluator waited for each PV in turn, so a
        full fitness report without a CA route took 28 × 5 s and outlived an
        MCP client's 60 s tool timeout.
        """
        timeout = self.timeout if timeout is None else timeout
        names = [name.strip() for name in pv_names]
        channels: dict[str, Any] = {}
        for name in names:
            try:
                channels[name] = self._get_pv(name)
            except Exception:  # noqa: BLE001 - _read() reports it for this PV
                channels[name] = None
        deadline = time.monotonic() + timeout
        return [self._read(name, channels[name],
                           max(deadline - time.monotonic(), _MIN_CONNECT_WAIT_S), timeout)
                for name in names]

    def close(self) -> None:
        """Disconnect and drop every cached PV connection."""
        for pv in self._pvs.values():
            try:
                pv.disconnect()
            except Exception:
                pass
        self._pvs.clear()

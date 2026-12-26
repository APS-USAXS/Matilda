"""
scan_data.py
============
1-D Bluesky scans from Tiled, ready to plot: the scan-plan registry, run
search, field-selected download with a metadata fallback, decimation, energy
checks and a session cache.  Shared by the scan viewer GUI
(``matilda-scans``), later the daemon's tune plots and matilda-mcp
(PLAN-scan-viewer.md §4.2).

v1 covers the alignment scans (tune_* and find_*); any other 1-D plan works
through the metadata fallback (x from the plot hints or the first motor, y
from the first detector that is not a housekeeping channel).

Core module: numpy + matilda.tiled_client / scan_analysis only; no Qt, no
matplotlib.

Public API
----------
ScanPlan, ScanRegistry, load_registry(cfg)
Scan
find_runs(client, plan_names, since, until, max_runs)
fetch_scan(client, run, plan=None)
decimate(items, max_curves)
group_of(run, registry), default_selection(runs, registry, max_curves),
every_nth_selection(runs, registry, n)
energy_mismatch(scans, tol_keV), energy_segments(scans, tol_keV)
write_scans_csv(scans, file), write_summary_csv(scans, file)
ScanCache
"""

from __future__ import annotations

import csv
import datetime
import logging
import math
import time
from collections import OrderedDict
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field

import numpy as np

from .scan_analysis import ScanSummary, VerdictThresholds, summarize
from .tiled_client import RunSummary, TiledBadResponse, TiledClient, TiledNoSuchField

logger = logging.getLogger(__name__)

KINDS = ("tune", "find", "line", "energy")
SHAPES = ("peak", "tophat", "none")

# Baseline field holding the monochromator energy in keV.
ENERGY_FIELD = "monochromator_dcm_energy"

# Peak statistics apstools >= 1.7.10 ``lineup2`` writes into the run (stream
# ``signal_stats``, device ``lineup2_signal_stats``; PLAN-scan-viewer.md §6.1).
# Read only when the run lists the stream, so older runs cost nothing extra.
STATS_STREAM = "signal_stats"
STATS_PREFIX = "lineup2_signal_stats_"
STATS_KEYS = ("centroid", "fwhm", "sigma", "x_at_max_y", "max_y", "min_y", "success")

# Column / detector names that are never the plotted signal.  ``scaler0*``
# are the old scaler's own channels; ``fx4``/``fx42`` are the FX4
# electrometers, whose ~80 housekeeping columns (``fx4_*``) are read at every
# point.  The signal is registered under its USAXS name (UPD, I0, I00, TRD).
# Same rule as convertTune._derive_detector_key (copied, PLAN §11 T1.7).
_NON_SIGNAL_PREFIXES = ("scaler0", "fx4")


# ---------------------------------------------------------------------------
# Registry
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class ScanPlan:
    """How to plot one Bluesky plan.

    Attributes:
        plan_name: Bluesky plan name, e.g. 'tune_ar'.
        kind: 'tune', 'find', 'line' or 'energy' (groups checkboxes).
        group: Plot group; plans in one group share a plot and an x axis.
        x_field: Primary-stream column for x; None = from run metadata.
        y_field: Primary-stream column for y; None = from run metadata.
        shape: 'peak', 'tophat' or 'none'; selects the analysis.
        result_field: Baseline field where the plan stores its result (the
            position it moved to), or None.  Written after the run, so it
            appears in the baseline of the NEXT run.
    """

    plan_name: str
    kind: str
    group: str
    x_field: str | None
    y_field: str | None
    shape: str = "peak"
    result_field: str | None = None

    @classmethod
    def from_dict(cls, d: dict) -> ScanPlan:
        """Build from a ``scan_plans`` config entry.

        Raises:
            ValueError: on a missing name or group, or an unknown kind/shape.
        """
        if not isinstance(d, dict):
            raise ValueError(f"scan plan entry is not an object: {d!r}")
        name, group = d.get("plan_name"), d.get("group")
        if not isinstance(name, str) or not name:
            raise ValueError(f"scan plan without plan_name: {d!r}")
        if not isinstance(group, str) or not group:
            raise ValueError(f"scan plan {name!r} has no group")
        kind = d.get("kind", "line")
        shape = d.get("shape", "none")
        if kind not in KINDS:
            raise ValueError(f"scan plan {name!r}: kind {kind!r} not in {KINDS}")
        if shape not in SHAPES:
            raise ValueError(f"scan plan {name!r}: shape {shape!r} not in {SHAPES}")
        fields = {}
        for key in ("x_field", "y_field", "result_field"):
            value = d.get(key)
            if value is not None and (not isinstance(value, str) or not value):
                raise ValueError(f"scan plan {name!r}: {key} must be a name or null")
            fields[key] = value
        return cls(name, kind, group, fields["x_field"], fields["y_field"], shape,
                   fields["result_field"])


class ScanRegistry:
    """The known scan plans, in configured order."""

    def __init__(self, plans: Iterable[ScanPlan]):
        self._plans: dict[str, ScanPlan] = {}
        for plan in plans:
            if plan.plan_name in self._plans:
                logger.warning(f"scan plan {plan.plan_name!r} listed twice; keeping the first")
                continue
            self._plans[plan.plan_name] = plan

    def __len__(self) -> int:
        return len(self._plans)

    def __iter__(self):
        return iter(self._plans.values())

    def __contains__(self, plan_name: object) -> bool:
        return plan_name in self._plans

    def get(self, plan_name: str | None) -> ScanPlan | None:
        return self._plans.get(plan_name) if plan_name else None

    def plan_names(self, kinds: Iterable[str] | None = None) -> list[str]:
        kinds = None if kinds is None else set(kinds)
        return [p.plan_name for p in self if kinds is None or p.kind in kinds]

    def groups(self) -> list[str]:
        """Group names in order of first appearance (= plot tab order)."""
        return list(dict.fromkeys(p.group for p in self))

    def plans_in_group(self, group: str) -> list[ScanPlan]:
        return [p for p in self if p.group == group]


def load_registry(cfg: dict | None = None) -> ScanRegistry:
    """Registry from the ``scan_plans`` site-config key; bad entries are logged and skipped."""
    if cfg is None:
        from .config import SITE_CONFIG as cfg
    plans = []
    for entry in cfg.get("scan_plans") or []:
        try:
            plans.append(ScanPlan.from_dict(entry))
        except ValueError as exc:
            logger.warning(f"Ignoring scan_plans entry: {exc}")
    return ScanRegistry(plans)


# ---------------------------------------------------------------------------
# Scans
# ---------------------------------------------------------------------------

@dataclass
class Scan:
    """One downloaded 1-D scan.

    Attributes:
        run: Search metadata of the run.
        plan: Registry entry used, or None (metadata fallback only).
        x, y: Data arrays (float), equal length.
        x_field, y_field: Columns they came from.
        baseline: First baseline reading of each fetched baseline field
            (energy, stored result); fields that were missing are absent.
        stored_stats: The run's own peak statistics (``signal_stats``
            stream; keys from STATS_KEYS), empty for runs without it.
        summary: Peak analysis, filled by :meth:`analyse`.
    """

    run: RunSummary
    plan: ScanPlan | None
    x: np.ndarray
    y: np.ndarray
    x_field: str
    y_field: str
    baseline: dict[str, float] = field(default_factory=dict)
    stored_stats: dict[str, float] = field(default_factory=dict)
    summary: ScanSummary | None = field(default=None, compare=False)

    def analyse(self, thresholds: VerdictThresholds | None = None) -> ScanSummary:
        """Compute (and keep in ``summary``) the peak statistics and verdict."""
        self.summary = summarize(self.x, self.y, self.run.exit_status, thresholds,
                                 stored=self.stored_stats or None)
        return self.summary

    @property
    def center(self) -> float | None:
        """The instrument's centroid (after :meth:`analyse`), else None."""
        return self.summary.center if self.summary else None

    @property
    def uid(self) -> str:
        return self.run.uid

    @property
    def time(self) -> float | None:
        return self.run.time

    @property
    def energy_keV(self) -> float | None:
        return self.baseline.get(ENERGY_FIELD)

    @property
    def group(self) -> str:
        return self.plan.group if self.plan else (self.run.plan_name or "?")

    @property
    def kind(self) -> str:
        return self.plan.kind if self.plan else "line"

    @property
    def stored_result(self) -> float | None:
        """The plan's result field as read at the START of this run.

        This is the result of the previous successful run of the same kind,
        not of this one (PLAN-scan-viewer.md §2).
        """
        if self.plan and self.plan.result_field:
            return self.baseline.get(self.plan.result_field)
        return None


def find_runs(client: TiledClient, plan_names: Iterable[str], since: float | None = None,
              until: float | None = None, max_runs: int = 1000) -> list[RunSummary]:
    """Runs of the given plans, newest first, at most ``max_runs``."""
    return list(client.iter_search(list(plan_names), since, until, max_runs=max_runs))


def _is_housekeeping(name: str) -> bool:
    return name.startswith(_NON_SIGNAL_PREFIXES) or name.endswith("_user_setpoint")


def metadata_x(run: RunSummary) -> str | None:
    """x column from run metadata: the primary-stream plot hint, else motors[0]."""
    try:
        for fields, stream in (run.hints or {}).get("dimensions", []):
            if stream == "primary" and fields:
                return fields[0]
    except (TypeError, ValueError):
        pass
    return run.motors[0] if run.motors else None


def metadata_y(run: RunSummary, columns: Sequence[str] | None = None,
               x: str | None = None) -> str | None:
    """y column: the first detector that is not housekeeping.

    With ``columns`` (the stream's actual column names), the detector must be
    one of them; otherwise the first column that is neither x, 'time', a
    setpoint nor housekeeping is used.
    """
    for det in run.detectors:
        if det and not _is_housekeeping(det) and (columns is None or det in columns):
            return det
    if columns is None:
        return None
    for name in columns:
        if name not in (x, "time") and not _is_housekeeping(name):
            return name
    return None


def _resolve_axes(run: RunSummary, plan: ScanPlan | None,
                  columns: Sequence[str] | None = None) -> tuple[str | None, str | None]:
    """x and y columns: registry first, then metadata; checked against columns if given."""
    def ok(name):
        return name is not None and (columns is None or name in columns)

    x = plan.x_field if plan and ok(plan.x_field) else None
    if x is None:
        x = metadata_x(run)
        if not ok(x):
            x = None
    y = plan.y_field if plan and ok(plan.y_field) else None
    if y is None:
        y = metadata_y(run, columns, x)
        if not ok(y):
            y = None
    return x, y


def _stream_values(client: TiledClient, uid: str, stream: str, fields: list[str],
                   index: int = 0) -> dict[str, float]:
    """One reading (``index``) of each field of a stream; missing fields are
    dropped, never fatal."""
    fields = list(dict.fromkeys(fields))
    while fields:
        try:
            cols = client.stream_columns(uid, stream, fields)
        except TiledNoSuchField as exc:
            if exc.field not in fields:
                return {}
            fields.remove(exc.field)
            continue
        except TiledBadResponse as exc:
            logger.info(f"No {stream} stream for {uid}: {exc}")
            return {}
        return {name: float(values[index]) for name, values in cols.items() if values.size}
    return {}


def _baseline(client: TiledClient, uid: str, fields: list[str]) -> dict[str, float]:
    """First baseline reading of each field (the values at the start of the run)."""
    return _stream_values(client, uid, "baseline", fields)


def _stored_stats(client: TiledClient, run: RunSummary) -> dict[str, float]:
    """The run's own ``signal_stats`` (last reading), keys without the prefix."""
    if STATS_STREAM not in run.stream_names:
        return {}
    values = _stream_values(client, run.uid, STATS_STREAM,
                            [STATS_PREFIX + key for key in STATS_KEYS], index=-1)
    return {name[len(STATS_PREFIX):]: value for name, value in values.items()}


def fetch_scan(client: TiledClient, run: RunSummary, plan: ScanPlan | None = None,
               want_baseline: bool = True) -> Scan | None:
    """Download x, y (and baseline values) of one run.

    Columns come from the registry entry, else from the run metadata.  When
    the server reports a column missing (it then fails the whole request),
    the stream's columns are listed and the axes resolved again, once.

    Returns:
        The Scan, or None when the run has no usable data (logged).  A failed
        or aborted run may still return a Scan with partial data.

    Raises:
        TiledUnavailable, TiledAuthError: the server cannot be used at all;
            callers decide (the GUI shows it, the daemon logs it).
    """
    x_field, y_field = _resolve_axes(run, plan)
    columns = None
    if x_field is None or y_field is None:
        columns = _list_columns(client, run)
        if columns is None:
            return None
        x_field, y_field = _resolve_axes(run, plan, columns)
    data = None
    for attempt in (1, 2):
        if x_field is None or y_field is None or x_field == y_field:
            logger.warning(f"Run {run.uid} ({run.plan_name} #{run.scan_id}): cannot resolve "
                           f"axes (x={x_field}, y={y_field})")
            return None
        try:
            data = client.stream_columns(run.uid, "primary", [x_field, y_field])
            break
        except TiledNoSuchField as exc:
            if attempt == 2 or columns is not None:
                logger.warning(f"Run {run.uid}: column {exc.field} missing; giving up")
                return None
            columns = _list_columns(client, run)
            if columns is None:
                return None
            x_field, y_field = _resolve_axes(run, plan, columns)
            logger.info(f"Run {run.uid} ({run.plan_name}): {exc.field} missing, using "
                        f"x={x_field}, y={y_field}")
        except TiledBadResponse as exc:
            logger.warning(f"Run {run.uid} ({run.plan_name} #{run.scan_id}): no primary "
                           f"data ({exc})")
            return None
    if data is None:
        return None
    x, y = data[x_field], data[y_field]
    if x.ndim != 1 or x.size == 0 or x.shape != y.shape:
        logger.warning(f"Run {run.uid}: unusable arrays x{x.shape} y{y.shape}")
        return None
    baseline = {}
    if want_baseline:
        fields = [ENERGY_FIELD] + ([plan.result_field] if plan and plan.result_field else [])
        baseline = _baseline(client, run.uid, fields)
    return Scan(run, plan, x, y, x_field, y_field, baseline, _stored_stats(client, run))


def _list_columns(client: TiledClient, run: RunSummary) -> list[str] | None:
    try:
        return client.list_columns(run.uid, "primary")
    except TiledBadResponse as exc:
        logger.warning(f"Run {run.uid}: cannot list primary columns ({exc})")
        return None


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def decimate(items: Sequence, max_curves: int) -> list:
    """Thin a newest-first sequence to at most ``max_curves`` items.

    Keeps the newest item and then every k-th, k = ceil(n / max_curves), so
    the spacing is even and the newest run is always shown.
    """
    if max_curves < 1:
        raise ValueError("max_curves must be >= 1")
    items = list(items)
    if len(items) <= max_curves:
        return items
    step = math.ceil(len(items) / max_curves)
    return items[::step]


def group_of(run: RunSummary, registry: ScanRegistry) -> str:
    """Plot group of a run: the registry's group, else the plan name itself."""
    plan = registry.get(run.plan_name)
    return plan.group if plan else (run.plan_name or "?")


def _succeeded_by_group(runs: Iterable[RunSummary],
                        registry: ScanRegistry) -> dict[str, list[RunSummary]]:
    groups: dict[str, list[RunSummary]] = {}
    for run in runs:
        if run.succeeded:
            groups.setdefault(group_of(run, registry), []).append(run)
    return groups


def default_selection(runs: Sequence[RunSummary], registry: ScanRegistry,
                      max_curves: int) -> list[str]:
    """uids shown by default: per plot group, the successful runs thinned to
    at most ``max_curves`` (newest always kept).  ``runs`` is newest first.
    Failed and aborted runs are never selected by default.
    """
    uids = []
    for group_runs in _succeeded_by_group(runs, registry).values():
        uids += [r.uid for r in decimate(group_runs, max_curves)]
    return uids


def every_nth_selection(runs: Sequence[RunSummary], registry: ScanRegistry,
                        n: int) -> list[str]:
    """uids of every n-th successful run per plot group, starting with the newest."""
    if n < 1:
        raise ValueError("n must be >= 1")
    uids = []
    for group_runs in _succeeded_by_group(runs, registry).values():
        uids += [r.uid for r in group_runs[::n]]
    return uids


def energy_mismatch(scans: Sequence[Scan], tol_keV: float) -> set[str]:
    """uids of scans whose energy differs from the newest known energy by > tol.

    Scans without an energy are not flagged (unknown is not "different").
    """
    known = [s for s in scans if s.energy_keV is not None]
    if not known:
        return set()
    reference = max(known, key=lambda s: s.time or 0.0).energy_keV
    return {s.uid for s in known if abs(s.energy_keV - reference) > tol_keV}


def energy_segments(scans: Sequence[Scan], tol_keV: float) -> list[int]:
    """Segment index per scan, in the given (time) order: a new segment starts
    whenever the energy moves by more than ``tol_keV`` from the segment's first
    energy.  Scans without energy stay in the current segment.  Used to break
    trend lines at energy changes.
    """
    segments, current, reference = [], 0, None
    for scan in scans:
        energy = scan.energy_keV
        if energy is not None:
            if reference is None:
                reference = energy
            elif abs(energy - reference) > tol_keV:
                current += 1
                reference = energy
        segments.append(current)
    return segments


CSV_COLUMNS = ("uid", "plan_name", "scan_id", "start_time", "exit_status", "energy_keV",
               "x_field", "y_field", "x", "y")


def write_scans_csv(scans: Iterable[Scan], file) -> int:
    """Write scans as one long CSV table (one row per point); returns the row count.

    Long format keeps scans of different lengths in one file.  The first
    line is a ``#`` comment (it contains a comma), the column names are on
    the second line: load with ``pandas.read_csv(path, comment="#")``; in
    Igor or Excel skip the first line.  ``start_time`` is local ISO time.

    Args:
        scans: Scans to write, in the order given.
        file: Path or an open text file.
    """
    if isinstance(file, (str, bytes)) or hasattr(file, "__fspath__"):
        with open(file, "w", newline="", encoding="utf-8") as fh:
            return write_scans_csv(scans, fh)
    writer = csv.writer(file)
    file.write(f"# Matilda scan viewer export, "
               f"{datetime.datetime.now().astimezone().isoformat(timespec='seconds')}\n")
    writer.writerow(CSV_COLUMNS)
    rows = 0
    for scan in scans:
        run = scan.run
        start = (datetime.datetime.fromtimestamp(run.time).isoformat(timespec="seconds")
                 if run.time is not None else "")
        energy = "" if scan.energy_keV is None else repr(scan.energy_keV)
        for xv, yv in zip(scan.x, scan.y, strict=True):
            writer.writerow((run.uid, run.plan_name, run.scan_id, start, run.exit_status,
                             energy, scan.x_field, scan.y_field, repr(float(xv)),
                             repr(float(yv))))
            rows += 1
    return rows


SUMMARY_COLUMNS = ("uid", "plan_name", "scan_id", "start_time", "exit_status", "energy_keV",
                   "x_field", "y_field", "center", "fwhm", "sigma", "x_at_max_y", "max_y",
                   "min_y", "lineup_success", "lineup_reasons", "stats_source", "centroid_com", "snr",
                   "verdict", "verdict_reason", "stored_result_at_start")


def write_summary_csv(scans: Iterable[Scan], file,
                      thresholds: VerdictThresholds | None = None) -> int:
    """Write one row per scan with its peak statistics; returns the row count.

    ``center`` is the instrument's centroid (scan_analysis.signal_stats);
    ``stored_result_at_start`` is the plan's result field read at the start of
    the run, i.e. the previous successful run's result.  Scans not analysed
    yet are analysed here with ``thresholds``.  Same layout as
    :func:`write_scans_csv`: a ``#`` comment line, then the column names;
    load with ``pandas.read_csv(path, comment="#")``.
    """
    if isinstance(file, (str, bytes)) or hasattr(file, "__fspath__"):
        with open(file, "w", newline="", encoding="utf-8") as fh:
            return write_summary_csv(scans, fh, thresholds)
    writer = csv.writer(file)
    file.write(f"# Matilda scan viewer peak summary, "
               f"{datetime.datetime.now().astimezone().isoformat(timespec='seconds')}\n")
    writer.writerow(SUMMARY_COLUMNS)

    def cell(value):
        return "" if value is None else repr(value) if isinstance(value, float) else value

    rows = 0
    for scan in scans:
        s = scan.summary or scan.analyse(thresholds)
        run = scan.run
        start = (datetime.datetime.fromtimestamp(run.time).isoformat(timespec="seconds")
                 if run.time is not None else "")
        writer.writerow([cell(v) for v in (
            run.uid, run.plan_name, run.scan_id, start, run.exit_status, scan.energy_keV,
            scan.x_field, scan.y_field, s.center, s.fwhm, s.sigma, s.x_at_max_y, s.max_y,
            s.min_y, s.success, "; ".join(s.reasons), s.source, s.centroid_com, s.snr,
            s.verdict, s.verdict_reason, scan.stored_result)])
        rows += 1
    return rows


class ScanCache:
    """Downloaded scans by uid for one session.

    Only finished runs (with a stop document) are stored: they can no longer
    change, so a cached copy never goes stale.  Oldest entries are dropped
    beyond ``max_items``.
    """

    def __init__(self, max_items: int = 20000):
        self.max_items = max_items
        self._items: OrderedDict[str, Scan] = OrderedDict()

    def __len__(self) -> int:
        return len(self._items)

    def __contains__(self, uid: object) -> bool:
        return uid in self._items

    def get(self, uid: str) -> Scan | None:
        return self._items.get(uid)

    def uids(self) -> list[str]:
        """uids of all cached scans, oldest stored first."""
        return list(self._items)

    def put(self, scan: Scan) -> bool:
        """Store a scan; returns False (not stored) for unfinished runs."""
        if not scan.run.finished:
            return False
        self._items[scan.uid] = scan
        self._items.move_to_end(scan.uid)
        while len(self._items) > self.max_items:
            self._items.popitem(last=False)
        return True

    def clear(self) -> None:
        self._items.clear()


# ---------------------------------------------------------------------------
# Live demo: python -m matilda.scan_data [hours]
# ---------------------------------------------------------------------------

def _demo(hours: float = 6.0, per_group: int = 3) -> None:
    import datetime
    registry = load_registry()
    client = TiledClient.from_config()
    print(client, "| auth required:", client.auth_required())
    runs = find_runs(client, registry.plan_names(), since=time.time() - hours * 3600)
    print(f"{len(runs)} tune/find runs in the last {hours:g} h")
    for group in registry.groups():
        names = {p.plan_name for p in registry.plans_in_group(group)}
        chosen = [r for r in runs if r.plan_name in names][:per_group]
        for run in chosen:
            scan = fetch_scan(client, run, registry.get(run.plan_name))
            when = datetime.datetime.fromtimestamp(run.time or 0).strftime("%m-%d %H:%M:%S")
            if scan is None:
                print(f"  {group:5s} {run.plan_name:10s} #{run.scan_id} {when}  no data")
                continue
            print(f"  {group:5s} {run.plan_name:10s} #{run.scan_id:<6} {when} "
                  f"{run.exit_status:8s} {scan.x_field}/{scan.y_field} n={scan.x.size} "
                  f"E={scan.energy_keV} stored={scan.stored_result}")


if __name__ == "__main__":
    import sys
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    _demo(float(sys.argv[1]) if len(sys.argv) > 1 else 6.0)

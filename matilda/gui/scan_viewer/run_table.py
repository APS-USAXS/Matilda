"""
matilda.gui.scan_viewer.run_table
=================================
Middle pane of the scan viewer: the runs found by the last search, newest
first, with a checkbox per run that decides what is plotted.

Failed and aborted runs are grey and unchecked by default.  The energy cell
turns orange when the run's energy differs from the rest of its plot group
(``energy_tolerance_keV``).  Selection logic itself (default thinning, every
n-th) lives in ``matilda.scan_data``.

Downloaded runs also show their peak analysis (``matilda.scan_analysis``):
the aievaluator verdict (red when bad), the instrument's centroid ("Center",
grey italic when lineup2 would have rejected the peak and so stored nothing),
the FWHM and the maximum.  Tooltips give the reasons.
"""

from __future__ import annotations

import datetime
from collections.abc import Callable, Sequence

from matilda import scan_data as sd
from matilda.tiled_client import RunSummary

from .. import raised_buttons
from .._qt import (
    QAbstractItemView,
    QAbstractTableModel,
    QBrush,
    QColor,
    QFont,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QModelIndex,
    QPushButton,
    QSpinBox,
    Qt,
    QTableView,
    QVBoxLayout,
    QWidget,
    Signal,
)

COLUMNS = ("", "Time", "Plan", "Scan", "E (keV)", "Status", "Verdict", "Center", "FWHM",
           "Max", "x", "y")
_GREY = QColor("#8a8a8a")
_WARN = QColor("#f5c08a")
_BAD = QColor("#f4b6b6")


class RunTableModel(QAbstractTableModel):
    """Runs plus their checked state; downloaded scans fill in energy and fields."""

    check_changed = Signal()

    def __init__(self, registry: sd.ScanRegistry, parent=None):
        super().__init__(parent)
        self._registry = registry
        self._runs: list[RunSummary] = []
        self._checked: set[str] = set()
        self._scans: dict[str, sd.Scan] = {}
        self._odd_energy: set[str] = set()

    # --- data in --------------------------------------------------------------

    def set_runs(self, runs: Sequence[RunSummary], checked: Sequence[str]) -> None:
        self.beginResetModel()
        self._runs = list(runs)
        uids = {r.uid for r in self._runs}
        self._checked = {u for u in checked if u in uids}
        self.endResetModel()
        self.check_changed.emit()

    def merge_runs(self, runs: Sequence[RunSummary], check_new: bool) -> list[str]:
        """Merge a fresh search into the table (auto-refresh).

        Runs not listed yet are added.  A listed run whose stored summary is
        unfinished (no exit status: it was running at an earlier search) is
        replaced by its fresh summary once that one is finished, so a tune
        caught mid-run is checked, downloaded and plotted when it ends
        (code review 2026-12, S2).  Finished runs never change and are kept.

        Args:
            runs: Runs from the search.
            check_new: Check the added and newly finished runs that succeeded.

        Returns:
            uids of the added and the newly finished runs.
        """
        index = {r.uid: i for i, r in enumerate(self._runs)}
        new = [r for r in runs if r.uid not in index]
        finished = [r for r in runs if r.uid in index and r.finished
                    and not self._runs[index[r.uid]].finished]
        if not new and not finished:
            return []
        self.beginResetModel()
        merged = list(self._runs)
        for run in finished:
            merged[index[run.uid]] = run
        self._runs = sorted(merged + new, key=lambda r: r.time or 0.0, reverse=True)
        if check_new:
            self._checked |= {r.uid for r in new + finished if r.succeeded}
        self.endResetModel()
        self.check_changed.emit()
        return [r.uid for r in new + finished]

    def set_scan(self, scan: sd.Scan) -> None:
        self._scans[scan.uid] = scan
        row = next((i for i, r in enumerate(self._runs) if r.uid == scan.uid), None)
        if row is not None:
            self.dataChanged.emit(self.index(row, 0), self.index(row, len(COLUMNS) - 1))

    def set_odd_energy(self, uids: set[str]) -> None:
        self._odd_energy = set(uids)
        if self._runs:
            col = COLUMNS.index("E (keV)")
            self.dataChanged.emit(self.index(0, col), self.index(len(self._runs) - 1, col))

    def set_checked(self, uids: Sequence[str]) -> None:
        self.beginResetModel()
        self._checked = set(uids) & {r.uid for r in self._runs}
        self.endResetModel()
        self.check_changed.emit()

    # --- data out ---------------------------------------------------------------

    def runs(self) -> list[RunSummary]:
        return list(self._runs)

    def checked_uids(self) -> list[str]:
        return [r.uid for r in self._runs if r.uid in self._checked]

    def run_at(self, row: int) -> RunSummary:
        return self._runs[row]

    # --- Qt model API ---------------------------------------------------------------

    def rowCount(self, parent=QModelIndex()):
        return 0 if parent.isValid() else len(self._runs)

    def columnCount(self, parent=QModelIndex()):
        return len(COLUMNS)

    def headerData(self, section, orientation, role=Qt.ItemDataRole.DisplayRole):
        if role == Qt.ItemDataRole.DisplayRole and orientation == Qt.Orientation.Horizontal:
            return COLUMNS[section]
        return None

    def flags(self, index):
        base = Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsSelectable
        if index.column() == 0:
            base |= Qt.ItemFlag.ItemIsUserCheckable
        return base

    def data(self, index, role=Qt.ItemDataRole.DisplayRole):
        if not index.isValid():
            return None
        run = self._runs[index.row()]
        col = index.column()
        if role == Qt.ItemDataRole.CheckStateRole and col == 0:
            return Qt.CheckState.Checked if run.uid in self._checked else Qt.CheckState.Unchecked
        name = COLUMNS[col]
        scan = self._scans.get(run.uid)
        summary = scan.summary if scan is not None else None
        rejected = summary is not None and summary.success is False
        if role == Qt.ItemDataRole.ForegroundRole:
            if not run.succeeded or (name == "Center" and rejected):
                return QBrush(_GREY)
            return None
        if role == Qt.ItemDataRole.FontRole and name == "Center" and rejected:
            font = QFont()
            font.setItalic(True)
            return font
        if role == Qt.ItemDataRole.BackgroundRole:
            if name == "E (keV)" and run.uid in self._odd_energy:
                return QBrush(_WARN)
            if name == "Verdict" and summary is not None and summary.verdict == "bad":
                return QBrush(_BAD)
            return None
        if role == Qt.ItemDataRole.ToolTipRole:
            return _tooltip(name, run, scan)
        if role != Qt.ItemDataRole.DisplayRole:
            return None
        plan = self._registry.get(run.plan_name)
        if name == "Time":
            return _fmt_time(run.time)
        if name == "Plan":
            return run.plan_name
        if name == "Scan":
            return "" if run.scan_id is None else str(run.scan_id)
        if name == "E (keV)":
            return "" if scan is None or scan.energy_keV is None else f"{scan.energy_keV:.4f}"
        if name == "Status":
            return run.exit_status or "running"
        if name == "Verdict":
            return summary.verdict if summary else ""
        if name == "Center":
            return _fmt_num(summary.center if summary else None, ".8g")
        if name == "FWHM":
            return _fmt_num(summary.fwhm if summary else None, ".4g")
        if name == "Max":
            return _fmt_num(summary.max_y if summary else None, ".4g")
        if name == "x":
            return scan.x_field if scan else (plan.x_field if plan else "") or ""
        if name == "y":
            return scan.y_field if scan else (plan.y_field if plan else "") or ""
        return None

    def setData(self, index, value, role=Qt.ItemDataRole.EditRole):
        if role != Qt.ItemDataRole.CheckStateRole or index.column() != 0:
            return False
        uid = self._runs[index.row()].uid
        if _is_checked(value):
            self._checked.add(uid)
        else:
            self._checked.discard(uid)
        self.dataChanged.emit(index, index)
        self.check_changed.emit()
        return True


def _is_checked(value) -> bool:
    """CheckStateRole value from a view: enum or int depending on the binding."""
    if value == Qt.CheckState.Checked:
        return True
    try:
        return int(value) == Qt.CheckState.Checked.value
    except (TypeError, ValueError, AttributeError):
        return False


def _fmt_num(value: float | None, fmt: str) -> str:
    return "" if value is None else format(value, fmt)


def _tooltip(name: str, run: RunSummary, scan: sd.Scan | None) -> str:
    """Per-column tooltip: the reasons behind the analysis columns."""
    base = f"{_fmt_time(run.time, full=True)}  uid {run.uid}"
    summary = scan.summary if scan is not None else None
    if summary is None or name not in ("Verdict", "Center", "FWHM", "Max"):
        return base
    if name == "Verdict":
        why = summary.verdict_reason or "all aievaluator checks passed"
        snr = "" if summary.snr is None else f"\nSNR {summary.snr:.1f}"
        return f"aievaluator verdict: {summary.verdict} ({why}){snr}"
    if name == "Center":
        source = ("stored by the instrument (signal_stats stream)" if summary.source == "stored"
                  else "recomputed here with the instrument's formula (apstools centroid)")
        if summary.success is False:
            verdict = ("lineup2 peak test failed: " + " ".join(summary.reasons)
                       + "\n(a tune then stores nothing and returns the motor to its start)")
        elif summary.success:
            verdict = "lineup2 peak test passed (a tune moves the motor to this centroid)."
        else:
            verdict = ""
        if scan.kind == "find":
            verdict += "\nfind_* wide-search steps move to the maximum, not the centroid."
        stored = scan.stored_result
        before = "" if stored is None else f"\nCenter stored before this run: {stored:.8g}"
        return f"Centroid, {source}.\n{verdict}{before}"
    return base


def _fmt_time(t: float | None, full: bool = False) -> str:
    if t is None:
        return ""
    fmt = "%Y-%m-%d %H:%M:%S" if full else "%m-%d %H:%M:%S"
    return datetime.datetime.fromtimestamp(t).strftime(fmt)


class RunTable(QWidget):
    """The run table with All / None / Default / Every-n-th buttons.

    Args:
        registry: Scan-plan registry.
        max_curves: Callable giving the current max-curves setting (Default button).

    Signals:
        checked_changed(list): uids currently checked (table order).
    """

    checked_changed = Signal(object)

    def __init__(self, registry: sd.ScanRegistry, max_curves: Callable[[], int], parent=None):
        super().__init__(parent)
        self._registry = registry
        self._max_curves = max_curves
        self.model = RunTableModel(registry, self)
        self.model.check_changed.connect(
            lambda: self.checked_changed.emit(self.model.checked_uids()))

        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        self._summary = QLabel("No search yet.")
        layout.addWidget(self._summary)

        self.view = QTableView()
        self.view.setModel(self.model)
        self.view.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.view.setAlternatingRowColors(True)
        self.view.verticalHeader().setVisible(False)
        self.view.verticalHeader().setDefaultSectionSize(20)
        header = self.view.horizontalHeader()
        header.setSectionResizeMode(QHeaderView.ResizeMode.ResizeToContents)
        header.setStretchLastSection(True)
        layout.addWidget(self.view, 1)

        buttons = QHBoxLayout()
        for label, tip, slot in (
            ("All", "Check every listed run (may download many)", self._all),
            ("None", "Uncheck every run", self._none),
            ("Default", "Newest successful runs, thinned to Max curves per plot", self._default),
        ):
            btn = QPushButton(label)
            raised_buttons.set_role(btn, None, size="small")
            btn.setToolTip(tip)
            btn.clicked.connect(slot)
            buttons.addWidget(btn)
        every = QPushButton("Every")
        raised_buttons.set_role(every, None, size="small")
        every.setToolTip("Check every n-th successful run of each plot group")
        self._nth = QSpinBox()
        self._nth.setRange(1, 100)
        self._nth.setValue(5)
        self._nth.setPrefix("n = ")
        every.clicked.connect(self._every_nth)
        buttons.addWidget(every)
        buttons.addWidget(self._nth)
        buttons.addStretch(1)
        layout.addLayout(buttons)

    def set_summary(self, text: str) -> None:
        self._summary.setText(text)

    def _all(self) -> None:
        self.model.set_checked([r.uid for r in self.model.runs()])

    def _none(self) -> None:
        self.model.set_checked([])

    def _default(self) -> None:
        self.model.set_checked(sd.default_selection(self.model.runs(), self._registry,
                                                    self._max_curves()))

    def _every_nth(self) -> None:
        self.model.set_checked(sd.every_nth_selection(self.model.runs(), self._registry,
                                                      self._nth.value()))

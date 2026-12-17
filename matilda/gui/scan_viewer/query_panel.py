"""
matilda.gui.scan_viewer.query_panel
===================================
Left pane of the scan viewer: which plans, which time window, how many
curves, Refresh / auto-refresh, and the server status line.

The panel only collects the query; the main window runs it.
"""

from __future__ import annotations

import time

from matilda import scan_data as sd

from .. import raised_buttons
from .._qt import (
    QCheckBox,
    QDateTime,
    QDateTimeEdit,
    QFormLayout,
    QGridLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
    Signal,
)

QUICK_HOURS = (1, 4, 12, 24, 72)
KIND_TITLES = {"tune": "Tunes", "find": "Find", "line": "Line scans", "energy": "Energy scans"}


class QueryPanel(QWidget):
    """Plan selection, time window and refresh controls.

    Signals:
        refresh_requested(): the user asked for a refresh (button or quick time).
        auto_refresh_changed(bool, int): auto-refresh on/off, interval in s.
    """

    refresh_requested = Signal()
    auto_refresh_changed = Signal(bool, int)

    def __init__(self, registry: sd.ScanRegistry, default_max_curves: int, parent=None):
        super().__init__(parent)
        self._registry = registry
        self._plan_boxes: dict[str, QCheckBox] = {}
        self._build(default_max_curves)

    # --- UI -----------------------------------------------------------------

    def _build(self, default_max_curves: int) -> None:
        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)

        # Plans, grouped by kind
        for kind in sd.KINDS:
            plans = [p for p in self._registry if p.kind == kind]
            if not plans:
                continue
            box = QGroupBox(KIND_TITLES.get(kind, kind))
            grid = QGridLayout(box)
            grid.setContentsMargins(6, 4, 6, 4)
            for i, plan in enumerate(plans):
                cb = QCheckBox(plan.plan_name)
                cb.setChecked(kind == "tune")
                cb.setToolTip(f"group '{plan.group}': x = {plan.x_field or 'from metadata'}, "
                              f"y = {plan.y_field or 'from metadata'}")
                self._plan_boxes[plan.plan_name] = cb
                grid.addWidget(cb, i // 2, i % 2)
            layout.addWidget(box)

        # Time window
        tbox = QGroupBox("Time window")
        tl = QVBoxLayout(tbox)
        quick = QHBoxLayout()
        quick.addWidget(QLabel("Last"))
        for hours in QUICK_HOURS:
            btn = QPushButton(f"{hours} h" if hours < 72 else "3 d")
            raised_buttons.set_role(btn, None, size="small")
            btn.setToolTip(f"Show the last {hours} hours and refresh")
            btn.clicked.connect(lambda checked=False, h=hours: self._quick(h))
            quick.addWidget(btn)
        tl.addLayout(quick)
        form = QFormLayout()
        self._hours = QSpinBox()
        self._hours.setRange(1, 24 * 14)
        self._hours.setValue(4)
        self._hours.setSuffix(" h")
        self._hours.setToolTip("Window ending now; used unless a date range is set")
        form.addRow("Last:", self._hours)
        self._use_range = QCheckBox("Use date range instead")
        form.addRow(self._use_range)
        now = QDateTime.currentDateTime()
        self._from = QDateTimeEdit(now.addSecs(-24 * 3600))
        self._to = QDateTimeEdit(now)
        for edit in (self._from, self._to):
            edit.setCalendarPopup(True)
            edit.setDisplayFormat("yyyy-MM-dd HH:mm")
            edit.setEnabled(False)
        self._use_range.toggled.connect(self._from.setEnabled)
        self._use_range.toggled.connect(self._to.setEnabled)
        self._use_range.toggled.connect(lambda on: self._hours.setEnabled(not on))
        form.addRow("From:", self._from)
        form.addRow("To:", self._to)
        tl.addLayout(form)
        layout.addWidget(tbox)

        # Curves and refresh
        rbox = QGroupBox("Display")
        rl = QFormLayout(rbox)
        self._max_curves = QSpinBox()
        self._max_curves.setRange(1, 500)
        self._max_curves.setValue(default_max_curves)
        self._max_curves.setToolTip("Most curves per plot by default; older runs are thinned")
        rl.addRow("Max curves:", self._max_curves)
        layout.addWidget(rbox)

        self._refresh = QPushButton("Refresh")
        raised_buttons.set_role(self._refresh, "primary", size="large")
        self._refresh.setToolTip("Search Tiled and download the selected runs")
        self._refresh.clicked.connect(self.refresh_requested)
        layout.addWidget(self._refresh)

        auto = QHBoxLayout()
        self._auto = QCheckBox("Auto-refresh every")
        self._auto_s = QSpinBox()
        self._auto_s.setRange(15, 3600)
        self._auto_s.setValue(60)
        self._auto_s.setSuffix(" s")
        self._auto.setToolTip("Re-run the search periodically; only new runs are downloaded")
        self._auto.toggled.connect(self._emit_auto)
        self._auto_s.valueChanged.connect(self._emit_auto)
        auto.addWidget(self._auto)
        auto.addWidget(self._auto_s)
        layout.addLayout(auto)

        layout.addStretch(1)
        self._server = QLabel("Server: checking…")
        self._server.setWordWrap(True)
        self._server.setStyleSheet("color: grey;")
        layout.addWidget(self._server)

    def _quick(self, hours: int) -> None:
        self._use_range.setChecked(False)
        self._hours.setValue(hours)
        self.refresh_requested.emit()

    def _emit_auto(self, *_args) -> None:
        self.auto_refresh_changed.emit(self._auto.isChecked(), self._auto_s.value())

    # --- state --------------------------------------------------------------

    def selected_plans(self) -> list[str]:
        return [name for name, cb in self._plan_boxes.items() if cb.isChecked()]

    def time_window(self) -> tuple[float, float | None]:
        """(since, until) as POSIX seconds; until None means 'now' (open end)."""
        if self._use_range.isChecked():
            since = self._from.dateTime().toSecsSinceEpoch()
            until = self._to.dateTime().toSecsSinceEpoch()
            return float(min(since, until)), float(max(since, until))
        return time.time() - self._hours.value() * 3600.0, None

    def uses_date_range(self) -> bool:
        return self._use_range.isChecked()

    def max_curves(self) -> int:
        return self._max_curves.value()

    def set_busy(self, busy: bool) -> None:
        self._refresh.setEnabled(not busy)

    def set_server_status(self, text: str, ok: bool) -> None:
        self._server.setText(text)
        self._server.setStyleSheet("" if ok else "color: #c0392b;")

    def state(self) -> dict:
        """Settings worth restoring next session."""
        return {"plans": self.selected_plans(), "hours": self._hours.value(),
                "max_curves": self._max_curves.value(), "auto_s": self._auto_s.value()}

    def restore(self, state: dict) -> None:
        plans = state.get("plans")
        if isinstance(plans, list):
            for name, cb in self._plan_boxes.items():
                cb.setChecked(name in plans)
        for key, widget in (("hours", self._hours), ("max_curves", self._max_curves),
                            ("auto_s", self._auto_s)):
            value = state.get(key)
            if isinstance(value, int):
                widget.setValue(value)

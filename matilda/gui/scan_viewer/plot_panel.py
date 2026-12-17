"""
matilda.gui.scan_viewer.plot_panel
==================================
Right pane of the scan viewer: one tab per plot group (mr, ar, a2rp, dx, dy,
…), each an overlay of the checked scans of that group.

* 10 curves or fewer: tab10 colours, newest first, with a legend
  ``#scan HH:MM``.  More: colour by time (viridis, dark = oldest), no legend.
* ``find_*`` scans dashed, failed or aborted runs dotted.
* An orange banner when the scans in a tab differ in X-ray energy by more
  than ``energy_tolerance_keV``: those curves are not directly comparable.
* Export of the current tab as CSV (``scan_data.write_scans_csv``) or image.
"""

from __future__ import annotations

import datetime
from pathlib import Path

import numpy as np
import pyqtgraph as pg

from matilda import scan_data as sd

from .. import raised_buttons
from .._qt import (
    QCheckBox,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPushButton,
    Qt,
    QTabWidget,
    QVBoxLayout,
    QWidget,
    Signal,
)

pg.setConfigOption("background", "w")
pg.setConfigOption("foreground", "k")

# matplotlib tab10, as in Matilda's JPEG plots and usaxs-qmonitor.
TAB10 = ("#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd",
         "#8c564b", "#e377c2", "#7f7f7f", "#bcbd22", "#17becf")
LEGEND_MAX = 10


def curve_label(scan: sd.Scan) -> str:
    when = datetime.datetime.fromtimestamp(scan.time).strftime("%H:%M") if scan.time else "?"
    tag = "" if scan.run.succeeded else f" [{scan.run.exit_status or 'running'}]"
    return f"#{scan.run.scan_id} {when}{tag}"


def curve_description(scan: sd.Scan) -> str:
    when = (datetime.datetime.fromtimestamp(scan.time).strftime("%Y-%m-%d %H:%M:%S")
            if scan.time else "?")
    energy = "" if scan.energy_keV is None else f", E = {scan.energy_keV:.4f} keV"
    return (f"{scan.run.plan_name} #{scan.run.scan_id}  {when}  "
            f"({scan.run.exit_status}{energy})  uid {scan.uid}")


class GroupPlot(QWidget):
    """One tab: energy banner, info line, and the overlay plot."""

    curve_clicked = Signal(object)

    def __init__(self, group: str, parent=None):
        super().__init__(parent)
        self.group = group
        self.scans: list[sd.Scan] = []
        layout = QVBoxLayout(self)
        layout.setContentsMargins(2, 2, 2, 2)
        self.banner = QLabel()
        self.banner.setWordWrap(True)
        self.banner.setStyleSheet("background: #f5c08a; color: #20303c; padding: 3px;")
        self.banner.hide()
        layout.addWidget(self.banner)
        self.info = QLabel()
        self.info.setStyleSheet("color: grey;")
        layout.addWidget(self.info)
        self.widget = pg.PlotWidget()
        self.plot = self.widget.getPlotItem()
        self.plot.showGrid(x=True, y=True, alpha=0.3)
        self.plot.getAxis("bottom").enableAutoSIPrefix(False)
        self.plot.setTitle(group)
        layout.addWidget(self.widget, 1)

    def show_scans(self, scans: list[sd.Scan], normalise: bool, tol_keV: float) -> set[str]:
        """Redraw with ``scans`` (newest first); returns uids with an odd energy."""
        self.scans = scans
        self.plot.clear()
        if self.plot.legend is not None:
            self.plot.legend.scene().removeItem(self.plot.legend)
            self.plot.legend = None
        odd = sd.energy_mismatch(scans, tol_keV)
        if not scans:
            self.info.setText("No checked runs in this group.")
            self.banner.hide()
            return odd
        use_legend = len(scans) <= LEGEND_MAX
        if use_legend:
            self.plot.addLegend(offset=(-10, 10))
        colours = self._colours(scans, use_legend)
        for scan, colour in zip(scans, colours, strict=True):
            y = scan.y
            if normalise:
                top = np.nanmax(y) if y.size else 0.0
                y = y / top if top else y
            pen = pg.mkPen(colour, width=2 if use_legend else 1.5)
            if not scan.run.succeeded:
                pen.setStyle(Qt.PenStyle.DotLine)
            elif scan.kind == "find":
                pen.setStyle(Qt.PenStyle.DashLine)
            item = self.plot.plot(scan.x, y, pen=pen,
                                  name=curve_label(scan) if use_legend else None)
            item.setCurveClickable(True, width=6)
            item.sigClicked.connect(lambda _item, *_a, s=scan: self.curve_clicked.emit(s))
        first = scans[0]
        self.plot.setLabel("bottom", first.x_field)
        self.plot.setLabel("left", first.y_field + (" (normalised to max)" if normalise else ""))
        fields = {(s.x_field, s.y_field) for s in scans}
        times = [s.time for s in scans if s.time]
        span = ""
        if times:
            fmt = "%m-%d %H:%M"
            span = (f", {datetime.datetime.fromtimestamp(min(times)).strftime(fmt)} → "
                    f"{datetime.datetime.fromtimestamp(max(times)).strftime(fmt)}")
        colour_note = "" if use_legend else "; colour = time (dark oldest → yellow newest)"
        mixed = "  ⚠ mixed axis fields" if len(fields) > 1 else ""
        self.info.setText(f"{len(scans)} curves{span}{colour_note}{mixed}")
        if odd:
            energies = sorted({round(s.energy_keV, 4) for s in scans if s.energy_keV is not None})
            self.banner.setText(
                f"⚠ X-ray energy differs by more than {tol_keV * 1000:.0f} eV between these "
                f"runs ({', '.join(f'{e:g}' for e in energies)} keV); curves are not "
                f"directly comparable. Odd runs are highlighted in the table.")
            self.banner.show()
        else:
            self.banner.hide()
        return odd

    @staticmethod
    def _colours(scans: list[sd.Scan], use_legend: bool) -> list:
        if use_legend:
            return [TAB10[i % len(TAB10)] for i in range(len(scans))]
        times = np.array([s.time or 0.0 for s in scans])
        lo, hi = times.min(), times.max()
        frac = (times - lo) / (hi - lo) if hi > lo else np.ones_like(times)
        cmap = pg.colormap.get("viridis")
        return [cmap.map(float(f), mode="qcolor") for f in frac]


class PlotPanel(QWidget):
    """Tabs of GroupPlots plus the normalise / export controls.

    Signals:
        odd_energy_changed(set): uids flagged for energy, across all tabs.
        curve_clicked(object): the Scan whose curve was clicked.
    """

    odd_energy_changed = Signal(object)
    curve_clicked = Signal(object)

    def __init__(self, groups: list[str], tol_keV: float, parent=None):
        super().__init__(parent)
        self._tol = tol_keV
        self._plots: dict[str, GroupPlot] = {}
        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)

        controls = QHBoxLayout()
        self.normalise = QCheckBox("Normalise to max")
        self.normalise.setToolTip("Divide each curve by its maximum to compare shapes")
        self.normalise.toggled.connect(self._redraw)
        controls.addWidget(self.normalise)
        controls.addStretch(1)
        csv_btn = QPushButton("Export CSV…")
        raised_buttons.set_role(csv_btn, "tool")
        csv_btn.setToolTip("Save the curves of the current tab as a CSV table")
        csv_btn.clicked.connect(self._export_csv)
        img_btn = QPushButton("Save image…")
        raised_buttons.set_role(img_btn, "tool")
        img_btn.setToolTip("Save the current plot as PNG or JPEG")
        img_btn.clicked.connect(self._save_image)
        controls.addWidget(csv_btn)
        controls.addWidget(img_btn)
        layout.addLayout(controls)

        self.tabs = QTabWidget()
        layout.addWidget(self.tabs, 1)
        for group in groups:
            self._add_tab(group)
        self._scans: list[sd.Scan] = []

    def _add_tab(self, group: str) -> GroupPlot:
        plot = GroupPlot(group)
        plot.curve_clicked.connect(self.curve_clicked)
        self._plots[group] = plot
        self.tabs.addTab(plot, group)
        return plot

    def show_scans(self, scans: list[sd.Scan]) -> None:
        """Plot ``scans`` (newest first), split into their groups' tabs."""
        self._scans = list(scans)
        self._redraw()

    def _redraw(self, *_args) -> None:
        by_group: dict[str, list[sd.Scan]] = {g: [] for g in self._plots}
        for scan in self._scans:
            by_group.setdefault(scan.group, []).append(scan)
        odd: set[str] = set()
        for group, scans in by_group.items():
            plot = self._plots.get(group) or self._add_tab(group)
            odd |= plot.show_scans(scans, self.normalise.isChecked(), self._tol)
            index = self.tabs.indexOf(plot)
            self.tabs.setTabText(index, f"{group} ({len(scans)})" if scans else group)
        self.odd_energy_changed.emit(odd)

    def current_plot(self) -> GroupPlot | None:
        widget = self.tabs.currentWidget()
        return widget if isinstance(widget, GroupPlot) else None

    def select_group(self, group: str) -> None:
        plot = self._plots.get(group)
        if plot is not None:
            self.tabs.setCurrentWidget(plot)

    def _default_name(self, plot: GroupPlot) -> str:
        return f"scans_{plot.group}_{datetime.datetime.now():%Y%m%d_%H%M}"

    def _export_csv(self) -> None:
        plot = self.current_plot()
        if plot is None or not plot.scans:
            QMessageBox.information(self, "Nothing to export", "No curves in this tab.")
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export curves as CSV", str(Path.home() / f"{self._default_name(plot)}.csv"),
            "CSV files (*.csv);;All files (*)")
        if not path:
            return
        try:
            rows = sd.write_scans_csv(plot.scans, path)
        except OSError as exc:
            QMessageBox.warning(self, "Export failed", f"Could not write {path}:\n{exc}")
            return
        self.window().statusBar().showMessage(f"Wrote {rows} rows to {path}", 8000)

    def _save_image(self) -> None:
        plot = self.current_plot()
        if plot is None:
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Save plot image", str(Path.home() / f"{self._default_name(plot)}.png"),
            "PNG images (*.png);;JPEG images (*.jpg *.jpeg);;All files (*)")
        if not path:
            return
        try:
            from pyqtgraph.exporters import ImageExporter
            exporter = ImageExporter(plot.plot)
            exporter.parameters()["width"] = 1600
            exporter.export(path)
        except Exception as exc:
            QMessageBox.warning(self, "Export failed", f"Could not save image:\n{exc}")
            return
        self.window().statusBar().showMessage(f"Saved {path}", 8000)


__all__ = ["PlotPanel", "GroupPlot", "curve_label", "curve_description", "TAB10"]

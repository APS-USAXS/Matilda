"""
matilda.gui.scan_viewer.plot_panel
==================================
Right pane of the scan viewer: one tab per plot group (mr, ar, a2rp, dx, dy,
…), each an overlay of the checked scans of that group above a trend plot.

* 10 curves or fewer: tab10 colours, newest first, with a legend
  ``#scan HH:MM``.  More: colour by time (viridis, dark = oldest), no legend.
* ``find_*`` scans dashed, failed or aborted runs dotted.
* An orange banner when the scans in a tab differ in X-ray energy by more
  than ``energy_tolerance_keV``: those curves are not directly comparable.
* "Shift to center" subtracts each scan's centroid (the instrument's
  definition, ``matilda.scan_analysis``) to compare shapes when the peak moved.
* Trend: center, FWHM or maximum vs time, one point per plotted scan in the
  same colour as its curve; the line breaks at energy changes.  Hollow points:
  lineup2 would have rejected the peak.  Triangles: find_* scans.
* Export of the current tab: curves (``scan_data.write_scans_csv``), the peak
  table (``scan_data.write_summary_csv``) or an image of the overlay.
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
    QComboBox,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPushButton,
    QSplitter,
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

# Trend quantities: combo label -> (ScanSummary attribute, axis label).
TRENDS = {
    "Center": ("center", "center"),
    "FWHM": ("fwhm", "FWHM"),
    "Max": ("max_y", "maximum"),
    "Off": (None, ""),
}


def curve_label(scan: sd.Scan) -> str:
    when = datetime.datetime.fromtimestamp(scan.time).strftime("%H:%M") if scan.time else "?"
    tag = "" if scan.run.succeeded else f" [{scan.run.exit_status or 'running'}]"
    return f"#{scan.run.scan_id} {when}{tag}"


def curve_description(scan: sd.Scan) -> str:
    when = (datetime.datetime.fromtimestamp(scan.time).strftime("%Y-%m-%d %H:%M:%S")
            if scan.time else "?")
    energy = "" if scan.energy_keV is None else f", E = {scan.energy_keV:.4f} keV"
    peak = ""
    if scan.summary is not None and scan.summary.center is not None:
        peak = f", center {scan.summary.center:.8g}, {scan.summary.verdict}"
    return (f"{scan.run.plan_name} #{scan.run.scan_id}  {when}  "
            f"({scan.run.exit_status}{energy}{peak})  uid {scan.uid}")


def trend_points(scans: list[sd.Scan], attr: str, tol_keV: float) -> list[list[tuple]]:
    """(time, value, scan) per scan with both, oldest first, split into energy segments.

    Kept free of Qt so the segmentation can be tested headless.
    """
    ordered = sorted((s for s in scans if s.time is not None), key=lambda s: s.time)
    segments: list[list[tuple]] = []
    last = None
    for scan, seg in zip(ordered, sd.energy_segments(ordered, tol_keV), strict=True):
        value = getattr(scan.summary, attr, None) if scan.summary is not None else None
        if value is None:
            continue
        if seg != last:
            segments.append([])
            last = seg
        segments[-1].append((scan.time, value, scan))
    return segments


class GroupPlot(QWidget):
    """One tab: energy banner, info line, the overlay plot and the trend plot."""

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

        self.trend_widget = pg.PlotWidget(axisItems={"bottom": pg.DateAxisItem()})
        self.trend = self.trend_widget.getPlotItem()
        self.trend.showGrid(x=True, y=True, alpha=0.3)
        self.trend.getAxis("left").enableAutoSIPrefix(False)

        self.splitter = QSplitter(Qt.Orientation.Vertical)
        self.splitter.addWidget(self.widget)
        self.splitter.addWidget(self.trend_widget)
        self.splitter.setStretchFactor(0, 3)
        self.splitter.setStretchFactor(1, 1)
        self.splitter.setSizes([600, 220])
        layout.addWidget(self.splitter, 1)

    def show_scans(self, scans: list[sd.Scan], normalise: bool, tol_keV: float,
                   shift: bool = False, trend: str = "Center") -> set[str]:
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
            self._draw_trend([], [], trend, tol_keV)
            return odd
        use_legend = len(scans) <= LEGEND_MAX
        if use_legend:
            self.plot.addLegend(offset=(-10, 10))
        colours = self._colours(scans, use_legend)
        unshifted = 0
        for scan, colour in zip(scans, colours, strict=True):
            x, y = scan.x, scan.y
            if shift:
                if scan.center is None:
                    unshifted += 1
                    continue
                x = x - scan.center
            if normalise:
                top = np.nanmax(y) if y.size else 0.0
                y = y / top if top else y
            pen = pg.mkPen(colour, width=2 if use_legend else 1.5)
            if not scan.run.succeeded:
                pen.setStyle(Qt.PenStyle.DotLine)
            elif scan.kind == "find":
                pen.setStyle(Qt.PenStyle.DashLine)
            item = self.plot.plot(x, y, pen=pen, name=curve_label(scan) if use_legend else None)
            item.setCurveClickable(True, width=6)
            item.sigClicked.connect(lambda _item, *_a, s=scan: self.curve_clicked.emit(s))
        first = scans[0]
        self.plot.setLabel("bottom", first.x_field + (" − center" if shift else ""))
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
        hidden = f"; {unshifted} without a center not shown" if unshifted else ""
        self.info.setText(f"{len(scans)} curves{span}{colour_note}{hidden}{mixed}")
        if odd:
            energies = sorted({round(s.energy_keV, 4) for s in scans if s.energy_keV is not None})
            self.banner.setText(
                f"⚠ X-ray energy differs by more than {tol_keV * 1000:.0f} eV between these "
                f"runs ({', '.join(f'{e:g}' for e in energies)} keV); curves are not "
                f"directly comparable. Odd runs are highlighted in the table.")
            self.banner.show()
        else:
            self.banner.hide()
        self._draw_trend(scans, colours, trend, tol_keV)
        return odd

    def rescale(self, x: bool = False, y: bool = False) -> None:
        """Turn auto-range back on for the overlay's x and/or y axis.

        pyqtgraph switches auto-range off for good as soon as the user zooms
        or pans with the mouse, so after a zoom a change of data scale
        (normalised max 1 vs raw currents of 1e8) would leave the view
        pointing at empty space until "View All".
        """
        if x:
            self.plot.enableAutoRange(axis="x")
        if y:
            self.plot.enableAutoRange(axis="y")

    def _draw_trend(self, scans: list[sd.Scan], colours: list, trend: str,
                    tol_keV: float) -> None:
        attr, label = TRENDS.get(trend, TRENDS["Center"])
        self.trend.clear()
        self.trend_widget.setVisible(attr is not None)
        if attr is None:
            return
        colour_of = {s.uid: c for s, c in zip(scans, colours, strict=True)}
        unit = scans[0].x_field if scans and attr in ("center", "fwhm") else (
            scans[0].y_field if scans else "")
        self.trend.setLabel("left", f"{label} ({unit})" if unit else label)
        line_pen = pg.mkPen("#9a9a9a", width=1)
        for segment in trend_points(scans, attr, tol_keV):
            t = np.array([p[0] for p in segment])
            v = np.array([p[1] for p in segment], dtype=float)
            if len(segment) > 1:
                self.trend.plot(t, v, pen=line_pen)
            spots = []
            for when, value, scan in segment:
                colour = colour_of.get(scan.uid, "#1f77b4")
                rejected = scan.summary.success is False
                spots.append({
                    "pos": (when, value), "data": scan, "size": 9,
                    "symbol": "t" if scan.kind == "find" else "o",
                    "pen": pg.mkPen(colour, width=1.5),
                    "brush": pg.mkBrush(None) if rejected else pg.mkBrush(colour),
                })
            scatter = pg.ScatterPlotItem(spots=spots)
            scatter.sigClicked.connect(
                lambda _item, points, *_a: points and self.curve_clicked.emit(points[0].data()))
            self.trend.addItem(scatter)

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
    """Tabs of GroupPlots plus the display and export controls.

    Signals:
        odd_energy_changed(set): uids flagged for energy, across all tabs.
        curve_clicked(object): the Scan whose curve or trend point was clicked.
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
        # Both change the data scale on one axis, so that axis is re-fitted;
        # other redraws (new scans, auto refresh) keep the user's zoom.
        self.normalise.toggled.connect(lambda: self._redraw_rescaled(y=True))
        controls.addWidget(self.normalise)
        self.shift = QCheckBox("Shift to center")
        self.shift.setToolTip("Subtract each scan's centroid (the value the tune moves to) "
                              "to compare shapes when the peak has moved")
        self.shift.toggled.connect(lambda: self._redraw_rescaled(x=True))
        controls.addWidget(self.shift)
        controls.addWidget(QLabel("Trend:"))
        self.trend = QComboBox()
        self.trend.addItems(list(TRENDS))
        self.trend.setToolTip("Quantity plotted against time below the curves")
        self.trend.currentTextChanged.connect(self._redraw)
        controls.addWidget(self.trend)
        controls.addStretch(1)
        for label, tip, slot in (
            ("Export CSV…", "Save the curves of the current tab as a CSV table",
             self._export_csv),
            ("Export table…", "Save center, FWHM, verdict, … of the current tab's scans "
             "(one row per scan)", self._export_table),
            ("Save image…", "Save the current curve plot as PNG or JPEG", self._save_image),
        ):
            btn = QPushButton(label)
            raised_buttons.set_role(btn, "tool")
            btn.setToolTip(tip)
            btn.clicked.connect(slot)
            controls.addWidget(btn)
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
            odd |= plot.show_scans(scans, self.normalise.isChecked(), self._tol,
                                   shift=self.shift.isChecked(),
                                   trend=self.trend.currentText())
            index = self.tabs.indexOf(plot)
            self.tabs.setTabText(index, f"{group} ({len(scans)})" if scans else group)
        self.odd_energy_changed.emit(odd)

    def _redraw_rescaled(self, x: bool = False, y: bool = False) -> None:
        """Redraw, then re-fit the given axis on every tab (not only the visible one)."""
        self._redraw()
        for plot in self._plots.values():
            plot.rescale(x=x, y=y)

    def state(self) -> dict:
        return {"normalise": self.normalise.isChecked(), "shift": self.shift.isChecked(),
                "trend": self.trend.currentText()}

    def restore(self, state: dict) -> None:
        self.normalise.setChecked(bool(state.get("normalise", False)))
        self.shift.setChecked(bool(state.get("shift", False)))
        if state.get("trend") in TRENDS:
            self.trend.setCurrentText(state["trend"])

    def current_plot(self) -> GroupPlot | None:
        widget = self.tabs.currentWidget()
        return widget if isinstance(widget, GroupPlot) else None

    def select_group(self, group: str) -> None:
        plot = self._plots.get(group)
        if plot is not None:
            self.tabs.setCurrentWidget(plot)

    def _default_name(self, plot: GroupPlot, what: str = "scans") -> str:
        return f"{what}_{plot.group}_{datetime.datetime.now():%Y%m%d_%H%M}"

    def _export(self, title: str, what: str, writer, unit: str) -> None:
        plot = self.current_plot()
        if plot is None or not plot.scans:
            QMessageBox.information(self, "Nothing to export", "No curves in this tab.")
            return
        path, _ = QFileDialog.getSaveFileName(
            self, title, str(Path.home() / f"{self._default_name(plot, what)}.csv"),
            "CSV files (*.csv);;All files (*)")
        if not path:
            return
        try:
            rows = writer(plot.scans, path)
        except OSError as exc:
            QMessageBox.warning(self, "Export failed", f"Could not write {path}:\n{exc}")
            return
        self.window().statusBar().showMessage(f"Wrote {rows} {unit} to {path}", 8000)

    def _export_csv(self) -> None:
        self._export("Export curves as CSV", "scans", sd.write_scans_csv, "rows")

    def _export_table(self) -> None:
        self._export("Export peak table as CSV", "peaks", sd.write_summary_csv, "scans")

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


__all__ = ["PlotPanel", "GroupPlot", "curve_label", "curve_description", "trend_points",
           "TAB10", "TRENDS"]

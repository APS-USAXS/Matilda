"""
matilda.gui.data_reduction.graph_panel
=======================================
Right panel: dual-axis pyqtgraph log-log plot.

Axis layout
-----------
Left  axis (cm⁻¹): calibrated / processed curves
  USAXS: Slit-smeared (SMR), Desmeared (DSM)
  SAXS/WAXS: Calibrated

Right axis (arb. units): raw / unnormalised curve (dashed grey)
  USAXS: Raw (R_data)
  SAXS/WAXS: Normalized (raw 1D)

Both axes share the same Q (X) axis.  Log-log mode is the default; the
"X log" / "Y log" buttons switch each axis to linear and redraw the last
result (ranges, limits and the pre-transformed right-axis curves follow the
mode).  Error bars are shown on calibrated (left-axis) curves only and can be
toggled with the toolbar button.

A "View 2D Image" button appears for SAXS/WAXS files only.
"""

import csv

import numpy as np
import pyqtgraph as pg

from .._qt import (
    QWidget, QVBoxLayout, QHBoxLayout, QPushButton, QFileDialog, QMessageBox, Qt, Signal,
)

from .sas_plot import make_sas_plot, draw_error_bars

# White background, black foreground — set before any pg widget is created.
pg.setConfigOption("background", "w")
pg.setConfigOption("foreground", "k")

_TWO_PI = 2.0 * np.pi


class _DspacingAxis(pg.AxisItem):
    """Top axis showing d = 2*pi/Q in Angstroms.

    The main X axis is log10(Q) in log mode and Q in linear mode
    (``log_x``).  This axis converts each tick value to d = 2*pi / Q and
    formats the result in Angstroms (no SI prefix).
    """

    log_x: bool = True

    def tickStrings(self, values, scale, spacing):
        strings = []
        for v in values:
            q = 10.0 ** v if self.log_x else v
            if q > 0:
                d = _TWO_PI / q
                if d >= 1e4:
                    strings.append(f"{d:.3g}")
                elif d >= 10:
                    strings.append(f"{d:.0f}")
                elif d >= 1:
                    strings.append(f"{d:.1f}")
                elif d >= 0.1:
                    strings.append(f"{d:.2f}")
                else:
                    strings.append(f"{d:.2g}")
            else:
                strings.append("")
        return strings


# ── Palette ──────────────────────────────────────────────────────────────────

# Right-axis raw curves: (color, Qt.PenStyle, width)
# Index 0 = sample raw, Index 1 = blank raw
_RAW_STYLES = [
    ((100, 100, 100), Qt.PenStyle.DashLine, 1.5),    # grey dashed  — sample raw
    (( 40, 180, 170), Qt.PenStyle.DotLine,  1.5),    # teal dotted  — blank raw
]


# ── Main widget ───────────────────────────────────────────────────────────────

class GraphPanel(QWidget):
    """Dual-axis log-log plot for reduction intermediate curves."""

    # Emitted when the "View 2D Image" button is clicked (SAXS/WAXS only)
    view_2d_requested = Signal(str, str, str)   # path, filename, technique

    def __init__(self, parent=None):
        super().__init__(parent)
        self._left_items: list  = []       # items on the left PlotItem
        self._error_bar_items: list = []   # subset of _left_items (error bars)
        self._right_items: list = []       # items on the right ViewBox
        self._last_result:    dict | None = None
        self._last_technique: str  | None = None
        self._last_path:      str  | None = None
        self._last_filename:  str  | None = None
        self._build_ui()

    # ── UI construction ───────────────────────────────────────────────────────

    def _build_ui(self):
        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.setSpacing(4)

        # Toolbar
        tb = QHBoxLayout()

        self._btn_xlog = QPushButton("X log")
        self._btn_xlog.setCheckable(True)
        self._btn_xlog.setChecked(True)
        self._btn_xlog.setToolTip("Toggle X-axis log scale")
        self._btn_xlog.clicked.connect(self._update_log_mode)
        tb.addWidget(self._btn_xlog)

        self._btn_ylog = QPushButton("Y log")
        self._btn_ylog.setCheckable(True)
        self._btn_ylog.setChecked(True)
        self._btn_ylog.setToolTip("Toggle Y-axis log scale")
        self._btn_ylog.clicked.connect(self._update_log_mode)
        tb.addWidget(self._btn_ylog)

        self._btn_errbar = QPushButton("Error bars")
        self._btn_errbar.setCheckable(True)
        self._btn_errbar.setChecked(False)
        self._btn_errbar.setToolTip("Show/hide error bars on calibrated curves")
        self._btn_errbar.clicked.connect(self._toggle_error_bars)
        tb.addWidget(self._btn_errbar)

        self._btn_clear = QPushButton("Clear")
        self._btn_clear.setToolTip("Remove all curves from the plot")
        self._btn_clear.clicked.connect(self.clear)
        tb.addWidget(self._btn_clear)

        tb.addStretch()

        self._btn_2d = QPushButton("View 2D Image")
        self._btn_2d.setToolTip(
            "Open 2D detector image viewer (SAXS/WAXS only)"
        )
        self._btn_2d.setVisible(False)
        self._btn_2d.clicked.connect(self._on_view_2d)
        tb.addWidget(self._btn_2d)

        self._btn_csv = QPushButton("Export CSV")
        self._btn_csv.setToolTip("Export displayed curves to CSV")
        self._btn_csv.clicked.connect(self._export_csv)
        tb.addWidget(self._btn_csv)

        self._btn_png = QPushButton("Export PNG")
        self._btn_png.setToolTip("Export plot as PNG image")
        self._btn_png.clicked.connect(self._export_png)
        tb.addWidget(self._btn_png)

        layout.addLayout(tb)

        # Graphics layout
        self._gl = pg.GraphicsLayoutWidget()
        self._plot = make_sas_plot(
            self._gl,
            row=0, col=0,
            x_label="Q  (Å⁻¹)",
            y_label="Intensity  (cm⁻¹)",
            parent_widget=self,
            jpeg_default_name="matilda_graph",
        )
        self._legend = self._plot.addLegend(offset=(10, 10))

        # ── Top X axis: D-spacing (d = 2π/Q) in Ångströms ────────────────
        # Replace the default (hidden) top axis with a D-spacing axis that
        # shares the main ViewBox X range but formats ticks as d values.
        # Grid lines come from the bottom Q axis only.
        self._top_ax = _DspacingAxis("top")
        self._top_ax.enableAutoSIPrefix(False)
        self._top_ax.setLabel("D  (Å)")
        self._top_ax.setGrid(False)
        self._top_ax.linkToView(self._plot.vb)
        # Remove default top axis item from the layout and insert ours
        old_top = self._plot.layout.itemAt(1, 1)
        if old_top is not None:
            self._plot.layout.removeItem(old_top)
        self._plot.layout.addItem(self._top_ax, 1, 1)
        self._top_ax.setStyle(showValues=True)

        # ── Right Y axis (raw/arb. units) ─────────────────────────────────
        self._right_vb = pg.ViewBox()
        self._right_ax = pg.AxisItem("right")
        self._right_ax.setLogMode(True)
        self._right_ax.enableAutoSIPrefix(False)
        self._right_ax.setLabel("Intensity  (arb. units)")

        # Row 2, col 3 = right side of the plot layout grid
        self._plot.layout.addItem(self._right_ax, 2, 3)
        self._plot.scene().addItem(self._right_vb)
        self._right_ax.linkToView(self._right_vb)
        self._right_vb.setXLink(self._plot)
        self._plot.vb.sigResized.connect(self._sync_right_vb)

        layout.addWidget(self._gl, 1)

    # ── Axis-mode helpers ─────────────────────────────────────────────────────

    def _log_x(self) -> bool:
        return self._btn_xlog.isChecked()

    def _log_y(self) -> bool:
        return self._btn_ylog.isChecked()

    def _sync_right_vb(self):
        """Keep right ViewBox geometry in sync with the main ViewBox."""
        self._right_vb.setGeometry(self._plot.vb.sceneBoundingRect())
        self._right_vb.linkedViewChanged(self._plot.vb, self._right_vb.XAxis)

    # ── Public API ────────────────────────────────────────────────────────────

    def clear(self):
        """Remove all curves and clear the legend."""
        # Remove each left-axis item from both the plot and the legend.
        # Note: legend.removeItem(item) searches for the item by identity;
        # it is a no-op if the item was never added to the legend (e.g. error
        # bar segments added without a name).  Do NOT use legend.setParentItem
        # (None) — pyqtgraph overrides setParentItem and calls self.anchor()
        # which requires a parent, raising "Cannot anchor; parent is not set."
        for item in self._left_items:
            self._legend.removeItem(item)
            self._plot.removeItem(item)
        self._left_items.clear()
        self._error_bar_items.clear()

        for item in self._right_items:
            self._legend.removeItem(item)
            self._right_vb.removeItem(item)
        self._right_items.clear()

        # Reset axis limits to unconstrained so the next update_curves()
        # can set fresh ranges without being clamped by the old data's limits.
        # We use extreme finite values instead of None (which triggers a
        # pyqtgraph TypeError in _effectiveLimits on some versions).
        _INF = 1e30
        self._plot.getViewBox().setLimits(
            xMin=-_INF, xMax=_INF, yMin=-_INF, yMax=_INF,
        )
        self._right_vb.setLimits(
            xMin=-_INF, xMax=_INF, yMin=-_INF, yMax=_INF,
        )

        self._last_result    = None
        self._last_technique = None
        self._last_path      = None
        self._last_filename  = None
        self._btn_2d.setVisible(False)

    def update_curves(
        self,
        result: dict,
        technique: str,
        path: str = "",
        filename: str = "",
    ):
        """Plot reduction intermediate curves from a result dict.

        Parameters
        ----------
        result :    dict returned by processFlyscan / processStepscan / process2Ddata
        technique : 'Flyscan', 'StepScan', 'SAXS', or 'WAXS'
        path :      directory containing the file (for 2D viewer)
        filename :  filename (for 2D viewer)
        """
        self.clear()
        self._last_result    = result
        self._last_technique = technique
        self._last_path      = path
        self._last_filename  = filename

        self._btn_2d.setVisible(technique in ("SAXS", "WAXS"))

        # Update left axis label based on intensity units
        cal_units = result.get("CalibratedData", {}).get("units", "[cm2/cm3]")
        if cal_units and "g" in cal_units:
            self._plot.setLabel("left", "Intensity  (cm²/g)")
        else:
            self._plot.setLabel("left", "Intensity  (cm⁻¹)")

        raw_curves, calibrated = _extract_curves(result, technique)

        # Accumulate all Q arrays so we can set a shared X limit at the end.
        all_q: list[np.ndarray] = []

        # ── Right axis: raw curves (arb. units, dashed) ───────────────────
        # Includes sample raw and (if available) blank raw overlay.
        all_right_I: list[np.ndarray] = []
        for i, (q, I, _dI, label) in enumerate(raw_curves):
            mask = (q > 0) & (I > 0) & np.isfinite(q) & np.isfinite(I)
            q_, I_ = q[mask], I[mask]
            if len(q_) < 2:
                continue
            all_q.append(q_)
            all_right_I.append(I_)
            # Pre-transform: the right ViewBox has no setLogMode, and its X
            # is linked to the main plot's view coordinates.
            q_view = np.log10(q_) if self._log_x() else q_
            I_view = np.log10(I_) if self._log_y() else I_
            color, style, width = _RAW_STYLES[i % len(_RAW_STYLES)]
            pen  = pg.mkPen(color=color, width=width, style=style)
            item = pg.PlotDataItem(q_view, I_view, pen=pen, name=label)
            self._right_vb.addItem(item)
            self._right_items.append(item)
            self._legend.addItem(item, label)

        # Set right Y range: show full data top-to-bottom, limit decades.
        # USAXS data can span ~13 decades; cap display at 10.
        # SAXS/WAXS typically spans less; cap at 5.
        if all_right_I:
            combined_r = np.concatenate(all_right_I)
            valid_r = combined_r[combined_r > 0]
            if len(valid_r) >= 3 and self._log_y():
                log_r = np.log10(valid_r)
                hi_r  = float(np.max(log_r)) + 0.3
                max_decades = 10 if technique in ("Flyscan", "StepScan") else 5
                lo_r  = max(float(np.min(log_r)) - 0.3, hi_r - max_decades)
                self._right_vb.enableAutoRange(axis=pg.ViewBox.YAxis, enable=False)
                self._right_vb.setYRange(lo_r, hi_r, padding=0)
                self._right_vb.setLimits(
                    yMin=float(np.min(log_r)) - 1,
                    yMax=float(np.max(log_r)) + 1,
                )
            elif len(valid_r) >= 3:
                lo_r, hi_r, lim_lo, lim_hi = _linear_span(valid_r)
                self._right_vb.enableAutoRange(axis=pg.ViewBox.YAxis, enable=False)
                self._right_vb.setYRange(lo_r, hi_r, padding=0)
                self._right_vb.setLimits(yMin=lim_lo, yMax=lim_hi)

        # ── Left axis: calibrated / cm⁻¹ (solid colored lines) ───────────
        all_cal_I: list[np.ndarray] = []
        for i, (q, I, dI, label, color) in enumerate(calibrated):
            mask = (q > 0) & (I > 0) & np.isfinite(q) & np.isfinite(I)
            q_, I_ = q[mask], I[mask]
            if len(q_) < 2:
                continue
            all_q.append(q_)
            all_cal_I.append(I_)

            pen   = pg.mkPen(color=color, width=1.5)
            scatter = self._plot.plot(q_, I_, pen=pen, name=label)
            self._left_items.append(scatter)

            if dI is not None:
                dI_ = np.asarray(dI, dtype=float)
                if dI_.shape == q.shape:
                    dI_ = dI_[mask]
                elif dI_.shape != q_.shape:
                    dI_ = None

                if dI_ is not None:
                    valid_I = I_[I_ > 0]
                    y_global_max = None
                    if len(valid_I) >= 5:
                        y_global_max = 10.0 ** (
                            float(np.percentile(np.log10(valid_I), 99)) + 3
                        )
                    eb = draw_error_bars(
                        self._plot, q_, I_, dI_,
                        y_global_max=y_global_max,
                        color=color,
                    )
                    if eb is not None:
                        self._left_items.append(eb)
                        self._error_bar_items.append(eb)
                        eb.setVisible(self._btn_errbar.isChecked())

        # Set left Y range: show full data range top-to-bottom.
        if all_cal_I:
            combined_c = np.concatenate(all_cal_I)
            valid_c = combined_c[combined_c > 0]
            if len(valid_c) >= 3 and self._log_y():
                log_c = np.log10(valid_c)
                hi_c  = float(np.max(log_c)) + 0.3
                lo_c  = float(np.min(log_c)) - 0.3
                self._plot.setYRange(lo_c, hi_c, padding=0)
                self._plot.getViewBox().setLimits(
                    yMin=lo_c - 1,
                    yMax=hi_c + 1,
                )
            elif len(valid_c) >= 3:
                lo_c, hi_c, lim_lo, lim_hi = _linear_span(valid_c)
                self._plot.setYRange(lo_c, hi_c, padding=0)
                self._plot.getViewBox().setLimits(yMin=lim_lo, yMax=lim_hi)

        # ── Shared X axis: set initial view + 1-decade hard limit ─────────
        if all_q:
            q_all   = np.concatenate(all_q)
            q_valid = q_all[q_all > 0]
            if len(q_valid) >= 2 and not self._log_x():
                lo_x, hi_x, lim_lo, lim_hi = _linear_span(q_valid)
                self._plot.getViewBox().setLimits(xMin=lim_lo, xMax=lim_hi)
                self._right_vb.setLimits(xMin=lim_lo, xMax=lim_hi)
                self._plot.setXRange(lo_x, hi_x, padding=0)
            elif len(q_valid) >= 2:
                # Clamp the displayed Qmin to 1e-5 — instrument resolution
                # cannot reach below ~3e-5, so anything lower is empty space.
                # SAXS/WAXS natural Qmin is well above this floor.
                q_lo_view = max(float(q_valid.min()), 1e-5)
                q_hi_view = float(q_valid.max())
                xlo_lim = np.log10(q_lo_view) - 1
                xhi_lim = np.log10(q_hi_view) + 1
                self._plot.getViewBox().setLimits(xMin=xlo_lim, xMax=xhi_lim)
                # Also limit the right ViewBox x range
                self._right_vb.setLimits(xMin=xlo_lim, xMax=xhi_lim)
                # Set initial X view range
                self._plot.setXRange(
                    np.log10(q_lo_view),
                    np.log10(q_hi_view),
                    padding=0.05,
                )

    # ── Private helpers ───────────────────────────────────────────────────────

    def _toggle_error_bars(self):
        visible = self._btn_errbar.isChecked()
        for item in self._error_bar_items:
            item.setVisible(visible)

    def _update_log_mode(self):
        """Apply the X/Y log buttons and redraw the last result.

        Ranges, limits and the right-axis curves are computed in view
        coordinates (log10 in log mode), so they are rebuilt for the new
        mode rather than reused.
        """
        log_x, log_y = self._log_x(), self._log_y()
        self._plot.setLogMode(x=log_x, y=log_y)
        self._right_ax.setLogMode(log_y)
        self._top_ax.log_x = log_x
        self._top_ax.picture = None     # re-render tick labels
        self._top_ax.update()
        if self._last_result is not None:
            self.update_curves(self._last_result, self._last_technique or "Unknown",
                               path=self._last_path or "",
                               filename=self._last_filename or "")

    def _on_view_2d(self):
        if self._last_path and self._last_filename and self._last_technique:
            self.view_2d_requested.emit(
                self._last_path, self._last_filename, self._last_technique
            )

    def _export_png(self):
        path, _ = QFileDialog.getSaveFileName(
            self, "Export PNG", "", "PNG Files (*.png)"
        )
        if not path:
            return
        # Import here: ``pg.exporters`` is not loaded by ``import pyqtgraph``
        # (it worked only after "Save graph as JPEG…" had imported it).
        from pyqtgraph.exporters import ImageExporter
        try:
            ImageExporter(self._plot).export(path)
        except Exception as exc:
            QMessageBox.warning(self, "Export failed", f"Could not save image:\n{exc}")

    def _export_csv(self):
        if self._last_result is None:
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export CSV", "", "CSV Files (*.csv)"
        )
        if not path:
            return
        technique = self._last_technique or "Unknown"
        raw_curves, calibrated = _extract_curves(self._last_result, technique)
        with open(path, "w", newline="") as f:
            writer = csv.writer(f)
            for q, I, dI, label in raw_curves:
                writer.writerow([f"# {label}"])
                writer.writerow(["Q (1/A)", "Intensity (arb.)", "Error"])
                err = dI if dI is not None else [0.0] * len(q)
                for row in zip(q, I, err):
                    writer.writerow(row)
                writer.writerow([])
            for q, I, dI, label, _color in calibrated:
                writer.writerow([f"# {label}"])
                writer.writerow(["Q (1/A)", "Intensity (1/cm)", "Error"])
                err = dI if dI is not None else [0.0] * len(q)
                for row in zip(q, I, err):
                    writer.writerow(row)
                writer.writerow([])


# ── Range helpers ─────────────────────────────────────────────────────────────

def _linear_span(values: np.ndarray) -> tuple[float, float, float, float]:
    """View range and pan limits for a linear axis over positive *values*.

    Returns (view_lo, view_hi, limit_lo, limit_hi): the view covers the data
    with 5 % padding; the limits allow panning one data span further.
    """
    lo, hi = float(np.min(values)), float(np.max(values))
    span = hi - lo if hi > lo else (abs(hi) or 1.0)
    return lo - 0.05 * span, hi + 0.05 * span, lo - span, hi + span


# ── Result-dict → curve extraction ───────────────────────────────────────────

def _safe(d: dict, key: str) -> np.ndarray | None:
    """Return float array from *d[key]*, or None if absent or unusable."""
    v = d.get(key)
    if v is None:
        return None
    try:
        arr = np.asarray(v, dtype=float).ravel()
    except (TypeError, ValueError):
        return None
    return arr if arr.size > 1 else None


# Colors for calibrated curves by role
_COLOR_INTERMEDIATE = (0,   114, 189)   # blue — SMR (intermediate)
_COLOR_FINAL        = (204,  30,  30)   # red  — DSM / Calibrated (final result)


def _extract_curves(
    result: dict,
    technique: str,
) -> tuple[list[tuple], list[tuple]]:
    """Parse a result dict into (raw_curves, calibrated_curves).

    Returns
    -------
    raw_curves : list of (Q, I, dI, label)
        Curves for the right (arb. units) axis.
        Index 0 = sample raw; index 1 = blank raw (if available).
    calibrated : list of (Q, I, dI, label, color)
        One or more curves for the left (cm⁻¹) axis.
        *color* is an (R, G, B) tuple.
    """
    raw_curves: list[tuple] = []
    calibrated: list[tuple] = []

    if technique in ("Flyscan", "StepScan"):
        rd = result.get("reducedData", {})
        q  = _safe(rd, "Q")
        I  = _safe(rd, "Intensity")
        dI = _safe(rd, "Error")
        if q is not None and I is not None:
            raw_curves.append((q, I, dI, "Raw (R_data)"))

        # Blank raw curve
        brd = result.get("BlankData")
        if brd:
            bq = _safe(brd, "Q")
            bI = _safe(brd, "Intensity")
            if bq is not None and bI is not None:
                raw_curves.append((bq, bI, None, "Blank (R_data)"))

        cd = result.get("CalibratedData", {})

        sq = _safe(cd, "SMR_Qvec")
        si = _safe(cd, "SMR_Int")
        se = _safe(cd, "SMR_Error")
        if sq is not None and si is not None:
            calibrated.append((sq, si, se, "Slit-smeared (SMR)", _COLOR_INTERMEDIATE))

        dq = _safe(cd, "Q")
        di = _safe(cd, "Intensity")
        de = _safe(cd, "Error")
        if dq is not None and di is not None:
            calibrated.append((dq, di, de, "Desmeared (DSM)", _COLOR_FINAL))

    elif technique in ("SAXS", "WAXS"):
        rd = result.get("reducedData", {})
        q  = _safe(rd, "Q")
        I  = _safe(rd, "Intensity")
        dI = _safe(rd, "Error")
        if q is not None and I is not None:
            raw_curves.append((q, I, dI, "Normalized (raw 1D)"))

        # Blank raw curve
        brd = result.get("BlankData")
        if brd:
            bq = _safe(brd, "Q")
            bI = _safe(brd, "Intensity")
            if bq is not None and bI is not None:
                raw_curves.append((bq, bI, None, "Blank (normalized)"))

        cd = result.get("CalibratedData", {})
        cq = _safe(cd, "Q")
        ci = _safe(cd, "Intensity")
        ce = _safe(cd, "Error")
        if cq is not None and ci is not None:
            calibrated.append((cq, ci, ce, "Calibrated", _COLOR_FINAL))

    return raw_curves, calibrated

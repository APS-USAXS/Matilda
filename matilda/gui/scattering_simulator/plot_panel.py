"""
matilda.gui.scattering_simulator.plot_panel
===========================================
The simulator's log-log plot, in two views:

* **as measured** (default, plans/scattering_simulator.md D2): the blank and
  the predicted sample curve in instrument units, S = T·(B + K·d·Ĩ), so the
  effect of transmission is visible; the model in cm⁻¹ on the right axis;
  dashed where the prediction depends on extrapolating the model;
* **reduced**: the predicted reduced I(Q) ± σ in cm⁻¹ (slit smeared for
  USAXS), with the range of usable signal shaded, and the model.

Built on the shared ``data_reduction.sas_plot`` helpers (log-log plot, error
bars, robust ranges, JPEG export in the context menu); the right axis is set
up as in ``data_reduction.graph_panel``.  Display only: all numbers come from
``matilda.simulate``.
"""

from __future__ import annotations

import numpy as np
import pyqtgraph as pg

from matilda.simulate import InstrumentBlank, Prediction

from .._qt import QVBoxLayout, QWidget
from ..data_reduction.sas_plot import draw_error_bars, make_sas_plot, set_robust_y_range

AS_MEASURED, REDUCED, COMBINED = "as_measured", "reduced", "combined"

#: Colour of each instrument in the combined (coverage) view.
INSTRUMENT_COLORS = {"usaxs": (200, 30, 30), "saxs": (39, 174, 96), "waxs": (142, 68, 173)}

BLANK_PEN = pg.mkPen((30, 30, 30), width=1.5)
SAMPLE_PEN = pg.mkPen((200, 30, 30), width=2)
SAMPLE_EXTRAP_PEN = pg.mkPen((200, 30, 30), width=2, style=pg.QtCore.Qt.PenStyle.DashLine)
MODEL_PEN = pg.mkPen((40, 90, 200), width=1.5, style=pg.QtCore.Qt.PenStyle.DashLine)
QMIN_PEN = pg.mkPen((39, 174, 96), width=1.5, style=pg.QtCore.Qt.PenStyle.DashLine)
END_PEN = pg.mkPen((120, 120, 120), width=1.2, style=pg.QtCore.Qt.PenStyle.DotLine)
USABLE_BRUSH = pg.mkBrush(39, 174, 96, 35)

#: Error bars are drawn on at most this many points (spread in log Q).
ERROR_BAR_POINTS = 120


class SimulatorPlot(QWidget):
    """Plot widget; call :meth:`show_blank` or :meth:`show_prediction`."""

    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(2, 2, 2, 2)
        self._gl = pg.GraphicsLayoutWidget()
        self.plot = make_sas_plot(self._gl, row=0, col=0, y_label="Intensity",
                                  parent_widget=self, jpeg_default_name="matilda_simulation")
        self._legend = self.plot.addLegend(offset=(-10, 10))

        self._right_vb = pg.ViewBox()
        self._right_ax = pg.AxisItem("right")
        self._right_ax.setLogMode(True)
        self._right_ax.enableAutoSIPrefix(False)
        self._right_ax.setLabel("Model  (cm⁻¹)")
        self.plot.layout.addItem(self._right_ax, 2, 3)
        self.plot.scene().addItem(self._right_vb)
        self._right_ax.linkToView(self._right_vb)
        self._right_vb.setXLink(self.plot)
        self.plot.vb.sigResized.connect(self._sync_right_vb)
        self._right_items: list = []
        layout.addWidget(self._gl)

    # -- public --------------------------------------------------------------------

    def clear(self) -> None:
        self.plot.clear()
        self._legend.clear()
        # Limits set for the previous view would clamp the next view's range.
        inf = float("inf")
        self.plot.getViewBox().setLimits(xMin=-inf, xMax=inf, yMin=-inf, yMax=inf)
        for item in self._right_items:
            self._right_vb.removeItem(item)
        self._right_items.clear()
        self._right_ax.setVisible(False)

    def show_blank(self, blank: InstrumentBlank, show_errors: bool = False) -> None:
        """Only the blank (before a model is loaded)."""
        self.clear()
        self.plot.setLabel("left", _measured_label(blank.technique))
        q, B = blank.Q, blank.intensity
        self._line(q, B, BLANK_PEN, "Blank")
        if show_errors:
            self._errors(q, B, blank.error, (30, 30, 30))
        self._full_y_range(B[(q > 0) & (B > 0)])
        self._x_range(q)

    def show_prediction(self, pred: Prediction, mode: str = AS_MEASURED,
                        show_errors: bool = False, show_model: bool = True) -> None:
        """Draw one prediction in the chosen view."""
        self.clear()
        if mode == REDUCED:
            self._reduced(pred, show_errors, show_model)
        else:
            self._as_measured(pred, show_errors, show_model)

    def show_combined(self, results, model_Q=None, model_I=None) -> None:
        """Coverage: the pinhole model, thick in each instrument's colour where it sees it.

        Args:
            results: ``matilda.simulate.InstrumentResult`` list.
            model_Q, model_I: The pinhole model [1/Å, cm⁻¹].
        """
        self.clear()
        self.plot.setLabel("left", "Model intensity  (cm⁻¹), coloured where measured")
        if model_Q is None or len(model_Q) < 2:
            return
        self._line(model_Q, model_I, pg.mkPen((150, 150, 150), width=1.2), "Model (pinhole)")
        all_q = [np.asarray(model_Q, dtype=float)]
        for res in results:
            color = INSTRUMENT_COLORS.get(res.instrument, (60, 60, 60))
            name = res.instrument.upper()
            pred = res.prediction
            if pred is None:
                self._legend.addItem(pg.PlotDataItem(pen=pg.mkPen(color)), f"{name}: failed")
                continue
            q_pos = pred.Q[pred.Q > 0]
            all_q.append(q_pos)
            region = pg.LinearRegionItem(values=(np.log10(q_pos.min()), np.log10(q_pos.max())),
                                         brush=pg.mkBrush(*color, 14), movable=False)
            for edge in region.lines:                  # instrument range: a tint, not a line
                edge.setPen(pg.mkPen(None))
            region.setZValue(-20)
            self.plot.addItem(region)
            if pred.signal_start_q and pred.signal_end_q:
                inside = (model_Q >= pred.signal_start_q) & (model_Q <= pred.signal_end_q)
                label = f"{name}: {pred.signal_start_q:.2g}–{pred.signal_end_q:.2g} 1/Å"
                self._line(model_Q, np.where(inside, model_I, np.nan),
                           pg.mkPen(color, width=4), label)
            else:
                self._legend.addItem(pg.PlotDataItem(pen=pg.mkPen(color, width=4)),
                                     f"{name}: no signal")
        I = np.asarray(model_I, dtype=float)
        I = I[np.isfinite(I) & (I > 0)]
        if I.size >= 2:                                # the whole model: high-Q segments matter
            lo, hi = np.log10(I.min()) - 0.3, np.log10(I.max()) + 0.3
            self.plot.setYRange(lo, hi, padding=0)
        self._x_range(np.concatenate(all_q))

    def export_image(self, path: str) -> None:
        """Save the plot as an image (format from the file extension)."""
        import pyqtgraph.exporters
        pyqtgraph.exporters.ImageExporter(self.plot).export(path)

    # -- views ---------------------------------------------------------------------

    def _as_measured(self, pred: Prediction, show_errors: bool, show_model: bool) -> None:
        self.plot.setLabel("left", _measured_label(pred.technique))
        q, B, S = pred.Q, pred.blank, pred.sample
        self._line(q, B, BLANK_PEN, "Blank (measured)")
        main = ~pred.extrapolated
        self._line(q, np.where(main, S, np.nan), SAMPLE_PEN, "Sample (predicted)")
        if pred.extrapolated.any():
            ext = pred.extrapolated.copy()
            first = int(np.argmax(ext))
            if first > 0:
                ext[first - 1] = True                  # join the dashed part to the solid one
            self._line(q, np.where(ext, S, np.nan), SAMPLE_EXTRAP_PEN,
                       "Sample (extrapolated model)")
        if show_errors:
            self._errors(q, B, pred.blank_error, (30, 30, 30))
            self._errors(q, S, pred.sample_error, (200, 30, 30))
        self._vlines(pred, label_end=True)
        ok = (q > 0) & np.isfinite(S) & (S > 0)
        self._full_y_range(np.concatenate([B[(q > 0) & (B > 0)], S[ok]]))
        self._x_range(q)
        if show_model:
            self._model_right(pred)

    def _reduced(self, pred: Prediction, show_errors: bool, show_model: bool) -> None:
        smeared = pred.slit_length > 0
        self.plot.setLabel("left", "Intensity  (cm⁻¹" + (", slit smeared)" if smeared else ")"))
        q, I = pred.reduced_Q, pred.reduced_I
        if pred.signal_start_q and pred.signal_end_q:
            region = pg.LinearRegionItem(values=(np.log10(pred.signal_start_q),
                                                 np.log10(pred.signal_end_q)),
                                         brush=USABLE_BRUSH, movable=False)
            region.setZValue(-10)
            self.plot.addItem(region)
        main = ~pred.reduced_extrapolated
        label = "Predicted reduced data" + (" (SMR)" if smeared else "")
        self._line(q, np.where(main, I, np.nan), SAMPLE_PEN, label)
        if pred.reduced_extrapolated.any():
            self._line(q, np.where(pred.reduced_extrapolated, I, np.nan), SAMPLE_EXTRAP_PEN,
                       "Predicted (extrapolated model)")
        if show_errors:
            self._errors(q, I, pred.reduced_sigma, (200, 30, 30))
        if show_model and pred.pinhole_Q is not None:
            self._line(pred.pinhole_Q, pred.pinhole_I, MODEL_PEN, "Model (pinhole)")
        self._vlines(pred, label_end=False)
        set_robust_y_range(self.plot, I[np.isfinite(I) & (I > 0)])
        self._x_range(pred.reduced_Q if pred.reduced_Q.size >= 2 else pred.Q)

    # -- helpers -------------------------------------------------------------------

    def _line(self, q, I, pen, name):
        q = np.asarray(q, dtype=float)
        I = np.asarray(I, dtype=float)
        ok = (q > 0) & np.isfinite(I) & (I > 0)
        if ok.sum() < 2:
            return None
        y = np.where(ok, I, np.nan)[q > 0]
        return self.plot.plot(q[q > 0], y, pen=pen, name=name, connect="finite")

    def _errors(self, q, I, dI, color):
        ok = np.flatnonzero((q > 0) & np.isfinite(I) & (I > 0) & np.isfinite(dI))
        if ok.size == 0:
            return
        pick = ok[_log_spread(q[ok], ERROR_BAR_POINTS)]
        draw_error_bars(self.plot, q[pick], I[pick], dI[pick], color=color)

    def _vlines(self, pred: Prediction, label_end: bool) -> None:
        if pred.reduction_qmin:
            self.plot.addItem(pg.InfiniteLine(
                pos=np.log10(pred.reduction_qmin), angle=90, pen=QMIN_PEN,
                label="Qmin", labelOpts={"position": 0.05, "color": (39, 174, 96)}))
        if label_end and pred.signal_end_q:
            self.plot.addItem(pg.InfiniteLine(
                pos=np.log10(pred.signal_end_q), angle=90, pen=END_PEN,
                label="signal end", labelOpts={"position": 0.05, "color": (120, 120, 120)}))

    def _model_right(self, pred: Prediction) -> None:
        if pred.pinhole_Q is not None:
            q, I, name = pred.pinhole_Q, pred.pinhole_I, "Model (pinhole, right axis)"
        else:
            keep = (pred.Q > 0) & np.isfinite(pred.model_instrument)
            q, I, name = pred.Q[keep], pred.model_instrument[keep], "Model (smeared, right axis)"
        ok = (q > 0) & np.isfinite(I) & (I > 0)
        if ok.sum() < 2:
            return
        item = pg.PlotDataItem(np.log10(q[ok]), np.log10(I[ok]), pen=MODEL_PEN)
        self._right_vb.addItem(item)
        self._right_items.append(item)
        self._legend.addItem(item, name)
        log_i = np.log10(I[ok])
        lo, hi = np.percentile(log_i, 1) - 0.5, np.percentile(log_i, 99) + 0.5
        self._right_vb.enableAutoRange(axis=pg.ViewBox.YAxis, enable=False)
        self._right_vb.setYRange(lo, hi, padding=0)
        self._right_ax.setVisible(True)
        self._sync_right_vb()

    def _full_y_range(self, values) -> None:
        """Y range up to the maximum (the USAXS rocking-curve peak, which T scales)."""
        v = np.asarray(values, dtype=float)
        v = v[np.isfinite(v) & (v > 0)]
        if v.size < 3:
            return
        log_v = np.log10(v)
        lo, hi = np.percentile(log_v, 1) - 0.5, log_v.max() + 0.3
        self.plot.setYRange(lo, hi, padding=0)
        self.plot.getViewBox().setLimits(yMin=lo - 3, yMax=hi + 3)

    def _x_range(self, q) -> None:
        q = np.asarray(q, dtype=float)
        q = q[q > 0]
        if q.size >= 2:
            self.plot.setXRange(np.log10(q.min()), np.log10(q.max()), padding=0.03)

    def _sync_right_vb(self) -> None:
        self._right_vb.setGeometry(self.plot.vb.sceneBoundingRect())
        self._right_vb.linkedViewChanged(self.plot.vb, self._right_vb.XAxis)


def _measured_label(technique: str) -> str:
    if technique in ("Flyscan", "StepScan"):
        return "Intensity, R curve  (arb.)"
    return "Intensity, raw 1-D  (counts/pixel, blank's monitor)"


def _log_spread(q: np.ndarray, n: int) -> np.ndarray:
    """Indices of at most *n* points of increasing *q*, spread evenly in log q."""
    if q.size <= n:
        return np.arange(q.size)
    targets = np.geomspace(q[0], q[-1], n)
    return np.unique(np.clip(np.searchsorted(q, targets), 0, q.size - 1))

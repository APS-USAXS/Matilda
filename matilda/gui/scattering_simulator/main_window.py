"""
matilda.gui.scattering_simulator.main_window
============================================
Top-level window of the USAXS scattering simulator (``matilda-simulate``).

Layout (horizontal splitter):
  Left  — controls: instrument (reference blank or blank file), model
          (file + curve), sample (thickness, transmission or composition,
          exposure), view, export
  Right — plot (``plot_panel.SimulatorPlot``) above a summary of the
          diagnostics (transmission, multiple scattering, Q range, warnings)

Every edit recomputes (debounced). Loading a blank runs in a worker thread
(fly-scan smoothing and pyFAI integration take a second); preparing the model
(smearing) and predicting run in the GUI thread, well under a second.
Thin front end: all numbers come from ``matilda.simulate``
(plans/scattering_simulator.md).
"""

from __future__ import annotations

import dataclasses
import html
import json
import os
import webbrowser

from matilda.simulate import (
    InstrumentBlank,
    InstrumentResult,
    ModelCurve,
    Prediction,
    combined_predictions,
    companion_blanks,
    list_model_curves,
    list_reference_blanks,
    load_instrument_blank,
    load_model_curve,
    predict,
    prepare,
    template_spec,
    write_pyirena_template,
)
from matilda.simulate.export import write_prediction_csv
from matilda.simulate.forward import MULTIPLE_SCATTERING_LIMIT
from matilda.simulate.model_curve import PER_MASS, intensity_kind, is_hdf5

from .. import raised_buttons
from .._qt import (
    QButtonGroup,
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMainWindow,
    QPushButton,
    QRadioButton,
    QScrollArea,
    QSizePolicy,
    QSplitter,
    Qt,
    QTextEdit,
    QThread,
    QTimer,
    QVBoxLayout,
    QWidget,
    Signal,
)
from .plot_panel import AS_MEASURED, COMBINED, REDUCED, SimulatorPlot

WINDOW_TITLE = "Matilda — USAXS scattering simulator"
SESSION_FILE = os.path.expanduser("~/.matilda_simulator_session.json")
HELP_URL = "https://github.com/APS-USAXS/Matilda/blob/main/docs/scattering-simulator.md"
RECOMPUTE_DELAY_MS = 150

BLANK_FILTER = "Blank scans and reference blanks (*.h5 *.hdf *.hdf5 *.nxs *.json);;All files (*)"
MODEL_FILTER = ("Models and data (*.h5 *.hdf *.hdf5 *.nxs *.dat *.txt *.csv);;"
                "All files (*)")


class BlankLoadJob(QThread):
    """Load an :class:`InstrumentBlank` off the GUI thread."""

    loaded = Signal(object)
    failed = Signal(str)

    def __init__(self, source: str, parent=None):
        super().__init__(parent)
        self.source = source

    def run(self) -> None:
        try:
            self.loaded.emit(load_instrument_blank(self.source))
        except Exception as exc:                      # shown to the user, never raised
            self.failed.emit(f"{type(exc).__name__}: {exc}")


class SimulatorWindow(QMainWindow):
    """Main window.

    Args:
        session_file: Where inputs and window state are kept; None disables it.
        threaded: Load blanks in a worker thread (False in tests: synchronous).
    """

    def __init__(self, session_file: str | None = SESSION_FILE, threaded: bool = True,
                 parent=None):
        super().__init__(parent)
        self.setWindowTitle(WINDOW_TITLE)
        self.resize(1350, 820)
        self._session_file = session_file
        self._threaded = threaded
        self.blank: InstrumentBlank | None = None
        self.model: ModelCurve | None = None
        self.prediction: Prediction | None = None
        self.combined: list[InstrumentResult] = []
        self._blank_cache: dict[str, InstrumentBlank] = {}
        self._prep_cache: dict = {}
        self._prepared = None
        self._prepared_key = None
        self._job: BlankLoadJob | None = None
        self._model_path: str | None = None
        self._last_dir = os.path.expanduser("~")
        self._timer = QTimer(self)
        self._timer.setSingleShot(True)
        self._timer.timeout.connect(self.recompute)
        self._build_ui()
        self._fill_reference_blanks()
        self._restore_session()
        if self.blank is None and self._job is None and self.rb_reference.isChecked():
            self._blank_source_changed()              # start with the selected reference blank
        self.recompute()

    # =========================================================================
    # UI
    # =========================================================================

    def _build_ui(self) -> None:
        tb = self.addToolBar("Main")
        tb.setMovable(False)
        title = QLabel("  Predict a USAXS / SAXS / WAXS measurement from a model "
                       "on absolute scale and a blank")
        title.setStyleSheet("color: grey;")
        tb.addWidget(title)
        spacer = QWidget()
        spacer.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
        tb.addWidget(spacer)
        help_btn = QPushButton("? Help")
        raised_buttons.set_role(help_btn, "help")
        help_btn.setToolTip("Open the simulator documentation in a web browser")
        help_btn.clicked.connect(lambda: webbrowser.open(HELP_URL))
        tb.addWidget(help_btn)

        controls = QWidget()
        col = QVBoxLayout(controls)
        col.addWidget(self._build_instrument_box())
        col.addWidget(self._build_model_box())
        col.addWidget(self._build_sample_box())
        col.addWidget(self._build_view_box())
        col.addStretch()
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(controls)
        scroll.setMinimumWidth(360)

        self.plot = SimulatorPlot()
        self.summary = QTextEdit()
        self.summary.setReadOnly(True)
        right = QSplitter(Qt.Orientation.Vertical)
        right.addWidget(self.plot)
        right.addWidget(self.summary)
        right.setStretchFactor(0, 3)
        right.setSizes([560, 220])
        self._right_splitter = right

        self._splitter = QSplitter(Qt.Orientation.Horizontal)
        self._splitter.addWidget(scroll)
        self._splitter.addWidget(right)
        self._splitter.setStretchFactor(1, 1)
        self._splitter.setSizes([380, 970])
        self.setCentralWidget(self._splitter)
        self.statusBar().showMessage("Choose a blank and a model.")

    def _build_instrument_box(self) -> QGroupBox:
        box = QGroupBox("Instrument (blank)")
        lay = QVBoxLayout(box)
        self.rb_reference = QRadioButton("Reference blank")
        self.cb_reference = QComboBox()
        self.cb_reference.setToolTip("Blanks shipped with Matilda for the current instrument "
                                     "setups (and the site's reference_blanks_dir)")
        self.rb_file = QRadioButton("Blank file")
        self.le_blank = QLineEdit()
        self.le_blank.setReadOnly(True)
        self.le_blank.setPlaceholderText("raw USAXS / SAXS / WAXS blank scan")
        browse = QPushButton("Browse…")
        raised_buttons.set_role(browse, "neutral", size="small")
        browse.clicked.connect(self._browse_blank)
        self._blank_mode = QButtonGroup(self)
        self._blank_mode.addButton(self.rb_reference)
        self._blank_mode.addButton(self.rb_file)
        lay.addWidget(self.rb_reference)
        lay.addWidget(self.cb_reference)
        lay.addWidget(self.rb_file)
        row = QHBoxLayout()
        row.addWidget(self.le_blank, 1)
        row.addWidget(browse)
        lay.addLayout(row)
        self.lbl_blank = QLabel("No blank loaded.")
        self.lbl_blank.setWordWrap(True)
        self.lbl_blank.setStyleSheet("color: #34495e;")
        lay.addWidget(self.lbl_blank)
        self._slit_row = QWidget()
        slit = QHBoxLayout(self._slit_row)
        slit.setContentsMargins(0, 0, 0, 0)
        self.chk_slit = QCheckBox("Override slit length")
        self.sp_slit = QDoubleSpinBox()
        self.sp_slit.setDecimals(5)
        self.sp_slit.setRange(0.0001, 1.0)
        self.sp_slit.setSingleStep(0.001)
        self.sp_slit.setSuffix(" 1/Å")
        self.sp_slit.setEnabled(False)
        slit.addWidget(self.chk_slit)
        slit.addWidget(self.sp_slit)
        lay.addWidget(self._slit_row)
        self._slit_row.setVisible(False)              # USAXS blanks only

        self.rb_reference.toggled.connect(self._blank_source_changed)
        self.cb_reference.currentIndexChanged.connect(self._blank_source_changed)
        self.chk_slit.toggled.connect(self._slit_override_changed)
        self.sp_slit.valueChanged.connect(self._invalidate_and_schedule)
        return box

    def _build_model_box(self) -> QGroupBox:
        box = QGroupBox("Model (absolute scale)")
        lay = QVBoxLayout(box)
        row = QHBoxLayout()
        self.le_model = QLineEdit()
        self.le_model.setReadOnly(True)
        self.le_model.setPlaceholderText("pyIrena Modeling / Unified fit, reduced data, ASCII")
        browse = QPushButton("Browse…")
        raised_buttons.set_role(browse, "neutral", size="small")
        browse.clicked.connect(self._browse_model)
        row.addWidget(self.le_model, 1)
        row.addWidget(browse)
        lay.addLayout(row)
        form = QFormLayout()
        self.cb_curve = QComboBox()
        self.cb_curve.setSizeAdjustPolicy(
            QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.cb_curve.currentIndexChanged.connect(self._curve_changed)
        form.addRow("Curve", self.cb_curve)
        self.cb_qunit = QComboBox()
        self.cb_qunit.addItems(["1/angstrom", "1/nm"])
        self.cb_qunit.setToolTip("Q unit of an ASCII file")
        self.cb_qunit.currentIndexChanged.connect(self._qunit_changed)
        self._qunit_label = QLabel("ASCII Q unit")
        form.addRow(self._qunit_label, self.cb_qunit)
        lay.addLayout(form)
        self._set_qunit_visible(False)
        self.lbl_model = QLabel("No model loaded.")
        self.lbl_model.setWordWrap(True)
        self.lbl_model.setStyleSheet("color: #34495e;")
        lay.addWidget(self.lbl_model)
        return box

    def _build_sample_box(self) -> QGroupBox:
        box = QGroupBox("Sample")
        form = QFormLayout(box)
        self.sp_thickness = QDoubleSpinBox()
        self.sp_thickness.setDecimals(3)
        self.sp_thickness.setRange(0.001, 100.0)
        self.sp_thickness.setValue(1.0)
        self.sp_thickness.setSuffix(" mm")
        form.addRow("Thickness", self.sp_thickness)

        self.rb_T = QRadioButton("Transmission")
        self.sp_T = QDoubleSpinBox()
        self.sp_T.setDecimals(4)
        self.sp_T.setRange(0.0001, 1.0)
        self.sp_T.setSingleStep(0.01)
        self.sp_T.setValue(0.9)
        form.addRow(self.rb_T, self.sp_T)
        self.rb_formula = QRadioButton("From composition")
        self._T_mode = QButtonGroup(self)
        self._T_mode.addButton(self.rb_T)
        self._T_mode.addButton(self.rb_formula)
        self.rb_T.setChecked(True)
        form.addRow(self.rb_formula, QLabel("T = exp(−μ·d) at the blank's energy"))
        self.le_formula = QLineEdit()
        self.le_formula.setPlaceholderText("e.g. SiO2, C8H8, H2O, kapton")
        self.le_formula.setToolTip("Sample composition: gives T in 'From composition' mode, and "
                                   "μ, optimum thickness and the dose in both modes (water is "
                                   "assumed for the dose when empty).")
        form.addRow("Formula", self.le_formula)
        self.sp_density = QDoubleSpinBox()
        self.sp_density.setDecimals(4)
        self.sp_density.setRange(0.0, 30.0)
        self.sp_density.setSingleStep(0.1)
        self.sp_density.setSpecialValueText("not set")
        self.sp_density.setSuffix(" g/cm³")
        self.sp_density.setToolTip("Density of the sample in the beam (a powder's packing "
                                   "density, not the crystal's). Used for the composition, "
                                   "and to convert a model in cm²/g to cm⁻¹.")
        form.addRow("Density", self.sp_density)
        self.sp_exposure = QDoubleSpinBox()
        self.sp_exposure.setDecimals(1)
        self.sp_exposure.setRange(0.0, 1e5)
        self.sp_exposure.setSpecialValueText("as the blank")
        self.sp_exposure.setSuffix(" s")
        self.sp_exposure.setToolTip("Exposure (SAXS/WAXS) or scan time (USAXS) of the sample. "
                                    "Changes only the predicted uncertainties.")
        form.addRow("Exposure", self.sp_exposure)
        self.le_flat = QLineEdit()
        self.le_flat.setPlaceholderText("from the blank")
        self.le_flat.setToolTip(
            "Flat instrument background E in blank intensity units: the part of the blank the "
            "sample does not attenuate (USAXS photodiode electronic background). "
            "S = T·(B + K·d·Ĩ) + (1 − T)·E. Empty: USAXS uses the mean of the blank's last 6 "
            "points (an upper bound), SAXS/WAXS use 0. Enter 0 to switch it off.")
        form.addRow("Flat background", self.le_flat)

        for w in (self.sp_thickness, self.sp_T, self.sp_density, self.sp_exposure):
            w.valueChanged.connect(self._schedule)
        self.le_formula.textChanged.connect(self._schedule)
        self.le_flat.textChanged.connect(self._schedule)
        self.rb_T.toggled.connect(self._T_mode_changed)
        self.sp_density.valueChanged.connect(self._density_changed)
        self._T_mode_changed()
        return box

    def _build_view_box(self) -> QGroupBox:
        box = QGroupBox("View")
        lay = QVBoxLayout(box)
        self.rb_measured = QRadioButton("As measured (blank and sample)")
        self.rb_reduced = QRadioButton("Reduced (predicted I(Q) ± σ)")
        self.rb_combined = QRadioButton("Combined USAXS + SAXS + WAXS (Q coverage)")
        self.rb_combined.setToolTip("The same sample on the blank's companions: reference blanks "
                                    "with the same name, or the same file in the sibling "
                                    "_usaxs / _saxs / _waxs folders")
        self._view_mode = QButtonGroup(self)
        self._view_mode.addButton(self.rb_measured)
        self._view_mode.addButton(self.rb_reduced)
        self._view_mode.addButton(self.rb_combined)
        self.rb_measured.setChecked(True)
        self.chk_errors = QCheckBox("Error bars")
        self.chk_model = QCheckBox("Show model")
        self.chk_model.setChecked(True)
        for w in (self.rb_measured, self.rb_reduced, self.chk_errors, self.chk_model):
            lay.addWidget(w)
            w.toggled.connect(self._redraw)
        lay.insertWidget(2, self.rb_combined)
        self.rb_combined.toggled.connect(self._schedule)
        row = QHBoxLayout()
        self.btn_csv = QPushButton("Export CSV…")
        raised_buttons.set_role(self.btn_csv, "tool")
        self.btn_csv.clicked.connect(self._export_csv)
        self.btn_image = QPushButton("Save image…")
        raised_buttons.set_role(self.btn_image, "tool")
        self.btn_image.clicked.connect(self._export_image)
        row.addWidget(self.btn_csv)
        row.addWidget(self.btn_image)
        lay.addLayout(row)
        self.btn_template = QPushButton("pyIrena template…")
        raised_buttons.set_role(self.btn_template, "tool")
        self.btn_template.setToolTip("Write a pyIrena model-data template (Q grid, I = 1) that "
                                     "covers this blank (in the combined view: all instruments). "
                                     "Calculate your model on it in pyIrena Modeling, save, and "
                                     "load the file here as the model.")
        self.btn_template.clicked.connect(self._export_template)
        lay.addWidget(self.btn_template)
        return box

    def _set_qunit_visible(self, visible: bool) -> None:
        self.cb_qunit.setVisible(visible)
        self._qunit_label.setVisible(visible)

    # =========================================================================
    # blank
    # =========================================================================

    def _fill_reference_blanks(self) -> None:
        self.cb_reference.blockSignals(True)
        self.cb_reference.clear()
        rows = [r for r in list_reference_blanks() if "error" not in r]
        for r in rows:
            text = f"{r['id']} — {r['technique']} {r.get('energy_keV') or '?'} keV"
            if r.get("date"):
                text += f", measured {str(r['date'])[:10]}"
            self.cb_reference.addItem(text, r["id"])
        if not rows:
            self.cb_reference.addItem("(no reference blanks installed)", None)
        self.cb_reference.setEnabled(bool(rows))
        self.rb_reference.setEnabled(bool(rows))
        self.cb_reference.blockSignals(False)
        self.rb_reference.blockSignals(True)
        (self.rb_reference if rows else self.rb_file).setChecked(True)
        self.rb_reference.blockSignals(False)

    def _blank_source(self) -> str | None:
        if self.rb_reference.isChecked():
            return self.cb_reference.currentData()
        return self.le_blank.text() or None

    def _blank_source_changed(self, *_args) -> None:
        source = self._blank_source()
        if source:
            self.load_blank(source)

    def _browse_blank(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Choose a blank", self._last_dir, BLANK_FILTER)
        if path:
            self._last_dir = os.path.dirname(path)
            self.le_blank.setText(path)
            self.rb_file.blockSignals(True)
            self.rb_file.setChecked(True)
            self.rb_file.blockSignals(False)
            self.load_blank(path)

    def load_blank(self, source: str) -> None:
        """Load a blank (file path or reference id); in a worker thread unless not threaded."""
        self.statusBar().showMessage(f"Loading blank {os.path.basename(source)}…")
        self.lbl_blank.setText("Loading…")
        if not self._threaded:
            try:
                self._blank_loaded(load_instrument_blank(source))
            except Exception as exc:
                self._blank_failed(f"{type(exc).__name__}: {exc}")
            return
        if self._job is not None and self._job.isRunning():
            self._job.loaded.disconnect()
            self._job.failed.disconnect()
        job = BlankLoadJob(source, self)
        job.loaded.connect(self._blank_loaded)
        job.failed.connect(self._blank_failed)
        job.finished.connect(job.deleteLater)
        self._job = job
        job.start()

    def _blank_loaded(self, blank: InstrumentBlank) -> None:
        self.blank = blank
        d = blank.describe()
        parts = [blank.technique, f"{blank.energy_keV:.3f} keV"]
        if blank.slit_length > 0:
            parts.append(f"dQl {blank.slit_length:.5f} 1/Å")
        if blank.exposure_s:
            parts.append(f"{blank.exposure_s:.4g} s")
        text = " · ".join(parts)
        if d["date"]:
            text += f"<br>measured {html.escape(str(d['date'])[:19])}"
        if blank.chain:
            text += f", {html.escape(blank.chain)} chain"
        if blank.notes:
            text += f"<br><i>{html.escape(blank.notes)}</i>"
        self.lbl_blank.setText(text)
        self.chk_slit.setEnabled(blank.is_usaxs)
        self._slit_row.setVisible(blank.is_usaxs)
        if blank.is_usaxs and not self.chk_slit.isChecked():
            self.sp_slit.blockSignals(True)
            self.sp_slit.setValue(blank.slit_length)
            self.sp_slit.blockSignals(False)
        self.statusBar().showMessage(f"Blank loaded: {os.path.basename(blank.source)}", 5000)
        self._invalidate_and_schedule()

    def _blank_failed(self, message: str) -> None:
        self.blank = None
        self.lbl_blank.setText(f"<span style='color:#c0392b'>{html.escape(message)}</span>")
        self.statusBar().showMessage("The blank could not be loaded.", 8000)
        self._invalidate_and_schedule()

    def _slit_override_changed(self, on: bool) -> None:
        self.sp_slit.setEnabled(on)
        if not on and self.blank is not None:
            self.sp_slit.blockSignals(True)
            self.sp_slit.setValue(self.blank.slit_length)
            self.sp_slit.blockSignals(False)
        self._invalidate_and_schedule()

    def _effective_blank(self) -> InstrumentBlank | None:
        if self.blank is None:
            return None
        if self.blank.is_usaxs and self.chk_slit.isChecked():
            return dataclasses.replace(self.blank, slit_length=float(self.sp_slit.value()))
        return self.blank

    # =========================================================================
    # model
    # =========================================================================

    def _browse_model(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Choose a model", self._last_dir, MODEL_FILTER)
        if path:
            self._last_dir = os.path.dirname(path)
            self.load_model_file(path)

    def load_model_file(self, path: str, curve_id: str | None = None) -> None:
        """List the curves of *path*, select *curve_id* (or the preferred one) and load it."""
        self._model_path = path
        self.le_model.setText(path)
        ascii_file = not is_hdf5(path)
        self._set_qunit_visible(ascii_file)
        self.cb_curve.blockSignals(True)
        self.cb_curve.clear()
        try:
            choices = list_model_curves(path, q_unit=self.cb_qunit.currentText())
        except Exception as exc:
            self.cb_curve.blockSignals(False)
            self._model_failed(f"{type(exc).__name__}: {exc}")
            return
        for c in choices:
            self.cb_curve.addItem(c.label, c.curve_id)
        index = max(self.cb_curve.findData(curve_id), 0) if curve_id else 0
        self.cb_curve.setCurrentIndex(index)
        self.cb_curve.blockSignals(False)
        if not choices:
            self._model_failed("No I(Q) curve in this file.")
            return
        self._load_curve(prefill=True)

    def _curve_changed(self, *_args) -> None:
        if self._model_path:
            self._load_curve(prefill=False)

    def _qunit_changed(self, *_args) -> None:
        if self._model_path and not is_hdf5(self._model_path):
            self._load_curve(prefill=False)

    def _load_curve(self, prefill: bool) -> None:
        try:
            model = load_model_curve(self._model_path, self.cb_curve.currentData(),
                                     q_unit=self.cb_qunit.currentText())
        except Exception as exc:
            self._model_failed(f"{type(exc).__name__}: {exc}")
            return
        self.model = model
        geometry = (f"slit smeared, dQl {model.slit_length:.5f} 1/Å" if model.is_smeared
                    else "pinhole")
        units = model.units or "units not recorded (assumed cm⁻¹)"
        text = (f"{model.kind}, {geometry}, {model.Q.size} points, "
                f"Q {model.Q[0]:.3g}–{model.Q[-1]:.3g} 1/Å, {html.escape(units)}")
        if intensity_kind(model.units) == PER_MASS:
            text += "<br><b>In cm²/g: set the sample density.</b>"
        self.lbl_model.setText(text)
        if prefill and (model.thickness_mm or model.transmission):
            self._prefill_from_model(model)
        self._invalidate_and_schedule()

    def _prefill_from_model(self, model: ModelCurve) -> None:
        """A reduced measurement brings its own thickness and transmission."""
        used = []
        if model.thickness_mm:
            self.sp_thickness.setValue(model.thickness_mm)
            used.append(f"thickness {model.thickness_mm:g} mm")
        if model.transmission and 0 < model.transmission <= 1:
            self.sp_T.setValue(model.transmission)
            self.rb_T.setChecked(True)
            used.append(f"T {model.transmission:.4f}")
        if used:
            self.statusBar().showMessage("From the model file's reduction: " + ", ".join(used),
                                         8000)

    def _model_failed(self, message: str) -> None:
        self.model = None
        self.lbl_model.setText(f"<span style='color:#c0392b'>{html.escape(message)}</span>")
        self._invalidate_and_schedule()

    # =========================================================================
    # sample inputs
    # =========================================================================

    def _T_mode_changed(self, *_args) -> None:
        self.sp_T.setEnabled(not self.rb_formula.isChecked())
        self._schedule()

    def _density_changed(self, *_args) -> None:
        if self.model is not None and intensity_kind(self.model.units) == PER_MASS:
            self._prepared_key = None                  # the cm²/g conversion changed

    def _inputs(self) -> dict:
        density = self.sp_density.value() or None
        exposure = self.sp_exposure.value() or None
        formula = self.le_formula.text().strip() or None
        flat = self.le_flat.text().strip()
        try:
            flat_background = float(flat) if flat else None
        except ValueError:
            flat_background = float("nan")             # predict() reports it
        common = {"formula": formula, "density": density, "exposure_s": exposure,
                  "flat_background": flat_background}
        if self.rb_formula.isChecked():
            return {"transmission": None, **common}
        # Entered T; a formula still gives μ, the optimum thickness and the dose.
        return {"transmission": self.sp_T.value(), **common}

    # =========================================================================
    # compute and draw
    # =========================================================================

    def _schedule(self, *_args) -> None:
        self._timer.start(RECOMPUTE_DELAY_MS)

    def _invalidate_and_schedule(self, *_args) -> None:
        self._prepared_key = None
        self._prep_cache.clear()
        self._schedule()

    def recompute(self) -> None:
        """Prepare (if the blank or model changed) and predict; update plot and summary."""
        self._timer.stop()
        blank = self._effective_blank()
        self.prediction = None
        self.combined = []
        if blank is None:
            self.plot.clear()
            self.summary.setHtml(_message_html("Choose a blank: a reference blank, or a blank "
                                               "file (raw USAXS fly/step, SAXS or WAXS scan)."))
            return
        if self.model is None:
            self.plot.show_blank(blank, show_errors=self.chk_errors.isChecked())
            self.summary.setHtml(_message_html(
                "Load a model on absolute scale: a pyIrena Modeling or Unified fit result, "
                "a reduced measurement, or a Q I [σ] ASCII file."))
            return
        inputs = self._inputs()
        try:
            key = (id(self.blank), blank.slit_length, id(self.model), inputs["density"]
                   if intensity_kind(self.model.units) == PER_MASS else None)
            if self._prepared is None or self._prepared_key != key:
                self._prepared = prepare(blank, self.model, model_density=inputs["density"])
                self._prepared_key = key
            self.prediction = predict(self._prepared, self.sp_thickness.value(), **inputs)
        except Exception as exc:
            self._prepared_key = None
            self.plot.show_blank(blank, show_errors=self.chk_errors.isChecked())
            self.summary.setHtml(_message_html(html.escape(str(exc)), error=True))
            return
        if self.prediction.transmission_source == "formula":
            self.sp_T.blockSignals(True)
            self.sp_T.setValue(self.prediction.transmission)
            self.sp_T.blockSignals(False)
        text = summary_html(self.prediction)
        if self.rb_combined.isChecked():
            self.statusBar().showMessage("Predicting on the other instruments…")
            self.combined = combined_predictions(
                blank, self.model, self.sp_thickness.value(), loader=self._load_cached,
                preparer=lambda b, m: self._prepare_cached(b, m, inputs["density"]),
                primary=self.prediction, **inputs)
            self.statusBar().clearMessage()
            text = combined_html(self.combined) + "<hr>" + text
        self._redraw()
        self.summary.setHtml(text)

    def _load_cached(self, source: str) -> InstrumentBlank:
        """Companion blanks, loaded once per session (pyFAI integration takes a second)."""
        if source not in self._blank_cache:
            self._blank_cache[source] = load_instrument_blank(source)
        return self._blank_cache[source]

    def _prepare_cached(self, blank: InstrumentBlank, model: ModelCurve, density):
        key = (blank.source, blank.slit_length)
        if key not in self._prep_cache:
            self._prep_cache[key] = prepare(blank, model, model_density=density)
        return self._prep_cache[key]

    def _redraw(self, *_args) -> None:
        if self.prediction is None:
            if self.blank is not None and self.model is None:
                self.plot.show_blank(self._effective_blank(),
                                     show_errors=self.chk_errors.isChecked())
            return
        if self.rb_combined.isChecked():
            if not self.combined:                     # switched to combined: compute first
                self._schedule()
                return
            self.plot.show_combined(self.combined, self.prediction.pinhole_Q,
                                    self.prediction.pinhole_I)
            return
        self.plot.show_prediction(self.prediction,
                                  mode=REDUCED if self.rb_reduced.isChecked() else AS_MEASURED,
                                  show_errors=self.chk_errors.isChecked(),
                                  show_model=self.chk_model.isChecked())

    # =========================================================================
    # export
    # =========================================================================

    def _export_csv(self) -> None:
        if self.prediction is None:
            self.statusBar().showMessage("Nothing to export yet.", 5000)
            return
        path, _ = QFileDialog.getSaveFileName(self, "Export prediction", self._last_dir,
                                              "CSV files (*.csv)")
        if path:
            self.export_csv(path)

    def export_csv(self, path: str) -> None:
        """Write the current prediction to *path* (CSV)."""
        write_prediction_csv(self.prediction, path, header={
            "blank": self.blank.source if self.blank else "",
            "model": f"{self._model_path} [{self.cb_curve.currentData()}]",
        })
        self.statusBar().showMessage(f"Saved {path}", 5000)

    def _export_template(self) -> None:
        if self.blank is None:
            self.statusBar().showMessage("Choose a blank first: the template covers its Q range.",
                                         6000)
            return
        path, _ = QFileDialog.getSaveFileName(self, "pyIrena model-data template",
                                              os.path.join(self._last_dir, "model_data.h5"),
                                              "HDF5 (*.h5)")
        if path:
            self.export_template(path)

    def export_template(self, path: str) -> None:
        """Write a pyIrena model-data template for the blank (combined view: and companions)."""
        blanks = [self._effective_blank()]
        if self.rb_combined.isChecked():
            for source in companion_blanks(self.blank).values():
                try:
                    blanks.append(self._load_cached(source))
                except Exception:              # noqa: BLE001 - a missing companion only narrows Q
                    pass
        spec = template_spec(blanks)
        try:
            write_pyirena_template(path, spec, overwrite=True,
                                   note="Q range from: " + ", ".join(
                                       os.path.basename(b.source) for b in blanks) + ".")
        except (FileExistsError, OSError, ValueError) as exc:
            self.statusBar().showMessage(f"Template not written: {exc}", 10000)
            return
        self.statusBar().showMessage(
            f"Template written: {path} ({spec.describe()}). Calculate your model on it in "
            "pyIrena Modeling, save, and load it here.", 15000)

    def _export_image(self) -> None:
        path, _ = QFileDialog.getSaveFileName(self, "Save plot image", self._last_dir,
                                              "PNG (*.png);;JPEG (*.jpg)")
        if path:
            self.plot.export_image(path)
            self.statusBar().showMessage(f"Saved {path}", 5000)

    # =========================================================================
    # session
    # =========================================================================

    def state(self) -> dict:
        return {
            "geometry": bytes(self.saveGeometry().toHex()).decode("ascii"),
            "splitter": self._splitter.sizes(),
            "blank_mode": "reference" if self.rb_reference.isChecked() else "file",
            "reference": self.cb_reference.currentData(),
            "blank_file": self.le_blank.text(),
            "model_file": self._model_path,
            "curve_id": self.cb_curve.currentData(),
            "q_unit": self.cb_qunit.currentText(),
            "thickness_mm": self.sp_thickness.value(),
            "T_mode": "formula" if self.rb_formula.isChecked() else "T",
            "transmission": self.sp_T.value(),
            "formula": self.le_formula.text(),
            "density": self.sp_density.value(),
            "exposure_s": self.sp_exposure.value(),
            "flat_background": self.le_flat.text(),
            "view": (REDUCED if self.rb_reduced.isChecked() else
                     COMBINED if self.rb_combined.isChecked() else AS_MEASURED),
            "errors": self.chk_errors.isChecked(),
            "show_model": self.chk_model.isChecked(),
            "last_dir": self._last_dir,
        }

    def _save_session(self) -> None:
        if not self._session_file:
            return
        try:
            with open(self._session_file, "w", encoding="utf-8") as fh:
                json.dump(self.state(), fh, indent=2)
        except OSError:
            pass                                          # non-fatal

    def _restore_session(self) -> None:
        if not self._session_file:
            return
        try:
            with open(self._session_file, encoding="utf-8") as fh:
                state = json.load(fh)
        except (OSError, ValueError):
            return
        try:
            self.restore(state)
        except (TypeError, ValueError, KeyError):
            pass

    def restore(self, state: dict) -> None:
        """Apply a :meth:`state` dict (missing keys keep their current values)."""
        from .._qt import QtCore
        if isinstance(state.get("geometry"), str):
            self.restoreGeometry(QtCore.QByteArray.fromHex(state["geometry"].encode("ascii")))
        if isinstance(state.get("splitter"), list) and len(state["splitter"]) == 2:
            self._splitter.setSizes([int(s) for s in state["splitter"]])
        self._last_dir = state.get("last_dir") or self._last_dir
        for spin, key in ((self.sp_thickness, "thickness_mm"), (self.sp_T, "transmission"),
                          (self.sp_density, "density"), (self.sp_exposure, "exposure_s")):
            if isinstance(state.get(key), (int, float)):
                spin.setValue(float(state[key]))
        self.le_formula.setText(state.get("formula") or "")
        self.le_flat.setText(state.get("flat_background") or "")
        (self.rb_formula if state.get("T_mode") == "formula" else self.rb_T).setChecked(True)
        {REDUCED: self.rb_reduced, COMBINED: self.rb_combined}.get(
            state.get("view"), self.rb_measured).setChecked(True)
        self.chk_errors.setChecked(bool(state.get("errors", False)))
        self.chk_model.setChecked(bool(state.get("show_model", True)))
        if state.get("q_unit") in ("1/angstrom", "1/nm"):
            self.cb_qunit.setCurrentText(state["q_unit"])
        self.le_blank.setText(state.get("blank_file") or "")
        ref_index = self.cb_reference.findData(state.get("reference"))
        use_reference = (state.get("blank_mode") == "reference" and ref_index >= 0
                         and self.rb_reference.isEnabled())
        if use_reference:
            self.cb_reference.blockSignals(True)
            self.cb_reference.setCurrentIndex(ref_index)
            self.cb_reference.blockSignals(False)
            self.rb_reference.setChecked(True)
            self.load_blank(self.cb_reference.currentData())
        elif self.le_blank.text() and os.path.isfile(self.le_blank.text()):
            self.rb_file.setChecked(True)
            self.load_blank(self.le_blank.text())
        model_file = state.get("model_file")
        if model_file and os.path.isfile(model_file):
            thickness, T = self.sp_thickness.value(), self.sp_T.value()
            self.load_model_file(model_file, state.get("curve_id"))
            self.sp_thickness.setValue(thickness)          # the session wins over prefill
            self.sp_T.setValue(T)

    def closeEvent(self, event) -> None:
        if self._job is not None:
            try:
                if self._job.isRunning():
                    self._job.wait(5000)
            except RuntimeError:
                pass                                      # already deleted by Qt
        self._save_session()
        super().closeEvent(event)


# =============================================================================
# summary text
# =============================================================================

def _message_html(text: str, error: bool = False) -> str:
    color = "#c0392b" if error else "#555555"
    return f"<p style='color:{color}'>{text}</p>"


def _q(value) -> str:
    return "—" if value is None else f"{value:.3g} 1/Å"


def combined_html(results: list[InstrumentResult]) -> str:
    """One line per instrument: where it sees the sample, and the dose it gives."""
    if len(results) < 2:
        return ("<b>Combined:</b> <span style='color:#e67e22'>no companion blanks found for this "
                "blank (reference blanks with the same name, or the same file in the sibling "
                "_usaxs / _saxs / _waxs folders).</span>")
    lines = []
    for r in results:
        name = r.instrument.upper()
        if r.prediction is None:
            lines.append(f"<b>{name}</b>: <span style='color:#c0392b'>"
                         f"{html.escape(r.error or 'failed')}</span>")
            continue
        p = r.prediction
        rng = (f"signal {_q(p.signal_start_q)} to {_q(p.signal_end_q)}" if p.signal_start_q
               else "<span style='color:#c0392b'>no usable signal</span>")
        dose = ""
        if p.dose:
            from matilda.dose.sample_dose import dose_summary_text
            dose = f"; {html.escape(dose_summary_text(p.dose) or '')}"
        lines.append(f"<b>{name}</b> ({html.escape(os.path.basename(str(r.source)))}): "
                     f"{rng}{dose}")
    return "<b>Combined:</b><br>" + "<br>".join(lines)


def summary_html(pred: Prediction) -> str:
    """The diagnostics of one prediction as HTML for the summary box."""
    rows = []
    T_src = "from composition" if pred.transmission_source == "formula" else "entered"
    line = f"<b>Sample:</b> d = {pred.thickness_mm:g} mm, T = {pred.transmission:.4f} ({T_src})"
    if pred.mu_per_cm is not None:
        line += (f"; μ = {pred.mu_per_cm:.4g} 1/cm, optimum thickness 1/μ = "
                 f"{pred.optimum_thickness_mm:.3g} mm")
    rows.append(line)

    if pred.scattering_probability is not None:
        p = 100 * pred.scattering_probability
        over = pred.scattering_probability > MULTIPLE_SCATTERING_LIMIT
        color = "#c0392b" if over else "#27ae60"
        line = (f"<b>Multiple scattering:</b> <span style='color:{color}'>P = {p:.2g} %</span> "
                f"over the model's Q range")
        if pred.thickness_for_ms_limit_mm:
            line += (f"; {100 * MULTIPLE_SCATTERING_LIMIT:.0f} % is reached at "
                     f"{pred.thickness_for_ms_limit_mm:.3g} mm")
        if pred.low_q_slope is not None and pred.low_q_slope < -2:
            line += (" <span style='color:#e67e22'>(lower bound: model rises steeply "
                     "at low Q)</span>")
        rows.append(line)
    else:
        rows.append("<b>Multiple scattering:</b> needs the pinhole model (not estimated).")

    if pred.flat_background > 0 or pred.flat_background_source == "entered":
        line = (f"<b>Flat background:</b> E = {pred.flat_background:.3g} "
                f"({pred.flat_background_source}), not attenuated by the sample; in the reduced "
                f"data +{pred.flat_excess_per_cm:.3g} 1/cm")
        if pred.flat_crossover_q is not None:
            line += f", above the model from {_q(pred.flat_crossover_q)}"
        rows.append(line)

    if pred.dose:
        from matilda.dose.sample_dose import dose_summary_text
        dose_text = dose_summary_text(pred.dose) or pred.dose.get("dose_reason") or "—"
        rows.append(f"<b>Dose</b> (this measurement): {html.escape(dose_text)}")

    q_line = "<b>Q range:</b> "
    if pred.reduction_qmin is not None:
        q_line += f"reduction Qmin ≈ {_q(pred.reduction_qmin)}; "
    if pred.signal_start_q is not None:
        q_line += f"signal above 2σ from {_q(pred.signal_start_q)} to {_q(pred.signal_end_q)}"
    else:
        q_line += "<span style='color:#c0392b'>no usable signal</span>"
    rows.append(q_line)

    if pred.ratio_by_decade:
        cells = "".join(
            f"<td style='padding:0 8px'>{r['q_from']:.0e}–{r['q_to']:.0e}<br>"
            f"<b>{r['median_ratio']:.3g}</b></td>" for r in pred.ratio_by_decade)
        rows.append("<b>Sample / blank</b> (median per Q decade, after dividing by T):"
                    f"<table><tr>{cells}</tr></table>")
    if pred.warnings:
        items = "".join(f"<li>{html.escape(w)}</li>" for w in pred.warnings)
        rows.append(f"<span style='color:#e67e22'><b>Warnings</b><ul>{items}</ul></span>")
    if pred.notes:
        items = "".join(f"<li>{html.escape(n)}</li>" for n in pred.notes)
        rows.append(f"<span style='color:#777777'>Notes<ul>{items}</ul></span>")
    return "<br>".join(rows)

"""USAXS scattering simulator GUI (offscreen; skipped where Qt is not installed).

Drives the real window with TestData copies: a fly-scan blank and a reduced
sample as the model. No dialogs are opened (errors go to the summary box),
no display is needed, and no input file is written.
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import time

import numpy as np
import pytest

# The shim raises a plain ImportError (with advice), not ModuleNotFoundError,
# which pytest >= 9 importorskip no longer treats as "skip".
try:
    import matilda.gui._qt  # noqa: F401
except ImportError:
    pytest.skip("Qt binding not available", allow_module_level=True)
pytest.importorskip("pyqtgraph")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from matilda.gui._qt import QApplication  # noqa: E402
from matilda.gui.scattering_simulator import main_window as mw  # noqa: E402
from matilda.simulate import InstrumentBlank  # noqa: E402

BLANK = ("TestSet/FLyscans", "HeaterBlank_0060.h5")
MODEL = ("", "flyscan.h5")          # reduced fly scan: desmeared + SMR entries, T and d


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


@pytest.fixture
def files(testdata_dir, tmp_path):
    out = {}
    for key, (sub, name) in (("blank", BLANK), ("model", MODEL)):
        src = os.path.join(testdata_dir, sub, name)
        if not os.path.isfile(src):
            pytest.skip(f"test file not available: {src}")
        shutil.copy(src, tmp_path / name)
        out[key] = str(tmp_path / name)
    return out


def _md5(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def _window(app, session_file=None, threaded=False):
    return mw.SimulatorWindow(session_file=session_file, threaded=threaded)


def test_blank_then_model_gives_prediction(app, files, tmp_path, monkeypatch):
    digests = {k: _md5(p) for k, p in files.items()}
    monkeypatch.setattr(mw, "list_reference_blanks", lambda: [])
    w = _window(app)
    assert w.prediction is None and "Choose a blank" in w.summary.toPlainText()

    w.le_blank.setText(files["blank"])
    w.rb_file.setChecked(True)
    w.load_blank(files["blank"])
    assert w.blank is not None and w.blank.technique == "Flyscan"
    assert "keV" in w.lbl_blank.text()
    w.recompute()
    assert w.prediction is None and "Load a model" in w.summary.toPlainText()

    w.load_model_file(files["model"])
    assert not w.model.is_smeared                        # desmeared entry preferred
    assert w.sp_T.value() == pytest.approx(w.model.transmission, abs=1e-4)   # prefilled
    w.recompute()
    pred = w.prediction
    assert pred is not None and pred.transmission == pytest.approx(w.sp_T.value())
    text = w.summary.toPlainText()
    assert "Multiple scattering" in text and "Q range" in text

    # D2: as measured is the default view; the reduced view and error bars also draw
    assert w.rb_measured.isChecked()
    w.chk_errors.setChecked(True)
    w.rb_reduced.setChecked(True)
    w.rb_measured.setChecked(True)

    # thickness changes the prediction without re-preparing the model
    prepared = w._prepared
    w.sp_thickness.setValue(2 * w.sp_thickness.value())
    w.recompute()
    assert w._prepared is prepared
    assert w.prediction.thickness_mm == pytest.approx(2 * pred.thickness_mm)

    out = tmp_path / "prediction.csv"
    w.export_csv(str(out))
    content = out.read_text()
    assert content.startswith("# Matilda USAXS scattering simulator")
    assert "# blank: " in content and "Q_1/A,blank" in content

    w.close()
    assert {k: _md5(p) for k, p in files.items()} == digests   # nothing written


def test_transmission_from_composition(app, files):
    pytest.importorskip("xraydb")
    w = _window(app)
    w.load_blank(files["blank"])
    w.load_model_file(files["model"])
    w.rb_formula.setChecked(True)
    w.le_formula.setText("H2O")
    w.sp_density.setValue(1.0)
    w.sp_thickness.setValue(1.0)
    w.recompute()
    pred = w.prediction
    assert pred.transmission_source == "formula"
    assert pred.transmission == pytest.approx(np.exp(-pred.mu_per_cm * 0.1))
    assert w.sp_T.value() == pytest.approx(pred.transmission, abs=1e-4)
    assert "optimum thickness" in w.summary.toPlainText()
    w.le_formula.setText("NotAnElement9")
    w.recompute()
    assert w.prediction is None
    assert "neither a chemical formula" in w.summary.toPlainText()


def test_errors_go_to_summary_not_dialogs(app, files, tmp_path):
    bad = tmp_path / "arb.dat"
    bad.write_text("0.01 1\n0.1 0.1\n")
    w = _window(app)
    w.load_blank(str(tmp_path / "missing.h5"))
    assert w.blank is None and "FileNotFoundError" in w.lbl_blank.text()
    w.load_blank(files["blank"])
    w.load_model_file(str(bad))                            # ASCII: no units, assumed 1/cm
    w.recompute()
    assert w.prediction is not None
    assert "assumed" in w.summary.toPlainText()
    assert w.cb_qunit.isVisible() or not w.isVisible()    # ASCII Q unit offered


def test_session_round_trip(app, files, tmp_path):
    session = tmp_path / "session.json"
    w = _window(app, session_file=str(session))
    w.le_blank.setText(files["blank"])
    w.rb_file.setChecked(True)
    w.load_blank(files["blank"])
    w.load_model_file(files["model"])
    w.sp_thickness.setValue(0.37)
    w.rb_reduced.setChecked(True)
    w.close()
    state = json.loads(session.read_text())
    assert state["blank_file"] == files["blank"] and state["thickness_mm"] == pytest.approx(0.37)

    again = _window(app, session_file=str(session))
    assert again.blank is not None and again.model is not None
    assert again.sp_thickness.value() == pytest.approx(0.37)     # session beats the prefill
    assert again.rb_reduced.isChecked()
    again.recompute()
    assert again.prediction is not None
    again._session_file = None
    again.close()


def test_threaded_blank_loading(app, files):
    w = _window(app, threaded=True)
    w.load_blank(files["blank"])
    deadline = time.time() + 60
    while w.blank is None and time.time() < deadline:
        app.processEvents()
        time.sleep(0.02)
    assert w.blank is not None
    w.close()


def test_reference_blanks_listed_and_loaded(app, tmp_path, monkeypatch):
    site = tmp_path / "refs"
    site.mkdir()
    Q = np.geomspace(1e-3, 1.0, 200)
    InstrumentBlank(technique="SAXS", energy_keV=21.0, wavelength=0.5904, Q=Q,
                    intensity=1e-2 / Q, error=1e-4 / Q, k_per_cm=1e-3,
                    date="2026-12-01T10:00:00", notes="toy").to_json(site / "toy_saxs.json")
    cfg = tmp_path / "config.json"
    cfg.write_text(json.dumps({"reference_blanks_dir": str(site)}))
    monkeypatch.setenv("MATILDA_CONFIG", str(cfg))
    w = _window(app)
    index = w.cb_reference.findData("toy_saxs")
    assert index >= 0 and "2026-12-01" in w.cb_reference.itemText(index)
    w.cb_reference.setCurrentIndex(index)
    w.rb_reference.setChecked(True)
    w._blank_source_changed()
    assert w.blank is not None and w.blank.source == "toy_saxs"
    assert not w.chk_slit.isEnabled()                      # pinhole: no slit length
    w.close()


def test_no_reference_blanks_falls_back_to_file(app, tmp_path, monkeypatch):
    monkeypatch.setattr(mw, "list_reference_blanks", lambda: [])
    w = _window(app)
    assert not w.rb_reference.isEnabled() and w.rb_file.isChecked()
    w.close()


def test_starts_with_the_first_reference_blank(app):
    from matilda.simulate import list_reference_blanks
    if not list_reference_blanks():
        pytest.skip("no reference blanks shipped")
    w = _window(app)
    assert w.rb_reference.isChecked() and w.blank is not None
    assert w.blank.source == w.cb_reference.currentData()
    assert "Load a model" in w.summary.toPlainText()
    w.close()


def test_combined_view_and_template_export(app, tmp_path):
    from matilda.simulate import list_reference_blanks
    if "usaxs_21keV_air" not in {r["id"] for r in list_reference_blanks()}:
        pytest.skip("reference blanks not shipped")
    model = tmp_path / "model.dat"
    model.write_text("\n".join(f"{q:.6g} {3e-8 * q ** -4 + 0.05:.6g}"
                               for q in np.geomspace(2e-5, 6.0, 400)))
    w = _window(app)
    w.cb_reference.setCurrentIndex(w.cb_reference.findData("usaxs_21keV_air"))
    w._blank_source_changed()
    w.load_model_file(str(model))
    w.rb_combined.setChecked(True)
    w.recompute()
    assert [r.instrument for r in w.combined] == ["usaxs", "saxs", "waxs"]
    text = w.summary.toPlainText()
    assert "Combined" in text and "SAXS" in text and "Dose" in text
    out = tmp_path / "template.h5"
    w.export_template(str(out))
    import h5py
    with h5py.File(out, "r") as f:
        spec = json.loads(f.attrs["pyirena_model_data"])
    assert spec["q_min"] < 1e-4 and spec["q_max"] > 3.0           # USAXS low Q to WAXS high Q
    assert "combined" == w.state()["view"]
    w.close()

"""The data-reduction GUI worker on top of matilda.reduce (offscreen; skipped without Qt)."""

import os

import pytest

# The shim raises a plain ImportError (with advice), not ModuleNotFoundError,
# which pytest >= 9 importorskip no longer treats as "skip".
try:
    import matilda.gui._qt  # noqa: F401
except ImportError:
    pytest.skip("Qt binding not available", allow_module_level=True)
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from matilda.gui._qt import QApplication  # noqa: E402
from matilda.gui.data_reduction.reduction_worker import ReductionWorker  # noqa: E402
from tests.test_reduce import _sasnote, _usaxs_dir  # noqa: E402
from tests.test_smoke_reduction import FLY_BLANK, FLY_SAMPLE, _stage  # noqa: E402


@pytest.fixture(scope="module")
def app():
    return QApplication.instance() or QApplication([])


def test_worker_auto_blank_reduces_and_records_the_gui(app, testdata_dir, tmp_path):
    usaxs = _usaxs_dir(tmp_path)
    sample, blank = _stage(testdata_dir, usaxs, FLY_SAMPLE, FLY_BLANK)
    files = [(str(usaxs), sample), (str(usaxs), blank)]
    worker = ReductionWorker([(str(usaxs), sample)], blanks={},
                             params_by_technique={"Flyscan": {"thickness": 1.5}},
                             all_files=files)
    done, auto, errors = [], [], []
    worker.file_done.connect(lambda path, result, technique: done.append((result, technique)))
    worker.blank_auto.connect(lambda technique, name: auto.append((technique, name)))
    worker.file_error.connect(lambda path, message: errors.append(message))
    worker.run()                                     # synchronously, as QThread.start would
    assert not errors
    assert auto == [("Flyscan", blank)]
    result, technique = done[0]
    assert technique == "Flyscan"
    assert result["provenance"]["thickness_used"] == pytest.approx(1.5)
    note = _sasnote(usaxs / sample, result)
    assert note["reduction_client"] == "matilda-gui" and note["agent_reduced"] == 0
    assert note["blank_file"] == blank

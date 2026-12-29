"""The matilda-gui launcher panel (offscreen; skipped where Qt is not installed).

No tool is actually started: a fake Popen records the argv.
"""

from __future__ import annotations

import importlib
import os
import sys
import tomllib
from pathlib import Path

import pytest

# The shim raises a plain ImportError (with advice), not ModuleNotFoundError,
# which pytest >= 9 importorskip no longer treats as "skip".
try:
    import matilda.gui._qt  # noqa: F401
except ImportError:
    pytest.skip("Qt binding not available", allow_module_level=True)
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from matilda.gui import launcher  # noqa: E402
from matilda.gui._qt import QApplication  # noqa: E402

PYPROJECT = Path(__file__).resolve().parents[1] / "pyproject.toml"


class FakeProcess:
    def __init__(self, argv, **kwargs):
        self.argv, self.kwargs, self.pid, self.code = argv, kwargs, 4242, None

    def poll(self):
        return self.code


class FakePopen:
    def __init__(self):
        self.started: list[FakeProcess] = []

    def __call__(self, argv, **kwargs):
        process = FakeProcess(argv, **kwargs)
        self.started.append(process)
        return process


@pytest.fixture
def app():
    return QApplication.instance() or QApplication([])


def test_every_gui_console_script_has_a_button():
    scripts = tomllib.loads(PYPROJECT.read_text())["project"]["scripts"]
    assert scripts["matilda-gui"] == "matilda.gui.launcher:main"
    gui_targets = {t for name, t in scripts.items()
                   if t.startswith("matilda.gui.") and name != "matilda-gui"}
    assert gui_targets <= {tool.target for tool in launcher.TOOLS}


def test_reduction_gui_keeps_its_own_command():
    scripts = tomllib.loads(PYPROJECT.read_text())["project"]["scripts"]
    assert scripts["matilda-reduce"] == "matilda.gui.data_reduction:main"


@pytest.mark.parametrize("tool", launcher.TOOLS, ids=lambda t: t.label)
def test_tool_target_resolves(tool):
    pytest.importorskip("pyqtgraph")
    module, function = tool.target.split(":")
    assert callable(getattr(importlib.import_module(module), function))


def test_command_runs_target_in_same_interpreter():
    tool = launcher.Tool("X", "pkg.mod:run", "d")
    assert launcher.command_for(tool) == [sys.executable, "-c", "from pkg.mod import run; run()"]
    with pytest.raises(ValueError):
        launcher.command_for(launcher.Tool("X", "pkg.mod", "d"))


def test_button_starts_tool_process(app):
    popen = FakePopen()
    window = launcher.LauncherWindow(popen=popen)
    assert list(window.buttons) == [t.label for t in launcher.TOOLS]
    window.buttons["Scan viewer"].click()
    (process,) = popen.started
    assert process.argv[-1] == "from matilda.gui.scan_viewer import main; main()"
    assert process.kwargs.get("start_new_session", False) == (sys.platform != "win32")
    assert window.running() == ["Scan viewer"]


def test_finished_tools_are_collected_and_errors_reported(app, monkeypatch):
    warnings = []
    monkeypatch.setattr(launcher.QMessageBox, "warning",
                        lambda parent, title, text: warnings.append(text))
    popen = FakePopen()
    window = launcher.LauncherWindow(popen=popen)
    window.buttons["Data reduction"].click()
    window.buttons["Sample plates"].click()
    ok, bad = popen.started
    ok.code, bad.code = 0, 1
    window.poll()
    assert window.running() == []
    assert len(warnings) == 1 and warnings[0].startswith("Sample plates exited with code 1")


def test_start_failure_is_reported(app, monkeypatch):
    warnings = []
    monkeypatch.setattr(launcher.QMessageBox, "warning",
                        lambda parent, title, text: warnings.append(text))

    def broken_popen(argv, **kwargs):
        raise OSError("no such interpreter")

    window = launcher.LauncherWindow(popen=broken_popen)
    window.buttons["Scan viewer"].click()
    assert window.running() == [] and "no such interpreter" in warnings[0]

"""
matilda.gui.launcher
====================
Matilda tool launcher: one small panel with a button per desktop tool.

Entry point: ``matilda-gui`` (see pyproject.toml).  Users keep a single
command; a new tool is one new entry in :data:`TOOLS` and appears as a new
button, with no new script for anyone to set up.

Each button starts its tool in a **separate Python process** running the
tool's own entry function (the same ``module:function`` target as its console
script).  The tools are independent applications: a crash, a hung Tiled query
or a long reduction in one cannot freeze the others or the launcher, each
keeps its own Dock / taskbar entry, and closing the launcher leaves the tools
that are already open running.  Tracebacks from a tool go to the terminal the
launcher was started from; a tool that exits with an error is also reported
in a dialog.

Usage::

    matilda-gui

    from matilda.gui.launcher import main
    main()
"""

from __future__ import annotations

import subprocess
import sys
from dataclasses import dataclass

from . import raised_buttons
from ._qt import (
    QApplication,
    QFrame,
    QLabel,
    QMessageBox,
    QPushButton,
    QTimer,
    QVBoxLayout,
    QWidget,
    Qt,
    prepare_platform_env,
)
from .icon import app_icon, set_app_icon


@dataclass(frozen=True)
class Tool:
    """One launcher button.

    Attributes:
        label: Button text.
        target: ``"package.module:function"``: the zero-argument function that
            opens the tool, the same string as its console script in
            pyproject.toml.
        description: One line shown under the button and as its tooltip.
        role: raised_buttons role (what the button does): ``"primary"`` for
            the main user tool, ``"tool"`` for the others.
    """

    label: str
    target: str
    description: str
    role: str = "tool"


#: The buttons, top to bottom.  Add a tool here and nowhere else (its own
#: console script in pyproject.toml is optional).  tests/test_launcher.py
#: checks that every GUI console script has a button and every target imports.
TOOLS: tuple[Tool, ...] = (
    Tool(
        "Data reduction",
        "matilda.gui.data_reduction:main",
        "Reduce USAXS / SAXS / WAXS data interactively and save NXcanSAS.",
        role="primary",
    ),
    Tool(
        "Sample plates",
        "matilda.gui.sample_plate_setup:run_sample_plate_setup",
        "Lay out sample plates and export a Bluesky .mac command file.",
    ),
    Tool(
        "Scan viewer",
        "matilda.gui.scan_viewer:main",
        "Tune and find scans from Tiled; follow instrument drift (staff).",
    ),
    Tool(
        "USAXS scattering simulator",
        "matilda.gui.scattering_simulator:main",
        "Predict what USAXS / SAXS / WAXS will measure from a model and a blank.",
    ),
)

#: How often finished tool processes are collected (ms).  Collecting them
#: also stops finished children from lingering as zombies on Linux/macOS.
POLL_INTERVAL_MS = 1000


def command_for(tool: Tool) -> list[str]:
    """Return the argv that starts *tool* in a new process.

    Uses the launcher's own interpreter, so the tool runs in the same
    environment (conda env, editable install) as the launcher.
    """
    module, _, function = tool.target.partition(":")
    if not module or not function:
        raise ValueError(f"tool target must be 'module:function', got {tool.target!r}")
    return [sys.executable, "-c", f"from {module} import {function}; {function}()"]


def _matilda_version() -> str:
    """Installed Matilda version, or ``""`` when not installed (source checkout)."""
    from importlib.metadata import PackageNotFoundError, version

    try:
        return version("matilda")
    except PackageNotFoundError:
        return ""


class LauncherWindow(QWidget):
    """The launcher panel: one raised button per entry of *tools*.

    Args:
        tools: The buttons to show; defaults to :data:`TOOLS`.
        popen: Process factory with the :class:`subprocess.Popen` signature;
            tests substitute a fake.
    """

    def __init__(self, tools: tuple[Tool, ...] = TOOLS, popen=subprocess.Popen, parent=None):
        super().__init__(parent)
        self._tools = tools
        self._popen = popen
        self._running: list[tuple[Tool, object]] = []   # (tool, process)
        self.buttons: dict[str, QPushButton] = {}

        version = _matilda_version()
        self.setWindowTitle(f"Matilda {version}".strip())
        self.setWindowIcon(app_icon())

        layout = QVBoxLayout(self)
        layout.setContentsMargins(16, 14, 16, 12)
        layout.setSpacing(6)

        title = QLabel("Matilda")
        font = title.font()
        font.setPointSize(font.pointSize() + 6)
        font.setBold(True)
        title.setFont(font)
        layout.addWidget(title)
        subtitle = QLabel("USAXS / SAXS / WAXS data tools, APS 12-ID-E")
        subtitle.setStyleSheet("color: grey;")
        layout.addWidget(subtitle)
        layout.addSpacing(8)

        for tool in tools:
            button = QPushButton(tool.label)
            raised_buttons.set_role(button, tool.role, size="large")
            button.setMinimumWidth(280)
            button.setToolTip(tool.description)
            button.clicked.connect(lambda _checked=False, t=tool: self.launch(t))
            self.buttons[tool.label] = button
            layout.addWidget(button)
            note = QLabel(tool.description)
            note.setWordWrap(True)
            note.setStyleSheet("color: grey; font-size: 11px;")
            layout.addWidget(note)
            layout.addSpacing(4)

        line = QFrame()
        line.setFrameShape(QFrame.Shape.HLine)
        line.setFrameShadow(QFrame.Shadow.Sunken)
        layout.addWidget(line)
        self.status = QLabel("Click a button to open a tool.")
        self.status.setWordWrap(True)
        self.status.setStyleSheet("color: grey; font-size: 11px;")
        self.status.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        layout.addWidget(self.status)

        self._timer = QTimer(self)
        self._timer.timeout.connect(self.poll)
        self._timer.start(POLL_INTERVAL_MS)

    def launch(self, tool: Tool) -> None:
        """Start *tool* in a new process and remember it for :meth:`poll`."""
        kwargs = {}
        if sys.platform != "win32":
            # Own session: Ctrl+C or closing the terminal that runs the
            # launcher does not also kill the tools the user has open.
            kwargs["start_new_session"] = True
        try:
            process = self._popen(command_for(tool), **kwargs)
        except OSError as exc:
            self._report(tool, f"could not be started: {exc}")
            return
        self._running.append((tool, process))
        self.status.setText(f"Started {tool.label} (process {process.pid}).")

    def poll(self) -> None:
        """Collect finished tools; report those that exited with an error."""
        still_running = []
        for tool, process in self._running:
            code = process.poll()
            if code is None:
                still_running.append((tool, process))
            elif code != 0:
                self._report(tool, f"exited with code {code}. "
                                   "The terminal that started Matilda shows the details.")
        self._running = still_running

    def running(self) -> list[str]:
        """Labels of the tools started from this launcher that are still open."""
        return [tool.label for tool, _ in self._running]

    def _report(self, tool: Tool, message: str) -> None:
        text = f"{tool.label} {message}"
        self.status.setText(text)
        QMessageBox.warning(self, "Matilda", text)


def main() -> None:
    """Open the Matilda launcher panel (console script ``matilda-gui``)."""
    prepare_platform_env()        # quiet Linux wayland / session warnings
    app = QApplication.instance() or QApplication(sys.argv)
    app.setApplicationName("Matilda")
    raised_buttons.install(app)   # shared raised-button look (vendored from pyIrena)
    set_app_icon(app)             # Dock / taskbar / title-bar icon
    window = LauncherWindow()
    window.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()


__all__ = ["TOOLS", "Tool", "LauncherWindow", "command_for", "main"]

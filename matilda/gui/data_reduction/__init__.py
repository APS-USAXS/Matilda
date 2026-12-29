"""
matilda.gui.data_reduction
==========================
Interactive data-reduction GUI for USAXS/SAXS/WAXS data.

Entry point: ``matilda-reduce``, and the Data reduction button of the
``matilda-gui`` panel (see pyproject.toml).

Usage
-----
From the command line::

    matilda-reduce

From Python::

    from matilda.gui.data_reduction import main
    main()
"""

from .main_window import MatildaReductionWindow


def main():
    """Launch the Matilda data-reduction GUI."""
    import sys

    from .. import raised_buttons
    from .._qt import QApplication, prepare_platform_env
    from ..icon import set_app_icon

    prepare_platform_env()        # quiet Linux wayland / session warnings
    app = QApplication.instance() or QApplication(sys.argv)
    raised_buttons.install(app)   # shared raised-button look (vendored from pyIrena)
    set_app_icon(app)             # Dock / taskbar / title-bar icon
    window = MatildaReductionWindow()
    window.show()
    sys.exit(app.exec())


__all__ = ["MatildaReductionWindow", "main"]

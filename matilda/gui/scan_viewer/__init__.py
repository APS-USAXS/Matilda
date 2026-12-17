"""
matilda.gui.scan_viewer
=======================
Matilda Scan Viewer: staff tool for 1-D Bluesky scans stored in Tiled — the
USAXS tune and find scans first (tune_mr/ar/a2rp/dx/dy, find_mr/ar/a2rp),
later line and energy scans.  Overlay scans, watch drift over hours to days,
get warned when compared scans were taken at different X-ray energies.

Entry point: ``matilda-scans`` (see pyproject.toml).  Design and task list:
PLAN-scan-viewer.md.  All data work is in ``matilda.tiled_client`` and
``matilda.scan_data``; this package is the Qt front end only.

Usage::

    matilda-scans

    from matilda.gui.scan_viewer import main
    main()
"""

from .main_window import ScanViewerWindow


def main():
    """Launch the Matilda Scan Viewer."""
    import logging
    import sys

    from .. import raised_buttons
    from .._qt import QApplication, prepare_platform_env
    from ..icon import set_app_icon

    logging.basicConfig(level=logging.WARNING, format="%(levelname)s %(name)s: %(message)s")
    prepare_platform_env()        # quiet Linux wayland / session warnings
    app = QApplication.instance() or QApplication(sys.argv)
    raised_buttons.install(app)   # shared raised-button look (vendored from pyIrena)
    set_app_icon(app)             # Dock / taskbar / title-bar icon
    window = ScanViewerWindow()
    window.show()
    sys.exit(app.exec())


__all__ = ["ScanViewerWindow", "main"]

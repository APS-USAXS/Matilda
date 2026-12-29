"""
matilda.gui.scattering_simulator
================================
USAXS scattering simulator: load a blank (the instrument) and a model on
absolute scale, and see the sample curve USAXS, SAXS or WAXS will record next
to the measured blank, with the usable Q range, the multiple-scattering risk
and the transmission (entered, or from composition). Port and correction of
Igor ``IN3M_CalculateDataFromModel``.

Entry point: ``matilda-simulate`` (also a button in the ``matilda-gui``
panel). Design: plans/scattering_simulator.md; user guide:
docs/scattering-simulator.md. All numbers come from ``matilda.simulate``;
this package is the Qt front end only.

Usage::

    matilda-simulate

    from matilda.gui.scattering_simulator import main
    main()
"""

from .main_window import SimulatorWindow


def main():
    """Launch the USAXS scattering simulator."""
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
    window = SimulatorWindow()
    window.show()
    sys.exit(app.exec())


__all__ = ["SimulatorWindow", "main"]

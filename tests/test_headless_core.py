"""The scan viewer core stays headless (PLAN-scan-viewer.md §3, T1.9).

tests/test_gui_qt_shim.py already keeps Qt and matilda.gui out of every
top-level module.  The scan viewer core must additionally stay free of
matplotlib: the daemon draws its JPEGs with matplotlib in plotData.py, but
tiled_client / scan_data / scan_analysis are also used by the Qt GUI and by
matilda-mcp, so plotting does not belong in them.
"""

import ast
import os

import pytest

_PKG = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "matilda")
CORE_MODULES = ("tiled_client.py", "scan_data.py", "scan_analysis.py",
                # scattering simulator core (plans/scattering_simulator.md): GUI and MCP front ends
                "simulate/__init__.py", "simulate/forward.py", "simulate/instrument_blank.py",
                "simulate/model_curve.py", "simulate/materials.py", "simulate/smearing.py")
FORBIDDEN = ("matplotlib", "PySide6", "PyQt6", "PyQt5", "pyqtgraph", "matilda.gui")


def _imports(path):
    tree = ast.parse(open(path, encoding="utf-8").read(), path)
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            yield from (alias.name for alias in node.names)
        elif isinstance(node, ast.ImportFrom):
            if node.level:                                  # relative: matilda.<module>
                yield "matilda." + (node.module or "")
            elif node.module:
                yield node.module


@pytest.mark.parametrize("name", CORE_MODULES)
def test_core_module_imports_no_plotting_or_gui(name):
    path = os.path.join(_PKG, name)
    if not os.path.exists(path):
        pytest.skip(f"{name} not written yet")
    bad = [m for m in _imports(path) if m.startswith(FORBIDDEN) or m == "matilda.gui"
           or m.startswith("matilda.gui.") or m.startswith("matilda.plotData")]
    assert not bad, f"{name} imports {bad}; the scan viewer core must stay headless"

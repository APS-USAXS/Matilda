"""
matilda.gui._qt — single Qt import point for the whole ``matilda.gui`` package.

PySide6 is the supported binding (it is what ``pip install matilda[gui]`` and
``environment.yml`` install); PyQt6 is accepted as a fallback so an environment
that only has PyQt6 still runs.  **Never install both into one environment** —
they fight over Qt plugin resolution and the symptom on macOS is the familiar
"could not load the Qt platform plugin cocoa".

Every GUI module imports the Qt names it needs from here instead of repeating a
``try: from PySide6 … except ImportError: from PyQt6 …`` block.  That removed
eight duplicated import blocks, and it means a binding change is a one-file
edit rather than a sweep through the package.

Two import styles are supported:

* flat names — ``from matilda.gui._qt import QWidget, Qt, Signal``
* submodules — ``from matilda.gui._qt import QtWidgets, QtCore, QtGui``

``Signal`` is normalised across bindings (it is ``pyqtSignal`` under PyQt6).

Nothing here may be imported from the daemon path: ``matilda.matilda`` and the
``convert*`` modules must stay headless (see CLAUDE.md invariant 3).
"""

try:
    from PySide6 import QtCore, QtGui, QtWidgets
    from PySide6.QtCore import Signal
    QT_BINDING = "PySide6"
except ImportError as _pyside_error:  # pragma: no cover - only without PySide6
    try:
        from PyQt6 import QtCore, QtGui, QtWidgets  # type: ignore[no-redef]
        from PyQt6.QtCore import pyqtSignal as Signal  # type: ignore[no-redef]
        QT_BINDING = "PyQt6"
    except ImportError as _pyqt_error:  # pragma: no cover
        # Do NOT report this as "not installed": ImportError also covers an
        # installed-but-unloadable binding — a shiboken6 version skew, or the
        # freetype/harfbuzz ABI mismatch that environment.yml pins against
        # ("undefined symbol: FT_Get_Colorline_Stops").  Telling the user to
        # reinstall Qt in that case sends them in a circle, so show both the
        # install hint and the underlying PySide6 error.
        del _pyqt_error  # PySide6 is the binding we report on
        raise ImportError(
            "matilda.gui could not load a Qt binding.\n"
            "  If Qt is missing:      pip install matilda[gui]\n"
            "  If Qt is installed:    the import failed for another reason — "
            "the original PySide6 error is chained below. A shiboken6 version "
            "skew or a freetype/harfbuzz ABI mismatch both look like this; see "
            "the notes in environment.yml."
        ) from _pyside_error

# --- QtWidgets ---------------------------------------------------------------
QAbstractItemView = QtWidgets.QAbstractItemView
QButtonGroup = QtWidgets.QButtonGroup
QApplication = QtWidgets.QApplication
QCheckBox = QtWidgets.QCheckBox
QComboBox = QtWidgets.QComboBox
QDialog = QtWidgets.QDialog
QDialogButtonBox = QtWidgets.QDialogButtonBox
QDateTimeEdit = QtWidgets.QDateTimeEdit
QDoubleSpinBox = QtWidgets.QDoubleSpinBox
QFileDialog = QtWidgets.QFileDialog
QFormLayout = QtWidgets.QFormLayout
QFrame = QtWidgets.QFrame
QGridLayout = QtWidgets.QGridLayout
QGroupBox = QtWidgets.QGroupBox
QHBoxLayout = QtWidgets.QHBoxLayout
QHeaderView = QtWidgets.QHeaderView
QInputDialog = QtWidgets.QInputDialog
QLabel = QtWidgets.QLabel
QLineEdit = QtWidgets.QLineEdit
QListWidget = QtWidgets.QListWidget
QListWidgetItem = QtWidgets.QListWidgetItem
QMainWindow = QtWidgets.QMainWindow
QMenu = QtWidgets.QMenu
QMessageBox = QtWidgets.QMessageBox
QPlainTextEdit = QtWidgets.QPlainTextEdit
QProgressBar = QtWidgets.QProgressBar
QPushButton = QtWidgets.QPushButton
QRadioButton = QtWidgets.QRadioButton
QScrollArea = QtWidgets.QScrollArea
QSizePolicy = QtWidgets.QSizePolicy
QSpinBox = QtWidgets.QSpinBox
QSplitter = QtWidgets.QSplitter
QTabWidget = QtWidgets.QTabWidget
QTableView = QtWidgets.QTableView
QTableWidget = QtWidgets.QTableWidget
QTableWidgetItem = QtWidgets.QTableWidgetItem
QTextEdit = QtWidgets.QTextEdit
QTreeWidget = QtWidgets.QTreeWidget
QTreeWidgetItem = QtWidgets.QTreeWidgetItem
QVBoxLayout = QtWidgets.QVBoxLayout
QWidget = QtWidgets.QWidget

# --- QtCore ------------------------------------------------------------------
Qt = QtCore.Qt
QAbstractTableModel = QtCore.QAbstractTableModel
QDateTime = QtCore.QDateTime
QModelIndex = QtCore.QModelIndex
QObject = QtCore.QObject
QSettings = QtCore.QSettings
QThread = QtCore.QThread
QTimer = QtCore.QTimer

# --- QtGui -------------------------------------------------------------------
QBrush = QtGui.QBrush
QColor = QtGui.QColor
QFont = QtGui.QFont
QIcon = QtGui.QIcon
QPen = QtGui.QPen


def prepare_platform_env(environ=None, plugins_dir: str | None = None) -> None:
    """Quiet two harmless Linux start-up messages; call before ``QApplication``.

    * ``Could not find the Qt platform plugin "wayland"``: the desktop session
      is Wayland (RHEL 8 GNOME default) but this Qt build has no Wayland
      plugin, so Qt complains and then falls back to xcb (XWayland).  When the
      plugin is missing we ask for xcb directly.  An explicit
      ``QT_QPA_PLATFORM`` is always respected.
    * ``Qt: Session management error: None of the authentication protocols
      specified are supported``: ``SESSION_MANAGER`` is set but this process
      cannot authenticate to it (another account than the desktop owner, or
      ssh -X).  Matilda does not use X session management, so the variable is
      dropped for this process.

    Does nothing on macOS and Windows.

    Args:
        environ: Environment mapping to edit (default ``os.environ``; tests).
        plugins_dir: Qt plugin directory (default from ``QLibraryInfo``; tests).
    """
    import glob
    import os
    import sys

    if not sys.platform.startswith("linux"):
        return
    env = os.environ if environ is None else environ
    env.pop("SESSION_MANAGER", None)
    if env.get("QT_QPA_PLATFORM"):
        return
    if env.get("XDG_SESSION_TYPE") != "wayland" and not env.get("WAYLAND_DISPLAY"):
        return
    if plugins_dir is None:
        try:
            plugins_dir = QtCore.QLibraryInfo.path(QtCore.QLibraryInfo.LibraryPath.PluginsPath)
        except AttributeError:      # pragma: no cover - PyQt6 spelling
            plugins_dir = QtCore.QLibraryInfo.location(QtCore.QLibraryInfo.PluginsPath)
    if not glob.glob(os.path.join(plugins_dir, "platforms", "*qwayland*")):
        env["QT_QPA_PLATFORM"] = "xcb"


__all__ = [
    "QtWidgets", "QtCore", "QtGui", "Signal", "QT_BINDING", "prepare_platform_env",
    # QtWidgets
    "QAbstractItemView", "QApplication", "QButtonGroup", "QCheckBox", "QComboBox", "QDateTimeEdit",
    "QDialog",
    "QDialogButtonBox", "QDoubleSpinBox", "QFileDialog", "QFormLayout",
    "QFrame", "QGridLayout", "QGroupBox", "QHBoxLayout", "QHeaderView",
    "QInputDialog", "QLabel", "QLineEdit", "QListWidget", "QListWidgetItem",
    "QMainWindow", "QMenu", "QMessageBox", "QPlainTextEdit", "QProgressBar",
    "QPushButton", "QRadioButton", "QScrollArea", "QSizePolicy", "QSpinBox", "QSplitter",
    "QTabWidget",
    "QTableView", "QTableWidget", "QTableWidgetItem", "QTextEdit", "QTreeWidget",
    "QTreeWidgetItem", "QVBoxLayout", "QWidget",
    # QtCore
    "Qt", "QAbstractTableModel", "QDateTime", "QModelIndex", "QObject", "QSettings",
    "QThread", "QTimer",
    # QtGui
    "QBrush", "QColor", "QFont", "QIcon", "QPen",
]

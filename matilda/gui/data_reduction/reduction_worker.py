"""
matilda.gui.data_reduction.reduction_worker
============================================
QThread worker that runs data reduction on a list of HDF5 files.

A thin Qt shell over :mod:`matilda.reduce`: blank selection is
``reduce.resolve_blank`` and the reduction ``reduce.reduce_file`` (shared
with the MCP server), with ``client="matilda-gui"`` recorded in the
provenance. Always recalculates (the user is explicitly requesting
re-reduction with custom parameters, so cached NXcanSAS groups are deleted
and the full pipeline is re-run).
"""

import logging
import os

from .._qt import QThread, Signal

from matilda.technique_detector import detect_technique
from matilda.reduce import BLANK_MODE_AUTO, CLIENT_GUI, reduce_file, resolve_blank


class _SignalHandler(logging.Handler):
    """Logging handler that emits records via a Qt signal."""

    def __init__(self, signal):
        super().__init__(level=logging.WARNING)
        self._signal = signal

    def emit(self, record):
        try:
            self._signal.emit(self.format(record))
        except RuntimeError:
            pass  # worker already destroyed


class ReductionWorker(QThread):
    """Background thread that processes a list of (path, filename) tuples.

    Signals
    -------
    progress(current, total)
        Emitted after each file attempt (success or failure).
    file_done(filepath, result_dict, technique)
        Emitted when a file is processed successfully.
    file_error(filepath, error_message)
        Emitted when processing raises an exception.
    all_done()
        Emitted once when the run ends, always: after the last file, on
        cancellation, or after an unexpected exception.
    """

    progress    = Signal(int, int)         # (current, total)
    file_done   = Signal(str, dict, str)   # (filepath, result, technique)
    file_error  = Signal(str, str)        # (filepath, error_message)
    log_message = Signal(str)             # (formatted log message)
    blank_auto  = Signal(str, str)        # (technique, blank_filename)
    all_done    = Signal()

    def __init__(
        self,
        file_list: list[tuple[str, str]],
        blanks: dict[str, tuple[str, str] | None],
        params_by_technique: dict[str, dict],
        all_files: list[tuple[str, str]] | None = None,
        parent=None,
    ):
        super().__init__(parent)
        self._file_list = file_list
        self._blanks = blanks
        self._params = params_by_technique
        self._all_files = all_files or []
        self._cancelled = False

    def cancel(self):
        """Request cancellation; checked between files."""
        self._cancelled = True

    # ── QThread entry point ───────────────────────────────────────────────────

    def run(self):
        # Route warnings from converter code to the GUI error log
        handler = _SignalHandler(self.log_message)
        handler.setFormatter(logging.Formatter("%(levelname)s: %(message)s"))
        root_logger = logging.getLogger()
        root_logger.addHandler(handler)

        try:
            total = len(self._file_list)
            for i, (path, filename) in enumerate(self._file_list):
                if self._cancelled:
                    break

                filepath = os.path.join(path, filename)
                # Technique detection and blank selection belong to the file:
                # an exception there is that file's error, not the end of the
                # run (it used to escape run() and leave the GUI "busy").
                try:
                    technique = detect_technique(path, filename)
                    params    = self._params.get(technique, {})
                    blank     = self._resolve_blank(technique, path, filename, params)
                    result = self._process_one(path, filename, technique, blank, params)
                    self.file_done.emit(filepath, result, technique)
                except Exception as exc:
                    self.file_error.emit(filepath, str(exc) or type(exc).__name__)

                self.progress.emit(i + 1, total)
        except Exception as exc:  # pragma: no cover - last-resort guard
            self.log_message.emit(f"ERROR: reduction run stopped: {exc}")
        finally:
            root_logger.removeHandler(handler)
            # Always tell the GUI the run is over, whatever happened above.
            self.all_done.emit()

    @property
    def was_cancelled(self) -> bool:
        """True when :meth:`cancel` was called during this run."""
        return self._cancelled

    # ── Private helpers ───────────────────────────────────────────────────────

    def _resolve_blank(
        self, technique: str, path: str, filename: str, params: dict,
    ) -> tuple[str | None, str | None]:
        """Return (blankPath, blankFilename); see ``matilda.reduce.resolve_blank``.

        Manual mode uses only the assigned blank; auto mode (default) falls
        back to the daemon's nearest-preceding rule over the loaded files.
        Only blanks of the sample's own technique are used.
        """
        bp, bf, auto = resolve_blank(
            technique, path, filename, assigned=self._blanks, candidates=self._all_files,
            mode=params.get("blank_mode", BLANK_MODE_AUTO))
        if auto:
            self.blank_auto.emit(technique, bf)
        return bp, bf

    def _process_one(
        self,
        path: str,
        filename: str,
        technique: str,
        blank: tuple[str | None, str | None],
        params: dict,
    ) -> dict:
        # NOTE: blank curve overlay via _get_blank_reduced_data is disabled.
        # Calling the converter on the blank file immediately after writing
        # to the sample HDF5 causes HDF5 file-locking contention on some
        # platforms, hanging the worker thread indefinitely.  Blank overlay
        # will be re-enabled once a direct h5py read approach is implemented.
        return reduce_file(path, filename, technique=technique, blank=blank, params=params,
                           client=CLIENT_GUI, recalculate=True)

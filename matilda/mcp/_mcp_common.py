"""Shared MCP plumbing for the Matilda / pyIrena / Bernardyn servers.

Meant to be byte-identical in every package that carries it (the
``raised_buttons.py`` pattern): nothing here names a package, an environment
variable or a tool. Each package imports *its own* copy, so the servers never
depend on each other and coexist in one Python environment. First written for
Matilda (plans/mcp_server.md §7); the intended source of truth is pyIrena,
with a sync/check script, once it adopts this file.

Pieces, each taken from the best existing version:

* :func:`import_fastmcp` — guarded import with the "mcp 2.x installed" hint
  (pyirena ``mcp/server.py``).
* :class:`ToolError`, :func:`make_error`, :func:`safe_tool` — structured error
  dicts ``{"error", "code", "suggestion"}`` (pyirena ``control/errors.py``
  keys; aievaluator's ``_safe_tool`` idea: an exception is a much worse
  experience for the model than a structured failure).
* :class:`PathPolicy` — data root / output root confinement with traversal
  checks and a FUSE fallback (pyirena ``api/_paths.py``, Bernardyn
  ``mcp/paths.py``).
* :func:`image_tool`, :func:`image_content` — returning PNGs as a
  ``[text with path, image]`` pair (pyirena ``mcp/server.py``).
"""

from __future__ import annotations

import functools
import logging
import os
from collections.abc import Callable, Mapping
from pathlib import Path
from typing import Any

__version__ = "0.1.0"

logger = logging.getLogger(__name__)


# ---------------------------------------------------------------------------
# Guarded SDK import
# ---------------------------------------------------------------------------

def import_fastmcp(install_hint: str) -> tuple[Any, Any]:
    """Return ``(FastMCP, Image)`` from the mcp 1.x SDK, or raise a helpful ImportError.

    Three failures land in the same ``ImportError`` and need three different
    fixes: mcp not installed, mcp 2.x installed (it removed
    ``mcp.server.fastmcp``), or a broken install.

    Args:
        install_hint: What to run to get the SDK, e.g.
            ``"pip install 'matilda[mcp]'"``.
    """
    try:
        from mcp.server.fastmcp import FastMCP, Image
        return FastMCP, Image
    except ImportError as exc:
        try:
            from importlib.metadata import version
            installed = version("mcp")
        except Exception:  # noqa: BLE001 - metadata unavailable means "not installed"
            installed = None
        if installed is None:
            hint = f"The 'mcp' package (1.x) is required. Install with: {install_hint}"
        elif installed.split(".", 1)[0].isdigit() and int(installed.split(".", 1)[0]) >= 2:
            hint = (f"mcp {installed} is installed, but this server needs the mcp 1.x SDK "
                    "(mcp 2.0 removed 'mcp.server.fastmcp'). Fix with: "
                    "pip install 'mcp>=1.0.0,<2.0'")
        else:
            hint = f"Could not import 'mcp.server.fastmcp' from mcp {installed}: {exc}"
        raise ImportError(hint) from exc


# ---------------------------------------------------------------------------
# Structured errors
# ---------------------------------------------------------------------------

class ToolError(Exception):
    """An expected failure the agent can act on: a code, a message, a next step."""

    def __init__(self, code: str, message: str, suggestion: str = ""):
        super().__init__(message)
        self.code = code
        self.message = message
        self.suggestion = suggestion


def make_error(code: str, message: str, suggestion: str = "") -> dict[str, str]:
    """The error shape shared by all servers."""
    return {"error": message, "code": code, "suggestion": suggestion}


def safe_tool(codes: Mapping[type, tuple[str, str]] | None = None) -> Callable:
    """Decorator turning exceptions of a tool body into error dicts.

    Args:
        codes: Extra exception types → ``(code, suggestion)``, checked in
            order; e.g. ``{TiledUnavailable: ("TILED_UNREACHABLE", "...")}``.

    :class:`ToolError` keeps its own code; :class:`PathSecurityError` becomes
    ``PATH_OUTSIDE_ROOT``, ``FileNotFoundError`` ``NOT_FOUND``,
    ``IsADirectoryError`` ``NOT_A_FILE``, ``NotADirectoryError``
    ``NOT_A_FOLDER``, ``PermissionError`` ``PERMISSION_DENIED``, ``ValueError``
    ``BAD_ARGUMENT``; anything else ``INTERNAL`` (with the traceback logged
    to stderr).
    """
    table: list[tuple[type, tuple[str, str]]] = list((codes or {}).items()) + [
        (PathSecurityError, ("PATH_OUTSIDE_ROOT", "Use a path inside the allowed data root.")),
        (FileNotFoundError, ("NOT_FOUND", "Check the path; list the folder first.")),
        (IsADirectoryError, ("NOT_A_FILE", "Give the path of a file, not of a folder.")),
        (NotADirectoryError, ("NOT_A_FOLDER", "Give the path of a folder, not of a file.")),
        (PermissionError, ("PERMISSION_DENIED",
                           "The server may not read or write this path; check its permissions.")),
        (ValueError, ("BAD_ARGUMENT", "Check the argument values against the tool description.")),
    ]

    def decorate(fn: Callable) -> Callable:
        @functools.wraps(fn)
        def wrapper(*args, **kwargs):
            try:
                return fn(*args, **kwargs)
            except ToolError as exc:
                return make_error(exc.code, exc.message, exc.suggestion)
            except Exception as exc:  # noqa: BLE001 - every failure becomes data
                for kind, (code, suggestion) in table:
                    if isinstance(exc, kind):
                        return make_error(code, str(exc), suggestion)
                logger.exception("tool %s failed", fn.__name__)
                return make_error("INTERNAL", f"{type(exc).__name__}: {exc}",
                                  "This is a bug in the server; the log has the traceback.")
        return wrapper

    return decorate


# ---------------------------------------------------------------------------
# Path confinement
# ---------------------------------------------------------------------------

class PathSecurityError(ValueError):
    """A path escapes the allowed root, or an output name is not a plain name."""


def resolve_path(path: str | os.PathLike) -> Path:
    """Absolute path, symlinks resolved when the file system allows it.

    Falls back to ``os.path.abspath`` where ``resolve()`` fails (the beamline
    FUSE drive): ``..`` is still collapsed, symlinks are not followed.
    """
    p = Path(path)
    try:
        return p.resolve()
    except OSError:
        return Path(os.path.abspath(p))


class PathPolicy:
    """Where a server may read and write, from ``<PREFIX>_DATA_ROOT`` / ``<PREFIX>_OUTPUT_ROOT``.

    Without a data root any existing absolute path is accepted (local use).
    With one, relative paths resolve against it and anything outside it is
    rejected, for reads and writes alike. The output root, when set, is
    where generated files go; it is always allowed in addition to the data
    root.
    """

    def __init__(self, prefix: str):
        self.prefix = prefix

    @property
    def data_root(self) -> Path | None:
        value = os.environ.get(f"{self.prefix}_DATA_ROOT")
        return resolve_path(Path(value).expanduser()) if value else None

    @property
    def output_root(self) -> Path | None:
        value = os.environ.get(f"{self.prefix}_OUTPUT_ROOT")
        return resolve_path(Path(value).expanduser()) if value else None

    def _roots(self) -> list[Path]:
        return [r for r in (self.data_root, self.output_root) if r is not None]

    def resolve(self, path: str | os.PathLike, must_exist: bool = True) -> Path:
        """Resolve ``path`` and enforce the roots.

        Raises:
            PathSecurityError: Outside every configured root.
            FileNotFoundError: ``must_exist`` and it does not exist.
        """
        root = self.data_root
        p = Path(path).expanduser()
        if not p.is_absolute() and root is not None:
            p = root / p
        p = resolve_path(p)
        roots = self._roots()
        if root is not None and not any(_inside(p, r) for r in roots):
            raise PathSecurityError(f"{p} is outside {self.prefix}_DATA_ROOT={root}")
        if must_exist and not p.exists():
            raise FileNotFoundError(f"No such path: {p}")
        return p

    def resolve_file(self, path: str | os.PathLike) -> Path:
        p = self.resolve(path)
        if not p.is_file():
            raise IsADirectoryError(f"Not a file: {p}")
        return p

    def resolve_folder(self, path: str | os.PathLike) -> Path:
        p = self.resolve(path)
        if not p.is_dir():
            raise NotADirectoryError(f"Not a folder: {p}")
        return p

    @staticmethod
    def safe_name(name: str) -> str:
        """A plain file or folder name: no separators, no ``.``/``..``."""
        if not name or name in {".", ".."} or Path(name).name != name or "/" in name \
                or "\\" in name:
            raise PathSecurityError(f"{name!r} must be a plain name, not a path")
        return name


def _inside(candidate: Path, root: Path) -> bool:
    try:
        candidate.relative_to(root)
        return True
    except ValueError:
        return False


# ---------------------------------------------------------------------------
# Images
# ---------------------------------------------------------------------------

def image_tool(mcp: Any, **kwargs: Any) -> Callable:
    """``@mcp.tool()`` for tools returning image content.

    FastMCP >= 1.10 derives a structured-output schema from the return
    annotation and then fails on ``Image`` *after* the PNG was written;
    image tools opt out of structured output. Older SDKs lack the argument.
    """
    try:
        return mcp.tool(structured_output=False, **kwargs)
    except TypeError:  # pragma: no cover - mcp < 1.10
        return mcp.tool(**kwargs)


def image_content(image_cls: Any, label: str, png_bytes: bytes,
                  path: str | None = None) -> list[Any]:
    """The portable ``[text, image]`` pair: hosts that drop images still get the path."""
    text = f"{label}\nPNG saved to: {path}" if path else label
    return [text, image_cls(data=png_bytes, format="png")]

"""matilda.gui._qt.prepare_platform_env: Linux start-up environment fixes.

Runs on any OS: sys.platform is patched; the environment and the Qt plugin
directory are fakes.  Skipped where Qt is not installed.
"""

import sys

import pytest

# The shim raises a plain ImportError (with advice), not ModuleNotFoundError,
# which pytest >= 9 importorskip no longer treats as "skip".
try:
    import matilda.gui._qt  # noqa: F401
except ImportError:
    pytest.skip("Qt binding not available", allow_module_level=True)

from matilda.gui._qt import prepare_platform_env  # noqa: E402


@pytest.fixture
def linux(monkeypatch):
    monkeypatch.setattr(sys, "platform", "linux")


def plugins(tmp_path, wayland: bool) -> str:
    platforms = tmp_path / "platforms"
    platforms.mkdir()
    (platforms / "libqxcb.so").touch()
    if wayland:
        (platforms / "libqwayland-generic.so").touch()
    return str(tmp_path)


def test_wayland_session_without_plugin_uses_xcb(linux, tmp_path):
    env = {"XDG_SESSION_TYPE": "wayland", "SESSION_MANAGER": "local/host:@/tmp/.ICE-unix/1"}
    prepare_platform_env(env, plugins(tmp_path, wayland=False))
    assert env == {"XDG_SESSION_TYPE": "wayland", "QT_QPA_PLATFORM": "xcb"}


def test_wayland_plugin_present_left_alone(linux, tmp_path):
    env = {"WAYLAND_DISPLAY": "wayland-0"}
    prepare_platform_env(env, plugins(tmp_path, wayland=True))
    assert "QT_QPA_PLATFORM" not in env


def test_explicit_platform_and_x11_respected(linux, tmp_path):
    env = {"XDG_SESSION_TYPE": "wayland", "QT_QPA_PLATFORM": "offscreen"}
    prepare_platform_env(env, plugins(tmp_path, wayland=False))
    assert env["QT_QPA_PLATFORM"] == "offscreen"
    env = {"XDG_SESSION_TYPE": "x11", "DISPLAY": ":0"}
    prepare_platform_env(env, str(tmp_path))
    assert env == {"XDG_SESSION_TYPE": "x11", "DISPLAY": ":0"}


def test_noop_off_linux(monkeypatch, tmp_path):
    monkeypatch.setattr(sys, "platform", "darwin")
    env = {"XDG_SESSION_TYPE": "wayland", "SESSION_MANAGER": "x"}
    prepare_platform_env(env, str(tmp_path))
    assert env == {"XDG_SESSION_TYPE": "wayland", "SESSION_MANAGER": "x"}

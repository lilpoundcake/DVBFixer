"""Opt-in, per-user Desktop launchers bound to one installation prefix."""

from __future__ import annotations

import hashlib
import os
import plistlib
import shlex
import sys
import tempfile
from pathlib import Path

from dvbfixer.gui_launcher import GuiLaunchError, installed_gui

BRANDING = Path(__file__).parent / "data/branding"


class ShortcutConflict(GuiLaunchError):
    def __init__(self, path: Path):
        self.path = path
        super().__init__(f"Shortcut already exists and was not overwritten: {path}")


def _exclusive_file(path: Path, content: bytes, mode: int = 0o644) -> None:
    """Idempotent exact reuse only; never replace a user's existing launcher."""
    if path.is_symlink():
        raise GuiLaunchError(f"Refusing shortcut symlink: {path}")
    try:
        with path.open("xb") as stream:
            os.fchmod(stream.fileno(), mode)
            stream.write(content)
            stream.flush()
            os.fsync(stream.fileno())
    except FileExistsError:
        if not path.is_file() or path.read_bytes() != content:
            raise GuiLaunchError(f"Shortcut target already exists with different content: {path}; it was not overwritten") from None


def _desktop_quote(value: str) -> str:
    # Desktop Entry Exec grammar is not shell grammar. Percent is a field code.
    value = value.replace("%", "%%")
    quoted = "".join("\\" + char if char in '\\"`$' else char for char in value)
    # General Desktop Entry string unescaping precedes Exec argument parsing.
    return '"' + quoted.replace("\\", "\\\\") + '"'


def _launcher_asset(path: Path, content: bytes, mode: int = 0o644) -> Path:
    # Older menu entries may still reference the original script or icon.
    if not path.is_symlink() and path.is_file() and path.read_bytes() != content:
        digest = hashlib.sha256(content).hexdigest()[:12]
        path = path.with_name(f"{path.stem}-{digest}{path.suffix}")
    _exclusive_file(path, content, mode)
    return path


def install_desktop_shortcut(prefix: Path, *, home: Path | None = None, platform: str | None = None,
                             copy_number: int = 1) -> Path:
    prefix = prefix.resolve()
    installed_gui(prefix)
    python = prefix / "bin/python"
    if not os.access(python, os.X_OK):
        raise GuiLaunchError(f"Desktop Python is unavailable: {python}")
    if any(char in str(prefix) for char in ("\n", "\r", "\0")):
        raise GuiLaunchError("Shortcut paths must not contain newlines or NUL")
    selected = platform or sys.platform
    if selected not in {"darwin", "linux"}:
        raise GuiLaunchError("Application shortcuts currently support macOS and Linux")
    home = home or Path.home()
    key = hashlib.sha256(str(prefix).encode()).hexdigest()[:12]
    name = f"DVBFixer ({prefix.name})"
    if copy_number > 1:
        key = f"{key}-{copy_number}"
        name = f"{name} ({copy_number})"
    script = (
        "#!/bin/sh\n# DVBFIXER_DESKTOP_LAUNCHER_V1\n"
        f"exec {shlex.quote(str(python))} -m dvbfixer.cli gui \"$@\"\n"
    ).encode()
    if selected == "darwin":
        # Finder activates the existing bundle process on a second click.
        # Keep the long-running CLI supervisor outside that process so each
        # click reaches the launcher's existing-server/browser path.
        script = (
            "#!/bin/sh\n# DVBFIXER_DESKTOP_LAUNCHER_V2\n"
            f"/usr/bin/nohup {shlex.quote(str(python))} -m dvbfixer.cli gui \"$@\" "
            "</dev/null >/dev/null 2>&1 &\n"
        ).encode()
        app = home / "Applications" / f"{name}-{key}.app"
        if app.is_symlink():
            raise GuiLaunchError(f"Refusing shortcut symlink: {app}")
        executable = app / "Contents/MacOS/DVBFixer"
        icon = app / "Contents/Resources/DVBFixer.icns"
        icon_bytes = (BRANDING / icon.name).read_bytes()
        info = plistlib.dumps({
            "CFBundleIconFile": icon.name,
            "CFBundleExecutable": "DVBFixer", "CFBundleIdentifier": f"org.dvbfixer.desktop.{key}",
            "CFBundleName": name, "CFBundleDisplayName": name, "CFBundlePackageType": "APPL",
            "CFBundleVersion": "1", "LSUIElement": True,
        }, sort_keys=True)
        if app.exists():
            # Do not write through user-added symlinks or adopt an unrelated app.
            if (not app.is_dir() or any((app / path).is_symlink() for path in ("Contents", "Contents/MacOS", "Contents/Resources", "Contents/Info.plist"))
                    or icon.is_symlink() or not icon.is_file() or icon.read_bytes() != icon_bytes
                    or executable.is_symlink() or not executable.is_file()
                    or not (app / "Contents/Info.plist").is_file()
                    or executable.read_bytes() != script or (app / "Contents/Info.plist").read_bytes() != info):
                raise ShortcutConflict(app)
            return app
        app.parent.mkdir(parents=True, exist_ok=True)
        app.mkdir()  # Exclusive reservation; never rename over an existing directory.
        executable.parent.mkdir(parents=True)
        icon.parent.mkdir()
        _exclusive_file(icon, icon_bytes)
        _exclusive_file(executable, script, 0o755)
        _exclusive_file(app / "Contents/Info.plist", info)
        return app
    script_path = prefix / "share/dvbfixer/desktop-launcher"
    script_path = _launcher_asset(script_path, script, 0o755)
    icon_path = script_path.with_name("DVBFixer_ice_30_blue.svg")
    icon_path = _launcher_asset(icon_path, (BRANDING / icon_path.name).read_bytes())
    data_home = Path(os.environ.get("XDG_DATA_HOME", str(home / ".local/share"))).expanduser()
    if not data_home.is_absolute():
        raise GuiLaunchError("XDG_DATA_HOME must be absolute")
    target = data_home / "applications" / f"dvbfixer-{key}.desktop"
    target.parent.mkdir(parents=True, exist_ok=True)
    desktop_name = name.replace("\\", "\\\\")
    desktop_icon = str(icon_path).replace("\\", "\\\\")
    entry = (
        "[Desktop Entry]\nType=Application\nVersion=1.0\n"
        f"Name={desktop_name}\nComment=Launch the local DVBFixer Desktop GUI\n"
        f"Icon={desktop_icon}\n"
        f"Exec={_desktop_quote(str(script_path))}\nTerminal=false\nCategories=Science;Education;\n"
        "Actions=Stop;\n\n[Desktop Action Stop]\nName=Stop DVBFixer\n"
        f"Exec={_desktop_quote(str(script_path))} --stop\n"
    )
    if target.exists() and not target.is_symlink() and (not target.is_file() or target.read_bytes() != entry.encode()):
        raise ShortcutConflict(target)
    _exclusive_file(target, entry.encode(), 0o755)
    return target


def install_or_keep_shortcut(prefix: Path, *, interactive: bool) -> Path | None:
    """Resolve visible launcher collisions without failing an otherwise ready install."""
    try:
        return install_desktop_shortcut(prefix)
    except ShortcutConflict as conflict:
        path = conflict.path
    print(f"Warning: a different Desktop shortcut already exists at {path}.", flush=True)
    choice = "keep"
    if interactive:
        from dvbfixer.install_ui import choose

        try:
            choice = choose("What should happen to the Desktop shortcut?", [
                ("keep", "Keep the existing shortcut and skip creating a new one"),
                ("both", "Keep both (use a numbered name for the new shortcut)"),
                ("replace", "Replace the existing shortcut (save a backup)"),
            ], default="keep")
        except EOFError:
            pass  # Cancelling the optional shortcut does not cancel the installation.
    if choice == "keep":
        print("Existing shortcut left unchanged.", flush=True)
        return None
    if choice == "both":
        number = 2
        while True:
            try:
                return install_desktop_shortcut(prefix, copy_number=number)
            except ShortcutConflict:
                number += 1
    # Move the old entry as a whole; never follow links or delete user files.
    backup_dir = Path(tempfile.mkdtemp(prefix=".dvbfixer-launcher-backup-", dir=path.parent))
    backup = backup_dir / path.name
    path.rename(backup)
    print(f"Previous shortcut saved at {backup}", flush=True)
    return install_desktop_shortcut(prefix)

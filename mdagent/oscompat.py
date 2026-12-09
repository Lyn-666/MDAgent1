"""The few things that differ between Linux/macOS and native Windows (step 4 of the multi-platform plan).

Everything else in Auto-MD is plain Python and runs the same everywhere. Each function here has a POSIX branch
(the behaviour Auto-MD always had) and a Windows branch:

- pid_alive: os.kill(pid, 0) only checks on POSIX; on Windows os.kill with any other signal than the console
  events ends the process, so Windows asks the process handle for its exit code instead.
- process_command_lines: pgrep on POSIX; PowerShell (Get-CimInstance Win32_Process) on Windows.
- detached: a run started from the chat must outlive the chat server. POSIX: its own session (process group).
  Windows: its own process group and a hidden console, so closing the chat's console window does not end it.
- stop_tree: the run and its worker processes (several GPUs). POSIX: SIGTERM to the process group. Windows:
  taskkill /T /F (a process in another console cannot get a Ctrl+Break).
- link_dir: runs/<name> pointing to a chosen save folder. A symbolic link needs administrator rights or Developer
  Mode on Windows, so Windows falls back to a directory junction, which needs neither.
- program: how to start Claude Code or Codex. npm installs them on Windows as .cmd files, and cmd.exe cuts long
  arguments at line breaks and misreads quotes; the program behind the .cmd file is started directly instead.
- flush_c_stdio: flush the C library's output buffers (used while C output is sent to the null device).
- file_lock: one process at a time changes a chat file (the web server and a terminal chat can run together).
  POSIX: flock. Windows: msvcrt.locking on the first byte.
"""

from __future__ import annotations

import json
import os
import re
import shutil
import signal
import subprocess
import time
from contextlib import contextmanager
from pathlib import Path

WINDOWS = os.name == "nt"


def pid_alive(pid: int) -> bool:
    if WINDOWS:
        import ctypes

        kernel32 = ctypes.WinDLL("kernel32", use_last_error=True)
        handle = kernel32.OpenProcess(0x1000, False, pid)          # PROCESS_QUERY_LIMITED_INFORMATION
        if not handle:
            return ctypes.get_last_error() == 5                    # ERROR_ACCESS_DENIED: it exists
        try:
            code = ctypes.c_ulong()
            if not kernel32.GetExitCodeProcess(handle, ctypes.byref(code)):
                return False
            return code.value == 259                               # STILL_ACTIVE
        finally:
            kernel32.CloseHandle(handle)
    try:
        os.kill(pid, 0)
    except PermissionError:
        return True                                                # exists, but belongs to another user
    except OSError:
        return False
    return True


def process_command_lines(word: str = "mdagent") -> list[str]:
    """Command lines of the running processes that contain `word`; [] when they cannot be listed."""
    if WINDOWS:
        script = ("Get-CimInstance Win32_Process | Where-Object { $_.CommandLine -like '*%s*' } | "
                  "ForEach-Object { $_.CommandLine }" % word.replace("'", ""))
        cmd = ["powershell", "-NoProfile", "-NonInteractive", "-Command", script]
    else:
        cmd = ["pgrep", "-af", word]
    try:
        out = subprocess.run(cmd, capture_output=True, text=True, timeout=20).stdout
    except (OSError, subprocess.SubprocessError):
        return []
    return [line for line in out.splitlines() if line.strip()]


def detached() -> dict:
    """Keyword arguments for subprocess.Popen that let a run outlive the process that started it."""
    if WINDOWS:
        return {"creationflags": subprocess.CREATE_NEW_PROCESS_GROUP | subprocess.CREATE_NO_WINDOW}
    return {"start_new_session": True}


def stop_tree(pid: int) -> None:
    """Stop a run started with detached(), with the worker processes it started."""
    if WINDOWS:
        subprocess.run(["taskkill", "/PID", str(pid), "/T", "/F"], capture_output=True, timeout=60)
    else:
        os.killpg(pid, signal.SIGTERM)


def link_dir(link: Path, target: Path) -> None:
    """Make `link` point to the folder `target`. Raises OSError when neither a link nor a junction works."""
    try:
        link.symlink_to(target, target_is_directory=True)
    except OSError:
        if not WINDOWS:
            raise
        import _winapi

        _winapi.CreateJunction(str(Path(target).resolve()), str(link))


NPM_PACKAGES = {"claude": "@anthropic-ai/claude-code", "codex": "@openai/codex"}


def program(name: str) -> list[str] | None:
    """The command that starts Claude Code or Codex, or None if it is not installed.

    On Windows, an npm .cmd file is replaced by the program it starts: the package's "bin" entry (claude.exe;
    for Codex, node with bin/codex.js). Programs installed in other ways (for example claude.exe from the
    native installer) are used as they are."""
    path = shutil.which(name)
    if path is None:
        return None
    if not (WINDOWS and path.lower().endswith((".cmd", ".bat", ".ps1"))):
        return [path]
    folder = Path(path).parent
    package = folder / "node_modules" / Path(NPM_PACKAGES.get(name, name))
    target = None
    try:
        bins = json.loads((package / "package.json").read_text(encoding="utf-8")).get("bin")
        rel = bins.get(name) if isinstance(bins, dict) else bins
        if rel:
            target = package / rel
    except (OSError, ValueError, AttributeError):
        pass
    if target is None or not target.exists():
        # Not a standard npm layout: read the path out of the .cmd file ("%dp0%\...\x.js" or ...\x.exe).
        text = Path(path).read_text(errors="replace")
        found = re.findall(r'"%~?dp0%?\\([^"]+?\.(?:js|cjs|mjs|exe))"', text, flags=re.I)
        target = folder / found[-1].replace("\\", "/") if found else None
    if target is None or not target.exists():
        return [path]                                  # last resort: through cmd.exe
    if target.suffix.lower() == ".exe":
        return [str(target)]
    node = shutil.which("node") or str(folder / "node.exe")
    return [node, str(target)]


def flush_c_stdio() -> None:
    import ctypes

    try:
        libc = ctypes.CDLL("ucrtbase") if WINDOWS else ctypes.CDLL(None)
        libc.fflush(None)
    except (OSError, AttributeError, TypeError):
        pass



@contextmanager
def file_lock(path: Path):
    """Hold an exclusive lock on `path` (created if missing) while the block runs; other processes wait."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "a+b") as f:
        if WINDOWS:
            import msvcrt

            f.seek(0)
            while True:
                try:
                    msvcrt.locking(f.fileno(), msvcrt.LK_NBLCK, 1)
                    break
                except OSError:
                    time.sleep(0.05)
            try:
                yield
            finally:
                f.seek(0)
                msvcrt.locking(f.fileno(), msvcrt.LK_UNLCK, 1)
        else:
            import fcntl

            fcntl.flock(f, fcntl.LOCK_EX)
            try:
                yield
            finally:
                fcntl.flock(f, fcntl.LOCK_UN)

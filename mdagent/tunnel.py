"""Open the chat web page from anywhere (a phone on mobile data, another city) through a Cloudflare quick tunnel.

    mdagent start --tunnel        # or choose "from anywhere" in the start menu

`cloudflared tunnel --url http://127.0.0.1:<port>` asks Cloudflare for a free, temporary address
https://<random words>.trycloudflare.com and forwards it to the local server. No Cloudflare account is needed and
no port is opened on this computer: cloudflared connects out to Cloudflare. The connection from the phone to
Cloudflare is HTTPS. The address changes at every start.

The address alone is not enough: the server asks for the access code (chat.access_code), as for other devices in
the local network. Requests through the tunnel reach the server from 127.0.0.1, so the server recognizes them by
the headers Cloudflare adds (chat.through_proxy), never by the address alone.

cloudflared is found on PATH, or in ~/.mdagent/bin/. If it is missing, it is downloaded once from the official
GitHub releases of Cloudflare (github.com/cloudflare/cloudflared).
"""

from __future__ import annotations

import os
import platform
import re
import shutil
import subprocess
import tarfile
import tempfile
import threading
import urllib.request
from pathlib import Path

RELEASES = "https://github.com/cloudflare/cloudflared/releases/latest/download/"
ADDRESS = re.compile(r"https://(?!api\.)[a-z0-9-]+\.trycloudflare\.com")   # not the API in error lines
WINDOWS = os.name == "nt"


def bin_dir() -> Path:
    return Path.home() / ".mdagent" / "bin"


def find() -> str | None:
    """The cloudflared program, or None."""
    found = shutil.which("cloudflared")
    if found:
        return found
    own = bin_dir() / ("cloudflared.exe" if WINDOWS else "cloudflared")
    return str(own) if own.is_file() else None


def asset(system: str | None = None, machine: str | None = None) -> str:
    """The name of the release file for this computer."""
    system = (system or platform.system()).lower()
    machine = (machine or platform.machine()).lower()
    arch = {"x86_64": "amd64", "amd64": "amd64", "aarch64": "arm64", "arm64": "arm64",
            "armv7l": "arm", "armv6l": "arm", "i386": "386", "i686": "386", "x86": "386"}.get(machine)
    if arch is None:
        raise RuntimeError(f"no cloudflared download for the processor {machine}")
    if system == "linux":
        return f"cloudflared-linux-{arch}"
    if system == "darwin" and arch in ("amd64", "arm64"):
        return f"cloudflared-darwin-{arch}.tgz"
    if system == "windows" and arch in ("amd64", "386"):
        return f"cloudflared-windows-{arch}.exe"
    raise RuntimeError(f"no cloudflared download for {system} on {machine}")


def install(say=print) -> str:
    """Download cloudflared into ~/.mdagent/bin/ and return its path."""
    name = asset()
    target = bin_dir() / ("cloudflared.exe" if WINDOWS else "cloudflared")
    target.parent.mkdir(parents=True, exist_ok=True)
    say(f"Downloading cloudflared (Cloudflare's tunnel program, about 40 MB) from {RELEASES}{name} ...")
    with tempfile.TemporaryDirectory() as tmp:
        part = Path(tmp) / name
        with urllib.request.urlopen(RELEASES + name, timeout=120) as r, open(part, "wb") as f:
            shutil.copyfileobj(r, f)
        if name.endswith(".tgz"):
            with tarfile.open(part) as tar:
                member = next(m for m in tar.getmembers() if Path(m.name).name == "cloudflared" and m.isfile())
                member.name = "cloudflared"
                tar.extract(member, tmp)
            part = Path(tmp) / "cloudflared"
        shutil.move(str(part), target)
    if not WINDOWS:
        target.chmod(0o755)
    say(f"cloudflared is in {target}")
    return str(target)


class Tunnel:
    """A running quick tunnel to http://127.0.0.1:<port>. `url` is its public address."""

    def __init__(self, port: int, program: str | None = None, timeout_s: float = 60.0, say=print):
        program = program or find() or install(say)
        self.proc = subprocess.Popen([program, "tunnel", "--no-autoupdate", "--url", f"http://127.0.0.1:{port}"],
                                     stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                     encoding="utf-8", errors="replace")
        self.url: str | None = None
        self.lines: list[str] = []
        found = threading.Event()

        def read():   # Keep reading, or cloudflared blocks when the pipe is full.
            for line in self.proc.stdout:
                self.lines = (self.lines + [line.rstrip()])[-30:]
                m = ADDRESS.search(line)
                if m and self.url is None:
                    self.url = m.group(0)
                    found.set()
            found.set()   # cloudflared ended

        threading.Thread(target=read, daemon=True).start()
        found.wait(timeout_s)
        if self.url is None:
            self.stop()
            raise RuntimeError("cloudflared gave no address. Its last lines:\n  " + "\n  ".join(self.lines[-10:]))

    def alive(self) -> bool:
        return self.proc.poll() is None

    def stop(self) -> None:
        if self.proc.poll() is None:
            self.proc.terminate()
            try:
                self.proc.wait(10)
            except subprocess.TimeoutExpired:
                self.proc.kill()

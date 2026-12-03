import os
import sys
import time

import pytest

from mdagent import tunnel

pytestmark = pytest.mark.skipif(os.name == "nt", reason="the fake cloudflared is a POSIX script")


def _fake(tmp_path, body):
    prog = tmp_path / "cloudflared"
    prog.write_text(f"#!{sys.executable}\nimport sys, time\n{body}\n")
    prog.chmod(0o755)
    return str(prog)


def test_the_address_is_read_from_cloudflared(tmp_path):
    prog = _fake(tmp_path, "assert sys.argv[1:] == ['tunnel', '--no-autoupdate', '--url', 'http://127.0.0.1:8765']\n"
                           "print('ERR retry: Post \"https://api.trycloudflare.com/tunnel\": timeout', flush=True)\n"
                           "print('INF |  https://quiet-river-blue-sky.trycloudflare.com  |', flush=True)\n"
                           "time.sleep(60)")
    t = tunnel.Tunnel(8765, program=prog, timeout_s=20)
    try:
        assert t.url == "https://quiet-river-blue-sky.trycloudflare.com" and t.alive()
    finally:
        t.stop()
    assert not t.alive()


def test_a_tunnel_without_address_explains_why(tmp_path):
    prog = _fake(tmp_path, "print('ERR failed to request quick Tunnel: no network', flush=True)")
    start = time.time()
    with pytest.raises(RuntimeError, match="no network"):
        tunnel.Tunnel(8765, program=prog, timeout_s=20)
    assert time.time() - start < 15     # it does not wait for the timeout when cloudflared ends


def test_download_names():
    assert tunnel.asset("Linux", "x86_64") == "cloudflared-linux-amd64"
    assert tunnel.asset("Linux", "aarch64") == "cloudflared-linux-arm64"
    assert tunnel.asset("Darwin", "arm64") == "cloudflared-darwin-arm64.tgz"
    assert tunnel.asset("Windows", "AMD64") == "cloudflared-windows-amd64.exe"
    with pytest.raises(RuntimeError):
        tunnel.asset("Linux", "sparc64")


def test_cloudflared_is_found_in_the_mdagent_folder(tmp_path, monkeypatch):
    monkeypatch.setattr(tunnel.shutil, "which", lambda name: None)
    monkeypatch.setattr(tunnel.Path, "home", lambda: tmp_path)
    assert tunnel.find() is None
    (tmp_path / ".mdagent" / "bin").mkdir(parents=True)
    (tmp_path / ".mdagent" / "bin" / "cloudflared").write_text("x")
    assert tunnel.find() == str(tmp_path / ".mdagent" / "bin" / "cloudflared")

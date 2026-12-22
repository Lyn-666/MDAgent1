"""The Linux/macOS and Windows differences in oscompat.py. The Windows branches that need Windows itself run in the
Windows job of the GitHub tests; here they are checked with a simulated npm layout."""

import json
import subprocess
import sys
import time

import pytest

from mdagent import oscompat


def test_a_running_process_is_alive_and_a_finished_one_is_not():
    proc = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(30)"], **oscompat.detached())
    try:
        assert oscompat.pid_alive(proc.pid)
    finally:
        oscompat.stop_tree(proc.pid)
    proc.wait(timeout=30)
    assert not oscompat.pid_alive(proc.pid)


def test_stop_tree_also_stops_the_workers(tmp_path):
    """A run with workers (several GPUs): stopping the run stops its children too."""
    child_pid = tmp_path / "child.pid"
    code = ("import subprocess, sys, time, pathlib\n"
            "c = subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(60)'])\n"
            f"pathlib.Path({str(child_pid)!r}).write_text(str(c.pid))\n"
            "time.sleep(60)\n")
    proc = subprocess.Popen([sys.executable, "-c", code], **oscompat.detached())
    for _ in range(200):
        if child_pid.exists() and child_pid.read_text():
            break
        time.sleep(0.05)
    child = int(child_pid.read_text())
    assert oscompat.pid_alive(child)
    oscompat.stop_tree(proc.pid)
    proc.wait(timeout=30)
    for _ in range(100):
        if not oscompat.pid_alive(child):
            break
        time.sleep(0.1)
    assert not oscompat.pid_alive(child)


def test_command_lines_of_running_processes():
    marker = "mdagent-oscompat-test"
    proc = subprocess.Popen([sys.executable, "-c", "import time, sys; time.sleep(30)", marker])
    try:
        for _ in range(50):
            lines = oscompat.process_command_lines(marker)
            if lines:
                break
            time.sleep(0.2)
        assert any(marker in line for line in lines)
    finally:
        proc.kill()
        proc.wait()


def test_no_process_lister_means_no_lines(monkeypatch):
    def missing(*a, **k):
        raise FileNotFoundError("pgrep")
    monkeypatch.setattr(oscompat.subprocess, "run", missing)
    assert oscompat.process_command_lines() == []


def test_link_dir_points_to_the_folder(tmp_path):
    target = tmp_path / "elsewhere" / "run1"
    target.mkdir(parents=True)
    (target / "run.json").write_text("{}")
    link = tmp_path / "runs" / "run1"
    link.parent.mkdir()
    oscompat.link_dir(link, target)
    assert (link / "run.json").read_text() == "{}" and link.resolve() == target.resolve()


def _npm_layout(tmp_path, name, package, bin_rel, shim_text):
    pkg = tmp_path / "node_modules" / package
    (pkg / bin_rel).parent.mkdir(parents=True)
    (pkg / bin_rel).write_text("")
    (pkg / "package.json").write_text(json.dumps({"name": package, "bin": {name: bin_rel}}))
    shim = tmp_path / f"{name}.cmd"
    shim.write_text(shim_text)
    (tmp_path / "node.exe").write_text("")
    return shim, pkg


def test_windows_npm_programs_are_started_without_cmd_exe(tmp_path, monkeypatch):
    claude, claude_pkg = _npm_layout(tmp_path, "claude", "@anthropic-ai/claude-code", "bin/claude.exe", "@echo off")
    codex, codex_pkg = _npm_layout(tmp_path, "codex", "@openai/codex", "bin/codex.js", "@echo off")
    monkeypatch.setattr(oscompat, "WINDOWS", True)
    shims = {"claude": str(claude), "codex": str(codex), "node": None}
    monkeypatch.setattr(oscompat.shutil, "which", lambda name: shims.get(name))
    assert oscompat.program("claude") == [str(claude_pkg / "bin/claude.exe")]
    assert oscompat.program("codex") == [str(tmp_path / "node.exe"), str(codex_pkg / "bin/codex.js")]
    shims["claude"] = None
    assert oscompat.program("claude") is None


def test_windows_shim_without_package_json_is_read(tmp_path, monkeypatch):
    target = tmp_path / "lib" / "tool.js"
    target.parent.mkdir()
    target.write_text("")
    shim = tmp_path / "tool.cmd"
    shim.write_text('@ECHO off\r\n"%_prog%"  "%dp0%\\lib\\tool.js" %*\r\n')
    monkeypatch.setattr(oscompat, "WINDOWS", True)
    monkeypatch.setattr(oscompat.shutil, "which", lambda name: str(shim) if name == "tool" else "C:/node.exe")
    assert oscompat.program("tool") == ["C:/node.exe", str(tmp_path / "lib" / "tool.js")]


def test_programs_on_linux_and_macos_are_used_as_they_are(monkeypatch):
    monkeypatch.setattr(oscompat, "WINDOWS", False)
    monkeypatch.setattr(oscompat.shutil, "which", lambda name: "/usr/local/bin/" + name)
    assert oscompat.program("claude") == ["/usr/local/bin/claude"]


def test_flush_c_stdio_never_fails():
    oscompat.flush_c_stdio()


@pytest.mark.skipif(oscompat.WINDOWS, reason="POSIX only")
def test_posix_runs_get_their_own_session():
    assert oscompat.detached() == {"start_new_session": True}


# ---------------------------------------------------------------- text encoding of a run started from the command line

def _ascii_system_env():
    """An environment where Python takes ASCII from the system: the "C" locale, with UTF-8 mode switched off."""
    import os

    env = {k: v for k, v in os.environ.items() if k not in ("PYTHONIOENCODING", "LANG", "LC_CTYPE")}
    return dict(env, LC_ALL="C", PYTHONUTF8="0")


@pytest.mark.skipif(oscompat.WINDOWS, reason="POSIX locales")
def test_the_command_line_starts_again_in_utf8_mode_when_the_system_says_ascii():
    # The help text holds "µ". With an ASCII system encoding the old command line stopped with UnicodeEncodeError.
    done = subprocess.run([sys.executable, "-m", "mdagent", "run", "--help"], capture_output=True,
                          env=_ascii_system_env(), timeout=120)
    assert done.returncode == 0, done.stderr.decode("utf-8", "replace")[-400:]
    assert "µ" in done.stdout.decode("utf-8")


def test_the_restart_is_asked_for_once_and_keeps_the_arguments(monkeypatch):
    import os

    import types

    from mdagent import cli

    # The tests themselves run in UTF-8 mode (tests/conftest.py), so play a process that does not.
    monkeypatch.setattr(sys, "flags", types.SimpleNamespace(utf8_mode=0))
    seen = {}

    def fake_execv(program, argv):
        seen["argv"] = argv
        raise SystemExit(0)

    monkeypatch.setattr(os, "execv", fake_execv)
    monkeypatch.setattr(subprocess, "call", lambda argv, **kw: seen.setdefault("argv", argv) and 0)
    monkeypatch.setattr(sys, "argv", ["mdagent", "resume", "--run", "runs/x"])
    monkeypatch.setenv("PYTHONUTF8", "0")
    try:
        cli.main()
    except SystemExit:
        pass
    assert seen["argv"] == [sys.executable, "-X", "utf8", "-m", "mdagent", "resume", "--run", "runs/x"]
    assert os.environ["PYTHONUTF8"] == "1"   # worker processes inherit UTF-8 mode


def test_utf8_mode_keeps_the_decision_log_writable_after_the_locale_is_reset(tmp_path):
    # A GPU library can reset the locale to "C" in the middle of a run. In UTF-8 mode the decision log, whose
    # lines hold "×", is still written; without it the write failed and the run stopped (2026-12-22).
    script = (
        "import locale, sys, types\n"
        "from pathlib import Path\n"
        "locale.setlocale(locale.LC_ALL, 'C')\n"
        "from mdagent.policy import Action, record\n"
        "state = types.SimpleNamespace(notes={}, save=lambda run_dir: None)\n"
        "record(Path(sys.argv[1]), state, Action('plain_md', 'extend', True, 'Next: 2 \\u00d7 0.3 ns.'))\n"
    )
    done = subprocess.run([sys.executable, "-X", "utf8", "-c", script, str(tmp_path)], capture_output=True,
                          timeout=120)
    assert done.returncode == 0, done.stderr.decode("utf-8", "replace")[-400:]
    assert "2 × 0.3 ns" in (tmp_path / "decisions.log").read_text(encoding="utf-8")

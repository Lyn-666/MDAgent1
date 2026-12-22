"""Installing and logging in Claude Code or Codex from mdagent start (tester request, 2026-12-11)."""

import os
import stat
import subprocess
from pathlib import Path

import pytest

pytest.importorskip("pydantic")

from mdagent import backends  # noqa: E402

# The fake npm, node and conda are shell scripts in a bin folder, as on Linux and macOS.
posix_only = pytest.mark.skipif(os.name == "nt", reason="uses shell-script stand-ins for npm, node and conda")


def _done(code=0, out="", err=""):
    return subprocess.CompletedProcess([], code, out, err)


def _env(tmp_path, monkeypatch, node="v22.3.0", conda=False):
    """A fake environment folder with node and npm in its bin folder, and a runner that plays npm and conda."""
    prefix = tmp_path / "env"
    bin_dir = prefix / "bin"
    bin_dir.mkdir(parents=True)
    (prefix / "conda-meta").mkdir()
    for name in (["node", "npm"] if node else []):
        f = bin_dir / name
        f.write_text("#!/bin/sh\n")
        f.chmod(f.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setattr(backends, "install_prefix", lambda: prefix)
    monkeypatch.setenv("PATH", str(tmp_path / "empty"))
    monkeypatch.delenv("CONDA_EXE", raising=False)
    if conda:
        c = tmp_path / "conda"
        c.write_text("#!/bin/sh\n")
        c.chmod(c.stat().st_mode | stat.S_IXUSR)
        monkeypatch.setenv("CONDA_EXE", str(c))
    calls = []

    def runner(cmd, **kw):
        calls.append(cmd)
        if cmd[1:] == ["--version"]:
            return _done(out=(node or "") + "\n")
        if "install" in cmd and Path(cmd[0]).name == "npm":
            exe = cmd[-1].split("/")[-1].replace("claude-code", "claude")   # @anthropic-ai/claude-code -> claude
            f = bin_dir / ("codex" if exe == "codex" else "claude")
            f.write_text("#!/bin/sh\n")
            f.chmod(f.stat().st_mode | stat.S_IXUSR)
            return _done()
        if Path(cmd[0]).name == "conda":
            for name in ("node", "npm"):
                f = bin_dir / name
                f.write_text("#!/bin/sh\n")
                f.chmod(f.stat().st_mode | stat.S_IXUSR)
            return _done()
        return _done(1, "", "unexpected command")

    return prefix, calls, runner


@posix_only
def test_install_puts_the_program_in_the_environment_and_on_the_path(tmp_path, monkeypatch):
    prefix, calls, runner = _env(tmp_path, monkeypatch)
    assert backends.install_program("claude", say=lambda s: None, runner=runner) is None
    npm = [c for c in calls if "install" in c][0]
    assert npm == [str(prefix / "bin" / "npm"), "install", "-g", "--prefix", str(prefix), "@anthropic-ai/claude-code"]
    assert os.environ["PATH"].startswith(str(prefix / "bin"))
    assert backends.program("claude") == [str(prefix / "bin" / "claude")]
    assert not any(Path(c[0]).name == "conda" for c in calls)   # Node.js was there already


@posix_only
def test_install_codex_uses_its_own_package(tmp_path, monkeypatch):
    prefix, calls, runner = _env(tmp_path, monkeypatch)
    assert backends.install_program("codex", say=lambda s: None, runner=runner) is None
    assert [c for c in calls if "install" in c][0][-1] == "@openai/codex"
    assert backends.program("codex") == [str(prefix / "bin" / "codex")]


@posix_only
def test_install_adds_node_from_conda_forge_when_it_is_too_old(tmp_path, monkeypatch):
    prefix, calls, runner = _env(tmp_path, monkeypatch, node="v18.0.0", conda=True)
    said = []
    assert backends.install_program("claude", say=said.append, runner=runner) is None
    conda = [c for c in calls if Path(c[0]).name == "conda"][0]
    assert conda[1:] == ["install", "-y", "-p", str(prefix), "-c", "conda-forge", "nodejs>=22"]
    assert any("Node.js 22" in s for s in said)


@posix_only
def test_install_explains_when_node_is_missing_and_conda_cannot_help(tmp_path, monkeypatch):
    _, _, runner = _env(tmp_path, monkeypatch, node=None, conda=False)
    reason = backends.install_program("claude", say=lambda s: None, runner=runner)
    assert reason and "nodejs.org" in reason


@posix_only
def test_install_reports_the_npm_error(tmp_path, monkeypatch):
    _, _, runner = _env(tmp_path, monkeypatch)

    def failing(cmd, **kw):
        if "install" in cmd:
            return _done(1, "", "npm ERR! network\nnpm ERR! request to registry failed")
        return runner(cmd, **kw)

    reason = backends.install_program("claude", say=lambda s: None, runner=failing)
    assert reason == "npm could not install @anthropic-ai/claude-code: npm ERR! request to registry failed"


def test_unknown_program_is_refused():
    assert "Unknown program" in backends.install_program("gemini")


def test_log_in_runs_the_login_in_the_terminal_without_the_api_key(monkeypatch):
    monkeypatch.setattr(backends, "program", lambda exe: ["/env/bin/" + exe])
    monkeypatch.setenv("ANTHROPIC_API_KEY", "sk-secret")
    seen = {}

    def runner(cmd, **kw):
        seen["cmd"], seen["env"] = cmd, kw["env"]
        return _done()

    monkeypatch.setattr(backends, "login_problem", lambda b: None)
    assert backends.log_in("claude", runner) is True
    assert seen["cmd"] == ["/env/bin/claude", "auth", "login"] and "ANTHROPIC_API_KEY" not in seen["env"]
    assert backends.login_command("codex") == ["/env/bin/codex", "login", "--device-auth"]
    monkeypatch.setattr(backends, "login_problem", lambda b: "codex login --device-auth")
    assert backends.log_in("codex", runner) is False       # the status check still says: not logged in


def test_log_in_without_the_program_does_nothing(monkeypatch):
    monkeypatch.setattr(backends, "program", lambda exe: None)
    assert backends.log_in("claude") is False and backends.login_command("claude") is None

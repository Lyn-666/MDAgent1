"""Language model backends for the chat window.

All backends take a system text, a user text and a Pydantic model, and return
an instance of that model. The model only fills in the form; it runs nothing.

- "claude": Claude Code in print mode (`claude -p`). Uses the Claude login of
  Claude Code (a subscription works, no API key). All tools are switched off.
- "codex": OpenAI Codex CLI (`codex exec`). Uses the login saved by Codex.
  Read-only sandbox.
- "api": the Anthropic API (needs ANTHROPIC_API_KEY or `ant auth login`).

Each call is independent: the chat window sends the recent conversation with
every call, so no backend needs to remember anything.
"""

from __future__ import annotations

import copy
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from pydantic import BaseModel

from .oscompat import NPM_PACKAGES, WINDOWS, program

BACKENDS = ("claude", "codex", "api")
API_KEY_VARS = ("ANTHROPIC_API_KEY", "ANTHROPIC_AUTH_TOKEN")
TIMEOUT_S = 300


def strict_schema(model: type[BaseModel]) -> dict:
    """JSON schema in the strict form that Codex requires (and Claude Code accepts).

    Every object lists all its properties as required and forbids extra ones.
    Optional fields stay optional by allowing null. Titles and defaults are removed.
    """
    schema = copy.deepcopy(model.model_json_schema())

    def fix(node):
        if isinstance(node, dict):
            node.pop("title", None)
            node.pop("default", None)
            if node.get("type") == "object" and "properties" in node:
                node["required"] = list(node["properties"])
                node["additionalProperties"] = False
            for v in node.values():
                fix(v)
        elif isinstance(node, list):
            for v in node:
                fix(v)

    fix(schema)
    return schema


def available() -> list[str]:
    found = [b for b in ("claude", "codex") if program(b)]
    if os.environ.get("ANTHROPIC_API_KEY"):
        found.append("api")
    return found


LOGIN_COMMANDS = {"claude": "claude auth login", "codex": "codex login --device-auth"}


def login_problem(backend: str, runner=subprocess.run) -> str | None:
    """None when the backend is logged in (or cannot be checked); otherwise the command that logs it in.

    `claude auth status` and `codex login status` exit 0 when logged in. They only read the saved login, so the
    check is fast and uses no tokens. The API key that the claude backend removes is removed here too."""
    exe = program(backend) if backend in ("claude", "codex") else None
    if exe is None:
        return None
    cmd = exe + (["auth", "status"] if backend == "claude" else ["login", "status"])
    env = {k: v for k, v in os.environ.items() if k not in API_KEY_VARS}
    try:
        done = runner(cmd, capture_output=True, text=True, timeout=30, env=env, stdin=subprocess.DEVNULL)
    except (OSError, subprocess.TimeoutExpired):
        return None                      # cannot tell; the first real call will report a problem
    return None if done.returncode == 0 else LOGIN_COMMANDS[backend]


def login_command(backend: str) -> list[str] | None:
    """The command that logs the program in (it asks the user in the terminal), or None if it is not installed."""
    exe = program(backend) if backend in LOGIN_COMMANDS else None
    if exe is None:
        return None
    return exe + (["auth", "login"] if backend == "claude" else ["login", "--device-auth"])


def log_in(backend: str, runner=subprocess.run) -> bool:
    """Run the login of Claude Code or Codex in this terminal. True when it is logged in afterwards.

    Both show a link to open in a browser on any computer or phone; Claude Code asks for the code to be pasted
    back. The API key that the claude backend ignores is removed here too, as in login_problem."""
    cmd = login_command(backend)
    if cmd is None:
        return False
    env = {k: v for k, v in os.environ.items() if k not in API_KEY_VARS}
    try:
        runner(cmd, env=env)
    except OSError:
        return False
    return login_problem(backend) is None


NODE_MIN = 22   # the Node.js version that Claude Code and Codex need (scripts/install.sh uses the same)


def install_prefix() -> Path:
    """Where the program is installed: the active (conda) environment, or ~/.mdagent/npm if that cannot be written."""
    prefix = Path(sys.prefix)
    return prefix if os.access(prefix, os.W_OK) else Path.home() / ".mdagent" / "npm"


def _node_ok(node: str | None, runner) -> bool:
    if not node:
        return False
    try:
        done = runner([node, "--version"], capture_output=True, text=True, timeout=30)
        return done.returncode == 0 and int(done.stdout.strip().lstrip("v").split(".")[0]) >= NODE_MIN
    except (OSError, subprocess.TimeoutExpired, ValueError):
        return False


def install_program(backend: str, say=print, runner=subprocess.run) -> str | None:
    """Install Claude Code or Codex with npm, in the same way as step 6 of scripts/install.sh.

    No administrator rights are needed: the program goes into the environment folder (on PATH after
    'conda activate') and is put on PATH for this process too. Node.js 22 or newer comes from conda-forge when the
    environment lacks it. Returns None when the program can be started afterwards, otherwise a short reason."""
    package = NPM_PACKAGES.get(backend)
    if package is None:
        return f"Unknown program {backend!r}."
    prefix = install_prefix()
    bin_dir = prefix if WINDOWS else prefix / "bin"

    def find(name):
        return shutil.which(name, path=str(bin_dir)) or shutil.which(name)

    if not (find("npm") and _node_ok(find("node"), runner)):
        conda = os.environ.get("CONDA_EXE") or shutil.which("conda") or shutil.which("mamba")
        if not conda or not (prefix / "conda-meta").is_dir():
            return (f"Node.js {NODE_MIN} or newer is needed and was not found. Install it from https://nodejs.org, "
                    "then run mdagent start again.")
        say(f"Installing Node.js {NODE_MIN} or newer into {prefix} (needed by {backend}) ...")
        done = runner([conda, "install", "-y", "-p", str(prefix), "-c", "conda-forge", f"nodejs>={NODE_MIN}"],
                      capture_output=True, text=True)
        if done.returncode != 0 or not find("npm"):
            return "Installing Node.js failed: " + ((done.stderr or done.stdout or "").strip().splitlines() or ["?"])[-1]
    say(f"Installing {backend} ({package}) into {prefix} ...")
    done = runner([find("npm"), "install", "-g", "--prefix", str(prefix), package], capture_output=True, text=True)
    if done.returncode != 0:
        return f"npm could not install {package}: " + ((done.stderr or done.stdout or "").strip().splitlines() or ["?"])[-1]
    os.environ["PATH"] = str(bin_dir) + os.pathsep + os.environ.get("PATH", "")
    if program(backend) is None:
        return f"{package} was installed, but the program '{backend}' was not found in {bin_dir}."
    return None


def choose(backend: str) -> str:
    if backend != "auto":
        return backend
    found = available()
    if not found:
        raise ValueError("No language model backend found. Install Claude Code (`claude`) or Codex (`codex`), "
                         "or set ANTHROPIC_API_KEY.")
    return found[0]


def call(backend: str, system: str, user: str, model: type[BaseModel], runner=subprocess.run) -> BaseModel:
    if backend == "claude":
        return _call_claude(system, user, model, runner)
    if backend == "codex":
        return _call_codex(system, user, model, runner)
    if backend == "api":
        return _call_api(system, user, model)
    raise ValueError(f"Unknown backend {backend!r}. Choose from {BACKENDS}.")


def _call_claude(system, user, model, runner):
    # Use the Claude Code login (for example a subscription). An API key in the environment would take
    # precedence over it, so it is removed for this call; the "api" backend is the one that uses keys.
    env = {k: v for k, v in os.environ.items() if k not in API_KEY_VARS}
    # Run in an empty folder, so Claude Code does not load this project's CLAUDE.md. The system prompt goes in a
    # file there: the whole command line must stay below the Windows limit of 32767 characters.
    with tempfile.TemporaryDirectory() as tmp:
        prompt_file = Path(tmp) / "system.txt"
        prompt_file.write_text(system, encoding="utf-8")
        cmd = (program("claude") or ["claude"]) + [
            "-p", user, "--output-format", "json", "--json-schema", json.dumps(strict_schema(model)),
            "--tools", "", "--system-prompt-file", str(prompt_file), "--no-session-persistence"]
        done = runner(cmd, capture_output=True, text=True, timeout=TIMEOUT_S, cwd=tmp, env=env, encoding="utf-8", errors="replace",
                      stdin=subprocess.DEVNULL)   # never read the caller's input (it holds the y/N answer)
    try:
        data = json.loads(done.stdout)
    except (json.JSONDecodeError, TypeError):
        data = None
    if done.returncode != 0 or data is None or data.get("is_error"):
        # The reason is in the JSON result if there is one; stderr may hold only warnings.
        reason = (data or {}).get("result") or done.stderr or done.stdout
        raise ValueError(f"Claude Code failed: {str(reason).strip()[:500]}. If you are not logged in, "
                         "run `claude` once in a terminal and log in.")
    if data.get("structured_output") is None:
        raise ValueError(f"Claude Code returned no structured answer: {str(data.get('result'))[:500]}")
    return model.model_validate(data["structured_output"])


def _call_codex(system, user, model, runner):
    with tempfile.TemporaryDirectory() as tmp:
        schema_path, out_path = Path(tmp) / "schema.json", Path(tmp) / "answer.json"
        schema_path.write_text(json.dumps(strict_schema(model)), encoding="utf-8")
        # Codex exec has no separate system prompt option, so the instructions go first.
        prompt = f"{system}\n\n---\n\n{user}"
        # Filling in a form needs little reasoning; low effort uses fewer tokens.
        cmd = (program("codex") or ["codex"]) + ["exec", "--skip-git-repo-check", "--sandbox", "read-only",
               "-c", 'model_reasoning_effort="low"',
               "--output-schema", str(schema_path), "-o", str(out_path), prompt]
        done = runner(cmd, capture_output=True, text=True, timeout=TIMEOUT_S, cwd=tmp, encoding="utf-8",
                      errors="replace", stdin=subprocess.DEVNULL)
        if done.returncode != 0:
            raise ValueError(f"Codex failed: {(done.stderr or done.stdout).strip()[:500]}")
        if not out_path.exists():
            raise ValueError("Codex wrote no answer file.")
        return model.model_validate_json(out_path.read_text(encoding="utf-8"))


def _call_api(system, user, model):
    import anthropic

    from .llm import MODEL

    response = anthropic.Anthropic().beta.messages.parse(
        model=MODEL,
        max_tokens=16000,
        betas=["server-side-fallback-2026-07-01"],
        fallbacks="default",
        output_config={"effort": "low"},
        system=system,
        messages=[{"role": "user", "content": user}],
        output_format=model,
    )
    if response.stop_reason == "refusal" or response.parsed_output is None:
        raise ValueError(f"The API returned no answer (stop reason: {response.stop_reason}).")
    return response.parsed_output

import json
import shutil
from pathlib import Path

import pytest

pytest.importorskip("pydantic")

from mdagent import backends  # noqa: E402
from mdagent.chat import Assistant, ChatAction, Runs  # noqa: E402
from mdagent.llm import RunPlan  # noqa: E402
from mdagent.terminal import run_terminal, start  # noqa: E402

REPO = Path(__file__).resolve().parents[1]


@pytest.fixture(autouse=True)
def _no_login_check(monkeypatch, request):
    """start() checks the login of the chosen backend; tests have no real login."""
    if "login_problem" not in request.node.name:
        monkeypatch.setattr(backends, "login_problem", lambda b: None)


@pytest.fixture(autouse=True)
def _not_over_ssh(monkeypatch):
    """The start menu words its choices differently over SSH; tests run the same everywhere."""
    monkeypatch.delenv("SSH_CONNECTION", raising=False)


@pytest.fixture
def project(tmp_path):
    (tmp_path / "structures").mkdir()
    shutil.copy(REPO / "tests" / "data" / "181L.pdb", tmp_path / "structures" / "181L.pdb")
    (tmp_path / "structures" / "uniprot").mkdir(parents=True)
    for f in (REPO / "tests" / "data" / "uniprot").glob("*.fasta"):
        shutil.copy(f, tmp_path / "structures" / "uniprot" / f.name)
    return tmp_path


def _scripted(lines):
    it = iter(lines)
    return lambda prompt="": next(it)


def test_terminal_card_runs_only_after_yes(project):
    plan = RunPlan(target_kind="ligand", ligand="BNZ", questions=[], summary="s", forcefield="amber14",
                   accept_problems=True, max_ns=0.3)
    calls = []

    def call(backend, system, prompt, model):
        calls.append(prompt)
        return ChatAction(action="plan_run", reply="I will run it.", run_name="dev", pdb="structures/181L.pdb", plan=plan)

    a = Assistant(root=project, backend="claude", runs=Runs(project), call=call, ui="terminal")
    started = []
    a.runs.launch = lambda name, argv, **kw: started.append(name) or 123
    out = []
    # First proposal declined, second accepted; /runs and /help use no language model.
    run_terminal(a, "en", read=_scripted(["/help", "run 181L", "n", "run 181L", "y", "/runs", "/quit"]),
                 out=out.append)
    text = "\n".join(out)
    assert len(calls) == 2 and started == ["dev"]
    assert "Nothing was done." in text and "started in the background" in text
    assert "Type /runs" in text and "run card" not in text   # Terminal wording, not the web page's.
    assert "Command: python -m mdagent run --pdb structures/181L.pdb --out runs/dev" in text
    assert "/runs" in text and "Bye." in text


def test_terminal_conversation_is_shared_with_the_web_page(project):
    a = Assistant(root=project, backend="claude", runs=Runs(project),
                  call=lambda *args: ChatAction(action="answer", reply="你好"))
    run_terminal(a, "zh", read=_scripted(["第一个案例", "/quit"]), out=lambda s: None)
    saved = list((project / "runs" / ".chats").glob("*.json"))
    assert len(saved) == 1 and json.loads(saved[0].read_text())["title"] == "第一个案例"


def test_start_asks_and_remembers_the_choices(project, monkeypatch):
    monkeypatch.setattr(backends, "available", lambda: ["claude", "codex"])
    out = []
    # English, the second backend (codex), terminal, no web page; then leave at once.
    assert start(project, read=_scripted(["2", "2", "2", "1", "/quit"]), out=out.append) == 0
    assert json.loads((project / "runs" / ".chats" / "start.json").read_text()) == \
        {"lang": "en", "backend": "codex", "ui": "terminal", "terminal_web": "none"}
    assert any("language model: ChatGPT" in line for line in out)
    out.clear()
    # Next time Enter keeps the saved choices.
    start(project, read=_scripted(["", "", "", "", "/quit"]), out=out.append)
    assert any("language model: ChatGPT" in line for line in out)


def test_start_without_a_language_model_explains_what_to_do(project, monkeypatch):
    monkeypatch.setattr(backends, "available", lambda: [])
    out = []
    # The third choice: do not install.
    assert start(project, lang="zh", read=_scripted(["3"]), out=out.append) == 2
    assert "Claude Code" in out[0] and any("mdagent run --help" in line for line in out)


def test_start_installs_the_missing_language_model_and_goes_on(project, monkeypatch):
    monkeypatch.setattr(backends, "available", lambda: [])
    installed = []
    monkeypatch.setattr(backends, "install_program", lambda name, say=print: installed.append(name))
    out = []
    # English; install Codex (2); terminal; no web page; leave at once.
    assert start(project, lang="en", read=_scripted(["2", "2", "1", "/quit"]), out=out.append) == 0
    assert installed == ["codex"] and any("Installed." in line for line in out)
    assert json.loads((project / "runs" / ".chats" / "start.json").read_text())["ui"] == "terminal"


def test_start_says_why_an_installation_failed(project, monkeypatch):
    monkeypatch.setattr(backends, "available", lambda: [])
    monkeypatch.setattr(backends, "install_program", lambda name, say=print: "npm could not install it: no network")
    out = []
    assert start(project, lang="en", read=_scripted(["1"]), out=out.append) == 2
    text = "\n".join(out)
    assert "The installation failed: npm could not install it: no network" in text and "scripts/install.sh" in text


def test_start_logs_in_when_the_user_agrees(project, monkeypatch):
    monkeypatch.setattr(backends, "available", lambda: ["claude"])
    state = {"in": False}
    monkeypatch.setattr(backends, "login_problem", lambda b: None if state["in"] else "claude auth login")
    monkeypatch.setattr(backends, "log_in", lambda b: state.update({"in": True}) or True)
    out = []
    # Log in now (Enter = yes); English is given; terminal; no web page; leave.
    assert start(project, lang="en", read=_scripted(["", "2", "1", "/quit"]), out=out.append) == 0
    assert state["in"] and any("not logged in. Log in now?" in line for line in out)


def test_ask_uses_the_chosen_login(tmp_path, monkeypatch, capsys):
    from mdagent.llm import ask

    seen = {}

    def call(backend, system, user, model):
        seen["backend"] = backend
        return RunPlan(target_kind="ligand", ligand="ATP", questions=["Which ligand?"], summary="s")

    monkeypatch.setattr(backends, "call", call)
    monkeypatch.setattr(backends, "available", lambda: ["codex"])
    assert ask("atp pocket", str(REPO / "tests" / "data" / "181L.pdb"), str(tmp_path / "r")) == 3
    assert seen["backend"] == "codex" and "(codex)" in capsys.readouterr().out


def test_prompt_says_how_the_user_confirms(project):
    seen = []
    call = lambda backend, system, prompt, model: seen.append(prompt) or ChatAction(action="answer", reply="ok")  # noqa: E731
    Assistant(root=project, backend="claude", runs=Runs(project), call=call, ui="terminal").message("hi")
    Assistant(root=project, backend="claude", runs=Runs(project), call=call).message("hi")
    assert seen[0].startswith("Interface: terminal") and seen[1].startswith("Interface: web page")


def test_development_test_can_shorten_equilibration():
    from mdagent.llm import to_argv

    plan = RunPlan(target_kind="ligand", ligand="BNZ", questions=[], summary="s", equil_ps=60)
    assert to_argv(plan, "x.pdb", "runs/a")[-2:] == ["--equil-ps", "60"]


def test_run_messages_reach_the_conversation_once(project):
    from mdagent.messages import post

    a = Assistant(root=project, backend="claude", runs=Runs(project),
                  call=lambda *args: ChatAction(action="answer", reply="ok"))
    chat = a.message("hello")["chat"]
    (project / "runs" / "dev").mkdir(parents=True)
    (project / "runs" / "dev" / "run.json").write_text("{}")
    with a.store.edit(chat) as conv:          # as the chat itself does: a change is saved, never only in memory
        conv.runs.append("dev")
    post(project / "runs" / "dev", "普通 MD 没有进展，建议改用增强采样。", "Plain MD makes no progress.", "suggestion")
    new = a.sync(chat, "zh")
    assert [m["text"] for m in new] == ["[dev] 普通 MD 没有进展，建议改用增强采样。"] and new[0]["kind"] == "suggestion"
    assert a.sync(chat, "zh") == []                                   # Shown once.
    assert a.store.get(chat).history[-1]["run"] == "dev"              # Saved, so the model sees it too.

    # The terminal prints a run message before the next prompt.
    post(project / "runs" / "dev", "结果已经可以用了。", "Results are ready.", "done")
    out = []
    lines = iter(["hello again", "/quit"])
    run_terminal(a, "en", read=lambda p="": next(lines), out=out.append, watch_every_s=3600)
    # A new terminal session starts a new conversation, so the old conversation keeps the message.
    assert not any("Results are ready." in line for line in out)
    assert a.sync(chat, "en")[0]["text"] == "[dev] Results are ready."


def test_long_replies_can_be_read_in_a_pager_and_commands_work_at_the_question(project):
    """/last shows the last reply in a pager (tmux turns the mouse wheel into arrow keys); a command typed at
    the y/N question is done, and the question comes again instead of counting as no."""
    plan = RunPlan(target_kind="ligand", ligand="BNZ", questions=[], summary="s", forcefield="amber14",
                   accept_problems=True, max_ns=0.3)
    long_reply = "\n".join(f"line {i}" for i in range(200))

    def call(backend, system, prompt, model):
        return ChatAction(action="plan_run", reply=long_reply, run_name="dev", pdb="structures/181L.pdb", plan=plan)

    a = Assistant(root=project, backend="claude", runs=Runs(project), call=call, ui="terminal")
    started, paged = [], []
    a.runs.launch = lambda name, argv, **kw: started.append(name) or 123
    out = []
    run_terminal(a, "en", read=_scripted(["/last", "run 181L", "/runs", "/last", "y", "/quit"]),
                 out=out.append, pager=paged.append)
    text = "\n".join(out)
    assert "No reply to show yet." in text                    # /last before any reply
    assert paged and "line 199" in paged[0]                     # the whole reply, in the pager
    assert started == ["dev"]                                   # /runs and /last did not decline the card
    assert "Nothing was done." not in text


def test_the_report_can_be_read_in_the_chat(project):
    a = Assistant(root=project, backend="claude", runs=Runs(project), call=None, ui="terminal")
    run = a.runs.dir / "r1"
    run.mkdir(parents=True)
    (run / "run.json").write_text("{}")
    out, paged = [], []
    run_terminal(a, "zh", read=_scripted(["/report", "/quit"]), out=out.append, pager=paged.append)
    assert "还没有结果报告" in "\n".join(out)
    (run / "report.zh.md").write_text("# 结果报告\n结论", encoding="utf-8")
    run_terminal(a, "zh", read=_scripted(["/report r1", "/quit"]), out=out.append, pager=paged.append)
    assert paged and "结论" in paged[0]


def test_start_stops_with_the_login_command_when_not_logged_in(tmp_path, monkeypatch):
    from mdagent import backends
    from mdagent.terminal import start

    monkeypatch.setattr(backends, "available", lambda: ["codex"])
    monkeypatch.setattr(backends, "login_problem", lambda b: "codex login --device-auth")
    out = []
    assert start(tmp_path, lang="en", read=_scripted(["2"]), out=out.append) == 2   # "No, I will do it later"
    assert any("codex login --device-auth" in line for line in out)


def test_a_failed_login_still_names_the_command(tmp_path, monkeypatch):
    monkeypatch.setattr(backends, "available", lambda: ["claude"])
    monkeypatch.setattr(backends, "login_problem", lambda b: "claude auth login")
    monkeypatch.setattr(backends, "log_in", lambda b: False)
    out = []
    assert start(tmp_path, lang="en", read=_scripted(["1"]), out=out.append) == 2
    assert any("claude auth login" in line for line in out)


def test_login_problem_reads_the_status_commands(monkeypatch):
    import subprocess

    from mdagent import backends

    monkeypatch.setattr(backends, "program", lambda exe: ["/usr/bin/" + exe])
    seen = []

    def runner(code):
        def run(cmd, **kw):
            seen.append(cmd)
            return subprocess.CompletedProcess(cmd, code, "", "")
        return run
    assert backends.login_problem("claude", runner(0)) is None
    assert backends.login_problem("claude", runner(1)) == "claude auth login"
    assert backends.login_problem("codex", runner(1)) == "codex login --device-auth"
    assert seen[0] == ["/usr/bin/claude", "auth", "status"] and seen[-1] == ["/usr/bin/codex", "login", "status"]
    assert backends.login_problem("api") is None


def test_start_asks_whether_other_devices_may_open_the_page(project, monkeypatch):
    from mdagent import chat

    monkeypatch.setattr(backends, "available", lambda: ["claude"])
    seen = {}
    monkeypatch.setattr(chat, "serve", lambda root, backend, port, open_browser, network, tunnel:
                        seen.update(network=network, tunnel=tunnel))
    # Chinese, web page, also other devices.
    assert start(project, read=_scripted(["1", "1", "2"]), out=lambda s: None) == 0
    assert seen["network"] is True
    assert json.loads((project / "runs" / ".chats" / "start.json").read_text())["network"] is True
    # Next time Enter keeps it; --network on the command line skips the question.
    start(project, read=_scripted(["", "", ""]), out=lambda s: None)
    assert seen["network"] is True
    start(project, ui="web", lang="zh", network=False, read=_scripted([]), out=lambda s: None)
    assert seen["network"] is False
    # The third choice: from anywhere, through the tunnel; remembered too.
    start(project, read=_scripted(["", "", "3"]), out=lambda s: None)
    assert seen == {"network": False, "tunnel": True}
    start(project, read=_scripted(["", "", ""]), out=lambda s: None)
    assert seen == {"network": False, "tunnel": True}
    start(project, ui="web", lang="zh", network=True, read=_scripted([]), out=lambda s: None)
    assert seen == {"network": True, "tunnel": False}


def test_terminal_follows_a_conversation_from_the_web_page(project):
    plan = RunPlan(target_kind="ligand", ligand="BNZ", questions=[], summary="s", forcefield="amber14",
                   accept_problems=True, max_ns=0.3)
    web = Assistant(root=project, backend="claude", runs=Runs(project),
                    call=lambda *a: ChatAction(action="plan_run", reply="Proposed on the phone.", run_name="phone",
                                               pdb="structures/181L.pdb", plan=plan))
    r = web.message("run 181L from my phone")
    term = Assistant(root=project, backend="claude", runs=Runs(project), ui="terminal",
                     call=lambda *a: ChatAction(action="answer", reply="terminal reply"))
    started = []
    term.runs.launch = lambda name, argv, **kw: started.append(name) or 7
    out = []
    lines = iter(["/chats", "/open 1", "/confirm", "y", "next question", "/quit"])

    def read(prompt=""):
        line = next(lines)
        if line == "next question":   # Meanwhile someone types on the web page.
            web.call = lambda *a: ChatAction(action="answer", reply="answer on the web page")
            web.message("typed on the laptop", chat_id=r["chat"])
        return line

    run_terminal(term, "en", read=read, out=out.append, watch_every_s=3600)
    text = "\n".join(out)
    assert "1) run 181L from my phone" in text and "open proposal" in text
    assert started == ["phone"]
    assert "you (web page or other device)> typed on the laptop" in text
    assert "Auto-MD> answer on the web page" in text
    texts = [h["text"] for h in web.store.find(r["chat"]).history]
    assert texts[-2:] == ["next question", "terminal reply"]        # the terminal wrote into the same chat


def test_the_terminal_can_also_show_the_web_page(project, monkeypatch):
    import socket
    import urllib.error
    import urllib.request

    monkeypatch.setattr(backends, "available", lambda: ["claude"])
    with socket.socket() as sock:
        sock.bind(("127.0.0.1", 0))
        port = sock.getsockname()[1]
    seen, out = {}, []
    answers = iter(["2", "2", "2"])   # English, terminal, also a web page on this computer

    def read(prompt=""):
        if "you>" in prompt:   # The terminal chat runs: the page answers meanwhile.
            seen["page"] = urllib.request.urlopen(f"http://127.0.0.1:{port}/", timeout=10).status
            return "/quit"
        return next(answers)

    start(project, port=port, read=read, out=out.append)
    assert seen["page"] == 200
    assert any(f"http://localhost:{port}" in line for line in out) and any("same conversation" in line for line in out)
    with pytest.raises(urllib.error.URLError):                       # closed together with the terminal
        urllib.request.urlopen(f"http://127.0.0.1:{port}/", timeout=3)
    assert json.loads((project / "runs" / ".chats" / "start.json").read_text())["terminal_web"] == "local"


def test_over_ssh_the_menu_offers_a_link_for_the_laptop(project, monkeypatch):
    from mdagent import chat

    monkeypatch.setenv("SSH_CONNECTION", "10.0.0.5 51234 192.17.28.164 22")
    monkeypatch.setattr(backends, "available", lambda: ["claude"])
    seen, out = {}, []
    monkeypatch.setattr(chat, "serve", lambda root, backend, port, open_browser, network, tunnel:
                        seen.update(network=network, tunnel=tunnel))
    start(project, read=_scripted(["2", "1", ""]), out=out.append)    # English, web page, Enter
    assert seen == {"network": True, "tunnel": False}                 # the default works on the laptop
    assert any("logged in through SSH" in line for line in out)
    assert not any("http://localhost" in line for line in out)

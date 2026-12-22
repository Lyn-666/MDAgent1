"""The chat window. Language model backends are replaced by fixed answers."""

import json
import os
import shutil
import subprocess
import sys
import threading
import time
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path
from types import SimpleNamespace

import pytest

pytest.importorskip("pydantic")

from mdagent import backends, oscompat  # noqa: E402
from mdagent import chat as chat_module  # noqa: E402
from mdagent.chat import Assistant, ChatAction, Runs, make_handler  # noqa: E402

_QRCODE = __import__("importlib.util", fromlist=["util"]).find_spec("qrcode") is not None  # optional package
from mdagent.llm import RunPlan  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
SLEEPER = [sys.executable, "-c", "import time; print('Round 1: running 2 replicas', flush=True); time.sleep(60)"]


@pytest.fixture
def project(tmp_path):
    (tmp_path / "structures").mkdir()
    shutil.copy(REPO / "tests" / "data" / "181L.pdb", tmp_path / "structures" / "181L.pdb")
    (tmp_path / "structures" / "uniprot").mkdir(parents=True)   # UniProt sequences, so tests run offline.
    for f in (REPO / "tests" / "data" / "uniprot").glob("*.fasta"):
        shutil.copy(f, tmp_path / "structures" / "uniprot" / f.name)
    return tmp_path


def _plan(**kw):
    # 181L differs from its UniProt entry at two positions; most tests accept that and look at other things.
    base = dict(target_kind="ligand", ligand="BNZ", questions=[], summary="s", forcefield="amber14",
                accept_problems=True)
    base.update(kw)
    return RunPlan(**base)


def test_strict_schema_for_codex():
    schema = backends.strict_schema(ChatAction)

    def check(node):
        if isinstance(node, dict):
            assert "default" not in node and "title" not in node
            if node.get("type") == "object" and "properties" in node:
                assert node["additionalProperties"] is False
                assert set(node["required"]) == set(node["properties"])
            for v in node.values():
                check(v)
        elif isinstance(node, list):
            for v in node:
                check(v)
    check(schema)


def test_claude_backend_command_and_answer():
    seen = {}

    def runner(cmd, **kw):
        seen["cmd"], seen["cwd"], seen["env"] = cmd, kw["cwd"], kw["env"]
        seen["system"] = Path(cmd[cmd.index("--system-prompt-file") + 1]).read_text(encoding="utf-8")
        out = {"result": "", "structured_output": {"action": "answer", "reply": "hi", "run_name": None,
                                                    "pdb": None, "prmtop": None, "inpcrd": None, "plan": None, "fetch_pdb_ids": []}}
        return SimpleNamespace(returncode=0, stdout=json.dumps(out), stderr="")

    os.environ["ANTHROPIC_API_KEY"] = "sk-test"     # Must not reach Claude Code: it would override the login.
    try:
        a = backends.call("claude", "SYS", "USER", ChatAction, runner=runner)
    finally:
        del os.environ["ANTHROPIC_API_KEY"]
    assert a.reply == "hi"
    assert "ANTHROPIC_API_KEY" not in seen["env"]
    cmd = seen["cmd"]
    assert Path(cmd[0]).stem == "claude" and cmd[1:3] == ["-p", "USER"] and "--json-schema" in cmd
    assert cmd[cmd.index("--tools") + 1] == ""          # No tools: it can only answer.
    assert seen["system"] == "SYS"                      # In a file: Windows limits a command line to 32767 chars.
    assert seen["cwd"] != str(REPO)                     # Not in the project, so no CLAUDE.md is loaded.


def test_claude_backend_error_shows_the_real_reason():
    out = json.dumps({"is_error": True, "result": "Invalid API key"})
    runner = lambda cmd, **kw: SimpleNamespace(returncode=1, stdout=out, stderr="warning: connectors disabled")
    with pytest.raises(ValueError, match="Invalid API key"):
        backends.call("claude", "S", "U", ChatAction, runner=runner)


def test_claude_backend_without_structured_output_fails():
    runner = lambda cmd, **kw: SimpleNamespace(returncode=0, stdout=json.dumps({"result": "sorry"}), stderr="")
    with pytest.raises(ValueError, match="no structured answer"):
        backends.call("claude", "S", "U", ChatAction, runner=runner)


def test_codex_backend_reads_output_file():
    def runner(cmd, **kw):
        out = Path(cmd[cmd.index("-o") + 1])
        assert json.loads(Path(cmd[cmd.index("--output-schema") + 1]).read_text())["additionalProperties"] is False
        assert cmd[-1].startswith("SYS")                # Instructions come first in the prompt.
        out.write_text(json.dumps({"action": "answer", "reply": "ok", "run_name": None, "pdb": None,
                                   "prmtop": None, "inpcrd": None, "plan": None, "fetch_pdb_ids": []}))
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    assert backends.call("codex", "SYS", "U", ChatAction, runner=runner).reply == "ok"


def test_runs_are_detached_and_can_be_stopped(project):
    runs = Runs(project)
    pid = runs.launch("demo", [], program=SLEEPER)
    try:
        if os.name != "nt":
            assert os.getpgid(pid) == pid               # Own process group: survives the chat server.
        time.sleep(1)
        st = runs.status("demo")
        assert st["state"] == "running" and st["last"] == ["Round 1: running 2 replicas"]
        assert runs.stop("demo")
        for _ in range(50):
            if not runs.alive("demo"):
                break
            time.sleep(0.1)
        assert runs.status("demo")["state"] == "stopped"
    finally:
        try:
            oscompat.stop_tree(pid)
        except (OSError, subprocess.SubprocessError):
            pass


def _assistant(project, action):
    return Assistant(root=project, backend="claude", runs=Runs(project),
                     call=lambda backend, system, prompt, model: action)


def test_plan_becomes_a_start_card_and_runs_only_after_confirm(project):
    action = ChatAction(action="plan_run", reply="I will run it.", run_name="Dev Test",
                        pdb="structures/181L.pdb", plan=_plan(max_ns=0.3))
    a = _assistant(project, action)
    started = []
    a.runs.launch = lambda name, argv, **kw: started.append((name, argv)) or 123
    r = a.message("amber, benzene pocket, development test")
    card = r["card"]
    assert card["kind"] == "start" and card["name"] == "dev-test"
    assert card["argv"][:5] == ["run", "--pdb", "structures/181L.pdb", "--out", "runs/dev-test"]
    assert started == []                                 # Nothing runs before the click.
    assert "已在后台开始" in a.confirm(card["id"])
    assert started and started[0][0] == "dev-test"
    assert "已经处理过" in a.confirm(card["id"])  # A card works once.


def test_messages_follow_the_page_language(project):
    stop = ChatAction(action="stop", reply="stopping", run_name="ghost")
    assert "there is no run named 'ghost'" in _assistant(project, stop).message("stop ghost", lang="en")["reply"]
    assert "没有名为“ghost”的运行" in _assistant(project, stop).message("停止 ghost", lang="zh")["reply"]


def test_prompt_contains_files_and_runs(project):
    seen = {}

    def call(backend, system, prompt, model):
        seen["prompt"] = prompt
        return ChatAction(action="answer", reply="ok")

    a = Assistant(root=project, backend="claude", runs=Runs(project), call=call)
    a.message("what can I simulate?")
    assert "structures/181L.pdb" in seen["prompt"] and "BNZ x1" in seen["prompt"]


def test_questions_and_bad_proposals_give_no_card(project):
    q = ChatAction(action="plan_run", reply="Which ligand?", run_name="x", pdb="structures/181L.pdb",
                   plan=_plan(questions=["Which ligand?"]))
    assert _assistant(project, q).message("atp pocket")["card"] is None
    missing = ChatAction(action="plan_run", reply="ok", run_name="x", pdb="nope.pdb", plan=_plan())
    r = _assistant(project, missing).message("run nope.pdb")
    assert r["card"] is None and "找不到输入文件" in r["reply"]
    stop = ChatAction(action="stop", reply="stopping", run_name="ghost")
    assert "没有名为" in _assistant(project, stop).message("stop ghost")["reply"]


def test_web_server(project):
    a = _assistant(project, ChatAction(action="answer", reply="你好"))
    server = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(a))
    threading.Thread(target=server.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{server.server_address[1]}"
    get = lambda path: json.loads(urllib.request.urlopen(base + path).read())

    def post(path, data):
        req = urllib.request.Request(base + path, data=json.dumps(data).encode(),
                                     headers={"Content-Type": "application/json"})
        return json.loads(urllib.request.urlopen(req).read())

    try:
        assert b"Auto-MD" in urllib.request.urlopen(base + "/").read()
        assert get("/api/runs") == [] and get("/api/chats") == []
        r = post("/api/chat", {"text": "第一个案例"})
        assert r["reply"] == "你好" and r["title"] == "第一个案例"
        hist = get(f"/api/history?chat={r['chat']}")
        assert [m["role"] for m in hist["history"]] == ["user", "assistant"]
        r2 = post("/api/chat", {"text": "second case"})            # No chat id: a new conversation.
        assert r2["chat"] != r["chat"]
        assert {c["title"] for c in get("/api/chats")} == {"第一个案例", "second case"}
    finally:
        server.shutdown()


def test_conversations_keep_cases_apart(project):
    plan = ChatAction(action="plan_run", reply="ok", run_name="case-a", pdb="structures/181L.pdb", plan=_plan())
    a = _assistant(project, plan)
    a.runs.launch = lambda name, argv, **kw: 1
    r = a.message("case A")
    a.confirm(r["card"]["id"])
    other = a.message("case B")                                # A second conversation.
    assert other["chat"] != r["chat"]
    assert a.store.chats[r["chat"]].runs == ["case-a"]
    assert a.store.chats[other["chat"]].runs == []
    # The prompt of conversation B lists case-a only as an "other run".
    seen = {}
    a.call = lambda backend, system, prompt, model: seen.setdefault("p", prompt) and ChatAction(action="answer", reply="x")
    a.message("how is it going?", chat_id=other["chat"])
    mine = seen["p"].split("Runs started in this conversation")[1].split("Recent conversation")[0]
    assert "- none" in mine.split("Other runs")[0]


def test_conversations_survive_a_restart(project):
    a = _assistant(project, ChatAction(action="answer", reply="hi"))
    r = a.message("remember me")
    b = _assistant(project, ChatAction(action="answer", reply="hi"))  # A new server process.
    c = b.store.chats[r["chat"]]
    assert c.title == "remember me" and [m["text"] for m in c.history] == ["remember me", "hi"]


def test_pdb_id_is_downloaded_then_the_model_is_asked_again(project, monkeypatch):
    import mdagent.fetch as fetch

    class Response:
        def __init__(self, data): self.data = data
        def __enter__(self): return self
        def __exit__(self, *a): return False
        def read(self): return self.data

    pdb_text = (REPO / "tests" / "data" / "181L.pdb").read_bytes()
    urls = []
    monkeypatch.setattr(fetch.urllib.request, "urlopen", lambda url, timeout: urls.append(url) or Response(pdb_text))
    prompts = []

    def call(backend, system, prompt, model):
        prompts.append(prompt)
        if len(prompts) == 1:
            return ChatAction(action="answer", reply="I will download it.", fetch_pdb_ids=["3htb"])
        return ChatAction(action="plan_run", reply="Ready.", run_name="t4", pdb="structures/3HTB.pdb", plan=_plan())

    a = Assistant(root=project, backend="claude", runs=Runs(project), call=call)
    r = a.message("use PDB 3HTB, benzene pocket", lang="en")
    assert urls == ["https://files.rcsb.org/download/3HTB.pdb"]
    assert (project / "structures" / "3HTB.pdb").exists()
    assert "structures/3HTB.pdb" in prompts[1] and "BNZ x1" in prompts[1]   # The second call sees the file.
    assert r["reply"].startswith("Downloaded 3HTB from the PDB to structures/3HTB.pdb.")
    assert r["card"]["argv"][:3] == ["run", "--pdb", "structures/3HTB.pdb"]
    # Asking again does not download again.
    a.call = lambda *x: ChatAction(action="answer", reply="ok", fetch_pdb_ids=["3HTB"])
    a.message("3HTB again", lang="zh")
    assert len(urls) == 1


def test_fetch_rejects_bad_ids_and_reports_missing_entries(tmp_path):
    import urllib.error

    from mdagent.fetch import fetch_pdb

    with pytest.raises(ValueError, match="not a PDB ID"):
        fetch_pdb("abcd", tmp_path)

    def not_found(url, timeout):
        raise urllib.error.HTTPError(url, 404, "Not Found", {}, None)

    with pytest.raises(ValueError, match="mmCIF"):
        fetch_pdb("9xyz", tmp_path, opener=not_found)
    assert not (tmp_path / "structures" / "9XYZ.pdb").exists()


def test_structure_problems_give_no_card_until_accepted(project):
    plan = ChatAction(action="plan_run", reply="ok", run_name="t4", pdb="structures/181L.pdb",
                      plan=_plan(accept_problems=None))
    r = _assistant(project, plan).message("181L, benzene pocket", lang="en")
    assert r["card"] is None
    assert "structure check found problems" in r["reply"] and "R12G" in r["reply"]
    ok = ChatAction(action="plan_run", reply="ok", run_name="t4", pdb="structures/181L.pdb", plan=_plan())
    r = _assistant(project, ok).message("go on anyway", lang="en")
    assert r["card"] and "--accept-problems" in r["card"]["argv"] and "R12G" in r["card"]["check"]


def _finished_run(project):
    """A run folder with result files and one file that is not a result."""
    run = project / "runs" / "demo"
    (run / "enhanced").mkdir(parents=True)
    (run / "run.json").write_text("{}")
    (run / "protein.pdb").write_text("ATOM\n")
    for i in (0, 1):
        (run / f"replica_{i}_part000.dcd").write_bytes(bytes([i]) * 100)
    (run / "replica_0_part000.state.xml").write_text("<State/>")
    (run / "enhanced" / "replica_0_chunk000.dcd").write_bytes(b"e" * 50)
    (run / "enhanced" / "replica_0_chi.npy").write_bytes(b"c")
    (project / "runs" / "demo.log").write_text("Summary\n")
    return run


def test_run_status_says_where_the_files_are(project):
    from mdagent.outputs import describe, host

    run = _finished_run(project)
    st = Runs(project).status("demo")
    assert st["host"] == host() and st["folder"] == str(run.resolve())
    assert [f["path"] for f in st["files"]] == [
        "protein.pdb", "replica_0_part000.dcd", "replica_1_part000.dcd",
        "enhanced/replica_0_chunk000.dcd", "enhanced/replica_0_chi.npy"]
    lines = describe(run)
    assert str(run.resolve()) in lines[0] and host() in lines[0]
    assert any("replica_<i>_part<k>.dcd" in l and "(2 files)" in l for l in lines)


def test_result_files_can_be_downloaded(project):
    import io
    import urllib.error
    import zipfile

    run = _finished_run(project)
    a = _assistant(project, ChatAction(action="answer", reply="ok"))
    server = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(a))
    threading.Thread(target=server.serve_forever, daemon=True).start()
    base = f"http://127.0.0.1:{server.server_address[1]}"
    try:
        r = urllib.request.urlopen(base + "/api/file?run=demo&path=replica_1_part000.dcd")
        assert r.read() == bytes([1]) * 100
        assert "demo_replica_1_part000.dcd" in r.headers["Content-Disposition"]
        # Only listed result files: no state files, no paths outside the run, no unknown runs.
        for bad in ["run=demo&path=replica_0_part000.state.xml", "run=demo&path=../demo.log",
                    "run=demo&path=/etc/passwd", "run=ghost&path=protein.pdb"]:
            with pytest.raises(urllib.error.HTTPError):
                urllib.request.urlopen(base + "/api/file?" + bad)
        z = zipfile.ZipFile(io.BytesIO(urllib.request.urlopen(base + "/api/download?run=demo").read()))
        assert sorted(z.namelist()) == sorted(f"demo/{p}" for p in [
            "protein.pdb", "replica_0_part000.dcd", "replica_1_part000.dcd",
            "enhanced/replica_0_chunk000.dcd", "enhanced/replica_0_chi.npy"])
        assert z.read("demo/enhanced/replica_0_chunk000.dcd") == (run / "enhanced" / "replica_0_chunk000.dcd").read_bytes()
    finally:
        server.shutdown()


def test_start_message_and_prompt_name_the_folder(project):
    seen = {}

    def call(backend, system, prompt, model):
        seen["prompt"] = prompt
        return ChatAction(action="plan_run", reply="ok", run_name="dev", pdb="structures/181L.pdb", plan=_plan())

    a = Assistant(root=project, backend="claude", runs=Runs(project), call=call)
    a.runs.launch = lambda name, argv, **kw: 123
    card = a.message("run it")["card"]
    msg = a.confirm(card["id"])
    assert str((project / "runs" / "dev").resolve()) in msg
    with a.store.edit(card["chat"]) as conv:   # as the chat itself does: a change is saved, never only in memory
        conv.runs.append("demo")
    _finished_run(project)
    a.message("where is the trajectory?", chat_id=conv.id)
    assert '"folder": ' + json.dumps(str((project / "runs" / "demo").resolve()), ensure_ascii=False) in seen["prompt"]
    assert '"enhanced/replica_*_chunk*.dcd": 1' in seen["prompt"]   # Counts, not every file name.


def test_busy_port_gives_a_clear_message(project, monkeypatch):
    import socket

    from mdagent import chat

    monkeypatch.setattr(chat.backends, "choose", lambda b: "claude")
    busy = socket.socket()
    busy.bind(("127.0.0.1", 0))
    busy.listen()
    try:
        stop = "close the window it runs in" if os.name == "nt" else "pkill -f 'mdagent \\(chat\\|start\\)'"
        with pytest.raises(SystemExit, match=f"(?s)already in use.*{stop}"):
            chat.serve(project, "claude", busy.getsockname()[1], open_browser=False)
    finally:
        busy.close()


@pytest.mark.skipif(os.name == "nt", reason="Windows has no SIGTERM handler; chat.Runs.stop writes the line there")
def test_a_stopped_run_leaves_a_trace_in_its_log(tmp_path):
    import signal
    import subprocess

    log = tmp_path / "run.log"
    code = ("import time; from mdagent.cli import _record_how_the_run_ends; "
            "_record_how_the_run_ends(); print('running', flush=True); time.sleep(60)")
    with open(log, "w") as f:
        p = subprocess.Popen([sys.executable, "-c", code], stdout=f, stderr=subprocess.STDOUT, cwd=REPO)
    for _ in range(100):
        if "running" in log.read_text():
            break
        time.sleep(0.1)
    p.send_signal(signal.SIGTERM)
    assert p.wait(timeout=10) == -signal.SIGTERM                 # Stops at once, as before.
    text = log.read_text()
    assert "started at" in text and "most recent call first" in text   # The stack shows where it was.


def _run_that_ends(project, name, ending):
    """Start a real process as the chat starts a run: detached, through the program's own entry point (cli.main
    with the command "run"), so its log gets the real first and last lines. `ending` is what the run does."""
    runs = Runs(project)
    code = (f"import sys; sys.path.insert(0, {str(REPO)!r}); from mdagent import cli\n"
            "def work(args):\n"
            "    print('Round 1: running 2 replicas', flush=True)\n"
            f"    {ending}\n"
            "class Parser:\n"
            "    def parse_args(self, argv):\n"
            "        import argparse\n"
            "        return argparse.Namespace(command='run', func=work)\n"
            "cli.build_parser = Parser\n"
            "sys.exit(cli.main([]))")
    pid = runs.launch(name, [], program=[sys.executable, "-X", "utf8", "-c", code])
    return runs, pid


@pytest.mark.skipif(os.name == "nt", reason="a real crash and a real kill signal, as on Linux and macOS")
def test_a_run_that_crashed_or_vanished_is_recognized_and_a_stopped_one_is_not(project):
    # A crash in C code (here: a real segmentation fault). The run's own handler names it in the log.
    runs, pid = _run_that_ends(project, "crashed", "import faulthandler; faulthandler._sigsegv()")
    runs.procs[pid].wait(timeout=30)
    end = runs.broke_off("crashed")
    assert end["kind"] == "crash" and end["detail"] == "Segmentation fault"
    assert end["id"] == "crashed#end:crashed.log"
    assert runs.status("crashed")["state"] == "stopped"      # All the card could say before.

    # Ended from outside with no chance to write anything (the system does this when memory runs out).
    runs, pid = _run_that_ends(project, "killed", "import os, signal; os.kill(os.getpid(), signal.SIGKILL)")
    runs.procs[pid].wait(timeout=30)
    assert runs.broke_off("killed")["kind"] == "gone"

    # Ended by itself with words the chat does not know (as a run that refuses to start does): not broken off.
    runs, pid = _run_that_ends(project, "refused", "print('The run did not start.'); return 4")
    assert runs.procs[pid].wait(timeout=30) == 4
    assert "ended by itself" in (project / "runs" / "refused.log").read_text()
    assert runs.broke_off("refused") is None

    # Still running: nothing to report. Stopped with the stop button: somebody asked for it, nothing to report.
    runs, pid = _run_that_ends(project, "asked", "import time; time.sleep(60)")
    try:
        for _ in range(100):
            if "Round 1" in (project / "runs" / "asked.log").read_text():
                break
            time.sleep(0.1)
        assert runs.broke_off("asked") is None
        assert runs.stop("asked")
        runs.procs[pid].wait(timeout=30)
        assert "most recent call first" in (project / "runs" / "asked.log").read_text()
        assert runs.broke_off("asked") is None
    finally:
        try:
            oscompat.stop_tree(pid)
        except (OSError, subprocess.SubprocessError):
            pass


def test_only_a_crash_or_a_vanished_process_counts_as_broken_off(project):
    runs = Runs(project)
    (project / "runs").mkdir(exist_ok=True)
    from mdagent.messages import LAST_LINE_NOTE

    start = (f"Process 4242 started at 2026-12-22 14:25:17 ({LAST_LINE_NOTE}).\n"
             "Round 1: running 3 replicas for 1 ns each.\n")
    ended = "Process 4242 ended by itself at 2026-12-22 14:30:00.\n"
    ends = {
        "finished": start + "Summary\n" + ended,
        "finished_then_crashed_on_exit": start + "Summary\nFatal Python error: Segmentation fault\n",
        "ended_with_other_words": start + "The run did not start.\n" + ended,
        "older_version": "Process 4242 started at 2026-12-22 14:25:17.\nThe run did not start.\n",
        "vanished": start + "replica 0:  20% of part 0\n",
        "python_error": start + "Traceback (most recent call last):\nValueError: no\n",   # The run tells the chat itself.
        "refused": start + "error: the structure check found problems\n",
        "old_log": "Round 1: running 3 replicas for 1 ns each.\n",                         # Says nothing about its end.
        "windows_stop": start + "\nStopped by the user at 2026-12-22 15:00:00.\n",
        "windows_crash": start + "Windows fatal exception: access violation\n\nCurrent thread 0x01 (most recent "
                                 "call first):\n",
        "long_log": start + "replica 0:  20% of part 0\n" * 5000 + "Fatal Python error: Bus error\n",
    }
    for name, text in ends.items():
        (project / "runs" / f"{name}.log").write_text(text)
    found = {name: runs.broke_off(name) for name in ends}
    assert [n for n, e in found.items() if e] == ["vanished", "windows_crash", "long_log"]
    assert found["vanished"]["kind"] == "gone" and found["long_log"]["kind"] == "crash"
    assert found["windows_crash"]["detail"] == "access violation" and found["long_log"]["detail"] == "Bus error"
    assert runs.broke_off("no_such_run") is None


def test_the_conversation_says_once_that_its_run_crashed_and_how_to_go_on(project):
    a = _assistant(project, ChatAction(action="answer", reply="ok"))
    conv = a.store.create()
    with a.store.edit(conv.id) as c:
        c.runs.append("demo")
    (project / "runs").mkdir(exist_ok=True)   # The chat files are in runs/.chats.
    log = project / "runs" / "demo.log"
    from mdagent.messages import LAST_LINE_NOTE

    log.write_text(f"Process 4242 started at 2026-12-22 14:25:17 ({LAST_LINE_NOTE}).\n"
                   "replica 1:  20% of part 0 (1 ns)\n"
                   "Fatal Python error: Segmentation fault\n\nCurrent thread 0x01 (most recent call first):\n")
    new = a.sync(conv.id, "en")
    assert len(new) == 1 and new[0]["run"] == "demo" and new[0]["id"] == "demo#end:demo.log"
    assert "crashed" in new[0]["text"] and "Segmentation fault" in new[0]["text"]
    assert 'say "continue demo"' in new[0]["text"]
    assert a.sync(conv.id, "en") == []                                    # Said once, also for a second process:
    other = Assistant(root=project, backend="claude", runs=Runs(project), call=a.call)
    assert other.sync(conv.id, "zh") == []
    assert sum(h.get("id") == "demo#end:demo.log" for h in a.store.find(conv.id).history) == 1

    # The user continues the run. A log that finishes says nothing; one that breaks off again is said again.
    again = project / "runs" / "demo.resume-1.log"
    start = f"Process 4243 started at 2026-12-22 15:00:00 ({LAST_LINE_NOTE}).\n"
    again.write_text(start + "Summary\nProcess 4243 ended by itself at 2026-12-22 15:10:00.\n")
    os.utime(again, (time.time() + 5, time.time() + 5))
    assert a.sync(conv.id, "en") == []
    again.write_text(start + "replica 1: part 0 runs on CUDA.\n")
    os.utime(again, (time.time() + 5, time.time() + 5))
    new = a.sync(conv.id, "zh")
    assert len(new) == 1 and new[0]["id"] == "demo#end:demo.resume-1.log" and "继续 demo" in new[0]["text"]


def test_resume_card_can_switch_to_enhanced_sampling(project):
    run = _finished_run(project)
    action = ChatAction(action="resume", reply="ok", run_name="demo", resume_enhanced_sampling=True,
                        resume_max_ns=30)
    a = _assistant(project, action)
    launched = []
    a.runs.launch = lambda name, argv, **kw: launched.append(argv) or 1
    card = a.message("continue demo with enhanced sampling")["card"]
    assert card["argv"] == ["resume", "--run", "runs/demo", "--enhanced-sampling", "--max-ns", "30"]
    a.confirm(card["id"])
    assert launched == [card["argv"]] and run.exists()


def test_user_can_choose_the_save_folder(project, tmp_path_factory, monkeypatch):
    elsewhere = tmp_path_factory.mktemp("data")
    monkeypatch.setenv("HOME", str(elsewhere))
    monkeypatch.setenv("USERPROFILE", str(elsewhere))               # what ~ means on Windows
    action = ChatAction(action="plan_run", reply="ok", run_name="dev", pdb="structures/181L.pdb", plan=_plan(),
                        save_dir="~/md_results")
    a = _assistant(project, action)
    launched = []
    a.runs.launch = lambda name, argv, **kw: launched.append(argv) or 1
    card = a.message("run 181L, save to ~/md_results")["card"]
    target = elsewhere / "md_results" / "dev"
    assert card["save_to"] == str(target.resolve()) and str(target.resolve()) in card["save_text"]
    assert not target.exists()                                      # Nothing happens before the click.
    msg = a.confirm(card["id"])
    link = project / "runs" / "dev"
    assert target.is_dir() and link.is_dir() and link.resolve() == target.resolve()   # a junction on Windows
    assert launched[0][:5] == ["run", "--pdb", "structures/181L.pdb", "--out", "runs/dev"]
    assert str(target.resolve()) in msg                             # The start message names the real folder.
    (target / "run.json").write_text("{}")
    (target / "protein.pdb").write_text("ATOM\n")
    st = a.runs.status("dev")
    assert st["folder"] == str(target.resolve()) and st["files"][0]["path"] == "protein.pdb"


def test_a_save_folder_with_files_is_refused(project, tmp_path_factory):
    base = tmp_path_factory.mktemp("busy")
    (base / "dev").mkdir()
    (base / "dev" / "old.dcd").write_text("x")
    action = ChatAction(action="plan_run", reply="ok", run_name="dev", pdb="structures/181L.pdb", plan=_plan(),
                        save_dir=str(base))
    r = _assistant(project, action).message("run it")
    assert r["card"] is None and "已经有文件" in r["reply"]


def test_a_distance_request_becomes_a_distance_run(project):
    plan = _plan(target_kind="distance", ligand=None, distances="A:88:OH-A:111:CG1@0.6")
    a = _assistant(project, ChatAction(action="plan_run", reply="ok", run_name="gate", pdb="structures/181L.pdb",
                                       plan=plan))
    card = a.message("how often is Tyr88 OH near Val111?")["card"]
    assert card["argv"][5:9] == ["--quantity", "distance", "--distances", "A:88:OH-A:111:CG1@0.6"]
    bad = _plan(target_kind="distance", ligand=None, distances="A:88:XX-A:111:CG1@0.6")
    r = _assistant(project, ChatAction(action="plan_run", reply="ok", run_name="g2", pdb="structures/181L.pdb",
                                       plan=bad)).message("x")
    assert r["card"] is None and "A:88:XX is not in the structure" in r["reply"]


def _server(project, monkeypatch, code, local=False):
    """A real chat server on a free port; local=False makes every client look like another device."""
    import threading
    from http.server import ThreadingHTTPServer

    from mdagent import chat

    monkeypatch.setattr(chat, "is_local", lambda address: local)
    a = Assistant(root=project, backend="claude", runs=Runs(project),
                  call=lambda *args: ChatAction(action="answer", reply="hi"))
    link = f"http://192.0.2.7:8765/?code={code}" if code else None
    server = ThreadingHTTPServer(("127.0.0.1", 0), chat.make_handler(a, code, link))
    threading.Thread(target=server.serve_forever, daemon=True).start()
    return server, f"http://127.0.0.1:{server.server_address[1]}"


def _get(url, cookie=None, data=None):
    import urllib.error
    import urllib.request

    class NoRedirect(urllib.request.HTTPRedirectHandler):
        def redirect_request(self, *args):
            return None

    req = urllib.request.Request(url, data=data, headers={"Cookie": cookie} if cookie else {})
    if data is not None:
        req.add_header("Content-Type", "application/json")
    try:
        r = urllib.request.build_opener(NoRedirect).open(req, timeout=10)
        return r.status, dict(r.headers), r.read()
    except urllib.error.HTTPError as e:
        return e.code, dict(e.headers), e.read()


def test_other_devices_need_the_access_code(project, monkeypatch):
    server, base = _server(project, monkeypatch, code="s3cret-code-1234567")
    try:
        assert _get(base + "/")[0] == 403
        assert _get(base + "/?code=wrong")[0] == 403
        assert _get(base + "/api/runs")[0] == 403
        assert _get(base + "/api/chat", data=b'{"text": "hi"}')[0] == 403
        status, headers, _ = _get(base + "/?code=s3cret-code-1234567")
        assert status == 303 and headers["Location"] == "/"
        cookie = headers["Set-Cookie"].split(";")[0]
        assert "HttpOnly" in headers["Set-Cookie"] and "SameSite=Lax" in headers["Set-Cookie"]
        assert _get(base + "/", cookie)[0] == 200
        assert _get(base + "/api/chat", cookie, data=b'{"text": "hi"}')[0] == 200
        status, _, body = _get(base + "/api/access", cookie)
        access = json.loads(body)
        assert access["open"] and access["link"].endswith("code=s3cret-code-1234567")
        assert "<svg" in access["qr"] if _QRCODE else access["qr"] is None
    finally:
        server.shutdown()


def test_without_network_access_only_this_computer_connects(project, monkeypatch):
    server, base = _server(project, monkeypatch, code=None)
    try:
        assert _get(base + "/")[0] == 403 and _get(base + "/?code=anything")[0] == 403
    finally:
        server.shutdown()
    server, base = _server(project, monkeypatch, code=None, local=True)
    try:
        assert _get(base + "/")[0] == 200
        assert json.loads(_get(base + "/api/access")[2]) == {"open": False, "link": None, "qr": None}
    finally:
        server.shutdown()


def test_access_code_is_kept_and_private(project):
    import stat

    from mdagent.chat import access_code

    first = access_code(project)
    assert len(first) >= 16 and access_code(project) == first
    path = project / "runs" / ".chats" / "access_code"
    if os.name != "nt":                                              # Windows has no such modes
        assert stat.S_IMODE(path.stat().st_mode) == 0o600
    path.unlink()
    assert access_code(project) != first


def test_is_local():
    from mdagent.chat import is_local

    assert is_local("127.0.0.1") and is_local("::1")
    assert not is_local("192.168.1.20") and not is_local("garbage")


# ---------------------------------------------------------------- one conversation on every device and the terminal

def test_two_processes_share_one_conversation(project):
    """The web server and a terminal chat are two processes with their own Assistant; both read the same files."""
    action = ChatAction(action="plan_run", reply="I will run it.", run_name="shared", pdb="structures/181L.pdb",
                        plan=_plan(max_ns=0.3))
    web = _assistant(project, action)
    term = _assistant(project, ChatAction(action="answer", reply="from the terminal"))
    started = []
    web.runs.launch = term.runs.launch = lambda name, argv, **kw: started.append(name) or 1
    r = web.message("run 181L")                                       # proposed on the phone
    term.message("and the pocket?", chat_id=r["chat"])               # the terminal answers in the same chat
    texts = [h["text"] for h in web.store.find(r["chat"]).history]
    assert texts == ["run 181L", "I will run it.", "and the pocket?", "from the terminal"]   # nothing overwritten
    assert "后台开始" in term.confirm(r["card"]["id"], chat_id=r["chat"])  # confirmed in the terminal
    assert started == ["shared"]
    assert "已经处理过" in web.confirm(r["card"]["id"])               # the button on the phone no longer works
    assert started == ["shared"]
    assert "shared" in web.store.find(r["chat"]).runs


def test_a_declined_or_old_proposal_cannot_be_confirmed(project, monkeypatch):
    action = ChatAction(action="plan_run", reply="ok", run_name="old", pdb="structures/181L.pdb", plan=_plan())
    a = _assistant(project, action)
    a.runs.launch = lambda *args, **kw: pytest.fail("must not start")
    r = a.message("run it")
    a.decline(r["card"]["id"], r["chat"])
    assert "已经处理过" in a.confirm(r["card"]["id"], chat_id=r["chat"])
    r = a.message("run it again")
    b = _assistant(project, action)                                   # after a restart of the server
    monkeypatch.setattr(chat_module.time, "time", lambda: r["card"]["created"] + chat_module.CARD_TTL_S + 1)
    assert "已经失效" in b.confirm(r["card"]["id"], chat_id=r["chat"])


def test_page_gets_only_new_entries_and_answered_cards(project):
    action = ChatAction(action="plan_run", reply="ok", run_name="poll", pdb="structures/181L.pdb", plan=_plan())
    a = _assistant(project, action)
    a.runs.launch = lambda *args, **kw: 1
    server = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(a))
    threading.Thread(target=server.serve_forever, daemon=True).start()
    get = lambda path: json.loads(urllib.request.urlopen(f"http://127.0.0.1:{server.server_address[1]}" + path).read())
    try:
        r = a.message("run it")
        h = get(f"/api/history?chat={r['chat']}&after=0")
        assert h["total"] == 2 and h["history"][1]["card"]["id"] == r["card"]["id"] and h["answered"] == []
        other = _assistant(project, ChatAction(action="answer", reply="x"))   # e.g. the terminal
        other.runs.launch = lambda *args, **kw: 1
        other.confirm(r["card"]["id"], chat_id=r["chat"])
        h = get(f"/api/history?chat={r['chat']}&after=2")
        assert h["total"] == 3 and len(h["history"]) == 1 and h["answered"] == [r["card"]["id"]]
        assert get("/api/history?chat=../../etc&after=0")["chat"] is None    # only real chat ids are read
    finally:
        server.shutdown()


# ---------------------------------------------------------------- the tunnel (requests come from 127.0.0.1)

def test_requests_through_a_tunnel_need_the_access_code(project, monkeypatch):
    import urllib.request

    server, base = _server(project, monkeypatch, code="s3cret-code-1234567", local=True)
    tunnel = {"Cf-Connecting-Ip": "203.0.113.5", "Cf-Ray": "abc", "Cf-Visitor": '{"scheme":"https"}'}

    def status(path, headers):
        try:
            return urllib.request.urlopen(urllib.request.Request(base + path, headers=headers), timeout=10).status
        except urllib.error.HTTPError as e:
            return e.code

    import urllib.error
    try:
        assert status("/", {}) == 200                               # this computer itself
        assert status("/", tunnel) == 403                           # the same address, but through Cloudflare
        assert status("/api/runs", {"X-Forwarded-For": "203.0.113.5"}) == 403
        assert status("/api/runs", {**tunnel, "Cookie": "mdagent_access=s3cret-code-1234567"}) == 200

        class NoRedirect(urllib.request.HTTPRedirectHandler):
            def redirect_request(self, *args):
                return None
        try:
            urllib.request.build_opener(NoRedirect).open(
                urllib.request.Request(base + "/?code=s3cret-code-1234567", headers=tunnel), timeout=10)
        except urllib.error.HTTPError as e:
            assert e.code == 303 and "; Secure" in e.headers["Set-Cookie"]   # only sent back over HTTPS
        else:
            pytest.fail("the access link must redirect")
        server.RequestHandlerClass.access_link = "https://a-b-c.trycloudflare.com/?code=s3cret-code-1234567"
        access = json.loads(urllib.request.urlopen(base + "/api/access", timeout=10).read())
        assert access["link"].startswith("https://a-b-c.trycloudflare.com")
        assert "<svg" in access["qr"] if _QRCODE else access["qr"] is None
    finally:
        server.shutdown()


def test_an_ssh_login_gets_a_link_that_works_on_the_laptop(monkeypatch):
    from mdagent import chat

    monkeypatch.setenv("SSH_CONNECTION", "10.0.0.5 51234 192.17.28.164 22")
    monkeypatch.setattr("getpass.getuser", lambda: "diego")
    assert chat.ssh_forward_command(8765) == "ssh -N -L 8765:localhost:8765 diego@192.17.28.164"
    assert not chat.has_screen()                       # no browser is opened on the server
    said = []
    chat.print_ssh_access(8765, said.append)
    assert "ssh -N -L 8765:localhost:8765 diego@192.17.28.164" in said[0] and "--tunnel" in said[0]
    monkeypatch.setenv("SSH_CONNECTION", "10.0.0.5 51234 192.17.28.164 2222")
    assert chat.ssh_forward_command(9000).endswith("-L 9000:localhost:9000 -p 2222 diego@192.17.28.164")
    monkeypatch.delenv("SSH_CONNECTION")
    assert chat.ssh_forward_command(8765) is None and chat.ssh_session() is None

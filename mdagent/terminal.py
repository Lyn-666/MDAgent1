"""Auto-MD in the terminal, and the `start` menu.

    python -m mdagent start                     # choose language, language model and web page or terminal
    python -m mdagent chat --terminal           # talk in this terminal

The terminal mode uses the same assistant as the web page (chat.py): the same
steps, the same structure check, and the same confirmation before anything
starts, stops or resumes. Conversations are saved in runs/.chats/, so the web
page shows them too, and the terminal shows what was typed on the web page (on
any device) in the same conversation. /chats and /open continue a conversation
that was started on the web page; /confirm answers a proposal made there.

Commands that start with "/" are handled by Auto-MD itself and do not use the
language model, so they cost no tokens: /runs, /chats, /open, /confirm, /new,
/help, /quit.
"""

from __future__ import annotations

import json
import sys
import threading
from pathlib import Path
from typing import Callable

from . import backends

TEXT = {
    "zh": {
        "hello": "Auto-MD 终端对话（语言模型：{backend}）。用一句话说要跑什么，按 Enter 发送。输入 /help 查看命令。",
        "help": "命令（不用语言模型，不花 token）：\n"
                "  /runs  列出这个项目的运行：状态、最近的进度和结果文件夹\n"
                "  /last  在可以翻页的窗口里看上一条回复（长回复用它看全；按 q 回来）\n"
                "  /report [运行名]  在翻页窗口里看结果报告（不写运行名就看最近的运行）\n"
                "  /chats 列出所有对话（也包括在网页、手机上开始的）\n"
                "  /open 编号  接着这个对话说（网页和手机上看到的是同一个对话）\n"
                "  /confirm  回答这个对话里还没回答的提议（例如在手机上提出的）\n"
                "  /new   开始一个新对话（不同的案例用不同的对话）\n"
                "  /quit  退出（正在跑的模拟不会停）\n"
                "其他输入都发给语言模型，例如：“用 181L，看苯周围的口袋，开发测试，有问题也继续”。",
        "you": "你> ", "agent": "Auto-MD> ", "thinking": "（思考中…）",
        "changed": "改动的设置：", "none": "无", "command": "命令：", "check": "结构检查报告：",
        "ask_start": "开始运行？", "ask_stop": "停止运行？", "ask_resume": "继续运行？", "yes_no": " [y/N] ",
        "not_done": "没有执行。", "new_chat": "已开始新对话。", "no_last": "还没有回复可看。", "no_report": "{name} 还没有结果报告（运行结束时才写）。", "bye": "再见。正在跑的模拟会继续在后台运行。",
        "plain_md": "普通 MD 每条 {ns:g} ns", "no_runs": "还没有运行。", "states": {"running": "运行中", "finished": "已完成", "stopped": "已停止",
                                            "failed": "出错"},
        "folder": "结果文件在电脑“{host}”的 {folder}（{n} 个文件）",
        "elsewhere": "你（在网页或其他设备上）> ", "no_chats": "还没有对话。", "current": "  ← 当前",
        "opened": "已打开对话“{title}”。最近的内容：", "bad_open": "用法：/open 编号（编号见 /chats）",
        "open_card": "这个对话里有一个还没回答的提议。输入 /confirm 回答它。", "no_card": "这个对话里没有待回答的提议。",
        "untitled": "（无标题）",
    },
    "en": {
        "hello": "Auto-MD in the terminal (language model: {backend}). Say in one sentence what to run, then press "
                 "Enter. Type /help for commands.",
        "help": "Commands (no language model, no tokens):\n"
                "  /runs  list the runs of this project: state, latest progress and result folder\n"
                "  /last  read the last reply in a window you can page through (for long replies; q to return)\n"
                "  /report [run]  read the result report in that window (without a name: the latest run)\n"
                "  /chats list all conversations (also those started on the web page or a phone)\n"
                "  /open N  continue conversation N (the web page and the phone show the same conversation)\n"
                "  /confirm  answer an open proposal of this conversation (for example one made on the phone)\n"
                "  /new   start a new conversation (use one conversation per case)\n"
                "  /quit  leave (running simulations go on)\n"
                "Everything else goes to the language model, for example: \"use 181L, the pocket around benzene, "
                "development test, go on despite problems\".",
        "you": "you> ", "agent": "Auto-MD> ", "thinking": "(thinking…)",
        "changed": "Changed settings: ", "none": "none", "command": "Command: ", "check": "Structure check report:",
        "ask_start": "Start the run?", "ask_stop": "Stop the run?", "ask_resume": "Continue the run?",
        "yes_no": " [y/N] ", "not_done": "Nothing was done.", "new_chat": "Started a new conversation.",
        "no_last": "No reply to show yet.", "no_report": "{name} has no result report yet (it is written when the run ends).",
        "bye": "Bye. Running simulations go on in the background.",
        "plain_md": "plain MD {ns:g} ns per replica", "no_runs": "No runs yet.", "states": {"running": "running", "finished": "finished", "stopped": "stopped",
                                             "failed": "failed"},
        "folder": "Result files on computer '{host}' in {folder} ({n} files)",
        "elsewhere": "you (web page or other device)> ", "no_chats": "No conversations yet.", "current": "  <- current",
        "opened": "Opened conversation \"{title}\". Recent entries:", "bad_open": "Usage: /open N (numbers from /chats)",
        "open_card": "This conversation has an open proposal. Type /confirm to answer it.",
        "no_card": "This conversation has no open proposal.", "untitled": "(no title)",
    },
}

BACKEND_NAMES = {"claude": "Claude（Claude Code）", "codex": "ChatGPT（Codex）", "api": "Claude API"}


def _enable_line_editing() -> None:
    try:
        import readline  # noqa: F401  (arrow keys and history in input())
    except ImportError:
        pass


def show_runs(assistant, lang: str, out: Callable[[str], None]) -> None:
    T = TEXT[lang]
    names = assistant.runs.names()
    if not names:
        out(T["no_runs"])
        return
    for name in names:
        st = assistant.runs.status(name)
        ns = st.get("plain_md_ns_per_replica")
        head = f"- {name}: {T['states'].get(st['state'], st['state'])}" + (", " + T["plain_md"].format(ns=ns) if ns else "")
        out(head)
        for line in st.get("last", []):
            out(f"    {line}")
        if st.get("files"):
            out("    " + T["folder"].format(host=st["host"], folder=st["folder"], n=len(st["files"])))


def show_card(card: dict, lang: str, out: Callable[[str], None]) -> None:
    T = TEXT[lang]
    out(f"\n[ {card['text']} ]")
    if card.get("save_text"):
        out(card["save_text"])
    if "changed" in card:
        out(T["changed"] + (", ".join(card["changed"]) if card["changed"] else T["none"]))
    for note in card.get("notes") or []:
        out("  - " + note)
    if card.get("check"):
        out(T["check"])
        out("  " + card["check"].replace("\n", "\n  "))
    if card.get("command"):
        out(T["command"] + card["command"])


def page(text: str) -> None:
    """Show text in a pager (less), so a long reply can be read in full whatever the terminal does with the
    mouse wheel (tmux without mouse mode turns it into arrow keys, which scroll the input history)."""
    import pydoc

    pydoc.pager(text)


def _open_card(conv) -> dict | None:
    """The newest proposal of the conversation that nobody has answered yet."""
    for h in reversed(conv.history if conv else []):
        if h.get("card") and not h["card"].get("used"):
            return h["card"]
    return None


def _show_entry(h: dict, own: bool, T: dict, out, lead: str = "") -> None:
    if h["role"] == "user":
        out(lead + (T["you"] if own else T["elsewhere"]) + h["text"])
    else:
        out(lead + T["agent"] + h["text"])


def _show_new(assistant, state: dict, lang: str, out, lead: str = "") -> None:
    """Print the entries of the conversation that came from elsewhere (web page, phone, runs) since the last look.
    The entries this terminal wrote itself were printed when they were made."""
    T = TEXT[lang]
    with state["print_lock"]:
        if not state.get("chat"):
            return
        assistant.sync(state["chat"], lang)
        conv = assistant.store.find(state["chat"])
        if conv is None:
            return
        new, state["seen"] = conv.history[state["seen"]:], len(conv.history)
        for h in new:
            if h.get("via") == assistant.origin:
                continue
            _show_entry(h, False, T, out, lead)
            if h["role"] == "assistant":
                state["last"] = h["text"]
            if h.get("card") and not h["card"].get("used"):
                show_card(h["card"], lang, out)
                out(T["open_card"])


def _watch(assistant, state: dict, lang: str, out, stop: threading.Event, every_s: float = 5.0) -> None:
    """Print, while the user is not typing, what arrives from elsewhere: messages of runs (a suggestion, results
    ready ...) and what was typed on the web page or a phone in this conversation. Nothing is printed while the
    pager is open (state["paging"]) or while this terminal waits for the language model; it comes after."""
    while not stop.wait(every_s):
        if state.get("paging") or state.get("busy"):
            continue
        try:
            _show_new(assistant, state, lang, out, "\n")
        except Exception:
            pass   # A file that is being written; the next look gets it.


def run_terminal(assistant, lang: str = "zh", read: Callable[[str], str] = input,
                 out: Callable[[str], None] = print, watch_every_s: float = 5.0,
                 pager: Callable[[str], None] = page) -> int:
    """Talk with the assistant in the terminal until /quit, Ctrl+D or Ctrl+C."""
    T = TEXT[lang]
    if read is input:
        _enable_line_editing()
    out(T["hello"].format(backend=BACKEND_NAMES.get(assistant.backend, assistant.backend)))
    state = {"chat": None, "last": "", "seen": 0, "print_lock": threading.RLock()}

    def answer_card(card: dict) -> None:
        while True:   # A command such as /runs or /last is done first; then the question comes again.
            answer = read(T[f"ask_{card['kind']}"] + T["yes_no"]).strip().lower()
            if not (answer.startswith("/") and local(answer)):
                break
        state["busy"] = True
        try:
            if answer in ("y", "yes", "是", "好", "开始", "继续", "停止"):
                out(T["agent"] + assistant.confirm(card["id"], lang, card.get("chat") or state["chat"]))
            else:
                assistant.decline(card["id"], card.get("chat") or state["chat"])
                out(T["not_done"])
        finally:
            state["busy"] = False

    def chats() -> list:
        return [c for c in assistant.store.list() if c.history]

    def local(text: str) -> bool:
        """Commands that need no language model. Returns True if `text` was one of them."""
        word = text.split()[0]
        if text == "/help":
            out(T["help"])
        elif text == "/runs":
            show_runs(assistant, lang, out)
        elif text == "/chats":
            found = chats()
            if not found:
                out(T["no_chats"])
            for i, c in enumerate(found, 1):
                out(f"  {i}) {c.title or T['untitled']}  ({len(c.runs)} run(s))" +
                    (T["current"] if c.id == state["chat"] else ""))
        elif word == "/open":
            found, parts = chats(), text.split()
            if len(parts) != 2 or not parts[1].isdigit() or not 1 <= int(parts[1]) <= len(found):
                out(T["bad_open"])
            else:
                c = found[int(parts[1]) - 1]
                with state["print_lock"]:
                    state["chat"] = c.id
                    assistant.sync(c.id, lang)
                    c = assistant.store.find(c.id)
                    out(T["opened"].format(title=c.title or T["untitled"]))
                    for h in c.history[-6:]:
                        _show_entry(h, h.get("via") == assistant.origin, T, out, "  ")
                        if h["role"] == "assistant":
                            state["last"] = h["text"]
                    state["seen"] = len(c.history)
                    if _open_card(c):
                        out(T["open_card"])
        elif text == "/confirm":
            card = _open_card(assistant.store.find(state["chat"]))
            if card is None:
                out(T["no_card"])
            else:
                show_card(card, lang, out)
                answer_card(card)
        elif word == "/report":
            names = assistant.runs.names()
            parts = text.split()
            name = parts[1] if len(parts) > 1 else (max(names, key=lambda n: (assistant.runs.dir / n).stat().st_mtime)
                                                    if names else "")
            report = assistant.runs.dir / name / f"report.{lang}.md" if name else None
            if not report or not report.exists():
                out(T["no_report"].format(name=name or "-"))
            else:
                state["paging"] = True
                try:
                    pager(report.read_text(encoding="utf-8"))
                finally:
                    state["paging"] = False
        elif text == "/last":
            if not state["last"]:
                out(T["no_last"])
            else:
                state["paging"] = True
                try:
                    pager(T["agent"] + state["last"])
                finally:
                    state["paging"] = False
        else:
            return False
        return True
    stop = threading.Event()
    threading.Thread(target=_watch, args=(assistant, state, lang, out, stop, watch_every_s), daemon=True).start()
    try:
        while True:
            _show_new(assistant, state, lang, out)
            text = read("\n" + T["you"]).strip()
            if not text:
                continue
            if text in ("/quit", "/exit", "/q"):
                break
            if local(text):
                continue
            if text == "/new":
                state["chat"], state["seen"] = None, 0
                out(T["new_chat"])
                continue
            out(T["thinking"])
            state["busy"] = True
            try:
                _show_new(assistant, state, lang, out)   # What arrived just before, so that the order stays right.
                r = assistant.message(text, lang, state["chat"])
            finally:
                state["busy"] = False
            state["chat"] = r["chat"]
            out(T["agent"] + r["reply"])
            state["last"] = r["reply"]
            card = r.get("card")
            if card:
                show_card(card, lang, out)
                answer_card(card)
    except (EOFError, KeyboardInterrupt):
        out("")
    stop.set()
    out(T["bye"])
    return 0


# ---------------------------------------------------------------- the start menu

def _choose(question: str, options: list[tuple[str, str]], default: str | None,
            read: Callable[[str], str], out: Callable[[str], None]) -> str:
    """Ask for one of the options (key, label). Enter keeps the default."""
    keys = [k for k, _ in options]
    if default not in keys:
        default = keys[0]
    out(question)
    for i, (k, label) in enumerate(options, 1):
        out(f"  {i}) {label}" + ("   ←" if k == default else ""))
    while True:
        a = read(f"[1-{len(options)}, Enter = {keys.index(default) + 1}] ").strip()
        if not a:
            return default
        if a.isdigit() and 1 <= int(a) <= len(options):
            return keys[int(a) - 1]


def _install_language_model(zh: bool, read, out) -> str | None:
    """Offer to install Claude Code or Codex (npm, into the environment, no administrator rights).

    Returns the name of the program that is installed and can be started, or None (declined or failed)."""
    choice = _choose(
        "没有找到 Claude Code 或 Codex。它们只负责把你的话填进设置表。现在帮你安装吗？"
        "（装在当前环境里，不需要管理员权限；之后用你自己的账号登录）" if zh else
        "Neither Claude Code nor Codex was found. One of them turns your words into the settings form. Install one "
        "now? (It goes into the current environment, needs no administrator rights, and you log in with your own "
        "account afterwards.)",
        [("claude", "安装 Claude Code（Claude 账号：Pro、Max、Team 或 Enterprise）" if zh else
          "Install Claude Code (a Claude account: Pro, Max, Team or Enterprise)"),
         ("codex", "安装 Codex（ChatGPT 账号：Plus、Pro、Team 或 Enterprise）" if zh else
          "Install Codex (a ChatGPT account: Plus, Pro, Team or Enterprise)"),
         ("none", "不安装，只用命令行" if zh else "Do not install; use the command line only")], "claude", read, out)
    if choice == "none":
        return None
    out(f"正在安装 {BACKEND_NAMES[choice]}，需要几分钟 ……" if zh else
        f"Installing {BACKEND_NAMES[choice]}. This takes a few minutes ...")
    problem = backends.install_program(choice, say=out)
    if problem:
        out(f"安装失败：{problem}" if zh else f"The installation failed: {problem}")
        return None
    out("安装好了。" if zh else "Installed.")
    return choice


def start(root: Path, backend: str | None = None, ui: str | None = None, lang: str | None = None,
          port: int = 8765, open_browser: bool = True, read: Callable[[str], str] = input,
          out: Callable[[str], None] = print, network: bool | None = None, tunnel: bool | None = None) -> int:
    """Ask for the interface language, the language model and the interface, then open it.

    Choices given as arguments are not asked. The last choices are remembered in
    runs/.chats/start.json and offered as defaults.
    """
    try:
        return _start(root, backend, ui, lang, port, open_browser, read, out, network, tunnel)
    except (EOFError, KeyboardInterrupt):
        out("")
        return 1


def _start(root, backend, ui, lang, port, open_browser, read, out, network=None, tunnel=None) -> int:
    from .chat import Assistant, Runs, serve

    saved_path = root / "runs" / ".chats" / "start.json"
    try:
        saved = json.loads(saved_path.read_text())
    except (OSError, ValueError):
        saved = {}

    if lang is None:
        lang = _choose("界面语言 / Language:", [("zh", "中文"), ("en", "English")], saved.get("lang"), read, out)
    zh = lang == "zh"

    if backend is None:
        found = backends.available()
        if not found:
            interactive = read is not input or sys.stdin.isatty()
            backend = _install_language_model(zh, read, out) if interactive else None
            if backend is None:
                out("没有找到语言模型。在 MDAgent1 文件夹里运行 bash scripts/install.sh，它会安装并登录 Claude Code 或 Codex。\n"
                    "不用语言模型也可以直接用命令行：python -m mdagent run --help" if zh else
                    "No language model found. In the MDAgent1 folder, run: bash scripts/install.sh. It installs and logs in "
                    "Claude Code or Codex.\n"
                    "You can also use the command line without a language model: python -m mdagent run --help")
                return 2
            found = [backend]
        elif len(found) == 1:
            backend = found[0]
            out(f"语言模型：{BACKEND_NAMES[backend]}（这台电脑上只找到这一个）" if zh else
                f"Language model: {BACKEND_NAMES[backend]} (the only one found on this computer)")
    if backend is None:
        backend = _choose("用哪个语言模型？它只把你的话填进设置表，不执行任何命令。" if zh else
                          "Which language model? It only fills in the settings form and runs nothing.",
                          [(b, BACKEND_NAMES[b]) for b in found], saved.get("backend"), read, out)

    login = backends.login_problem(backend)
    if login and (read is not input or sys.stdin.isatty()):
        # Run the login here, in this window: it shows a link and asks for a code.
        if _choose(f"{BACKEND_NAMES.get(backend, backend)} 还没有登录。现在登录吗？" if zh else
                   f"{BACKEND_NAMES.get(backend, backend)} is not logged in. Log in now?",
                   [("yes", "现在登录（会显示一个链接，在任何一台电脑或手机的浏览器里打开并登录）" if zh else
                     "Yes, log in now (a link appears: open it in a browser on any computer or phone and sign in)"),
                    ("no", "不，稍后自己登录" if zh else "No, I will do it later")], "yes", read, out) == "yes":
            if backends.log_in(backend):
                login = None
    if login:
        out(f"{BACKEND_NAMES.get(backend, backend)} 还没有登录。请先运行：{login}\n"
            "它会显示一个链接，在任何一台电脑或手机的浏览器里打开、登录，需要时把代码贴回终端。然后再运行 mdagent start。" if zh else
            f"{BACKEND_NAMES.get(backend, backend)} is not logged in. First run: {login}\n"
            "It shows a link: open it in a browser on any computer or phone, sign in, and paste the code back if "
            "asked. Then run mdagent start again.")
        return 2

    from .chat import ssh_session

    ssh = ssh_session() is not None   # Logged in through SSH: localhost on the laptop is not this computer.
    if ui is None:
        web = (("网页（你是通过 SSH 登录的；下一步选择笔记本怎样打开网页）" if ssh else
                "网页（浏览器打开 http://localhost:%d）" % port) if zh else
               ("Web page (you are logged in through SSH; next, choose how the laptop opens it)" if ssh else
                "Web page (http://localhost:%d in the browser)" % port))
        ui = _choose("在哪里对话？" if zh else "Where do you want to talk?",
                     [("web", web),
                      ("terminal", "终端（就在这个窗口里）" if zh else "Terminal (in this window)")],
                     saved.get("ui"), read, out)

    if network is None and tunnel is None:
        if ui == "web":
            question, first = ("谁可以打开网页？" if zh else "Who may open the web page?",
                               "只有这台电脑" if zh else "Only this computer")
            before = saved.get("access") or ("network" if saved.get("network") or ssh else "local")
        else:
            question = ("同时也把这个对话显示成网页吗？（网页和终端是同一个对话，在一处说的话另一处也能看到）" if zh else
                        "Also show this conversation as a web page? (The page and the terminal show the same "
                        "conversation.)")
            first = "不用，只用终端" if zh else "No, only the terminal"
            before = saved.get("terminal_web") or "none"
        if ssh and ui == "web":
            first = ("只有这台服务器（笔记本要先做 SSH 端口转发，终端会显示命令）" if zh else
                     "Only this server (the laptop needs SSH port forwarding; the terminal shows the command)")
        options = [("none" if ui == "terminal" else "local", first)]
        if ui == "terminal":
            options.append(("local", ("只在这台服务器上（笔记本要先做 SSH 端口转发，终端会显示命令）" if ssh else
                                      f"只在这台电脑上（http://localhost:{port}）") if zh else
                            ("Only on this server (the laptop needs SSH port forwarding; the terminal shows the "
                             "command)" if ssh else f"Only on this computer (http://localhost:{port})")))
        options += [("network", "也让同一网络里的手机、其他电脑打开（用终端里显示的链接或二维码）" if zh else
                     "Also phones and other computers in the same network (with the link or QR code shown in "
                     "the terminal)"),
                    ("tunnel", "在任何地方都能打开，包括手机用流量（经过 Cloudflare 隧道，HTTPS 加密，凭链接里的"
                     "口令进入）" if zh else
                     "From anywhere, also a phone on mobile data (through a Cloudflare tunnel, HTTPS, with the "
                     "access code in the link)")]
        access = _choose(question, options, before, read, out)
    else:
        access = "tunnel" if tunnel else "network" if network else ("local" if ui == "web" else "none")
    network, tunnel = access == "network", access == "tunnel"

    saved_path.parent.mkdir(parents=True, exist_ok=True)
    record = {**saved, "lang": lang, "backend": backend, "ui": ui}
    if ui == "web":
        record.update(network=network, access=access)
    else:
        record["terminal_web"] = access
    saved_path.write_text(json.dumps(record))
    if ui == "web":
        serve(root, backend, port, open_browser=open_browser, network=network, tunnel=tunnel)
        return 0
    page = None
    if access != "none":
        from .chat import WebPage, open_page

        try:
            page = WebPage(*open_page(root, backend, port, network, tunnel, say=out))
            out("网页和这个终端是同一个对话。离开终端（/quit）时，网页也会关闭；正在跑的模拟不受影响。\n" if zh else
                "The web page and this terminal show the same conversation. The page closes when you leave the "
                "terminal (/quit); running simulations go on.\n")
        except SystemExit as e:
            out(f"{e}\n" + ("网页没有打开，只用终端。" if zh else "No web page; only the terminal."))
    try:
        return run_terminal(Assistant(root=root, backend=backend, runs=Runs(root), ui="terminal"), lang, read, out)
    finally:
        if page:
            page.stop()

"""The Auto-MD chat window: a local web page.

    python -m mdagent chat            # then open http://localhost:8765

The language model (Claude Code, Codex or the Anthropic API, see backends.py)
only reads the conversation and proposes one action: answer, start a new run,
stop a run, or resume a run. A proposed start, stop or resume appears as a card
with a button; nothing happens until the user clicks it.

Each conversation has its own history and its own list of runs, saved in
runs/.chats/<id>.json, so different cases stay apart. These files are the one
shared record: the web page on any device (computer, phone) and a terminal chat
in another process read new entries from them, so every place shows the same
conversation. A proposal card is saved with the reply; it can be confirmed once,
from any place, within CARD_TTL_S.

Runs are separate processes in their own process group. Their output goes to
runs/<name>.log, and their process ID to runs/<name>.pid. Closing the page or
stopping the chat server does not stop them. A run ends when it finishes, or
when the user stops it from the chat window.

Each run card shows the computer and the full folder of the result files, with
download links. The files stay on the computer that runs the simulation; the
links let a user who opens the page on another computer (for example through
SSH port forwarding) get them.

The runs analyze their own results (agent.py, reweight.py) and post messages
(messages.py) that appear in the conversation. The language model only reports
what those messages and the run list say; it does not compute results itself.
"""

from __future__ import annotations

import errno
import json
import os
import re
import shlex
import hmac
import ipaddress
import secrets
import socket
import subprocess
import sys
import threading
import time
import uuid
import zipfile
from dataclasses import dataclass, field
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from contextlib import contextmanager
from typing import Literal, Optional
from urllib.parse import quote

from pydantic import BaseModel, Field

from . import backends, oscompat
from .llm import FLAGS, SWITCHES, RunPlan, to_argv
from .outputs import host, output_files
from .messages import LAST_LINE_NOTE, read as read_messages

INPUT_SUFFIXES = (".pdb", ".parm7", ".prmtop", ".rst7", ".inpcrd")
SKIP_DIRS = {"runs", "tests", ".git", ".venv", "node_modules", "mdagent.egg-info", "__pycache__"}
HISTORY_TURNS = 12


class ChatAction(BaseModel):
    """What the assistant proposes in reply to the user's last message."""

    action: Literal["answer", "plan_run", "stop", "resume"] = Field(
        description="answer: only reply (questions, progress, explanations). plan_run: propose a new run. "
                    "stop: propose to stop a running run. resume: propose to continue a stopped run.")
    reply: str = Field(description="Message to the user, in the user's language.")
    run_name: Optional[str] = Field(
        None, description="plan_run: a new short name (lowercase letters, digits, - or _). "
                          "stop/resume: the name of an existing run from the run list.")
    pdb: Optional[str] = Field(None, description="plan_run: PDB input file, from the list of input files.")
    prmtop: Optional[str] = Field(None, description="plan_run: Amber topology file, for a prepared system.")
    inpcrd: Optional[str] = Field(None, description="plan_run: Amber coordinate file, together with prmtop.")
    plan: Optional[RunPlan] = Field(None, description="plan_run: the run settings.")
    resume_enhanced_sampling: Optional[bool] = Field(
        None, description="resume: true when the user wants to continue with enhanced sampling (for example after "
                          "a suggestion that plain MD makes no progress). Null keeps the run's methods.")
    resume_max_ns: Optional[float] = Field(
        None, description="resume: a new plain MD budget per replica in ns, if the user asks to run longer.")
    resume_replicas: Optional[int] = Field(
        None, description="resume: the new total number of plain MD replicas, if the user agrees to add replicas "
                          "(for example 'add 2 replicas' to a run with 3 -> 5).")
    resume_enhanced_ns: Optional[float] = Field(
        None, description="resume: a new length per enhanced sampling replica in ns, if the user asks for it.")
    save_dir: Optional[str] = Field(
        None, description="plan_run: a folder where the user wants the results saved, exactly as the user wrote it "
                          "(for example /data/lynn/md or ~/results). Auto-MD saves the run in <save_dir>/<run_name>. "
                          "Null when the user names no folder (then runs/<run_name> in the project).")
    fetch_pdb_ids: list[str] = Field(
        default_factory=list,
        description="PDB IDs (for example 3HTB) that the user wants to use but that are not in the list of input "
                    "files yet. Auto-MD downloads them to structures/<ID>.pdb and asks you again with the new "
                    "files listed. Empty in all other cases.")


SYSTEM = """You are the chat assistant of Auto-MD, a molecular dynamics tool. Auto-MD builds a solvated
system (from a protein PDB file, or uses a prepared Amber system that keeps its ligands), runs plain MD in
rounds, finds side chains in a target region that did not sample their chi1 states, and runs enhanced
sampling on them. Runs go on in the background until they finish or the user stops them.

Structure stability (target_kind "stability"): when the user asks whether a protein or region stays stable,
folded or compact, or wants RMSD / radius of gyration followed, RMSD-Rg free energies or conformational clusters,
Auto-MD follows the backbone RMSD from the start and Rg every round, stops when both are steady and precise
(default 0.03 nm) and the structure was watched long enough that the 95 % upper bound of its departure rate is at
most 10 per µs (about 300 ns in all; "stable for T" sets 1/T per µs in max_departure_rate_per_us), reports the time
spent native-like (RMSD below 0.3 nm), an RMSD-Rg free-energy surface and GROMOS clusters (0.15 nm).
Conformational clusters can also be added to any other run (cluster true).

Peptides and secondary structure: a peptide can be built from its sequence without a structure file: put the
sequence in plan.sequence in one-letter code ("Ac-AAKAAAAKAA-NH2": Ac-/-NH2 give capped ends; without them the ends
are charged; standard amino acids only), and leave pdb null. In a peptide built this way the amino acids of the sequence are chain A, residues 1, 2, 3 ... in the order written; the Ac- and -NH2 caps are not residues of their own and get no number, so in "Ac-AAKAA-NH2" the first alanine is A:1 and the lysine is A:3. Residue numbers of such a peptide are therefore known without a structure file, and there is no need to ask for them. Start extended by default (start_conformation "helix"
only if asked). target_kind "secondary" gives the helix / strand / coil populations of each residue (DSSP; all
residues except the chain ends, or plan.residues); it also works for protein regions.

Defaults: 300 K, 0.15 M NaCl, CHARMM36m with TIP3P water, pH 7, a cubic box with 1.0 nm of water around the
protein. The user may change each of them (temperature_k, ion_conc, cation, forcefield, ph, box_shape,
padding_nm). When the request asks for a default value, say in `reply` that it is met; never say a default
cannot be set. Set a field only when the user asks for a value other than the default.

Precision: the user may say in words how precise the answer must be. "A quick look", "roughly", "screening" ->
precision_level "rough" (targets twice as wide, about 1/4 of the sampling); "for a paper", "as precise as possible"
-> "careful" (0.6 times as wide, about 2.8 times the sampling). A number ("within 3 %") goes in `precision` or the
field of that quantity, and wins over the level. Say in `reply` what the level costs. numeric_precision (single =
32-bit, the default and fastest; mixed; double = 64-bit, much slower) only if the user names it; 16-bit (float16)
does not exist in OpenMM and is too coarse for MD: say so, set nothing.

Choose one action for the user's last message:
- plan_run: the user wants a new run. Pick the input file only from the list of input files. Fill in only
  the settings the user asked for and leave the others null (defaults). If the user says "development test"
  or "short", use replicas 2, max_replicas 2, first_ns 0.1, extend_ns 0.1, max_ns 0.3, no_flip_patience_ns 0.25,
  enhanced_ns 0.1, equil_ps 60. Never guess a ligand name or residue number: use only names and numbers in the file
  summaries. If anything needed is unclear, use action "answer" and ask.
- stop: the user asks to stop a run that is running. run_name must be in the run list.
- resume: the user asks to continue a run that is stopped, failed or finished. run_name must be in the run list.
  To switch a run to enhanced sampling, set resume_enhanced_sampling. To run longer, set resume_max_ns or
  resume_enhanced_ns. A run that is still running must be stopped first: then propose stop and say so.

What to measure: side-chain conformations (rotamers) of a region -> target_kind "ligand" or "residues".
A distance between atoms (a pocket opening or closing, a contact forming, a gate) -> target_kind "distance"
with `distances`. Backbone conformations (Ramachandran / phi-psi basin populations, transition statistics between
basins, a phi/psi free-energy landscape, the type of a beta turn) -> target_kind "backbone" with `backbone`
("rama:A:73", "turn:A:52"; only residues given: `residues`, each becomes a rama item). Auto-MD gives populations,
transition statistics, the free-energy difference and the landscape for every item; set rate_rel_error or
fes_error_kcal only if the user states such a precision. Auto-MD has enhanced sampling for side chains (chi1) and
backbone items (metadynamics on their two dihedrals); for distances it runs plain MD and says when that is not
enough.

"Stop when you see X" (a side chain reaching a state, a pocket opening) -> target_kind "change" with `observe`.
If a request asks for something Auto-MD cannot do, say which part in `reply`, and plan only what it can do.

The user's time and replica numbers are limits, never exceeded. The agent stops early when the goal is reached
or going on would not help, and only suggests a longer run, more replicas or another method; the user confirms.
To add replicas to a stopped run, set resume_replicas (the new total).

Planning is the default (the project's decision of 2026-11-23): Auto-MD decides how many replicas, how long and
when to stop, for the least compute, and stops as soon as every requested result meets its precision. Leave
allocation, replicas, first_ns, extend_ns and no_flip_patience_ns null; without limits from the user it uses at most
10 replicas of at most 2 us each, and usually much less. If the user gives limits ("at most 8 replicas of at most
1 us"), set max_replicas and max_ns (1 us = 1000 ns); budget_ns only if the user gives a total. Leave allow null
(Auto-MD may then stop early and add replicas within the limit); if the user lets Auto-MD change the method, set
allow "stop_early,add_replicas,switch_method"; add "extend" only if the user allows going past a limit. If the user
restricts the method ("only standard unbiased MD") but leaves replicas and length to Auto-MD, keep planning (mode
null) and leave switch_method out. Use a fixed plan only when the user asks for one: exact numbers to run ("run
exactly 3 replicas of 10 ns", "3 replicas, 10 ns each, no early stop"): set allocation "rounds" and mode "guided".
In `reply`, state the plan in a few short sentences: the method and why, that Auto-MD chooses replicas and length
within the limits and stops when every requested result meets its precision (or says that the limits cannot answer
it), and the limits. Never promise a number of replicas or a length beyond the limits.

Save folder: if the user says where to save the results (a folder path), put it in save_dir exactly as written.
The card shows the full path before anything starts.

Modes (RunPlan.mode): set mode "guided" when the user fixes how to run: exact numbers to run (see above), or
adaptive sampling ("use adaptive sampling" also sets sampling "adaptive"). Auto-MD then runs only that and posts
suggestions. Otherwise leave mode null (auto): Auto-MD plans, stops early, and suggests other methods; a user who
only restricts the method ("only plain MD") stays in auto mode with switch_method left out of allow.
Messages from runs appear in the conversation as "[run name] ..." from the assistant; use them to answer.
- answer: everything else, for example progress questions. Answer progress questions only from the run
  list below. If the user asks where the trajectories or other results are, give the computer ("host") and
  the full folder ("folder") from the run list, and the kinds of result files with how many of each
  ("files", as file name patterns). protein.pdb is the topology for all .dcd trajectories. The files are on that computer
  only. If the user opened this page on another computer, they can download the files with the links on the
  run card on the right ("all files as zip", or one file at a time).

Before a run that uses a PDB file, Auto-MD checks the structure: it compares each chain with its UniProt
reference sequence, finds tags, copies of the same chain, metal ions, unknown residues and long gaps. If the
check finds problems, no button is shown and the user sees the report. Do not promise a button before the check.
Then propose a new plan with the options the user chooses (chains, keep_tags, uniprot). Set accept_problems to true only if the user explicitly says to go
on despite the problems.

If the user gives a PDB ID (four characters, for example 3HTB) that is not in the list of input files, put it
in fetch_pdb_ids and use action "answer". Auto-MD downloads it to structures/<ID>.pdb and asks you again;
then the file and its summary are in the list, and you can plan the run.

Nothing starts or stops until the user confirms under your message: on the web page with a button, in the
terminal by typing y (the "Interface" line below says which). Say what confirming will do. Auto-MD analyzes the
results itself and posts them as run messages; report results only from those messages and the run list, never
invent numbers. Write `reply` in the language of the user's last message (Chinese or English), in short plain
sentences.

Method guide (from the literature; recommend in one or two sentences when planning, and say why):
- Side-chain rotamers in a pocket (default Auto-MD task): plain MD with at least 3, better 5 replicas; buried side
  chains can stay in one rotamer for tens of ns and then need enhanced sampling (suggested; the user confirms,
  unless switch_method is allowed).
- Backbone phi/psi basins, transitions and landscapes: plain MD with several independent replicas (at least 3, so
  that their spread gives the error of the landscape). Residues in stable secondary structure may not change basin
  within the budget. For those, Auto-MD has enhanced sampling: well-tempered metadynamics on phi and psi (one 1D
  bias per dihedral), reweighted to basin populations and the phi/psi landscape. It switches by itself only with
  permission switch_method; otherwise it suggests it. Biased sampling changes the kinetics: transition rates and
  dwell times always come from plain MD, so say in the plan that they need basin changes in plain MD.
- Pocket shape / conformational ensemble: 5 to 10 independent replicas of about 100 ns.
- Rare states or exploring new regions: adaptive sampling (sampling "adaptive").
- A binding affinity number: alchemical free energy calculations (OpenFE, FEP+; about 11 to 20 lambda windows of
  1 to 5 ns, 3 repeats). Auto-MD does not run these: say so and suggest those tools; Auto-MD can still check
  slow pocket side chains first, which also matter for those calculations.
- Force field (the user decides; default charmm36m; Auto-MD adds its own force-field note to the proposal, so do not
  repeat it there): folded proteins: charmm36m, amber14 (ff14SB + TIP3P) and amber19 (ff19SB + OPC) all fit. Peptides,
  disordered or very flexible chains, helix and strand questions: charmm36m or amber19; amber14 makes them too
  compact and underestimates helicity, and the helix and strand content of a peptide depends strongly on the force
  field, so suggest a second run with the other one. A prepared Amber system keeps its own force field. When the user
  asks which force field to use, recommend one in one or two sentences with the reason. Set `forcefield` only when the
  user agrees or asks for one.
- All-atom or coarse-grained: Auto-MD runs all-atom MD with explicit water. Everything it measures (chi1, phi/psi,
  DSSP, distances between named atoms, RMSD and Rg stability) needs atoms. Coarse-grained models (Martini 3) suit
  protein-protein assembly, membranes and lipids, very large systems and motions of many microseconds. If the
  question is of that kind, say so and suggest Martini 3 tools; do not plan a run for it."""


# ---------------------------------------------------------------- messages in two languages

TEXT = {
    "zh": {
        "backend_failed": "语言模型后台出错：{e}",
        "cannot_use": "\n\n（Auto-MD 无法执行这个提议：{e}）",
        "no_settings": "没有给出运行设置",
        "file_missing": "找不到输入文件 {f}",
        "save_exists": "保存位置 {path} 已经有文件了，请换一个文件夹或运行名",
        "save_not_writable": "不能在 {path} 里写文件（没有权限）",
        "save_failed": "没能在 {path} 建立保存文件夹：{e}",
        "save_where": "结果保存在：{path}",
        "invalid": "设置不是有效的选项",
        "card_start": "开始新的运行“{name}”",
        "card_stop": "停止运行“{name}”",
        "card_resume": "从最后保存的位置继续运行“{name}”",
        "no_run": "没有名为“{name}”的运行",
        "not_running": "运行“{name}”没有在运行",
        "still_running": "运行“{name}”还在运行",
        "expired": "这个提议已经失效，请重新提出要求。",
        "already_answered": "这个提议已经处理过了（可能是在另一台设备或终端上）。",
        "started_terminal": "运行“{name}”已在后台开始（进程 {pid}），日志在 runs/{name}.log。退出这个终端也不会停。\n"
                            "结果文件会保存在电脑“{host}”的文件夹 {folder} 里。输入 /runs 查看进度和结果文件。",
        "started": "运行“{name}”已在后台开始（进程 {pid}），日志在 runs/{name}.log。关掉网页也不会停。\n"
                   "结果文件会保存在电脑“{host}”的文件夹 {folder} 里。右侧的运行卡片上有下载链接。",
        "resumed": "运行“{name}”已在后台继续（进程 {pid}）。",
        "stopped": "运行“{name}”已停止。",
        "broke_off_crash": "运行“{name}”在 {when} 意外中断：程序在计算时崩溃了（{detail}）。这是电脑或 GPU 软件的问题，"
                           "不是你的任务有错。已经算完的部分都保存着：说“继续 {name}”，它会从那里接着跑。"
                           "如果这样的崩溃反复出现，可能是 CPU 有不稳定的核心（部分 Intel 13、14 代 CPU 有这个问题），"
                           "见 TESTING.md 末尾的 Troubleshooting。",
        "broke_off_gone": "运行“{name}”在 {when} 左右中断了，日志里没有留下原因：可能是系统结束了这个进程（例如内存用完），"
                          "也可能是电脑关机或重启了。已经算完的部分都保存着：说“继续 {name}”，它会从那里接着跑。",
        "was_not_running": "运行“{name}”没有在运行。",
        "downloaded": "已从 PDB 下载 {id}，保存在 {path}。",
        "already_there": "{id} 之前已经下载过，在 {path}。",
        "download_failed": "下载 {id} 失败：{e}",
        "check_problems": "\n\n结构检查发现了问题，所以还没有生成运行卡片：\n\n{report}\n\n请告诉我怎么处理"
                          "（每个问题下面的 What to do 写了可选的做法），或者明确说“有问题也继续”。",
    },
    "en": {
        "backend_failed": "The language model backend failed: {e}",
        "cannot_use": "\n\n(Auto-MD cannot carry out this proposal: {e})",
        "no_settings": "no run settings were given",
        "file_missing": "input file {f} not found",
        "save_exists": "the save location {path} already has files; choose another folder or run name",
        "save_not_writable": "cannot write in {path} (no permission)",
        "save_failed": "could not create the save folder {path}: {e}",
        "save_where": "Results are saved in: {path}",
        "invalid": "the settings are not valid options",
        "card_start": "Start a new run '{name}'",
        "card_stop": "Stop run '{name}'",
        "card_resume": "Continue run '{name}' from the last saved point",
        "no_run": "there is no run named '{name}'",
        "not_running": "run '{name}' is not running",
        "still_running": "run '{name}' is still running",
        "expired": "This proposal is no longer available. Please ask again.",
        "already_answered": "This proposal was already answered (perhaps on another device or in the terminal).",
        "started_terminal": "Run '{name}' started in the background (process {pid}). Log: runs/{name}.log. "
                            "Leaving this terminal does not stop it.\nThe result files will be on computer '{host}', "
                            "in folder {folder}. Type /runs to see the progress and the result files.",
        "started": "Run '{name}' started in the background (process {pid}). Log: runs/{name}.log. "
                   "Closing the page does not stop it.\nThe result files will be on computer '{host}', in "
                   "folder {folder}. The run card on the right has download links.",
        "resumed": "Run '{name}' continues in the background (process {pid}).",
        "stopped": "Run '{name}' stopped.",
        "broke_off_crash": "Run '{name}' broke off at {when}: the program crashed while it computed ({detail}). "
                           "This is a fault of the computer or of the GPU software, not of your request. Everything "
                           "up to the last finished part is saved: say \"continue {name}\" and it goes on from there. "
                           "If runs crash like this again and again, the CPU may have unstable cores (some Intel "
                           "13th and 14th generation CPUs do): see \"Troubleshooting\" at the end of TESTING.md.",
        "broke_off_gone": "Run '{name}' broke off at about {when} and left no reason in its log: the system ended "
                          "the process (for example when memory ran out), or the computer was switched off or "
                          "restarted. Everything up to the last finished part is saved: say \"continue {name}\" "
                          "and it goes on from there.",
        "was_not_running": "Run '{name}' was not running.",
        "downloaded": "Downloaded {id} from the PDB to {path}.",
        "already_there": "{id} was downloaded before; it is in {path}.",
        "download_failed": "Download of {id} failed: {e}",
        "check_problems": "\n\nThe structure check found problems, so there is no run button yet:\n\n{report}\n\n"
                          "Tell me what to do (see \"What to do\" under each problem), or say clearly that I "
                          "should go on despite the problems.",
    },
}


def t(lang: str, key: str, **kw) -> str:
    return TEXT.get(lang, TEXT["en"])[key].format(**kw)


# ---------------------------------------------------------------- runs

# faulthandler, when C code crashes: "Fatal Python error: Segmentation fault" (on Windows also "Windows fatal
# exception: access violation").
_FATAL = re.compile(r"^(?:Fatal Python error|Windows fatal exception): (.+)$")
_STACK = re.compile(r"\(most recent call first\):\s*$")   # faulthandler: a stack (crash or stop signal)
_ENDED = re.compile(r"^Process \d+ ended by itself at ")   # cli._record_how_the_run_ends, at any orderly end


@dataclass
class Runs:
    root: Path                                  # Project folder; runs live in root / "runs".
    procs: dict = field(default_factory=dict)   # pid -> Popen, for runs started by this server

    @property
    def dir(self) -> Path:
        return self.root / "runs"

    def names(self) -> list[str]:
        if not self.dir.exists():
            return []
        found = {p.name for p in self.dir.iterdir() if (p / "run.json").exists()}
        found |= {p.stem for p in self.dir.glob("*.pid")}
        return sorted(found, key=lambda n: -self._mtime(n))

    def _mtime(self, name: str) -> float:
        files = [self.dir / name, *self._logs(name)]
        return max((f.stat().st_mtime for f in files if f.exists()), default=0.0)

    def _logs(self, name: str) -> list[Path]:
        return sorted(self.dir.glob(f"{name}*.log"), key=lambda p: p.stat().st_mtime)

    def pid(self, name: str) -> int | None:
        f = self.dir / f"{name}.pid"
        return int(f.read_text()) if f.exists() else None

    def alive(self, name: str) -> bool:
        pid = self.pid(name)
        if pid is not None:
            if pid in self.procs:
                return self.procs[pid].poll() is None
            if oscompat.pid_alive(pid):
                return True
        # Runs started outside the chat window (for example with nohup) have no pid file.
        target = str(self.dir / name)
        return any(re.search(rf"(--out|--run)\s+\"?\S*{re.escape(target)}\"?(\s|$)", line)
                   or re.search(rf"(--out|--run)\s+\"?runs[/\\]{re.escape(name)}\"?(\s|$)", line)
                   for line in oscompat.process_command_lines())

    def status(self, name: str) -> dict:
        logs = self._logs(name)
        lines = logs[-1].read_text(errors="replace").splitlines()[-300:] if logs else []
        meaningful = [l for l in lines if re.match(
            r"^(Round \d|replica \d+: (minimized|part|\s*\d+%)|enhanced replica|Enhanced sampling|Decision:|"
            r"Loading|Building|Summary|AdaptivePy|error|Traceback|\w*Error)", l)]
        finished = any(l.startswith("Summary") for l in lines)
        failed = any(l.startswith(("Traceback", "error:")) for l in lines)
        running = self.alive(name)
        state = "running" if running else "finished" if finished else "failed" if failed else "stopped"
        info = {"name": name, "state": state, "last": meaningful[-3:], "log": logs[-1].relative_to(self.root).as_posix()
                if logs else None}
        run_dir = self.dir / name
        info["host"] = host()
        info["folder"] = str(run_dir.resolve())
        info["files"] = [{"path": f.as_posix(), "size": (run_dir / f).stat().st_size}
                         for f in output_files(run_dir)] if run_dir.is_dir() else []
        run_json = run_dir / "run.json"
        if run_json.exists():
            d = json.loads(run_json.read_text())
            info["plain_md_ns_per_replica"] = round(sum(d.get("rounds_ns", [])), 6)
            info["replicas"] = d.get("n_replicas")
        return info

    def broke_off(self, name: str) -> dict | None:
        """How a run broke off, when it ended without finishing and without a word to the chat; else None.

        A run that finishes prints "Summary", and one that Python stops with an error tells the chat itself
        (agent.record_failure). Two other ends left the user with a card that only says "stopped": a crash in C
        code (the GPU driver, an unstable CPU core), which the run writes to its log as "Fatal Python error",
        and a process that is gone with no trace at all (ended by the system when memory ran out, or the
        computer lost power). The traces are written by cli._record_how_the_run_ends: a run that ends by itself,
        for whatever reason, writes a last line, so only a log that promises this line and does not have it is a
        run that vanished. A stop signal (the stop button, a shutdown) writes a stack without "Fatal Python
        error" and is not reported here: somebody asked for that stop.
        """
        logs = self._logs(name)
        if not logs:
            return None
        log = logs[-1]
        try:
            with open(log, "rb") as f:
                head = f.read(300).decode("utf-8", errors="replace")
                f.seek(0, os.SEEK_END)
                f.seek(max(0, f.tell() - 65536))   # The end of the log says how the run ended.
                lines = f.read().decode("utf-8", errors="replace").splitlines()
            when = log.stat().st_mtime
        except OSError:
            return None
        if any(l.startswith(("Summary", "Traceback", "error:", "Stopped by the user")) for l in lines):
            return None
        fatal = next((m.group(1).strip() for m in map(_FATAL.match, lines) if m), None)
        if fatal is None and (LAST_LINE_NOTE not in head
                              or any(_ENDED.match(l) or _STACK.search(l) for l in lines)):
            return None   # An older log, a run that ended by itself, or a stop signal.
        if self.alive(name):
            return None
        return {"id": f"{name}#end:{log.name}", "kind": "crash" if fatal else "gone", "detail": fatal or "",
                "when": time.strftime("%Y-%m-%d %H:%M", time.localtime(when))}

    def result_file(self, name: str, rel: str) -> Path | None:
        """A result file of a run, or None if it is not one. Only listed result files can be downloaded."""
        if name not in self.names():
            return None
        run_dir = self.dir / name
        return run_dir / rel if rel in {f.as_posix() for f in output_files(run_dir)} else None

    def launch(self, name: str, argv: list[str], log_suffix: str = "", program: list[str] | None = None) -> int:
        """Start `python -m mdagent <argv>` (or `program`, in tests) as a detached process."""
        self.dir.mkdir(exist_ok=True)
        log = open(self.dir / f"{name}{log_suffix}.log", "ab")
        program = program or [sys.executable, "-u", "-m", "mdagent"]
        proc = subprocess.Popen(
            [*program, *argv], cwd=self.root, stdout=log, env=dict(os.environ, PYTHONUTF8="1"),
            stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL,
            **oscompat.detached(),  # Own process group: closing the page or the server does not stop it.
        )
        log.close()
        self.procs[proc.pid] = proc
        (self.dir / f"{name}.pid").write_text(str(proc.pid))
        return proc.pid

    def stop(self, name: str) -> bool:
        pid = self.pid(name)
        if pid is None or not self.alive(name):
            return False
        logs = self._logs(name)
        if logs and oscompat.WINDOWS:
            # On Linux and macOS the run writes its own stack on SIGTERM (cli._record_how_the_run_ends);
            # taskkill on Windows leaves no trace, so say it here.
            with open(logs[-1], "a", encoding="utf-8") as f:
                f.write(f"\nStopped by the user at {time.strftime('%Y-%m-%d %H:%M:%S')}.\n")
        oscompat.stop_tree(pid)
        return True


# ---------------------------------------------------------------- the assistant

def input_files(root: Path, limit: int = 20) -> list[Path]:
    out = []
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames[:] = [d for d in dirnames if d not in SKIP_DIRS and not d.startswith(".")]
        for f in sorted(filenames):
            if f.lower().endswith(INPUT_SUFFIXES):
                out.append(Path(dirpath, f).relative_to(root))
                if len(out) >= limit:
                    return out
    return out


_summary_cache: dict = {}


def file_summary(root: Path, rel: Path) -> str:
    from .target import pdb_summary

    path = root / rel
    if rel.suffix.lower() not in (".pdb", ".parm7", ".prmtop"):
        return ""
    key = (str(path), path.stat().st_mtime)
    if key not in _summary_cache:
        try:
            _summary_cache[key] = pdb_summary(path)
        except Exception as e:  # A broken file should not stop the chat.
            _summary_cache[key] = f"(could not read: {e})"
    return _summary_cache[key]


@dataclass
class Conversation:
    id: str
    title: str = ""
    created: float = 0.0
    updated: float = 0.0
    history: list = field(default_factory=list)   # [{"role": "user"|"assistant", "text": ...}]
    runs: list = field(default_factory=list)      # Names of runs started in this conversation.
    seen: dict = field(default_factory=dict)      # Run name -> number of its messages already shown here.


CARD_TTL_S = 24 * 3600   # A proposal older than this cannot be confirmed any more.
_CHAT_ID = re.compile(r"[0-9a-f]{6,32}")


class ChatStore:
    """Conversations, one JSON file each in runs/.chats/. They survive a restart of the server.

    The files are the shared record. Several processes may use them at once (the web server, a terminal chat),
    so every change is made with edit(): it reads the file again under a lock, changes it and writes it back.
    `chats` is only a cache of what was read last."""

    def __init__(self, folder: Path):
        self.folder = folder
        self.chats: dict[str, Conversation] = {}
        self._mtime: dict[str, int] = {}
        self._lock = threading.RLock()
        self._refresh()

    def _read(self, f: Path, force: bool = False) -> None:
        """Load a conversation file into the cache. force: read it even if it looks unchanged.

        A file is "unchanged" only by its timestamp and size, and some file systems give every write of one
        second the same timestamp (seen on ext4 with nanosecond fields that do not advance). Two processes that
        write the same chat in the same moment would then hide each other's message, so every read of one named
        chat (find) reads the file, and only the listing of all chats uses the cache.
        """
        try:
            st = f.stat()
            stamp = (st.st_mtime_ns, st.st_size)
            if not force and self._mtime.get(f.stem) == stamp:
                return
            c = Conversation(**json.loads(f.read_text(encoding="utf-8")))
            self.chats[c.id] = c
            self._mtime[c.id] = stamp
        except (OSError, ValueError, TypeError):
            pass  # A broken or half-written file should not stop the chat.

    def _refresh(self) -> None:
        with self._lock:
            if self.folder.exists():
                for f in self.folder.glob("*.json"):
                    self._read(f)

    def list(self) -> list[Conversation]:
        self._refresh()
        return sorted(self.chats.values(), key=lambda c: -c.updated)

    def find(self, chat_id: str | None) -> Conversation | None:
        """The conversation as it is now on disk, or None."""
        if not chat_id or not _CHAT_ID.fullmatch(chat_id):
            return None
        with self._lock:
            self._read(self.folder / f"{chat_id}.json", force=True)
            return self.chats.get(chat_id)

    def create(self) -> Conversation:
        now = time.time()
        c = Conversation(id=uuid.uuid4().hex[:12], created=now, updated=now)
        self.chats[c.id] = c
        return c

    def get(self, chat_id: str | None) -> Conversation:
        return self.find(chat_id) or self.create()

    @contextmanager
    def edit(self, chat_id: str | None):
        """Change a conversation (a new one if chat_id is unknown); it is saved only if something changed."""
        with self._lock, oscompat.file_lock(self.folder / ".lock"):
            c = self.get(chat_id)
            before = json.dumps(c.__dict__, sort_keys=True, default=str)
            new = c.id not in self._mtime
            yield c
            if new or json.dumps(c.__dict__, sort_keys=True, default=str) != before:
                self.save(c)

    def save(self, c: Conversation) -> None:
        with self._lock:
            self.folder.mkdir(parents=True, exist_ok=True)
            c.updated = time.time()
            tmp = self.folder / f"{c.id}.{os.getpid()}.tmp"
            tmp.write_text(json.dumps(c.__dict__, ensure_ascii=False, indent=1), encoding="utf-8")
            tmp.replace(self.folder / f"{c.id}.json")
            self.chats[c.id] = c
            st = (self.folder / f"{c.id}.json").stat()
            self._mtime[c.id] = (st.st_mtime_ns, st.st_size)


def build_prompt(root: Path, runs: Runs, conv: Conversation, message: str) -> str:
    parts = ["Input files (paths relative to the project folder):"]
    for rel in input_files(root):
        summary = file_summary(root, rel)
        parts.append(f"- {rel.as_posix()}" + (f"\n  " + summary.replace("\n", "\n  ") if summary else ""))
    names = runs.names()
    mine = [n for n in names if n in conv.runs]
    parts.append("\nRuns started in this conversation (newest first):")
    parts += [f"- {json.dumps(_for_prompt(runs.status(n)), ensure_ascii=False)}" for n in mine] or ["- none"]
    others = [n for n in names if n not in conv.runs][:20]
    if others:
        parts.append("\nOther runs in this project (from other conversations or the command line); use them only "
                     "if the user names one:")
        parts += [f"- {n}: {runs.status(n)['state']}" for n in others]
    parts.append("\nRecent conversation:")
    parts += [f"{h['role']}: {h['text']}" for h in conv.history[-HISTORY_TURNS:]] or ["(none)"]
    parts.append(f"\nUser's last message:\n{message}")
    return "\n".join(parts)


def _for_prompt(status: dict) -> dict:
    """The run status with the number of each kind of result file instead of every file name,
    so that the prompt stays short (a long run has dozens of trajectory files)."""
    from .outputs import OUTPUTS

    paths = [Path(f["path"]) for f in status.get("files", [])]
    kinds = {pattern: sum(1 for p in paths if p.match(pattern)) for pattern, _ in OUTPUTS}
    return {**status, "files": {k: n for k, n in kinds.items() if n}}


def _clean_name(name: str | None, existing: list[str]) -> str:
    base = re.sub(r"[^a-z0-9_-]+", "-", (name or "run").lower()).strip("-")[:40] or "run"
    candidate, i = base, 2
    while candidate in existing:
        candidate, i = f"{base}-{i}", i + 1
    return candidate


class CheckProblems(Exception):
    """The structure check found problems, and the user has not accepted them."""

    def __init__(self, report: str):
        super().__init__(report)
        self.report = report


@dataclass
class Assistant:
    root: Path
    backend: str
    runs: Runs
    store: ChatStore | None = None
    pending: dict = field(default_factory=dict)   # card id -> card
    call: object = backends.call                  # Replaced in tests.
    ui: str = "web"                               # "web" or "terminal": how the user confirms a proposal.
    lock: threading.Lock = field(default_factory=threading.Lock)
    # Marks the entries this process wrote, so that a terminal shows only what came from elsewhere.
    origin: str = field(default_factory=lambda: uuid.uuid4().hex[:8])

    def __post_init__(self):
        if self.store is None:
            self.store = ChatStore(self.runs.dir / ".chats")

    def sync(self, chat_id: str | None, lang: str = "zh") -> list[dict]:
        """Add new messages from this conversation's runs to its history, and return them."""
        if self.store.find(chat_id) is None:
            return []
        with self.lock, self.store.edit(chat_id) as conv:
            new = []
            for name in conv.runs:
                msgs = read_messages(self.runs.dir / name)
                for i in range(conv.seen.get(name, 0), len(msgs)):
                    m = msgs[i]
                    text = f"[{name}] " + (m.get(lang) or m.get("en") or "")
                    # The id lets the page show each message once, even if it also arrives with the history.
                    new.append({"role": "assistant", "text": text, "run": name, "kind": m.get("kind", "info"),
                                "id": f"{name}#{i}"})
                conv.seen[name] = len(msgs)
                # A run that crashed or vanished cannot say so itself: say it here, once for each of its logs.
                end = self.runs.broke_off(name)
                if end and not any(h.get("id") == end["id"] for h in conv.history):
                    new.append({"role": "assistant", "run": name, "kind": "suggestion", "id": end["id"],
                                "text": f"[{name}] " + t(lang, "broke_off_" + end["kind"], name=name,
                                                         when=end["when"], detail=end["detail"])})
            conv.history += new
            return new

    def message(self, text: str, lang: str = "zh", chat_id: str | None = None) -> dict:
        self.sync(chat_id, lang)  # The model sees what the runs said before the user's message.
        with self.lock, self.store.edit(chat_id) as conv:
            prompt = self._prompt(conv, text)
            conv.history.append({"role": "user", "text": text, "via": self.origin})
            if not conv.title:
                conv.title = text.strip().splitlines()[0][:40]
        try:
            action = self.call(self.backend, SYSTEM, prompt, ChatAction)
            notes = self._fetch(action.fetch_pdb_ids, lang)
            if notes:  # Ask again, now with the downloaded files in the list.
                prompt = self._prompt(conv, text) + "\n\nAuto-MD note: " + " ".join(notes)
                action = self.call(self.backend, SYSTEM, prompt, ChatAction)
            reply, card = action.reply, None
            if notes:
                reply = "\n".join(notes) + "\n\n" + reply
            try:
                card = self._card(action, lang)
            except CheckProblems as e:
                reply += t(lang, "check_problems", report=e.report)
            except (ValueError, SystemExit) as e:
                reply += t(lang, "cannot_use", e=e)
        except Exception as e:
            reply, card = t(lang, "backend_failed", e=e), None
        with self.lock, self.store.edit(conv.id) as conv:
            entry = {"role": "assistant", "text": reply, "via": self.origin}
            if card:
                card.update(chat=conv.id, created=time.time())
                self.pending[card["id"]] = card
                entry["card"] = card   # Saved, so that another device or the terminal can confirm it.
            conv.history.append(entry)
        return {"reply": reply, "card": card, "chat": conv.id, "title": conv.title}

    def _prompt(self, conv: Conversation, text: str) -> str:
        how = ("Interface: terminal. The user confirms a proposal by typing y; there is no button."
               if self.ui == "terminal" else "Interface: web page. The user confirms a proposal with a button.")
        return how + "\n\n" + build_prompt(self.root, self.runs, conv, text)

    def _fetch(self, ids: list[str], lang: str) -> list[str]:
        """Download the requested PDB files. Returns one note per ID (empty if nothing was asked)."""
        from .fetch import fetch_pdb

        notes = []
        for pdb_id in ids[:5]:
            try:
                path, new = fetch_pdb(pdb_id, self.root)
                rel = path.relative_to(self.root).as_posix()
                notes.append(t(lang, "downloaded" if new else "already_there", id=pdb_id.upper(), path=rel))
            except ValueError as e:
                notes.append(t(lang, "download_failed", id=pdb_id, e=e))
        return notes

    def _card(self, a: ChatAction, lang: str = "zh") -> dict | None:
        from .cli import build_parser

        names = self.runs.names()
        if a.action == "plan_run":
            if a.plan is None:
                raise ValueError(t(lang, "no_settings"))
            if a.plan.questions:
                return None
            name = _clean_name(a.run_name, names + [p.name for p in self.runs.dir.glob("*")]
                               if self.runs.dir.exists() else names)
            if a.plan.sequence:
                from .peptide import parse_sequence

                parse_sequence(a.plan.sequence)   # a clear reason if the sequence cannot be built
                a.pdb = a.prmtop = a.inpcrd = None
            argv = to_argv(a.plan, a.pdb, f"runs/{name}", prmtop=a.prmtop, inpcrd=a.inpcrd)
            for f in [a.pdb, a.prmtop, a.inpcrd]:
                if f and not (self.root / f).exists():
                    raise ValueError(t(lang, "file_missing", f=f))
            try:
                build_parser().parse_args(argv)  # The same checks as the command line.
            except SystemExit:
                raise ValueError(t(lang, "invalid"))
            if a.plan.target_kind == "distance" and a.pdb:
                import mdtraj as md

                from .observables import distance_atoms, parse_distances

                distance_atoms(md.load_topology(str(self.root / a.pdb)), parse_distances(a.plan.distances))
            if a.plan.target_kind == "backbone" and a.pdb:
                import mdtraj as md

                from .basins import dihedral_atoms, parse_sets, residue_sets
                from .target import Target, parse_residue_spec, resolve_target

                top = md.load_topology(str(self.root / a.pdb))
                if a.plan.backbone:
                    for s in parse_sets(a.plan.backbone):
                        dihedral_atoms(top, s)   # The user named these items: every atom must be there.
                elif a.plan.residues:
                    keys = resolve_target(Target(residues=parse_residue_spec(a.plan.residues)), self.root / a.pdb)
                    found, why = [], []
                    for s in parse_sets(residue_sets(keys)):
                        try:
                            dihedral_atoms(top, s)
                            found.append(s)
                        except ValueError as e:
                            why.append(str(e))
                    if not found:
                        raise ValueError("; ".join(why) or "no residue with phi and psi")
            if a.plan.target_kind == "change" and a.pdb:
                from .cli import _check_events
                from .observables import parse_events

                _check_events(parse_events(a.plan.observe), self.root / a.pdb)
            check_text = None
            n_residues = None
            if a.plan.sequence:
                from .peptide import parse_sequence as _parse

                n_residues = len(_parse(a.plan.sequence).residues)
                check_text = ("Built from the sequence " + a.plan.sequence + ": no structure file and no reference-"
                              "sequence check needed.")
            if a.pdb and not a.prmtop:
                from .check import check_structure

                chains = [c.strip() for c in (a.plan.chains or "").split(",") if c.strip()] or None
                check = check_structure(self.root / a.pdb, chains=chains, keep_tags=bool(a.plan.keep_tags),
                                        uniprot=a.plan.uniprot, root=self.root)
                check_text = check.report()
                n_residues = check.n_residues
                if not check.clean and not a.plan.accept_problems:
                    raise CheckProblems(check_text)
                if a.plan.termini and a.plan.termini != "auto":   # as the command line says it (cli._structure_check)
                    check_text += (f"\n  note: chain ends: --termini {a.plan.termini} replaces the suggestion above."
                                   + {"charged": " Both ends stay charged (NH3+, COO-).",
                                      "capped": " Both ends get neutral ACE/NME caps."}.get(a.plan.termini, ""))
            changed = [f"{n} = {getattr(a.plan, n)}" for n, _ in FLAGS + SWITCHES
                       if getattr(a.plan, n) not in (None, False)]
            from .advice import plan_notes

            notes = [n.text(lang) for n in plan_notes(
                forcefield=a.plan.forcefield, target_kind=a.plan.target_kind, sequence=a.plan.sequence,
                n_residues=n_residues, prepared=bool(a.prmtop), precision_level=a.plan.precision_level,
                numeric_precision=a.plan.numeric_precision)]
            save_to = self._save_folder(a.save_dir, name, lang)
            return {"id": uuid.uuid4().hex, "kind": "start", "name": name, "argv": argv,
                    "text": t(lang, "card_start", name=name), "changed": changed, "check": check_text,
                    "notes": notes,
                    "save_to": str(save_to), "save_text": t(lang, "save_where", path=save_to),
                    "command": "python -m mdagent " + " ".join(shlex.quote(x) for x in argv)}
        if a.action in ("stop", "resume"):
            if a.run_name not in names:
                raise ValueError(t(lang, "no_run", name=a.run_name))
            alive = self.runs.alive(a.run_name)
            if a.action == "stop" and not alive:
                raise ValueError(t(lang, "not_running", name=a.run_name))
            if a.action == "resume" and alive:
                raise ValueError(t(lang, "still_running", name=a.run_name))
            text = t(lang, "card_stop" if a.action == "stop" else "card_resume", name=a.run_name)
            card = {"id": uuid.uuid4().hex, "kind": a.action, "name": a.run_name, "text": text}
            if a.action == "resume":
                argv = ["resume", "--run", f"runs/{a.run_name}"]
                changed = []
                if a.resume_enhanced_sampling:
                    argv.append("--enhanced-sampling")
                    changed.append("enhanced sampling = on")
                if a.resume_max_ns is not None:
                    argv += ["--max-ns", f"{a.resume_max_ns:g}"]
                    changed.append(f"max_ns = {a.resume_max_ns:g}")
                if a.resume_replicas is not None:
                    argv += ["--replicas", str(a.resume_replicas)]
                    changed.append(f"replicas = {a.resume_replicas}")
                if a.resume_enhanced_ns is not None:
                    argv += ["--enhanced-ns", f"{a.resume_enhanced_ns:g}"]
                    changed.append(f"enhanced_ns = {a.resume_enhanced_ns:g}")
                card.update(argv=argv, changed=changed,
                            command="python -m mdagent " + " ".join(shlex.quote(x) for x in argv))
            return card
        return None

    def _save_folder(self, save_dir: str | None, name: str, lang: str) -> Path:
        """The folder where the run's files will be. With save_dir, <save_dir>/<name>; runs/<name> then links to it."""
        default = self.runs.dir / name
        if not save_dir:
            return default.resolve()
        base = Path(os.path.expanduser(save_dir.strip()))
        if not base.is_absolute():
            base = self.root / base
        target = (base / name).resolve()
        if target == default.resolve():
            return target
        if target.exists() and (not target.is_dir() or any(target.iterdir())):
            raise ValueError(t(lang, "save_exists", path=target))
        probe = target
        while not probe.exists():
            probe = probe.parent
        if not os.access(probe, os.W_OK):
            raise ValueError(t(lang, "save_not_writable", path=probe))
        return target

    def _make_save_link(self, card: dict, lang: str) -> str | None:
        """Create the chosen folder and the link runs/<name> to it. Returns an error message, or None."""
        target, link = Path(card.get("save_to", "")), self.runs.dir / card["name"]
        if not card.get("save_to") or target == link.resolve():
            return None
        try:
            target.mkdir(parents=True, exist_ok=True)
            self.runs.dir.mkdir(exist_ok=True)
            oscompat.link_dir(link, target)
        except OSError as e:
            return t(lang, "save_failed", path=target, e=e)
        return None

    def _answer_card(self, card_id: str, chat_id: str | None, answer: str) -> tuple[dict | None, str | None]:
        """Mark a proposal as answered ("yes" or "no") in its saved conversation, once.

        Returns (card, None), or (None, reason) when it cannot be answered: already answered elsewhere, too old,
        or unknown. The mark is made under the file lock, so two places cannot both start the same run."""
        with self.lock:
            memory = self.pending.pop(card_id, None)
        chat_id = (memory or {}).get("chat") or chat_id
        chats = [chat_id] if chat_id else [c.id for c in self.store.list()]
        for cid in chats:
            if self.store.find(cid) is None:
                continue
            with self.store.edit(cid) as conv:
                for h in conv.history:
                    card = h.get("card")
                    if not card or card.get("id") != card_id:
                        continue
                    if card.get("used"):
                        return None, "already_answered"
                    if time.time() - card.get("created", 0) > CARD_TTL_S:
                        return None, "expired"
                    card["used"] = answer
                    return dict(card), None
        return (memory, None) if memory else (None, "expired")

    def decline(self, card_id: str, chat_id: str | None = None) -> None:
        self._answer_card(card_id, chat_id, "no")

    def confirm(self, card_id: str, lang: str = "zh", chat_id: str | None = None) -> str:
        card, why = self._answer_card(card_id, chat_id, "yes")
        if card is None:
            return t(lang, why)
        name = card["name"]
        if card["kind"] == "start" and (name in self.runs.names() or (self.runs.dir / name).exists()):
            return t(lang, "already_answered")   # The run exists already: started from another place.
        if card["kind"] == "resume" and self.runs.alive(name):
            return t(lang, "still_running", name=name)
        conv_id = card.get("chat")
        if card["kind"] == "start":
            error = self._make_save_link(card, lang)
            if error:
                return error
            pid = self.runs.launch(name, card["argv"])
            msg = t(lang, "started_terminal" if self.ui == "terminal" else "started", name=name, pid=pid, host=host(), folder=(self.runs.dir / name).resolve())
        elif card["kind"] == "resume":
            argv = card.get("argv") or ["resume", "--run", f"runs/{name}"]
            pid = self.runs.launch(name, argv, log_suffix=f".resume-{int(time.time())}")
            msg = t(lang, "resumed", name=name, pid=pid)
        else:
            msg = t(lang, "stopped", name=name) if self.runs.stop(name) else t(lang, "was_not_running", name=name)
        with self.lock, self.store.edit(conv_id) as conv:
            if name not in conv.runs:
                conv.runs.append(name)
                # A new run: all its messages. A run stopped or resumed here: only messages from now on.
                conv.seen[name] = 0 if card["kind"] == "start" else len(read_messages(self.runs.dir / name))
            conv.history.append({"role": "assistant", "text": msg, "via": self.origin})
        return msg


# ---------------------------------------------------------------- web server

PAGE = (Path(__file__).parent / "chat_page.html")


def _lang(body: dict) -> str:
    return "en" if body.get("lang") == "en" else "zh"


COOKIE = "mdagent_access"


def access_code(root: Path) -> str:
    """The access code for other devices: random, kept in runs/.chats/access_code (delete it for a new one)."""
    path = root / "runs" / ".chats" / "access_code"
    try:
        code = path.read_text().strip()
        if len(code) >= 16:
            return code
    except OSError:
        pass
    code = secrets.token_urlsafe(18)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(code + "\n")
    try:
        path.chmod(0o600)
    except OSError:
        pass
    return code


def network_address() -> str:
    """This computer's address in the local network (no packet is sent)."""
    try:
        with socket.socket(socket.AF_INET, socket.SOCK_DGRAM) as sock:
            sock.connect(("192.0.2.1", 9))      # a documentation address; connect() on UDP only picks a route
            return sock.getsockname()[0]
    except OSError:
        return socket.gethostbyname(socket.gethostname())


def ssh_session() -> dict | None:
    """The SSH login this program runs in (SSH sets SSH_CONNECTION="client port server port"), or None."""
    parts = os.environ.get("SSH_CONNECTION", "").split()
    return {"client": parts[0], "server": parts[2], "port": parts[3]} if len(parts) == 4 else None


def ssh_forward_command(port: int) -> str | None:
    """The command to run on the laptop so that http://localhost:<port> there reaches this server."""
    s = ssh_session()
    if s is None:
        return None
    import getpass

    server = f"[{s['server']}]" if ":" in s["server"] else s["server"]
    extra = "" if s["port"] == "22" else f" -p {s['port']}"
    return f"ssh -N -L {port}:localhost:{port}{extra} {getpass.getuser()}@{server}"


def has_screen() -> bool:
    """A browser can open on this computer: not an SSH login, and on Linux a graphical display."""
    if ssh_session():
        return False
    return os.name == "nt" or sys.platform == "darwin" or bool(os.environ.get("DISPLAY") or
                                                               os.environ.get("WAYLAND_DISPLAY"))


def print_ssh_access(port: int, say=print) -> None:
    command = ssh_forward_command(port)
    if not command:
        return
    say(f"""
You are logged in through SSH, so http://localhost:{port} on your laptop does not reach this server.
On the laptop, open a new terminal window, run this command and keep the window open:
  {command}
Then open http://localhost:{port} in the laptop's browser. If the address in the command does not work, use the
host name you normally use with ssh. Or start again with --network (laptop in the same network) or --tunnel
(from anywhere): then the link works directly.
你是通过 SSH 登录这台服务器的，所以在笔记本上打开 http://localhost:{port} 连不到这里。
请在笔记本上新开一个终端窗口，运行上面这条命令，并保持窗口开着；然后在笔记本的浏览器里打开 http://localhost:{port}。
如果命令里的地址不通，换成你平时 ssh 用的主机名。也可以加 --network（笔记本和服务器在同一网络）
或 --tunnel（任何地方）重新启动，那样终端里显示的链接可以直接打开。
""")


def is_local(address: str) -> bool:
    try:
        return ipaddress.ip_address(address.split("%")[0]).is_loopback
    except ValueError:
        return False


def qr_svg(text: str) -> str | None:
    """The text as a QR code (SVG), or None when the qrcode package is missing."""
    try:
        import qrcode
        import qrcode.image.svg
    except ImportError:
        return None
    image = qrcode.make(text, image_factory=qrcode.image.svg.SvgPathImage, box_size=10, border=2)
    return image.to_string(encoding="unicode")


def qr_text(text: str) -> str | None:
    """The text as a QR code drawn with characters, for the terminal, or None without the qrcode package."""
    try:
        import io

        import qrcode
    except ImportError:
        return None
    code = qrcode.QRCode(border=2)
    code.add_data(text)
    out = io.StringIO()
    code.print_ascii(out=out, invert=True)
    return out.getvalue()


FORBIDDEN_PAGE = """<!doctype html><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Auto-MD</title><body style="font-family:system-ui,sans-serif;max-width:32em;margin:3em auto;padding:0 16px">
<h2>Auto-MD</h2>
<p>需要访问链接。请打开运行 Auto-MD 的电脑终端里显示的链接，或者扫描那里的二维码。</p>
<p>This page needs the access link. Open the link shown in the terminal of the computer that runs Auto-MD, or scan
the QR code there.</p></body>"""


PROXY_HEADERS = ("Cf-Connecting-Ip", "Cf-Ray", "Cf-Visitor", "X-Forwarded-For", "X-Forwarded-Proto", "X-Real-Ip",
                 "Forwarded")


def through_proxy(headers) -> bool:
    """The request came through a tunnel or proxy (Cloudflare, nginx ...), so it is from another device."""
    return any(headers.get(h) for h in PROXY_HEADERS)


def https_proxy(headers) -> bool:
    return "https" in (headers.get("Cf-Visitor") or "") or (headers.get("X-Forwarded-Proto") or "") == "https"


def make_handler(assistant: Assistant, code: str | None = None, link: str | None = None):
    """code: the access code that other devices need (None: only this computer can connect)."""
    class Handler(BaseHTTPRequestHandler):
        access_link = link   # serve() sets the tunnel link here when there is one.

        def log_message(self, *args):  # Keep the terminal quiet.
            pass

        def _send(self, code: int, body: bytes, ctype: str):
            self.send_response(code)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def _attachment(self, ctype: str, filename: str, length: int | None = None):
            self.send_response(200)
            self.send_header("Content-Type", ctype)
            self.send_header("Content-Disposition", f"attachment; filename*=UTF-8''{quote(filename)}")
            if length is not None:
                self.send_header("Content-Length", str(length))
            self.end_headers()

        def _send_file(self, path: Path, filename: str):
            # A trajectory can still grow while it is sent: send the size it had at the start.
            left = path.stat().st_size
            self._attachment("application/octet-stream", filename, left)
            try:
                with open(path, "rb") as f:
                    while left > 0:
                        block = f.read(min(left, 1 << 20))
                        if not block:
                            break
                        self.wfile.write(block)
                        left -= len(block)
            except (BrokenPipeError, ConnectionResetError):
                pass  # The user cancelled the download.

        def _send_zip(self, run_dir: Path, name: str):
            # All result files, uncompressed (trajectories do not compress well), streamed as they are read.
            # Without a length, the browser reads until the server closes the connection (HTTP/1.0).
            self._attachment("application/zip", f"{name}.zip")
            try:
                with zipfile.ZipFile(self.wfile, "w", zipfile.ZIP_STORED, allowZip64=True) as z:
                    for rel in output_files(run_dir):
                        z.write(run_dir / rel, f"{name}/{rel.as_posix()}")
            except (BrokenPipeError, ConnectionResetError):
                pass

        def _json(self, data, code=200):
            self._send(code, json.dumps(data, ensure_ascii=False).encode(), "application/json; charset=utf-8")

        def _allowed(self, query_code: str = "") -> bool:
            """This computer always; another device only with the access code (link or cookie).
            A request through a tunnel or proxy also comes from 127.0.0.1; its forwarding headers show that it
            comes from another device."""
            if is_local(self.client_address[0]) and not through_proxy(self.headers):
                return True
            if code is None:
                return False
            from http.cookies import SimpleCookie

            jar = SimpleCookie(self.headers.get("Cookie", ""))
            given = query_code or (jar[COOKIE].value if COOKIE in jar else "")
            return bool(given) and hmac.compare_digest(given.encode(), code.encode())

        def _forbidden(self):
            self._send(403, FORBIDDEN_PAGE.encode(), "text/html; charset=utf-8")

        def do_GET(self):
            from urllib.parse import parse_qs, urlparse

            url = urlparse(self.path)
            q = {k: v[0] for k, v in parse_qs(url.query).items()}
            if not self._allowed(q.get("code", "") if url.path == "/" else ""):
                self._forbidden()
                return
            if url.path == "/" and "code" in q:
                # Keep the code in a cookie and take it out of the address bar.
                self.send_response(303)
                secure = "; Secure" if https_proxy(self.headers) else ""
                self.send_header("Set-Cookie", f"{COOKIE}={q['code']}; Path=/; HttpOnly; SameSite=Lax; "
                                               f"Max-Age=31536000{secure}")
                self.send_header("Location", "/")
                self.send_header("Content-Length", "0")
                self.end_headers()
            elif url.path == "/":
                self._send(200, PAGE.read_bytes(), "text/html; charset=utf-8")
            elif url.path == "/api/access":
                self._json({"open": code is not None, "link": self.access_link,
                            "qr": qr_svg(self.access_link) if self.access_link else None})
            elif url.path == "/api/chats":
                self._json([{"id": c.id, "title": c.title, "updated": c.updated, "runs": c.runs}
                            for c in assistant.store.list() if c.history])
            elif url.path == "/api/history":
                # The page asks every few seconds for the entries after the ones it has (`after`), so a message
                # typed on another device or in the terminal, and messages from runs, appear on every device.
                chat = q.get("chat") or None
                if chat:
                    assistant.sync(chat, "en" if q.get("lang") == "en" else "zh")
                c = assistant.store.find(chat)
                history = c.history if c else []
                try:
                    after = max(0, int(q.get("after", "0")))
                except ValueError:
                    after = 0
                self._json({"history": history[after:], "total": len(history), "backend": assistant.backend,
                            "chat": c.id if c else None, "title": c.title if c else "",
                            "answered": [h["card"]["id"] for h in history if h.get("card", {}).get("used")]})
            elif url.path == "/api/file":
                name, rel = q.get("run", ""), q.get("path", "")
                path = assistant.runs.result_file(name, rel)
                if path is None:
                    self._send(404, b"not found", "text/plain")
                else:
                    self._send_file(path, f"{name}_{rel.replace('/', '_')}")
            elif url.path == "/api/download":
                name = q.get("run", "")
                if name not in assistant.runs.names():
                    self._send(404, b"not found", "text/plain")
                else:
                    self._send_zip(assistant.runs.dir / name, name)
            elif url.path == "/api/sync":
                self._json(assistant.sync(q.get("chat") or None, "en" if q.get("lang") == "en" else "zh"))
            elif url.path == "/api/runs":
                names = assistant.runs.names()
                if q.get("all") != "1":
                    c = assistant.store.find(q.get("chat"))
                    names = [n for n in names if c and n in c.runs]
                self._json([assistant.runs.status(n) for n in names])
            else:
                self._send(404, b"not found", "text/plain")

        def do_POST(self):
            if not self._allowed():
                self._forbidden()
                return
            length = int(self.headers.get("Content-Length", 0))
            body = json.loads(self.rfile.read(length) or b"{}")
            if self.path == "/api/chat":
                self._json(assistant.message(str(body.get("text", "")), _lang(body), body.get("chat") or None))
            elif self.path == "/api/confirm":
                self._json({"reply": assistant.confirm(str(body.get("id", "")), _lang(body),
                                                       str(body.get("chat") or "") or None)})
            else:
                self._send(404, b"not found", "text/plain")

    return Handler


def print_network_access(link: str) -> None:
    print("\nOther devices in the same network (phone, tablet, another computer) can open the chat with this link")
    print("(同一网络里的手机、平板或其他电脑可以用这个链接打开对话)：")
    print("  " + link)
    drawing = qr_text(link)
    if drawing:
        print(drawing)
    print("Anyone with this link can use the chat and start or stop runs. Use it only in a network you trust: the")
    print("connection is not encrypted. For a new code, delete runs/.chats/access_code and start again.")
    print("有这个链接的人都能使用对话、启动或停止运行。只在你信任的网络里使用：连接没有加密。")
    print("要换一个新口令，删除 runs/.chats/access_code 后重新启动。\n")


def print_tunnel_access(link: str) -> None:
    print("\nFrom anywhere (also a phone on mobile data), open the chat with this link")
    print("（在任何地方，包括用手机流量，都可以用这个链接打开对话）：")
    print("  " + link)
    drawing = qr_text(link)
    if drawing:
        print(drawing)
    print("The link goes through Cloudflare (HTTPS). Anyone with the whole link can use the chat and start or stop")
    print("runs, so do not share it. The address changes at every start. For a new access code, delete")
    print("runs/.chats/access_code and start again. Large downloads (trajectories) can be slow through the tunnel.")
    print("链接经过 Cloudflare 转发（HTTPS 加密）。拿到完整链接的人都能使用对话、启动或停止运行，所以不要外传。")
    print("每次启动，地址都会变。要换访问口令，删除 runs/.chats/access_code 后重新启动。")
    print("通过隧道下载大文件（轨迹）可能较慢。\n")


class ChatServer(ThreadingHTTPServer):
    # On Windows, SO_REUSEADDR would let this server silently share a port that another program listens on.
    allow_reuse_address = not oscompat.WINDOWS


class WebPage:
    """The chat web server, running in a background thread, and its tunnel. stop() ends both."""

    def __init__(self, server: ChatServer, opened=None):
        self.server, self.tunnel = server, opened
        threading.Thread(target=server.serve_forever, daemon=True).start()

    def stop(self) -> None:
        self.server.shutdown()
        self.server.server_close()
        if self.tunnel:
            self.tunnel.stop()


def open_page(root: Path, backend: str, port: int, network: bool = False, tunnel: bool = False,
              assistant: Assistant | None = None, say=print) -> tuple[ChatServer, object]:
    """Create the chat server (not yet serving) and, with tunnel, the Cloudflare tunnel; print the links.
    network: also accept other devices in the local network (phone, another computer), with an access code.
    tunnel: also open the page from anywhere through a Cloudflare quick tunnel (tunnel.py), with the access code.
    Raises SystemExit with a clear message when the port is in use."""
    assistant = assistant or Assistant(root=root, backend=backend, runs=Runs(root))
    code = access_code(root) if (network or tunnel) else None
    link = f"http://{network_address()}:{port}/?code={code}" if network else None
    handler = make_handler(assistant, code, link)
    try:
        server = ChatServer(("0.0.0.0" if network else "127.0.0.1", port), handler)
    except OSError as e:
        # Windows reports a busy port as WSAEADDRINUSE (10048) or, for an exclusive one, WSAEACCES (10013).
        if e.errno not in (errno.EADDRINUSE, errno.EACCES) and getattr(e, "winerror", None) not in (10048, 10013):
            raise
        how = "close the window it runs in." if oscompat.WINDOWS else "with: pkill -f 'mdagent (chat|start)'"
        raise SystemExit(
            f"error: port {port} is already in use. An older chat server is probably still running.\n"
            f"  Stop it with Ctrl+C in its terminal, or {how}\n"
            f"  Running simulations are not affected. Or start this one on another port: --port {port + 1}")
    say(f"Auto-MD chat window: http://localhost:{port}  (language model backend: {backend})")
    if not network and not tunnel:
        print_ssh_access(port, say)
    if network:
        print_network_access(link)
    opened = None
    if tunnel:
        from .tunnel import Tunnel

        say("Opening a Cloudflare tunnel (开启 Cloudflare 隧道) ...")
        try:
            opened = Tunnel(port, say=say)
            handler.access_link = f"{opened.url}/?code={code}"   # The "Open on phone" button shows this link.
            print_tunnel_access(handler.access_link)
        except Exception as e:
            say(f"The tunnel could not be opened (隧道没有打开): {e}\n"
                "The page still works on this computer" + (" and in the local network." if network else "."))
    return server, opened


def serve(root: Path, backend: str, port: int, open_browser: bool = True, network: bool = False,
          tunnel: bool = False) -> None:
    backend = backends.choose(backend)
    server, opened = open_page(root, backend, port, network, tunnel)
    print("Runs keep going when you close the page or stop this server (Ctrl+C).")
    if open_browser and has_screen():   # On a server reached by SSH, a browser would open on the server.
        import webbrowser
        webbrowser.open(f"http://localhost:{port}")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nChat server stopped. Running simulations go on.")
    finally:
        if opened:
            opened.stop()

"""Benchmark of the language-model step: one sentence in the chat -> the settings form (preregistration section 6).

The language model makes no numerical decision. It only fills the fixed form (`chat.ChatAction`, with `llm.RunPlan`)
from what the user writes. This benchmark measures how well it does that, through the same path as the chat: a
fresh project folder per request, `chat.Assistant.message`, and the same checks that make a proposal card.

Cases are JSON lines, written by people who did not develop Auto-MD:

    {"id": "c01", "request": "...", "lang": "zh", "category": "complete",
     "files": ["tests/data/181L.pdb"],
     "expect": {"action": "plan_run", "plan.target_kind": "backbone", "plan.allocation": "projection",
                "plan.allow": "stop_early,add_replicas", "valid": true}}

`expect` lists only the fields that matter for the request; every other field is free. Keys are dotted paths into
the model's answer. Two keys are special: "asks" (true: the answer asks a question instead of guessing, that is
plan.questions is not empty or the action is "answer") and "valid" (true: the answer became a proposal card, so it
passes the command-line checks). Strings are compared without case, and comma lists as sets; numbers within 1e-6.
Categories (free text) are summarized separately, for example complete, missing_info, unsupported, defaults.
"""

from __future__ import annotations

import json
import shutil
import tempfile
import time
from pathlib import Path


def load_cases(path) -> list[dict]:
    cases = []
    for n, line in enumerate(Path(path).read_text(encoding="utf-8").splitlines(), 1):
        if line.strip() and not line.lstrip().startswith("#"):
            c = json.loads(line)
            if "request" not in c or "expect" not in c:
                raise ValueError(f"{path}:{n}: a case needs 'request' and 'expect'")
            c.setdefault("id", f"case{n}")
            cases.append(c)
    return cases


def _get(d: dict, path: str):
    for part in path.split("."):
        if not isinstance(d, dict) or part not in d:
            return None
        d = d[part]
    return d


def _norm(x):
    if isinstance(x, str):
        parts = [p.strip().casefold() for p in x.split(",")]
        return frozenset(parts) if len(parts) > 1 else parts[0]
    if isinstance(x, (list, tuple)):
        return frozenset(_norm(v) for v in x)
    return x


def same(expected, got) -> bool:
    if expected is None or got is None:
        return expected is None and (got is None or got == [] or got == "")
    if isinstance(expected, bool) or isinstance(got, bool):
        return expected is got or expected == got
    if isinstance(expected, (int, float)) and isinstance(got, (int, float)):
        return abs(expected - got) <= 1e-6 * max(1.0, abs(expected))
    return _norm(expected) == _norm(got)


def score(case: dict, answer: dict | None, card: dict | None) -> dict:
    """Field by field: expected, got, ok. `answer` is the model's ChatAction as a dict (None if the call failed)."""
    fields = {}
    for key, want in case["expect"].items():
        if key == "asks":
            got = bool(answer) and (answer.get("action") == "answer" or bool(_get(answer, "plan.questions")))
        elif key == "valid":
            got = card is not None
        else:
            got = _get(answer or {}, key)
        fields[key] = {"expected": want, "got": got, "ok": same(want, got)}
    return {"fields": fields, "all_ok": all(f["ok"] for f in fields.values())}


def run_case(case: dict, backend: str, source_root: Path, call=None) -> dict:
    """One request through the chat path, in a fresh project folder (so that no earlier run or chat leaks in)."""
    from . import backends
    from .chat import Assistant, Runs

    call = call or backends.call
    answers = []

    def recording(*args, **kwargs):
        a = call(*args, **kwargs)
        answers.append(a)
        return a

    with tempfile.TemporaryDirectory(prefix="automd-bench-") as tmp:
        root = Path(tmp)
        for rel in case.get("files", []):
            dst = root / rel
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source_root / rel, dst)
        assistant = Assistant(root, backend, Runs(root), call=recording)
        t0 = time.time()
        out = assistant.message(case["request"], case.get("lang", "zh"))
        seconds = time.time() - t0
    answer = answers[-1].model_dump() if answers else None
    res = score(case, answer, out.get("card"))
    return {"id": case["id"], "category": case.get("category", ""), "request": case["request"],
            "reply": out.get("reply", ""), "answer": answer, "card": bool(out.get("card")), "calls": len(answers),
            "seconds": round(seconds, 1), **res}


def summarize(results: list[dict]) -> dict:
    n = len(results) or 1
    fields, cats = {}, {}
    for r in results:
        for k, f in r["fields"].items():
            fields.setdefault(k, []).append(f["ok"])
        cats.setdefault(r["category"] or "-", []).append(r["all_ok"])
    return {"cases": len(results), "whole_form_accuracy": sum(r["all_ok"] for r in results) / n,
            "field_accuracy": {k: sum(v) / len(v) for k, v in sorted(fields.items())},
            "field_counts": {k: len(v) for k, v in sorted(fields.items())},
            "by_category": {k: {"cases": len(v), "whole_form_accuracy": sum(v) / len(v)} for k, v in cats.items()},
            "median_seconds": sorted(r["seconds"] for r in results)[len(results) // 2] if results else 0.0}


def markdown(res: dict) -> str:
    s = res["summary"]
    L = [f"# Translation benchmark: {res['backend']}", "",
         f"Written {time.strftime('%Y-%m-%d %H:%M')}. Cases: {s['cases']} from {res['cases_file']}.", "",
         f"- Whole form right: **{s['whole_form_accuracy']:.0%}**",
         f"- Median time per request: {s['median_seconds']:g} s", "", "| Category | Cases | Whole form right |",
         "|---|---|---|"]
    L += [f"| {k} | {v['cases']} | {v['whole_form_accuracy']:.0%} |" for k, v in s["by_category"].items()]
    L += ["", "| Field | Cases | Right |", "|---|---|---|"]
    L += [f"| {k} | {s['field_counts'][k]} | {v:.0%} |" for k, v in s["field_accuracy"].items()]
    wrong = [r for r in res["results"] if not r["all_ok"]]
    if wrong:
        L += ["", "## Wrong answers", ""]
        for r in wrong:
            bad = "; ".join(f"{k}: expected {f['expected']!r}, got {f['got']!r}" for k, f in r["fields"].items()
                            if not f["ok"])
            L.append(f"- **{r['id']}** ({r['category']}): {bad}")
    return "\n".join(L) + "\n"


def run(cases_file, backend: str, source_root=".", out_dir=None, call=None) -> dict:
    cases = load_cases(cases_file)
    results = [run_case(c, backend, Path(source_root), call) for c in cases]
    res = {"backend": backend, "cases_file": str(cases_file), "results": results, "summary": summarize(results)}
    if out_dir:
        out = Path(out_dir)
        out.mkdir(parents=True, exist_ok=True)
        (out / f"translation_{backend}.json").write_text(json.dumps(res, indent=1, ensure_ascii=False, default=str),
                                                        encoding="utf-8")
        (out / f"translation_{backend}.md").write_text(markdown(res), encoding="utf-8")
    return res

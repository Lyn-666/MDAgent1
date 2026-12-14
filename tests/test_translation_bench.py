"""The translation benchmark scores the model's form field by field, through the real chat path (fake model)."""

import json
from pathlib import Path

from mdagent import translation_bench as tb
from mdagent.chat import ChatAction
from mdagent.llm import RunPlan

ROOT = Path(__file__).resolve().parents[1]


def test_same_compares_without_case_and_lists_as_sets():
    assert tb.same("Projection", "projection")
    assert tb.same("stop_early,add_replicas", "add_replicas, stop_early")
    assert tb.same(500, 500.0)
    assert not tb.same(5, 6)
    assert tb.same(None, None) and tb.same(None, [])
    assert not tb.same(None, "x")


def test_example_cases_load():
    cases = tb.load_cases(ROOT / "docs" / "translation_cases.example.jsonl")
    assert [c["id"] for c in cases] == ["ex1", "ex2", "ex3", "ex4"]


def _fake(answer):
    def call(backend, system, user, model):
        assert model is ChatAction and "181L" in user and "Interface" in user
        return answer
    return call


def test_a_right_form_scores_every_field(tmp_path):
    case = {"id": "a", "request": "181L backbone A:110-112, at most 5 replicas of 500 ns", "lang": "en",
            "files": ["tests/data/181L.pdb"],
            "expect": {"action": "plan_run", "plan.target_kind": "backbone", "plan.max_replicas": 5,
                       "plan.allocation": "projection", "valid": True}}
    plan = RunPlan(target_kind="backbone", residues="A:110-112", allocation="projection", max_replicas=5,
                   max_ns=500, accept_problems=True, questions=[], summary="backbone basins")
    answer = ChatAction(action="plan_run", reply="ok", run_name="bb", pdb="tests/data/181L.pdb", plan=plan)
    r = tb.run_case(case, "claude", ROOT, call=_fake(answer))
    assert r["all_ok"], r["fields"]
    assert r["calls"] == 1 and r["card"]


def test_a_guess_instead_of_a_question_is_wrong():
    case = {"id": "b", "request": "backbone of a few residues of 181L", "files": ["tests/data/181L.pdb"],
            "category": "missing_info", "expect": {"asks": True}}
    plan = RunPlan(target_kind="backbone", residues="A:1-3", questions=[], summary="guessed")
    answer = ChatAction(action="plan_run", reply="ok", run_name="g", pdb="tests/data/181L.pdb", plan=plan)
    r = tb.run_case(case, "claude", ROOT, call=_fake(answer))
    assert not r["all_ok"]
    s = tb.summarize([r])
    assert s["whole_form_accuracy"] == 0 and s["by_category"]["missing_info"]["cases"] == 1


def test_run_writes_the_report(tmp_path):
    cases = tmp_path / "c.jsonl"
    cases.write_text(json.dumps({"id": "q", "request": "what can 181L do?", "files": ["tests/data/181L.pdb"],
                                 "expect": {"action": "answer"}}) + "\n")
    answer = ChatAction(action="answer", reply="It can run MD.")
    res = tb.run(cases, "claude", ROOT, tmp_path / "out", call=_fake(answer))
    assert res["summary"]["whole_form_accuracy"] == 1.0
    assert (tmp_path / "out" / "translation_claude.md").exists()

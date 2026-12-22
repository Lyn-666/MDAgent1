"""Precision levels, numeric precision, and the notes on the plan card (tester feedback, 2026-12-11)."""

import shutil
from pathlib import Path

import pytest

from mdagent import advice, levels
from mdagent.cli import _goal_from_args, build_parser, resolve_defaults
from mdagent.simulate import MDSettings, platform_properties

REPO = Path(__file__).resolve().parents[1]
BASE = ["run", "--pdb", "x.pdb", "--residues", "A:1", "--out", "o"]


def _args(*extra):
    args = build_parser().parse_args(BASE + list(extra))
    resolve_defaults(args)
    return args


# ---------------------------------------------------------------- precision levels

def test_standard_level_is_the_default_and_changes_nothing():
    plain, standard = _args(), _args("--precision-level", "standard")
    for name in levels.STANDARD:
        assert getattr(plain, name) == getattr(standard, name) == levels.STANDARD[name]


def test_rough_and_careful_scale_every_target():
    rough, careful = levels.values("rough"), levels.values("careful")
    for name, standard in levels.STANDARD.items():
        assert rough[name] == pytest.approx(standard * 2.0, rel=1e-3)
        assert careful[name] == pytest.approx(standard * 0.6, rel=1e-3)
    assert _args("--precision-level", "rough").precision == 0.1
    goal = _goal_from_args(_args("--precision-level", "careful"))
    assert goal.precision == 0.03 and goal.fes_error_kcal == 0.3 and goal.max_departure_rate_per_us == 6.0


def test_a_number_from_the_user_wins_over_the_level():
    args = _args("--precision-level", "rough", "--precision", "0.03")
    assert args.precision == 0.03            # the user's number
    assert args.stability_tolerance == 0.06  # the level still sets what the user left alone


def test_cost_of_a_level_follows_the_standard_error():
    assert levels.relative_compute("rough") == pytest.approx(0.25)
    assert levels.relative_compute("careful") == pytest.approx(1 / 0.36)
    assert "1/4" in levels.describe("rough") and "1/4" in levels.describe("rough", "zh")
    assert "2.8" in levels.describe("careful")
    with pytest.raises(ValueError):
        levels.values("sloppy")


def test_levels_stay_valid_settings():
    for level in levels.LEVELS:
        v = levels.values(level)
        assert 0 < v["precision"] < 1 and 0 < v["rate_rel_error"] < 1


# ---------------------------------------------------------------- numeric precision

class _Platform:
    def __init__(self, names):
        self._names = names

    def getPropertyNames(self):
        return self._names


def test_numeric_precision_is_off_unless_asked():
    assert MDSettings().numeric_precision is None
    assert platform_properties(_Platform(["Precision"]), MDSettings()) is None


def test_numeric_precision_reaches_gpu_platforms_only():
    s = MDSettings(numeric_precision="mixed")
    assert platform_properties(_Platform(["DeviceIndex", "Precision"]), s) == {"Precision": "mixed"}
    assert platform_properties(_Platform(["Threads"]), s) is None   # the CPU platform has one precision


def test_numeric_precision_rejects_half_precision():
    with pytest.raises(ValueError, match="float16|half|single"):
        platform_properties(_Platform(["Precision"]), MDSettings(numeric_precision="half"))
    with pytest.raises(SystemExit):
        build_parser().parse_args(BASE + ["--numeric-precision", "half"])


def test_numeric_precision_is_kept_in_the_run_settings():
    from dataclasses import asdict

    s = MDSettings(**asdict(MDSettings(numeric_precision="double")))
    assert s.numeric_precision == "double"
    assert MDSettings(**{k: v for k, v in asdict(MDSettings()).items() if k != "numeric_precision"}).numeric_precision is None


def test_the_cpu_platform_runs_with_a_requested_precision():
    openmm = pytest.importorskip("openmm")
    cpu = openmm.Platform.getPlatformByName("Reference")
    assert platform_properties(cpu, MDSettings(numeric_precision="double")) is None


# ---------------------------------------------------------------- notes

def _topics(**kw):
    return {n.topic: n for n in advice.plan_notes(**kw)}


def test_default_folded_protein_keeps_charmm36m_and_says_why_all_atom():
    notes = _topics(forcefield=None, target_kind="residues", n_residues=164)
    assert "CHARMM36m (the default)" in notes["forcefield"].en
    assert "all-atom" in notes["resolution"].en and "chi1" in notes["resolution"].en
    assert set(notes) == {"forcefield", "resolution"}   # no precision or numeric note when nothing was asked


def test_ff14sb_is_warned_against_for_peptides_and_flexible_chains():
    for kw in (dict(sequence="Ac-AAKAAAAKAA-NH2", target_kind="secondary"),
               dict(n_residues=20, target_kind="stability"),
               dict(target_kind="secondary", n_residues=300)):
        note = _topics(forcefield="amber14", **kw)["forcefield"]
        assert "too compact" in note.en and "amber19" in note.en and "doi:10.1021/ct500569b" in note.en
        assert "紧缩" in note.zh
    assert "too compact" not in _topics(forcefield="amber14", target_kind="residues", n_residues=164)["forcefield"].en


def test_peptide_questions_suggest_a_second_force_field():
    note = _topics(forcefield="charmm36m", target_kind="secondary", sequence="AAKAA")["forcefield"]
    assert "other one" in note.en and "doi:10.1038/nmeth.4067" in note.en


def test_prepared_amber_system_keeps_its_force_field():
    note = _topics(forcefield=None, target_kind="backbone", prepared=True)["forcefield"]
    assert "prepared Amber system" in note.en and "CHARMM36m" not in note.en


def test_every_target_kind_has_a_reason_for_all_atom():
    for kind in ("ligand", "residues", "distance", "backbone", "change", "stability", "secondary"):
        n = advice.resolution_note(kind)
        assert n.en.startswith("Resolution: all-atom") and n.zh.startswith("分辨率：全原子")
    assert "elastic network" in advice.resolution_note("stability").en


def test_level_and_numeric_notes_appear_only_when_asked():
    notes = _topics(forcefield=None, target_kind="residues", precision_level="rough", numeric_precision="double")
    assert "1/4" in notes["precision"].en and "double" in notes["numeric"].en
    assert "precision" not in _topics(forcefield=None, target_kind="residues", precision_level="standard")
    assert "default" in _topics(forcefield=None, target_kind="residues", numeric_precision="single")["numeric"].en


def test_every_note_is_in_both_languages():
    for kw in (dict(forcefield="amber14", target_kind="secondary", sequence="AAKAA", precision_level="careful",
                    numeric_precision="mixed"),
               dict(forcefield="amber19", target_kind="stability", n_residues=100),
               dict(forcefield=None, target_kind="backbone", prepared=True)):
        for n in advice.plan_notes(**kw):
            assert n.en and n.zh and n.en != n.zh and n.text("zh") == n.zh and n.text("en") == n.en


# ---------------------------------------------------------------- the chat card and the form

@pytest.fixture
def project(tmp_path):
    (tmp_path / "structures").mkdir()
    shutil.copy(REPO / "tests" / "data" / "181L.pdb", tmp_path / "structures" / "181L.pdb")
    (tmp_path / "structures" / "uniprot").mkdir(parents=True)
    for f in (REPO / "tests" / "data" / "uniprot").glob("*.fasta"):
        shutil.copy(f, tmp_path / "structures" / "uniprot" / f.name)
    return tmp_path


def _assistant(project, action):
    pytest.importorskip("pydantic")
    from mdagent.chat import Assistant, Runs

    return Assistant(root=project, backend="claude", runs=Runs(project),
                     call=lambda backend, system, prompt, model: action)


def test_the_start_card_carries_the_notes_and_the_new_options(project):
    from mdagent.chat import ChatAction
    from mdagent.llm import RunPlan

    plan = RunPlan(target_kind="ligand", ligand="BNZ", questions=[], summary="s", accept_problems=True,
                   precision_level="rough", numeric_precision="mixed")
    action = ChatAction(action="plan_run", reply="ok", run_name="quick", pdb="structures/181L.pdb", plan=plan)
    card = _assistant(project, action).message("quick look at the pocket", lang="en")["card"]
    assert "--precision-level" in card["argv"] and card["argv"][card["argv"].index("--precision-level") + 1] == "rough"
    assert card["argv"][card["argv"].index("--numeric-precision") + 1] == "mixed"
    text = "\n".join(card["notes"])
    assert "CHARMM36m (the default)" in text and "Resolution: all-atom" in text
    assert "Precision level rough" in text and "Numeric precision: mixed" in text
    zh = _assistant(project, action).message("看一下口袋", lang="zh")["card"]["notes"]
    assert any(n.startswith("力场") for n in zh) and any(n.startswith("分辨率") for n in zh)


def test_a_peptide_card_warns_about_ff14sb(project):
    from mdagent.chat import ChatAction
    from mdagent.llm import RunPlan

    plan = RunPlan(target_kind="secondary", sequence="Ac-AAKAAAAKAA-NH2", forcefield="amber14", questions=[],
                   summary="s")
    action = ChatAction(action="plan_run", reply="ok", run_name="pep", pdb=None, plan=plan)
    card = _assistant(project, action).message("helicity of this peptide with ff14SB", lang="en")["card"]
    assert any("too compact" in n for n in card["notes"])


# ---------------------------------------------------------------- the report

def test_the_report_names_the_notes_and_the_numeric_precision(tmp_path):
    import json

    from mdagent.report import write
    from test_report import _run

    run = _run(tmp_path, "a")
    state = json.loads((run / "run.json").read_text())
    state["md"]["numeric_precision"] = "double"
    state["notes"]["advice"] = [{"topic": n.topic, "en": n.en, "zh": n.zh} for n in advice.plan_notes(
        forcefield="charmm36m", target_kind="residues", n_residues=164, precision_level="careful",
        numeric_precision="double")]
    (run / "run.json").write_text(json.dumps(state))
    zh, en = write(run)
    text_en, text_zh = en.read_text(), zh.read_text()
    assert "Numeric precision: double (GPU platforms)." in text_en and "数值精度：double" in text_zh
    assert "Resolution: all-atom with explicit water" in text_en and "分辨率：全原子" in text_zh
    assert "Precision level careful" in text_en and "Force field: CHARMM36m (the default)" in text_en
    assert "Numeric precision: double." not in text_en   # the note topic "numeric" is not repeated in the report


def test_old_runs_without_notes_still_report(tmp_path):
    from mdagent.report import write
    from test_report import _run

    zh, en = write(_run(tmp_path, "old"))
    assert "Resolution:" not in en.read_text()

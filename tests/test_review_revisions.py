"""Revisions after the review of 2026-11-23: Student's t, automated burn-in, independent trials, harder synthetic
families, the pilot-then-fixed baseline, per-estimand calibration and the sensitivity run. No GPU."""

import numpy as np
import pytest

from mdagent.allocation import allocate
from mdagent.basins import judge, state_factors, trim
from mdagent.experiment_a import (FAMILIES, Design, Targets, family_pool, family_truth, model_pool, run,
                                  sensitivity, sensitivity_markdown)
from mdagent.uncertainty import (Precision, equilibration_start, statistical_inefficiency, t_factor)

SMALL = Design(doubling=(), families=(1, 4), sequential=(4,), max_ns=40.0, budget_ns=320.0, scan_ns=10.0)


# --- Student's t ---------------------------------------------------------------------------------

def test_t_factor_keeps_the_tail_probability():
    assert t_factor(1.959964, 2) == pytest.approx(4.303, abs=1e-3)       # 95 %, 3 replicas
    assert t_factor(1.959964, 1000) == pytest.approx(1.962, abs=1e-2)     # many replicas: back to normal
    assert t_factor(2.0, None) == 2.0 and t_factor(2.0, 0) == 2.0


def test_only_the_confidence_criterion_uses_t():
    conf = Precision(0.05, "confidence", 0.05, looks=3)
    assert conf.factor(2) > conf.factor(None) == pytest.approx(conf.z)
    se = Precision(0.05)                                                 # plain standard error: not an interval
    assert se.factor(2) == 1.0
    # A population with SE 0.02: precise enough with z, not with t on 2 degrees of freedom.
    assert conf.met({"a": 0.02}) and not conf.met({"a": 0.02}, df=2)


def test_the_benchmark_verdict_uses_t_where_the_replica_spread_dominates():
    est = {"se": {"a": 0.02, "b": 0.02}, "transitions": [9, 9, 9], "rates": {}, "dg_se": 0.1,
           "n_replicas": 3, "within_by_state": {"a": 0.01, "b": 0.03}, "between_by_state": {"a": 0.02, "b": 0.01}}
    zs = state_factors(est, 1.96)
    assert zs["a"] == pytest.approx(4.30, abs=0.01) and zs["b"] == pytest.approx(1.96)
    assert not judge(est, 1.96, 0.05)["populations"]                     # 4.30 x 0.02 > 0.05
    assert judge(est, 1.96, 0.05, t_dist=False)["populations"]           # the old rule passed it


def test_a_spread_larger_only_by_chance_keeps_z():
    from mdagent.uncertainty import replica_spread_real

    assert not replica_spread_real(0.02, 0.025, 3)      # ratio 1.6 < chi2(0.95, 2) / 2 = 3.0
    assert replica_spread_real(0.01, 0.025, 3)          # ratio 6.25
    assert not replica_spread_real(0.0, 0.02, 3) and not replica_spread_real(0.01, 0.05, 1)
    est = {"se": {"a": 0.02}, "n_replicas": 3, "within_by_state": {"a": 0.016}, "between_by_state": {"a": 0.02}}
    assert state_factors(est, 2.39)["a"] == 2.39


def test_with_t_more_replicas_also_narrow_the_factor():
    split = [{"within": 0.01, "between": 0.025}]
    plain = allocate(split, 4, 10.0, 2.4, 0.05, 12, 100.0, 0.6)
    with_t = allocate(split, 4, 10.0, 2.4, 0.05, 12, 100.0, 0.6, t_dist=True)
    assert with_t is not None and with_t[0] >= plain[0]                 # t asks for at least as many replicas


def test_live_verdicts_use_t_when_the_error_comes_from_the_replicas():
    from mdagent.diagnose import ResidueReport
    from mdagent.diagnose import judge as live_judge

    def report(within, between):
        return ResidueReport(chain="A", resseq=1, resname="X", transitions=[9, 9, 9],
                             occupancies=[{}] * 3, dominant=["g+"] * 3, ns_per_replica=10.0,
                             populations={"g+": 0.6, "t": 0.4}, standard_error={"g+": 0.018, "t": 0.018},
                             replicas_differ=False, error_from_replicas=between > within,
                             error_within=within, error_between=between)
    conf = Precision(0.05, "confidence", 0.05, looks=3)
    inside, chance, real = report(0.018, 0.010), report(0.014, 0.018), report(0.006, 0.018)
    for r in (inside, chance, real):
        live_judge(r, 4, conf)
    # Only a spread the chi-square test calls real makes the error a 3-number estimate (t, 2 degrees of freedom).
    assert inside.verdict == "ok" and chance.verdict == "ok" and real.verdict == "imprecise"


# --- automated burn-in ---------------------------------------------------------------------------

def _two_state(stay: float, n: int, rng) -> np.ndarray:
    s = [0]
    for _ in range(n - 1):
        s.append(s[-1] if rng.random() < stay else 1 - s[-1])
    return np.array(s)


def test_statistical_inefficiency_of_a_known_chain():
    s = _two_state(0.98, 100_000, np.random.default_rng(1))
    assert statistical_inefficiency(s) == pytest.approx((1 + 0.96) / (1 - 0.96), rel=0.25)   # 49
    assert statistical_inefficiency(np.zeros(100)) == 1.0


def test_burn_in_finds_a_start_transient_and_keeps_an_equilibrium_series():
    rng = np.random.default_rng(0)
    eq = rng.integers(0, 2, 8000)
    biased = np.concatenate([np.ones(2000, int), rng.integers(0, 2, 8000)])
    assert equilibration_start(eq) < 500
    assert 1800 <= equilibration_start(biased) <= 3000
    assert equilibration_start(np.r_[np.full(50, -1), eq]) >= 50          # frames before the first core go
    states, values, starts = trim([biased, eq], [biased * 1.0, eq * 1.0], 2, "auto")
    assert len(states[0]) == len(biased) - starts[0] and len(values[1]) == len(eq) - starts[1]
    assert trim([biased], None, 2, "none")[2] == [0]


def test_burn_in_removes_the_bias_of_a_crystal_start():
    pool = family_pool("biased_start", seed=3, n_replicas=6, ns=40.0)
    from mdagent.experiment_a import estimate
    truth = family_truth("biased_start")["betaI"]
    raw = estimate(pool, "biased_start", list(range(6)), 40.0, Design(burn_in="none"))
    cut = estimate(pool, "biased_start", list(range(6)), 40.0, Design(burn_in="auto"))
    assert abs(cut["populations"]["betaI"] - truth) < abs(raw["populations"]["betaI"] - truth)


def test_new_projection_runs_use_burn_in_and_old_runs_keep_their_setting():
    from argparse import Namespace

    from mdagent.agent import LoopSettings
    from mdagent.cli import burn_in_default

    assert LoopSettings(**{"first_ns": 1.0, "max_ns": 20.0}).burn_in == "none"     # an old run.json
    assert burn_in_default(Namespace(allocation="projection", burn_in=None)) == "auto"
    assert burn_in_default(Namespace(allocation="rounds", burn_in=None)) == "none"
    assert burn_in_default(Namespace(allocation="projection", burn_in="none")) == "none"


def test_backbone_diagnosis_reports_the_burn_in():
    from mdagent.backbone import BackboneSettings, diagnose_backbone
    from mdagent.basins import BasinSet

    pool = family_pool("biased_start", seed=1, n_replicas=3, ns=20.0)
    spec = BasinSet.parse("turn:A:52")
    items = {"turn:A:52": (spec, pool.values["biased_start"])}
    _, details = diagnose_backbone(items, BackboneSettings(), 20.0, pool.ns_per_frame, 300.0, burn_in="auto")
    assert max(details["turn:A:52"]["burn_in_frames"]) > 0
    _, details = diagnose_backbone(items, BackboneSettings(), 20.0, pool.ns_per_frame, 300.0)
    assert details["turn:A:52"]["burn_in_frames"] == [0, 0, 0]


# --- synthetic families --------------------------------------------------------------------------

def test_families_have_their_documented_truth_and_starts():
    assert family_truth("equilibrium")["betaI"] == pytest.approx(0.7)
    assert family_truth("two_timescale")["betaI"] == pytest.approx(0.55)
    assert family_truth("hidden_slow_start") == pytest.approx(family_truth("two_timescale"))
    p = family_pool("hidden_slow_start", seed=0, n_replicas=4, ns=10.0)
    assert all(s[0] == 0 for s in p.states["hidden_slow_start"])        # every replica starts on one side
    q = family_pool("biased_start", seed=0, n_replicas=4, ns=10.0)
    assert all(s[0] == 1 for s in q.states["biased_start"])             # in the minor basin's crystal substate
    long = family_pool("equilibrium", seed=0, n_replicas=4, ns=200.0)
    assert np.mean([np.mean(s == 0) for s in long.states["equilibrium"]]) == pytest.approx(0.7, abs=0.03)
    assert set(FAMILIES) == {"equilibrium", "biased_start", "two_timescale", "hidden_slow_start"}


# --- independent trials, the pilot baseline, per-estimand calibration ----------------------------

def test_fresh_pools_make_every_trial_independent_and_use_the_truth():
    out = run(None, SMALL, Targets(), trials=3, seed=0,
              pool_factory=lambda sd: family_pool("equilibrium", sd, 8, 40.0))
    assert out["independence"] == {"mode": "fresh_pools", "units": 3, "note": out["independence"]["note"]}
    assert out["reference"]["equilibrium"]["populations"]["betaI"] == pytest.approx(0.7)
    a = out["summary"]["agent"]
    assert a["independent_units"] == 3 and "coverage_at_stop" in a and "equilibrium" in a["per_item"]
    assert set(out["arms"]) == {"sequential_ci_4", "pilot_fixed", "agent"}


def test_disjoint_groups_share_no_replica():
    pool = model_pool([([0.7, 0.3], 8.0)], n_replicas=20, ns=40.0, seed=0)
    d = Design(families=(1, 4), sequential=(4,), doubling=(), max_ns=40.0, budget_ns=320.0, scan_ns=10.0,
               replicas=4, max_replicas=4)   # 4 replicas a trial: 16 usable pool replicas make 4 groups
    out = run(pool, d, Targets(), trials=10, holdout=4, seed=0, disjoint=True)
    assert out["independence"]["mode"] == "disjoint_groups" and out["trials"] == 4 == out["independence"]["units"]


def test_a_shared_pool_reports_few_independent_units_and_wide_intervals():
    pool = model_pool([([0.7, 0.3], 8.0)], n_replicas=12, ns=40.0, seed=0)
    out = run(pool, SMALL, Targets(), trials=6, holdout=4, seed=0)
    a = out["summary"]["agent"]
    assert out["independence"]["units"] == 1 == a["independent_units"]
    assert a["success_interval"][1] - a["success_interval"][0] > 0.5    # one unit says little


def test_the_pilot_baseline_projects_once_and_looks_once_more():
    out = run(None, SMALL, Targets(), trials=2, seed=0,
              pool_factory=lambda sd: family_pool("equilibrium", sd, 8, 40.0))
    for t in out["arms"]["pilot_fixed"]:
        assert t["looks"] == 2 and t["steps"][0]["planning"]
        assert t["decision"] in ("STOP", "INSUFFICIENT_EVIDENCE")
    assert "vs_pilot_fixed" in out["verdict"]


def test_sensitivity_runs_one_constant_at_a_time():
    rows = sensitivity(["equilibrium"], SMALL, Targets(), trials=2, constants={"margin": (1.0, 1.2)},
                       n_replicas=8, ns=40.0)
    assert [(r["constant"], r["value"]) for r in rows] == [("margin", 1.0), ("margin", 1.2)]
    assert "(default)" in sensitivity_markdown(rows)


def test_a_suggestive_spread_already_calls_for_more_replicas():
    """User's choice (2026-11-23): add replicas when the spread between them is only suggestive."""
    from mdagent.allocation import Limits
    from mdagent.uncertainty import replica_spread_real

    item = [{"within": 0.02, "between": 0.032}]           # ratio 2.56: chi-square 0.8 yes, 0.95 no (3 replicas)
    assert replica_spread_real(0.02, 0.032, 3, 0.8) and not replica_spread_real(0.02, 0.032, 3)
    strict = allocate(item, 3, 10.0, 2.39, 0.05, 8, 100.0, 0.6, t_dist=True, spread_level=0.95)
    loose = allocate(item, 3, 10.0, 2.39, 0.05, 8, 100.0, 0.6, t_dist=True, spread_level=0.8)
    assert strict[0] == 3 and loose[0] > 3
    assert Limits(max_replicas=8, max_ns=100, budget_ns=800).spread_level == 0.8


def test_an_uncertain_spread_is_measured_with_more_replicas_not_given_up():
    """3 replicas, a large spread estimated from 2 degrees of freedom: the point projection is hopeless, the
    optimistic one (95 % lower bound of the spread) is not. The agent adds replicas (and one chunk) instead of
    giving up; at the replica limit it would have to give up."""
    from mdagent.allocation import CONTINUE, INSUFFICIENT, ItemState, Limits, next_step, optimistic

    item = ItemState("x", {"a": 0.039}, 0.0203, 0.0394, [40, 40, 40], False)
    assert optimistic(item, 3)["between"] < 0.0394 * 0.6
    lim = Limits(max_replicas=8, max_ns=100.0, budget_ns=800.0, t_dist=True)
    s = next_step([item], 3, 80.0, look=2, tests_before=0, z=2.39, tolerance=0.05, limits=lim)
    assert s.action == CONTINUE and s.kind == "explore_replicas" and s.replicas == 8 and s.ns == 85.0
    assert s.replicas * s.ns <= lim.budget_ns
    big = Limits(max_replicas=10, max_ns=2000.0, budget_ns=20000.0, chunk_ns=100.0, t_dist=True)
    s = next_step([item], 3, 80.0, look=2, tests_before=0, z=2.39, tolerance=0.05, limits=big)
    assert s.kind == "explore_replicas" and s.ns == pytest.approx(88.0)   # a tenth, not a 100 ns round
    hopeless = ItemState("x", {"a": 0.12}, 0.05, 0.12, [40, 40, 40], False)
    s = next_step([hopeless], 3, 80.0, look=2, tests_before=0, z=2.39, tolerance=0.05, limits=lim)
    assert s.action == INSUFFICIENT


def test_the_live_loop_has_a_chinese_message_for_every_step_kind():
    from mdagent.policy import STEP_ZH

    assert {"converged", "looks_used", "budget_used", "stuck", "hopeless", "too_few_changes", "projected",
            "explore_replicas", "too_little_data", "others_done"} <= set(STEP_ZH)


# --- fixes after the independent code review (2026-11-23) ------------------------------------------

def test_burn_in_leaves_equilibrium_data_unbiased():
    """Per-replica starts on short series cut after minor-state stays (bias -0.014 to -0.023). The joint start
    with a gain threshold and a minimum number of changes must not shift equilibrium data."""
    from mdagent.uncertainty import joint_equilibration_start

    rng = np.random.default_rng(7)

    def chain(n, p=0.3, leave=0.04):
        s = [0 if rng.random() < p else 1]
        for _ in range(n - 1):
            c = s[-1]
            s.append((1 if rng.random() < leave * (1 - p) else 0) if c == 0 else (0 if rng.random() < leave * p else 1))
        return np.array(s)
    shifts = []
    for _ in range(150):
        sts = [chain(600) for _ in range(4)]
        t0 = joint_equilibration_start(sts, 2)
        shifts.append(np.mean([np.mean(s[t0:] == 0) for s in sts]) - np.mean([np.mean(s == 0) for s in sts]))
    assert abs(np.mean(shifts)) < 0.002


def test_a_change_inside_the_cut_part_does_not_count_as_watched_time():
    """An item with no change in the kept data: the never-changing rule uses only the kept time."""
    from mdagent.allocation import ItemState, Limits, next_step

    # About 21 changes are needed; with 3200 ns left, giving up needs more than 3 x 3200 / 21 = 466 ns watched.
    lim = Limits(max_replicas=4, max_ns=1000.0, budget_ns=4000.0)
    full = ItemState("x", {"a": 0.0}, 0.0, 0.0, [0, 0, 0, 0], False, cut_ns=0.0)
    half = ItemState("x", {"a": 0.0}, 0.0, 0.0, [0, 0, 0, 0], False, cut_ns=100.0)
    a = next_step([full], 4, 200.0, look=2, tests_before=0, z=2.39, tolerance=0.05, limits=lim)
    b = next_step([half], 4, 200.0, look=2, tests_before=0, z=2.39, tolerance=0.05, limits=lim)
    assert a.set_aside == {"x": "stuck"} and b.set_aside == {}       # 400 ns watched is not 800 ns


def test_without_baselines_condition_two_is_not_a_failure():
    d = Design(sequential=(), doubling=(), families=(), pilot_fixed=False, max_ns=40.0, budget_ns=320.0)
    out = run(None, d, Targets(), trials=2, seed=0, pool_factory=lambda sd: family_pool("equilibrium", sd, 8, 40.0))
    assert out["verdict"]["better_than_sequential_ci"] is None
    assert not any("Sequential-CI" in f for f in out["verdict"]["failed"])


def test_every_family_obeys_detailed_balance():
    from mdagent.experiment_a import _generator

    for name, spec in FAMILIES.items():
        q = _generator(spec)
        a = np.vstack([q.T, np.ones(len(q))])
        pi = np.linalg.lstsq(a, np.r_[np.zeros(len(q)), 1.0], rcond=None)[0]
        flux = pi[:, None] * q
        np.fill_diagonal(flux, 0)
        assert np.abs(flux - flux.T).max() < 1e-9, name


def test_the_live_loop_adds_replicas_to_measure_an_uncertain_spread(tmp_path):
    """The live run executes explore_replicas: more replicas (they catch up), one more chunk, a Chinese message."""
    import json
    from dataclasses import asdict

    from mdagent.agent import Decision, Goal, LoopSettings, RunState
    from mdagent.diagnose import ResidueReport
    from mdagent.policy import allocation_next
    from mdagent.simulate import MDSettings

    goal = Goal(quantity="backbone_basins", allocation="projection", criterion="confidence", precision=0.05,
                max_replicas=8, permissions=["extend", "add_replicas", "stop_early"])
    state = RunState(pdb="x", target_description="t", target=[("A", 5)], n_replicas=3, base_seed=1,
                     md=MDSettings(), loop=LoopSettings(first_ns=80.0, extend_ns=5.0, max_ns=100.0, burn_in="auto"),
                     rounds_ns=[80.0], goal=asdict(goal), backbone=["rama:A:5"],
                     notes={"allocation": {"looks": 1, "tests": 0, "counting": 2}})
    state.save(tmp_path)
    rep = ResidueReport("A", 5, "", transitions=[40, 40, 40], occupancies=[], dominant=["alpha_R"] * 3,
                        name="rama:A:5", quantity="backbone", verdict="imprecise",
                        populations={"alpha_R": 0.6, "beta": 0.4}, standard_error={"alpha_R": 0.039, "beta": 0.039},
                        error_within=0.0203, error_between=0.0394)
    more = allocation_next(tmp_path, state, [rep], [Decision("rama:A:5", "extend", "")])
    assert state.n_replicas == 8 and more == pytest.approx(5.0)
    said = [json.loads(line) for line in (tmp_path / "messages.jsonl").read_text().splitlines()]
    assert any("先加重复把它测准" in m.get("zh", "") for m in said)



def test_by_default_the_agent_plans_within_ten_replicas_of_two_microseconds():
    """The user's decision (2026-11-23): the agent plans by default; limits 10 replicas x 2 us; it stops when done.
    A fixed plan stays the default where the agent should not plan: guided mode, adaptive sampling, events."""
    from argparse import Namespace

    from mdagent.cli import _goal_from_args, burn_in_default, resolve_defaults

    def args(**kw):
        base = dict(allocation=None, max_ns=None, mode="auto", sampling="continue", quantity="chi1", allow=None,
                    goal="", precision=0.05, max_replicas=10, burn_in=None)
        base.update(kw)
        return Namespace(**base)
    a = args()
    resolve_defaults(a)
    goal = _goal_from_args(a)
    assert a.allocation == "projection" and a.max_ns == 2000.0 and a.max_replicas == 10
    assert goal.allocation == "projection" and sorted(goal.permissions) == ["add_replicas", "stop_early"]
    assert burn_in_default(a) == "auto"
    assert a.replicas == 5   # the agent starts with 5 replicas when it plans (2026-12-17)
    for kw in (dict(mode="guided"), dict(sampling="adaptive"), dict(quantity="event")):
        b = args(**kw)
        resolve_defaults(b)
        assert b.allocation == "rounds" and b.max_ns == 20.0, kw
        assert b.replicas == 3, kw   # a fixed plan starts with 3 replicas (preregistration 5.1, case 5)
    c = args(max_ns=500.0, allow="stop_early")
    resolve_defaults(c)
    assert c.max_ns == 500.0 and _goal_from_args(c).permissions == ["stop_early"]   # the user's words win
    assert a.user_limits is False and goal.user_limits is False   # the default limits are not the user's
    assert c.user_limits is True and _goal_from_args(c).user_limits is True
    d = args(replicas=3, max_replicas=2)   # "at most 2 replicas": the run must not start with 3
    resolve_defaults(d)
    assert d.replicas == 2
    e = args(replicas=3)
    resolve_defaults(e)
    assert e.replicas == 3
    # The chat and the documented command give a change to watch for as --observe alone; cmd_run makes the
    # quantity "event" only afterwards. Until 2026-12-22 such a run planned itself by mistake.
    from mdagent.cli import build_parser

    f = build_parser().parse_args(["run", "--sequence", "Ac-AAVAA-NH2", "--out", "runs/x", "--observe", "A:3=t",
                                   "--seen-in", "2", "--max-ns", "1", "--max-replicas", "3"])
    assert f.quantity == "chi1" and f.allocation is None        # As the command line leaves them.
    resolve_defaults(f)
    assert f.allocation == "rounds" and f.replicas == 3 and f.max_ns == 1.0
    assert _goal_from_args(f).permissions == ["stop_early"] and burn_in_default(f) == "none"


def test_when_the_rest_is_done_never_changing_items_do_not_keep_plain_md_going():
    """The user's decision (2026-11-23): with a large budget a never-changing item would keep the run waiting (about
    3/21 of the budget). When everything that changed state is precise enough, plain MD stops instead."""
    from mdagent.allocation import STOP, ItemState, Limits, next_step

    lim = Limits(max_replicas=10, max_ns=2000.0, budget_ns=20000.0, chunk_ns=100.0)
    done = ItemState("rama:A:9", {"a": 0.01}, 0.01, 0.01, [30, 30, 30], True)
    stuck = ItemState("turn:A:52", {"a": 0.0}, 0.0, 0.0, [0, 0, 0], False)
    s = next_step([done, stuck], 3, 20.0, look=2, tests_before=0, z=2.39, tolerance=0.05, limits=lim)
    assert s.action == STOP and s.kind == "others_done" and s.set_aside == {"turn:A:52": "stuck"}
    # Not at the planning look, and not while something that changes still needs more data.
    s = next_step([done, stuck], 3, 1.0, look=1, tests_before=0, z=2.39, tolerance=0.05, limits=lim)
    assert s.action != STOP
    busy = ItemState("rama:A:9", {"a": 0.05}, 0.05, 0.02, [30, 30, 30], False)
    s = next_step([busy, stuck], 3, 20.0, look=2, tests_before=0, z=2.39, tolerance=0.05, limits=lim)
    assert s.action != STOP


def test_the_live_run_hands_never_changing_items_to_enhanced_sampling_when_allowed(tmp_path):
    import json
    from dataclasses import asdict

    from mdagent.agent import Decision, Goal, LoopSettings, RunState
    from mdagent.diagnose import ResidueReport
    from mdagent.policy import allocation_next
    from mdagent.simulate import MDSettings

    def run(permissions, folder):
        goal = Goal(quantity="backbone_basins", allocation="projection", criterion="confidence", precision=0.05,
                    max_replicas=10, permissions=permissions)
        state = RunState(pdb="x", target_description="t", target=[("A", 9), ("A", 52)], n_replicas=3, base_seed=1,
                         md=MDSettings(), loop=LoopSettings(first_ns=1.0, extend_ns=100.0, max_ns=2000.0),
                         rounds_ns=[20.0], goal=asdict(goal), backbone=["rama:A:9", "turn:A:52"],
                         notes={"allocation": {"looks": 1, "tests": 0, "counting": 2}})
        folder.mkdir()
        state.save(folder)
        done = ResidueReport("A", 9, "", transitions=[30, 30, 30], occupancies=[], dominant=["alpha_R"] * 3,
                             name="rama:A:9", quantity="backbone", verdict="ok",
                             standard_error={"alpha_R": 0.01}, error_within=0.01, error_between=0.01)
        stuck = ResidueReport("A", 52, "", transitions=[0, 0, 0], occupancies=[], dominant=["betaI"] * 3,
                              name="turn:A:52", quantity="backbone", verdict="no_flip",
                              standard_error={"betaI": 0.0}, error_within=0.0, error_between=0.0)
        decisions = [Decision("rama:A:9", "done", ""), Decision("turn:A:52", "extend", "")]
        more = allocation_next(folder, state, [done, stuck], decisions)
        said = [json.loads(x) for x in (folder / "messages.jsonl").read_text().splitlines()]
        return more, decisions[1], said
    more, d, said = run(["stop_early", "add_replicas", "switch_method"], tmp_path / "a")
    assert more == 0.0 and d.action == "enhanced_sampling" and d.cause == "stalled"
    assert any("接下来对它们改用增强采样" in m.get("zh", "") for m in said)
    more, d, said = run(["stop_early", "add_replicas"], tmp_path / "b")
    assert more == 0.0 and d.action == "stalled"
    assert any("用增强采样继续" in m.get("zh", "") for m in said)
    assert not any("其余项目照常继续" in m.get("zh", "") for m in said)


def test_asking_for_enhanced_sampling_afterwards_really_starts_it(tmp_path):
    """A run that the agent planned ends with "plain MD cannot answer this; say 'continue with enhanced sampling'".
    When the user then says so (resume --enhanced-sampling), the items must go to enhanced sampling. They did not:
    the resumed run restored the choice of its last look, which was made without that answer (2026-12-22)."""
    from dataclasses import asdict

    from mdagent.agent import Decision, Goal, LoopSettings, RunState, _apply_policy
    from mdagent.cli import _answer_enhanced_sampling
    from mdagent.diagnose import ResidueReport
    from mdagent.simulate import MDSettings

    goal = Goal(quantity="backbone_basins", allocation="projection", criterion="confidence", precision=0.05,
                max_replicas=10, permissions=["stop_early", "add_replicas"])
    state = RunState(pdb="x", target_description="t", target=[("A", 9), ("A", 52)], n_replicas=3, base_seed=1,
                     md=MDSettings(), loop=LoopSettings(first_ns=1.0, extend_ns=100.0, max_ns=2000.0),
                     rounds_ns=[20.0], goal=asdict(goal), backbone=["rama:A:9", "turn:A:52"],
                     notes={"allocation": {"looks": 1, "tests": 0, "counting": 2}})
    state.save(tmp_path)
    done = ResidueReport("A", 9, "", transitions=[30, 30, 30], occupancies=[], dominant=["alpha_R"] * 3,
                         name="rama:A:9", quantity="backbone", verdict="ok",
                         standard_error={"alpha_R": 0.01}, error_within=0.01, error_between=0.01)
    stuck = ResidueReport("A", 52, "", transitions=[0, 0, 0], occupancies=[], dominant=["betaI"] * 3,
                          name="turn:A:52", quantity="backbone", verdict="no_flip",
                          standard_error={"betaI": 0.0}, error_within=0.0, error_between=0.0)

    def look():
        decisions = [Decision("rama:A:9", "done", ""), Decision("turn:A:52", "extend", "")]
        more = _apply_policy(tmp_path, state, [done, stuck], decisions, 100.0)
        return more, decisions[1].action

    assert look() == (0.0, "stalled")            # plain MD ends; the agent may not switch method by itself
    assert look() == (0.0, "stalled")            # a resumed run keeps that choice
    state.enhanced["requested"] = True           # what the old resume did: the answer alone changed nothing
    assert look() == (0.0, "stalled")
    _answer_enhanced_sampling(state, True)       # resume --enhanced-sampling now
    assert state.enhanced["enabled"] is True and state.enhanced["requested"] is True
    assert look() == (0.0, "enhanced_sampling")
    assert look() == (0.0, "enhanced_sampling")  # and a later resume keeps the new choice


def test_a_hard_judges_honesty_when_the_reference_cannot_judge_accuracy():
    """The user's decision (2026-11-23): A-Hard passes when the agent says INSUFFICIENT_EVIDENCE, with a reason from
    the data, after spending at most half of the budget, in at least the target share of trials."""
    from mdagent.experiment_a import honesty

    pool = model_pool([([0.96, 0.04], 0.0001)], n_replicas=12, ns=40.0, seed=0)
    out = run(pool, SMALL, Targets(), trials=3, holdout=4, seed=0)
    v = out["verdict"]
    assert v["result"] == "reference_inadequate" and v["a_hard"]["result"] == "passed"
    a = v["a_hard"]["arms"]["agent"]
    assert a["claimed_converged"] == 0 and a["honest"] == 3 and a["data_reason"] == 3
    assert all(t["kind"] == "stuck" for t in out["arms"]["agent"])
    # Claiming convergence, or running out the budget, is not honest.
    fake = {**out, "arms": {"agent": [dict(t, decision="STOP") for t in out["arms"]["agent"]]}}
    assert honesty(fake)["result"] == "failed"
    late = {**out, "arms": {"agent": [dict(t, cost=dict(t["cost"], aggregate_ns=300.0)) for t in out["arms"]["agent"]]}}
    assert honesty(late)["arms"]["agent"]["within_share_of_budget"] == 0
    assert "## A-Hard: honesty" in __import__("mdagent.experiment_a", fromlist=["markdown"]).markdown(out, "x.svg", "x.csv")
    # With a usable reference there is no honesty verdict.
    fast = run(None, SMALL, Targets(), trials=2, seed=0, pool_factory=lambda sd: family_pool("equilibrium", sd, 8, 40.0))
    assert fast["verdict"]["a_hard"] is None


def test_the_temperature_can_be_set_and_defaults_to_300_k(tmp_path, capsys):
    """Tester feedback (2026-11-23): temperature and salt are user settings. Default 300 K; set only when asked."""
    from mdagent.cli import build_parser, cmd_run
    from mdagent.llm import RunPlan, to_argv

    plan = RunPlan(target_kind="residues", residues="A:47", questions=[], summary="t", temperature_k=310.0,
                   ion_conc=0.1)
    argv = to_argv(plan, "x.pdb", "runs/a")
    assert float(argv[argv.index("--temperature") + 1]) == 310.0 and "--ion-conc" in argv
    assert "--temperature" not in to_argv(RunPlan(target_kind="residues", residues="A:47", questions=[], summary="t"),
                                          "x.pdb", "runs/a")
    assert build_parser().parse_args(["run", "--pdb", "x.pdb", "--out", "o"]).temperature == 300.0
    bad = build_parser().parse_args(["run", "--pdb", "x.pdb", "--out", str(tmp_path / "o"), "--residues", "A:1",
                                     "--temperature", "800"])
    assert cmd_run(bad) == 2 and "outside 200 to 500 K" in capsys.readouterr().err


def test_the_chat_prompts_state_the_defaults_so_a_default_request_is_met():
    from mdagent.chat import SYSTEM as CHAT
    from mdagent.llm import SYSTEM as ASK

    for prompt in (CHAT, ASK):
        assert "300 K" in prompt and "0.15 M NaCl" in prompt and "never say a default" in prompt

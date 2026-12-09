"""Second review (2026-12-09): Doubling-CI, held-out random families, and the robust / cheaper judgment."""

import numpy as np
import pytest

from mdagent import experiment_a as ea


def test_doubling_schedule_doubles_up_to_the_cap():
    d = ea.Design()
    assert ea.doubling_schedule(d, 8, 100.0) == [5.0, 10.0, 20.0, 40.0, 80.0, 100.0]
    # 4 replicas: the budget allows 200 ns each, but the pool holds 100 ns
    assert ea.doubling_schedule(d, 4, 100.0)[-1] == 100.0
    # 3 replicas, a budget of 60 ns: the cap is 20 ns
    assert ea.doubling_schedule(ea.Design(budget_ns=60.0), 3, 100.0) == [5.0, 10.0, 20.0]


@pytest.mark.parametrize("index", range(12))
def test_random_families_are_reversible_and_valid(index):
    spec = ea.random_family(1234, index)
    q = ea._generator(spec)
    a = np.vstack([q.T, np.ones(len(q))])
    pi = np.linalg.lstsq(a, np.r_[np.zeros(len(q)), 1.0], rcond=None)[0]
    assert np.all(pi > 0)
    flux = pi[:, None] * q
    off = ~np.eye(len(q), dtype=bool)
    assert np.allclose(flux[off], flux.T[off])          # detailed balance, like equilibrium MD
    truth = ea.family_truth(spec)
    assert abs(sum(truth.values()) - 1) < 1e-9
    assert spec["start"] == "stationary" or 0 <= spec["start"] < len(spec["show"])


def test_random_families_depend_only_on_the_seed():
    assert ea.random_family(7, 3) == ea.random_family(7, 3)
    assert ea.random_family(7, 3) != ea.random_family(8, 3)


def test_heldout_seed_comes_from_the_commit():
    assert ea.heldout_seed("ABCDEF01" + "0" * 32) == 0xabcdef01
    with pytest.raises(ValueError):
        ea.heldout_seed("main")


def test_family_pool_takes_a_random_spec():
    spec = ea.random_family(5, 0)
    pool = ea.family_pool(spec, seed=0, n_replicas=2, ns=2.0)
    assert pool.labels == [spec["name"]]
    assert pool.truth[spec["name"]] == ea.family_truth(spec)


def _arm(outcomes, cost):
    return [{"outcome": o, "cost": {"compute_ns": cost}} for o in outcomes]


def _outs(spec):
    """spec: family -> arm -> (outcomes, cost)."""
    return {f: {"arms": {a: _arm(o, c) for a, (o, c) in arms.items()}} for f, arms in spec.items()}


def test_robust_and_cheaper_when_no_fixed_choice_fits_every_family():
    ok, no = "correct_stop", "over_cautious"
    outs = _outs({
        "easy": {"agent": ([ok] * 20, 110.0), "small": ([ok] * 20, 100.0), "large": ([ok] * 20, 200.0)},
        "hard": {"agent": ([ok] * 20, 300.0), "small": ([no] * 20, 400.0), "large": ([ok] * 20, 320.0)},
    })
    r = ea.robustness(outs, bootstrap=200)
    assert r["point"]["agent"]["worst"] == pytest.approx(1.1)
    assert r["point"]["small"]["worst"] == float("inf")
    assert r["point"]["large"]["worst"] == pytest.approx(2.0)
    assert r["robust"] and r["cheaper"]


def test_a_false_stop_rate_above_the_limit_fails_the_agent():
    ok, bad = "correct_stop", "false_stop"
    outs = _outs({"easy": {"agent": ([ok] * 17 + [bad] * 3, 50.0), "other": ([ok] * 20, 100.0)}})
    r = ea.robustness(outs, false_stop_max=0.1, bootstrap=100)
    assert not r["agent_safe"]
    assert not r["robust"] and not r["cheaper"]
    assert r["point"]["agent"]["worst"] == float("inf")


def test_families_that_nobody_answers_are_judged_on_safety_only():
    ok, no = "correct_stop", "correct_insufficient"
    outs = _outs({
        "easy": {"agent": ([ok] * 10, 100.0), "other": ([ok] * 10, 150.0)},
        "trapped": {"agent": ([no] * 10, 300.0), "other": ([no] * 10, 800.0)},
    })
    r = ea.robustness(outs, bootstrap=100)
    assert r["unanswerable_families"] == ["trapped"]
    assert set(r["ratios"]["agent"]) == {"easy"}
    assert r["robust"] and r["cheaper"]


@pytest.mark.slow
def test_suite_runs_every_method_on_every_family():
    res = ea.suite(["equilibrium", ea.random_family(3, 0)], trials=2, seed=0, bootstrap=20)
    assert set(res["families"]) == {"equilibrium", "heldout_0"}
    arms = set(res["families"]["equilibrium"]["arms"])
    assert {"agent", "doubling_ci_4", "doubling_ci_8", "sequential_ci_8", "pilot_fixed"} <= arms
    assert "Robust" in ea.suite_markdown(res)


def test_an_ablation_is_reported_but_decides_nothing():
    ok, no = "correct_stop", "over_cautious"
    outs = _outs({
        "easy": {"agent": ([ok] * 20, 110.0), "base": ([ok] * 20, 200.0), "pilot_fixed": ([ok] * 10 + [no] * 10, 30.0)},
        "hard": {"agent": ([ok] * 20, 300.0), "base": ([ok] * 20, 700.0), "pilot_fixed": ([ok] * 10 + [no] * 10, 100.0)},
    })
    r = ea.robustness(outs, bootstrap=200)
    assert r["baselines"] == ["base"] and r["ablations"] == ["pilot_fixed"]
    assert r["point"]["agent"]["worst"] == pytest.approx(1.0)     # the best of agent and baselines, not the ablation
    assert r["point"]["pilot_fixed"]["worst"] < 1.0               # still reported on the same scale
    assert r["robust"] and r["cheaper"]
    assert "(ablation)" in ea.suite_markdown({"robustness": r, "families": {
        f: {"arms": o["arms"], "summary": {a: {"success_rate": 1.0, "false_stop_rate": 0.0, "compute_ns_median": 1.0}
                                          for a in o["arms"]}} for f, o in outs.items()}})

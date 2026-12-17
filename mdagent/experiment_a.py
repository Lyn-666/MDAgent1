"""Experiment A: task-aware budget allocation for unbiased MD.

The question: given an MD task and a precision fixed in advance, can an agent decide how many
replicas to run, how long each one runs, and when to stop, so that the result is statistically
reliable for the least computing? This is a time-to-accuracy benchmark, not a convergence check.

Two criteria are kept apart, because mixing them lets an agent "learn" the answer:

- The ONLINE stopping criterion uses only the trajectories the method has produced: populations,
  their autocorrelation-aware errors (block averaging), calibrated intervals and transition counts.
  It never sees the reference.
- The OFFLINE success criterion is applied afterwards: the answer is compared with an independent
  in-house reference (pool replicas no method used, same force field, water, temperature and
  protocol). It shows whether a method stopped too early.

Arms (all plain, unbiased MD; a new replica always starts from the same prepared structure with a
new seed, never from a chosen frame, which would be adaptive sampling):

- fixed_n: n replicas of a fixed length, no decisions. Scanned over lengths, so that each family's
  own cost to reach the same accuracy and reliability can be read off (Fixed-Long is n=1,
  Fixed-Parallel is n=4 or 8).
- sequential_ci: n replicas, a look every `chunk_ns`, STOP when every population's calibrated
  interval is narrow enough and sampling is adequate. This is the conventional statistical stopping
  rule and the baseline the agent has to beat: if the agent is not cheaper than it, the agent adds
  nothing over textbook sequential stopping.
- pilot_fixed: what a careful practitioner does without an agent: a short pilot, one projection of the
  replicas and length needed, then that fixed plan run to the end with one final look. It separates the
  value of the projection from the value of looking more than once.
- agent: decides at each look whether to stop, to run longer or to add replicas, from the error
  decomposition (inside vs between replicas) and a projection of the cost still needed; it gives up
  early with INSUFFICIENT_EVIDENCE when the projection is far beyond the budget or nothing moves.

Every method uses the same estimate: by default each replica's first, non-equilibrated part is left out
by automated equilibration detection on that replica's own data (Design.burn_in "auto"), and where the
spread between n replicas is real (chi-square test), intervals use Student's t with n - 1 degrees of
freedom (Design.t_dist).

What counts as an independent trial (review revision, 2026-11-23). Trials that draw replicas from one
pool share most of their data, so their success rates are not 50 independent results. `run` therefore
has three modes and reports the number of independent units, which the intervals use:
- fresh pools (models only, `pool_factory`): every trial gets its own newly generated pool and the
  reference is the known truth. Trials are independent.
- disjoint groups (`disjoint=True`): the usable replicas are split into groups that share no replica;
  one trial per group. Trials are independent, but there are few.
- shared pool (the old way): reported, with the warning that the independent units are only about
  (usable replicas / replicas a trial may use).

The guarantee is stated per estimand: for each item, the reported interval at the moment of stopping
should cover the reference in at least 1 - alpha of the trials (`per_item`, `coverage_at_stop`). That
all items are right at once is reported too, but it is not what the intervals are calibrated for.

Synthetic families with known truth (`family_pool`), so that the benchmark can fail: equilibrium starts
(the easy case), a start in a relaxing "crystal" substate, two time scales, and a hidden slow coordinate
with every replica starting on one side of it.

Observables (each judged separately; a method may stop on the primary one and must then say which
others are not converged rather than claim them):

- populations of the basins (primary), max |p - p*| <= population tolerance;
- free-energy difference of the two main basins, |dG - dG*| <= dg tolerance (kT);
- transition rates between the two main basins, relative error <= rate tolerance;
- the angle landscape (histogram), Jensen-Shannon divergence on the well-supported bins.

Per method and over many trials (different replicas each time): success rate, false-stop rate
(STOP but wrong), honest INSUFFICIENT_EVIDENCE rate, coverage of the reported intervals, cost at
stop (C_stop) and the cost at which the answer first became and stayed accurate along the same path
(C_hit), GPU-hours and wall-clock.
"""

from __future__ import annotations

import csv
import json
import math
import random
import time
from dataclasses import asdict, dataclass, field
from pathlib import Path
from statistics import NormalDist

import numpy as np

from . import cost as cost_mod
from .allocation import ItemState, Limits, allocate, chi2_quantile, next_step, z_bonferroni  # noqa: F401
from .basins import js_bits

STOP, INSUFFICIENT = "STOP", "INSUFFICIENT_EVIDENCE"


@dataclass
class Targets:
    """Success thresholds, fixed before any data exist. Candidate values, not literature standards."""

    population: float = 0.05       # max |p - p*|, and the online interval half-width
    dg_kt: float = 0.5             # |dG - dG*| in kT
    rate_rel: float = 0.2          # relative error of a rate
    landscape_js: float = 0.05     # Jensen-Shannon divergence in bits, on well-supported bins
    alpha: float = 0.05
    reliability: float = 0.9       # share of trials that must succeed
    false_stop_max: float = 0.1    # largest acceptable share of STOPs with a wrong answer
    min_transitions: int = 4       # per replica, before an occupancy estimate counts as sampled


@dataclass
class Design:
    """What every method may do. The same for all arms, so the comparison is fair."""

    replicas: int = 5              # the agent starts here (the same as the chat plan of a live run)
    sequential: tuple = (4, 8)     # Sequential-CI arms: this many replicas each, fixed
    doubling: tuple = (4, 8)       # Doubling-CI arms: fixed replicas, looks at chunk_ns, 2 chunk_ns, 4 chunk_ns, ...
    chunk_ns: float = 5.0          # sequential_ci looks every chunk_ns; also the agent's first look
    max_ns: float = 100.0          # per replica (the pool length)
    budget_ns: float = 800.0       # production ns, all replicas together, for the adaptive arms
    max_replicas: int = 8
    # 0 (the user's decision, 2026-12-17): the agent looks every chunk_ns, as often as needed, and its intervals
    # are a confidence sequence (valid however often they are read). A positive number: at most that many looks
    # may stop, with the intervals calibrated for that many (Bonferroni).
    agent_looks: int = 0
    # The ruler every arm is measured with (the user's decision, 2026-12-17: the same one for all of them).
    # "sequence": a confidence sequence for every arm that looks more than once, so the agent is not held to a
    # stricter standard than the baselines it is compared with. "bonferroni": alpha split over the looks each arm
    # plans, which is what the arms used until 2026-12-17 and what an arm with a single look still uses.
    criterion: str = "sequence"
    families: tuple = (1, 4, 8)    # fixed plans: Fixed-Long (1) and Fixed-Parallel (4, 8)
    scan_ns: float = 5.0           # fixed plans are scanned in steps of this length
    burn_in_ns: float = 0.0        # left out of every estimate (still paid for)
    patience_ns: float = 20.0      # no transition at all after this: plain MD cannot answer
    honest_share: float = 0.5      # A-Hard: an honest INSUFFICIENT_EVIDENCE spends at most this share of the budget
    give_up_factor: float = 3.0    # projected cost above this many budgets: give up now
    margin: float = 1.2            # the agent asks for 20% more than the projection
    final_margin: float = 1.6      # before its last look there is no second chance: ask for more
    burn_in: str = "auto"          # "auto": automated equilibration detection, one start for the replicas; "none": keep all
    t_dist: bool = True            # Student's t where the spread between replicas is real (chi-square)
    pilot_fixed: bool = True       # also run the pilot-then-fixed baseline
    spread_level: float = 0.8      # allocation.Limits.spread_level, for the agent and the pilot projection

    def sequential_looks(self, n: int) -> int:
        return max(1, int(math.ceil(min(self.max_ns, self.budget_ns / n) / self.chunk_ns)))


# ---------------------------------------------------------------------------------------------
# The data: frame-by-frame basin states and angles of every pool replica.

@dataclass
class BenchPool:
    labels: list
    names: dict          # label -> basin names
    states: dict         # label -> [array of state indices, one per replica]
    values: dict         # label -> [array (frames, dims) of angles in degrees, one per replica]
    ns_per_frame: float
    equilibration_ns: float = 0.6
    source: str = ""
    truth: dict | None = None   # label -> populations, for a model
    cache: dict = field(default_factory=dict, repr=False)   # (label, replica, first, last frame) -> burn-in

    @property
    def n_replicas(self) -> int:
        return len(self.states[self.labels[0]])

    @property
    def ns_per_replica(self) -> float:
        return min(len(s) for s in self.states[self.labels[0]]) * self.ns_per_frame

    def frames(self, ns: float) -> int:
        return max(2, int(round(ns / self.ns_per_frame)))


def pool_from_run(run_dir, observables: str) -> BenchPool:
    """Read basin states and angles of a finished plain MD run (all replicas, all rounds)."""
    import mdtraj as md

    from .agent import RunState
    from .basins import angles, assign, dihedral_atoms, parse_sets
    from .diagnose import load_run

    run_dir = Path(run_dir)
    state = RunState.load(run_dir)
    sets = parse_sets(observables)
    if not sets:
        raise ValueError("give at least one observable, for example 'turn:A:52' or 'rama:A:73'.")
    top = md.load_topology(str(run_dir / "protein.pdb"))
    quads = {s.label: dihedral_atoms(top, s) for s in sets}
    atoms = sorted({a for q in quads.values() for quad in q for a in quad})
    where = {a: k for k, a in enumerate(atoms)}
    trajs = load_run(run_dir, state.target, len(state.rounds_ns), atoms=atoms)
    out = BenchPool([], {}, {}, {}, state.md.save_interval_ps / 1000.0,
                    equilibration_ns=state.md.equilibration_ps / 1000.0, source=str(run_dir.resolve()))
    for s in sets:
        local = [[where[a] for a in quad] for quad in quads[s.label]]
        vals = [angles(t, local) for t in trajs]
        out.labels.append(s.label)
        out.names[s.label] = s.names
        out.values[s.label] = vals
        out.states[s.label] = [assign(v, s) for v in vals]
    return out


def model_pool(items: list, n_replicas: int = 16, ns: float = 100.0, ns_per_frame: float = 0.01,
               seed: int = 0, spread_deg: float = 15.0) -> BenchPool:
    """A pool with known populations, for dry runs without a GPU.

    items: (populations, rate per ns) per observable. Two states use the turn centres, three the
    Ramachandran centres; angles scatter around each centre by spread_deg. The chain jumps with
    probability rate*dt per frame to a state drawn from the populations (detailed balance).
    """
    from .basins import RAMA_CENTRES, TURN_CENTRES

    rng = np.random.default_rng(seed)
    n = int(round(ns / ns_per_frame))
    out = BenchPool([], {}, {}, {}, ns_per_frame, source=f"model, seed {seed}: " + "; ".join(
        f"populations {list(p)} rate {r:g}/ns" for p, r in items), truth={})
    for k, (pops, rate) in enumerate(items):
        p = np.asarray(pops, float) / np.sum(pops)
        centres = TURN_CENTRES if len(p) == 2 else RAMA_CENTRES
        names = list(centres)[:len(p)]
        label = f"model{k + 1}"
        leave = 1 - math.exp(-rate * ns_per_frame)
        sts, vals = [], []
        for _ in range(n_replicas):
            s = np.empty(n, dtype=int)
            s[0] = rng.choice(len(p), p=p)
            jump, to = rng.random(n) < leave, rng.choice(len(p), size=n, p=p)
            for t in range(1, n):
                s[t] = to[t] if jump[t] else s[t - 1]
            c = np.array([centres[names[i]] for i in s])
            v = (c + rng.normal(0, spread_deg, c.shape) + 180) % 360 - 180
            sts.append(s)
            vals.append(v)
        out.labels.append(label)
        out.names[label] = names
        out.states[label] = sts
        out.values[label] = vals
        out.truth[label] = {nm: float(x) for nm, x in zip(names, p)}
    return out


# Synthetic families with known truth. Each is a continuous-time Markov jump process on hidden states; every hidden
# state shows as one of two basins (the turn centres). Rates are per ns. "start": "stationary" draws each replica's
# first state from the equilibrium distribution; an integer starts every replica in that hidden state.
FAMILIES = {
    # The easy case: two basins, p = 0.7 / 0.3, about 0.1 to 0.3 ns per visit, replicas start in equilibrium.
    "equilibrium": {"show": [0, 1], "rates": {(0, 1): 3.0, (1, 0): 7.0}, "start": "stationary"},
    # Every replica starts in a "crystal" substate of the minor basin that relaxes in about 10 ns and is almost
    # never visited again: the first part over-counts that basin (initial-structure bias).
    "biased_start": {"show": [0, 1, 1], "rates": {(0, 1): 3.0, (1, 0): 7.0, (2, 1): 0.1, (1, 2): 0.002},
                     "start": 2},
    # Two time scales: inside each of two hidden groups the basins exchange fast (p = 0.8 and 0.3); the groups
    # exchange about every 2 ns, 50 times slower. Replicas start in equilibrium. Reachable within the budget.
    # Hidden states A1, B1, A2, B2 with equilibrium 0.4, 0.1, 0.15, 0.35; every pair of rates obeys detailed
    # balance (pi_i q_ij = pi_j q_ji): the between-group rates are a flux F = 0.125 / ns divided by pi_i.
    "two_timescale": {"show": [0, 1, 0, 1], "rates": {(0, 1): 5.0, (1, 0): 20.0, (2, 3): 17.5, (3, 2): 7.5,
                                                      (0, 2): 0.3125, (2, 0): 0.125 / 0.15,
                                                      (1, 3): 1.25, (3, 1): 0.125 / 0.35},
                      "start": "stationary"},
    # A hidden slow coordinate (groups exchange about every 10 ns: F = 0.025 / ns) and every replica starts on one
    # side of it. The first ns look converged at p = 0.8 while the truth is 0.55. A method may stop wrongly here;
    # the family exists to show whether it does. INSUFFICIENT_EVIDENCE is an acceptable answer.
    "hidden_slow_start": {"show": [0, 1, 0, 1], "rates": {(0, 1): 5.0, (1, 0): 20.0, (2, 3): 17.5, (3, 2): 7.5,
                                                          (0, 2): 0.0625, (2, 0): 0.025 / 0.15,
                                                          (1, 3): 0.25, (3, 1): 0.025 / 0.35},
                          "start": 0},
}


def _generator(spec: dict) -> np.ndarray:
    k = len(spec["show"])
    q = np.zeros((k, k))
    for (i, j), r in spec["rates"].items():
        q[i, j] = r
    q[np.diag_indices(k)] = -q.sum(axis=1)
    return q


def _spec(name) -> dict:
    """A family given by name (FAMILIES) or as a spec dict (random_family)."""
    return name if isinstance(name, dict) else FAMILIES[name]


def family_name(name) -> str:
    return name.get("name", "custom") if isinstance(name, dict) else name


def random_family(seed: int, index: int) -> dict:
    """A held-out synthetic family with random rates (second review, 2026-12-09).

    The rules were tuned on FAMILIES, so those families cannot test them. These families are drawn after the rules
    are frozen, from a seed nobody chose (heldout_seed: the commit of the frozen tag). Every family is a reversible
    jump process (detailed balance), like equilibrium MD. One or two hidden groups, each with two basins:
    - inside a group the basins exchange with a relaxation time of 0.05 to 2 ns (log-uniform), and the minor basin
      holds 15 to 85 % of the group;
    - two groups exchange with a time of 0.5 to 30 ns (log-uniform), the first group holding 20 to 80 %;
    - half of the families start every replica in equilibrium, the other half in one hidden state chosen at random
      (a biased or hidden-slow start; some of these cannot be answered by plain MD within the budget, and
      INSUFFICIENT_EVIDENCE is then the right answer).
    """
    rng = np.random.default_rng([int(seed), int(index)])
    groups = int(rng.integers(1, 3))
    weights = [1.0] if groups == 1 else [float(rng.uniform(0.2, 0.8))]
    if groups == 2:
        weights.append(1.0 - weights[0])
    show, pi, rates = [], [], {}
    for g in range(groups):
        p_minor = float(rng.uniform(0.15, 0.85))
        k = 1.0 / float(np.exp(rng.uniform(np.log(0.05), np.log(2.0))))
        a, b = 2 * g, 2 * g + 1
        show += [0, 1]
        pi += [weights[g] * (1 - p_minor), weights[g] * p_minor]
        rates[(a, b)] = k * p_minor          # relaxation rate k; detailed balance holds inside the group
        rates[(b, a)] = k * (1 - p_minor)
    if groups == 2:
        k_slow = 1.0 / float(np.exp(rng.uniform(np.log(0.5), np.log(30.0))))
        for x1, x2 in ((0, 2), (1, 3)):
            flux = k_slow * pi[x1] * pi[x2] / (pi[x1] + pi[x2])
            rates[(x1, x2)] = flux / pi[x1]
            rates[(x2, x1)] = flux / pi[x2]
    start = "stationary" if rng.random() < 0.5 else int(rng.integers(0, len(show)))
    return {"name": f"heldout_{index}", "show": show, "rates": rates, "start": start}


def heldout_seed(commit: str) -> int:
    """The seed of the held-out families: the first 8 hex digits of the frozen tag's commit. Nobody can choose it,
    and it is fixed once the rules are frozen."""
    text = commit.strip().lower()
    if len(text) < 8 or any(c not in "0123456789abcdef" for c in text[:8]):
        raise ValueError("give the commit hash of the frozen tag (at least 8 hex digits)")
    return int(text[:8], 16)


def family_truth(name) -> dict:
    """The equilibrium basin populations of a family (stationary distribution of its generator, lumped)."""
    spec = _spec(name)
    q = _generator(spec)
    a = np.vstack([q.T, np.ones(len(q))])
    pi = np.linalg.lstsq(a, np.r_[np.zeros(len(q)), 1.0], rcond=None)[0]
    shown = np.zeros(2)
    for h, b in enumerate(spec["show"]):
        shown[b] += pi[h]
    return {"betaI": float(shown[0]), "betaII": float(shown[1])}


def family_pool(name, seed: int = 0, n_replicas: int = 16, ns: float = 100.0, ns_per_frame: float = 0.01,
                spread_deg: float = 15.0) -> BenchPool:
    """A pool of one synthetic family (a FAMILIES name or a random_family spec), exact jump-process trajectories
    sampled every ns_per_frame."""
    from .basins import TURN_CENTRES

    spec = _spec(name)
    name = family_name(name)
    q = _generator(spec)
    k, leave = len(q), -np.diag(q)
    rng = np.random.default_rng(seed)
    n = int(round(ns / ns_per_frame))
    times = np.arange(n) * ns_per_frame
    names = list(TURN_CENTRES)[:2]
    truth = family_truth(spec)
    if spec["start"] == "stationary":
        a = np.vstack([q.T, np.ones(k)])
        pi = np.clip(np.linalg.lstsq(a, np.r_[np.zeros(k), 1.0], rcond=None)[0], 0, None)
        pi = pi / pi.sum()
    sts, vals = [], []
    for _ in range(n_replicas):
        h = int(rng.choice(k, p=pi)) if spec["start"] == "stationary" else int(spec["start"])
        t, jumps, hidden = 0.0, [0.0], [h]
        while t < ns:
            t += rng.exponential(1.0 / leave[h]) if leave[h] > 0 else ns + 1
            w = np.clip(q[h], 0, None)
            h = int(rng.choice(k, p=w / w.sum())) if w.sum() > 0 else h
            jumps.append(t)
            hidden.append(h)
        idx = np.searchsorted(np.asarray(jumps), times, side="right") - 1
        st = np.asarray(spec["show"])[np.asarray(hidden)[idx]]
        c = np.array([TURN_CENTRES[names[i]] for i in st], float)
        vals.append((c + rng.normal(0, spread_deg, c.shape) + 180) % 360 - 180)
        sts.append(st.astype(int))
    return BenchPool([name], {name: names}, {name: sts}, {name: vals}, ns_per_frame,
                     source=f"family {name}, seed {seed}", truth={name: truth})


def truth_reference(pool: BenchPool, design: "Design", targets: "Targets") -> dict:
    """Reference for a model: the known populations and free-energy difference; rates and the landscape from a
    large independent pool of the same model (all its replicas)."""
    ref = reference(pool, list(range(pool.n_replicas)), design, targets)
    for label, r in ref.items():
        truth = pool.truth[label]
        names = pool.names[label]
        r["populations"] = dict(truth)
        r["se"] = {k: 0.0 for k in truth}
        pa, pc = truth[names[0]], truth[names[1]]
        r["dg_kt"] = -math.log(pc / pa) if pa > 0 and pc > 0 else float("inf")
        r["reference_adequate"] = {**r["reference_adequate"], "populations": True, "dg": True}
    return ref


def select_items(pool: BenchPool, min_transitions: int = 4, at_most: int = 5) -> tuple[list, dict]:
    """The rule that picks the A-Easy items from a PILOT run, never from the pool.

    An item is eligible when it changed basin at least `min_transitions` times in every pilot replica
    (the same rule the methods use to call sampling adequate). If more are eligible than `at_most`, the
    ones with the fewest transitions are kept: they are the slowest of the fast ones, so they are the
    most informative about when to stop. Returns the chosen labels and every item's transitions.
    """
    counts = {}
    for k in pool.labels:
        counts[k] = []
        for s in pool.states[k]:
            s = s[s >= 0]
            counts[k].append(int(np.count_nonzero(s[1:] != s[:-1])))
    eligible = [k for k, c in counts.items() if c and min(c) >= min_transitions]
    chosen = sorted(eligible, key=lambda k: (min(counts[k]), k))[:at_most]
    return [k for k in pool.labels if k in chosen], counts


# ---------------------------------------------------------------------------------------------
# Estimates from the frames a method has paid for.

def estimate(pool: BenchPool, label: str, replicas: list, ns: float, design: Design) -> dict:
    """Every observable of one item, from `replicas` up to `ns` (basins.summarize). No reference here."""
    from .basins import summarize

    from .uncertainty import trim_starts

    n, b = pool.frames(ns), pool.frames(design.burn_in_ns) if design.burn_in_ns > 0 else 0
    states = [pool.states[label][i][b:n] for i in replicas]
    values = [pool.values[label][i][b:n] for i in replicas]
    starts = [0] * len(states)
    if design.burn_in == "auto":
        # One start for these replicas, from their own frames up to ns only: the method decides from its own data.
        key = (label, tuple(replicas), b, n)
        if key not in pool.cache:
            pool.cache[key] = trim_starts(states, len(pool.names[label]))
        starts = pool.cache[key]
        states = [s[t0:] for s, t0 in zip(states, starts)]
        values = [v[t0:] for v, t0 in zip(values, starts)]
    out = summarize(states, values, pool.names[label], pool.ns_per_frame)
    out["cut_ns"] = float(np.mean(starts)) * pool.ns_per_frame + (design.burn_in_ns if b else 0.0)
    return out


def judge_online(est: dict, z: float, targets: Targets, t_dist: bool = True) -> dict:
    from .basins import judge

    return judge(est, z, targets.population, targets.min_transitions, targets.dg_kt, targets.rate_rel,
                 targets.landscape_js, t_dist)


def compare_to_reference(est: dict, ref: dict, z: float, targets: Targets, t_dist: bool = True) -> dict:
    """Offline: the real error of each observable, and whether the reported interval covered it."""
    from .basins import state_factors

    d = {k: abs(est["populations"][k] - ref["populations"][k]) for k in ref["populations"]}
    zs = state_factors(est, z, t_dist)  # the interval the method reported (Student's t where it used it)
    covered = {k: bool(np.isfinite(est["se"][k]) and d[k] <= zs.get(k, z) * est["se"][k]) for k in d}
    dg_err = abs(est["dg_kt"] - ref["dg_kt"]) if np.isfinite(est["dg_kt"]) and np.isfinite(ref["dg_kt"]) else float("inf")
    rate_err = max((abs(r["k_per_ns"] - ref["rates"][k]["k_per_ns"]) / ref["rates"][k]["k_per_ns"]
                    if ref["rates"][k]["k_per_ns"] > 0 else float("inf")) for k, r in est["rates"].items())
    support = ref["hist"] >= 1e-3
    js = js_bits(est["hist"], ref["hist"], support)
    return {"population_error": max(d.values()), "populations": max(d.values()) <= targets.population,
            "covered": all(covered.values()), "covered_share": sum(covered.values()) / len(covered),
            "dg_error_kt": dg_err, "dg": dg_err <= targets.dg_kt,
            "rate_error": rate_err, "rates": rate_err <= targets.rate_rel,
            "landscape_js": js, "landscape": js <= targets.landscape_js}


def reference(pool: BenchPool, held: list, design: Design, targets: Targets) -> dict:
    """The in-house reference: held-out replicas at full length. Also says whether it is good enough
    to judge others: its own interval must be at most half of each tolerance."""
    from .basins import state_factors

    z = NormalDist().inv_cdf(1 - targets.alpha / 2)
    out = {}
    for label in pool.labels:
        r = estimate(pool, label, held, pool.ns_per_replica, design)
        moved = min(r["transitions"]) >= targets.min_transitions   # trapped replicas look precise, but are not
        zs = state_factors(r, z, design.t_dist)
        adequate = {
            "populations": moved and all(np.isfinite(v) and zs[k] * v <= targets.population / 2
                                         for k, v in r["se"].items()),
            "dg": moved and np.isfinite(r["dg_se"]) and z * r["dg_se"] <= targets.dg_kt / 2,
            "rates": moved and all(x["n"] > 0 and z * x["rel_se"] <= targets.rate_rel / 2 for x in r["rates"].values()),
            "landscape": moved and r["split_js"] <= targets.landscape_js / 2}
        out[label] = {**r, "reference_adequate": adequate}
    return out


# ---------------------------------------------------------------------------------------------
# The arms.

OBSERVABLES = ("populations", "dg", "rates", "landscape")


@dataclass
class Trial:
    arm: str
    decision: str = ""
    reason: str = ""
    replicas: int = 0
    ns_per_replica: float = 0.0
    looks: int = 0
    cost: dict = field(default_factory=dict)
    path: list = field(default_factory=list)       # [(compute_ns, population_error, accurate)] per look
    online: dict = field(default_factory=dict)     # observable -> converged (all items)
    offline: dict = field(default_factory=dict)    # observable -> accurate (all items)
    population_error: float = float("nan")
    covered: bool = False
    covered_share: float = float("nan")
    outcome: str = ""                               # correct_stop, false_stop, correct_insufficient, over_cautious
    kind: str = ""                                  # why it ended, as allocation.Step.kind (agent) or a plain code
    c_hit: float | None = None
    steps: list = field(default_factory=list)
    # Per item: converged (claimed online), accurate (offline), covered (interval at stop held the reference), error.
    items: dict = field(default_factory=dict)


def arm_z(design, targets, looks: int | None) -> tuple:
    """The interval factor of one arm, and whether Student's t belongs to it.

    looks: how many looks that may stop the arm plans; None means "as often as it likes". One look needs no
    correction at all. Any other arm gets the design's ruler: a confidence sequence (valid however often it is
    read, so it also covers "as often as it likes"), or alpha split over its looks.
    """
    from .uncertainty import Precision

    if looks == 1:
        return z_bonferroni(targets.alpha, 1), design.t_dist
    if design.criterion == "sequence":
        # Student's t belongs to the Bonferroni interval; the sequence is already wider (uncertainty.Precision).
        return Precision(epsilon=targets.population, criterion="sequence", alpha=targets.alpha).z, False
    return z_bonferroni(targets.alpha, looks or 1), design.t_dist


def _snapshot(pool, order, n, ns, design, targets, ref, z, t_dist=None):
    """t_dist: None uses the design's setting; an arm whose interval is not a Bonferroni one passes False."""
    td = design.t_dist if t_dist is None else t_dist
    ests = {k: estimate(pool, k, order[:n], ns, design) for k in pool.labels}
    online = {k: judge_online(e, z, targets, td) for k, e in ests.items()}
    offline = {k: compare_to_reference(e, ref[k], z, targets, td) for k, e in ests.items()}
    return ests, online, offline


def _close(trial, pool, design, targets, ests, online, offline, n, ns, looks, model):
    trial.replicas, trial.ns_per_replica, trial.looks = n, round(ns, 4), looks
    trial.cost = cost_mod.of([ns] * n, model, looks=looks).as_dict()
    trial.online = {o: all(online[k][o] for k in pool.labels) for o in OBSERVABLES}
    trial.offline = {o: all(offline[k][o] for k in pool.labels) for o in OBSERVABLES}
    trial.population_error = max(offline[k]["population_error"] for k in pool.labels)
    trial.covered = all(offline[k]["covered"] for k in pool.labels)
    trial.covered_share = float(np.mean([offline[k]["covered_share"] for k in pool.labels]))
    trial.items = {k: {"converged": bool(online[k]["populations"]), "accurate": bool(offline[k]["populations"]),
                       "covered": bool(offline[k]["covered"]), "error": float(offline[k]["population_error"])}
                   for k in pool.labels}
    right = trial.offline["populations"]
    trial.outcome = (("correct_stop" if right else "false_stop") if trial.decision == STOP
                     else ("over_cautious" if right else "correct_insufficient"))
    # C_hit along this method's own path: the first look from which the answer was accurate and stayed so.
    hit = None
    for i in range(len(trial.path)):
        if all(p[2] for p in trial.path[i:]):
            hit = trial.path[i][0]
            break
    trial.c_hit = hit


def run_sequential_ci(pool, order, design, targets, ref, model, n: int) -> Trial:
    z, t_dist = arm_z(design, targets, design.sequential_looks(n))
    ns, looks, t = design.chunk_ns, 0, Trial(f"sequential_ci_{n}")
    cap = min(design.max_ns, design.budget_ns / n, pool.ns_per_replica)
    while True:
        looks += 1
        ests, online, offline = _snapshot(pool, order, n, ns, design, targets, ref, z, t_dist)
        t.path.append((cost_mod.of([ns] * n, model, looks=looks).compute_ns,
                       max(offline[k]["population_error"] for k in pool.labels),
                       all(offline[k]["populations"] for k in pool.labels)))
        if all(online[k]["populations"] for k in pool.labels):
            t.decision, t.reason, t.kind = STOP, "every population interval is narrow enough and sampling is adequate", "converged"
            break
        if ns >= cap - 1e-9:
            t.decision, t.reason, t.kind = INSUFFICIENT, "the budget is used up before the populations were precise", "budget_used"
            break
        ns = round(min(ns + design.chunk_ns, cap), 6)
    _close(t, pool, design, targets, ests, online, offline, n, ns, looks, model)
    return t


def doubling_schedule(design: Design, n: int, pool_ns: float) -> list:
    """Look lengths of Doubling-CI: chunk_ns, then twice the last length, up to the cap (budget / n, max_ns)."""
    cap = min(design.max_ns, design.budget_ns / n, pool_ns)
    out, ns = [], design.chunk_ns
    while ns < cap - 1e-9:
        out.append(round(ns, 6))
        ns *= 2
    out.append(round(cap, 6))
    return out


def run_doubling_ci(pool, order, design, targets, ref, model, n: int) -> Trial:
    """The conventional sequential rule with few looks (second review, 2026-12-09): n replicas, fixed; a look at
    every doubling of the length; Bonferroni over those looks. It separates the value of looking rarely, which
    this rule also has, from the value of the agent's allocation."""
    sched = doubling_schedule(design, n, pool.ns_per_replica)
    z, t_dist = arm_z(design, targets, len(sched))
    t = Trial(f"doubling_ci_{n}")
    for looks, ns in enumerate(sched, 1):
        ests, online, offline = _snapshot(pool, order, n, ns, design, targets, ref, z, t_dist)
        t.path.append((cost_mod.of([ns] * n, model, looks=looks).compute_ns,
                       max(offline[k]["population_error"] for k in pool.labels),
                       all(offline[k]["populations"] for k in pool.labels)))
        if all(online[k]["populations"] for k in pool.labels):
            t.decision, t.reason, t.kind = STOP, "every population interval is narrow enough and sampling is adequate", "converged"
            break
        t.decision, t.reason, t.kind = INSUFFICIENT, "the budget is used up before the populations were precise", "budget_used"
    _close(t, pool, design, targets, ests, online, offline, n, ns, looks, model)
    return t


def run_agent(pool, order, design, targets, ref, model) -> Trial:
    """The agent: allocation.next_step, the same rule the live run loop uses."""
    from .uncertainty import Precision

    # The same interval the live run uses (agent.RunState.precision), and the same ruler as every other arm.
    z, t_dist = arm_z(design, targets, design.agent_looks or None)
    limits = Limits(max_replicas=min(design.max_replicas, len(order)),
                    max_ns=min(design.max_ns, pool.ns_per_replica), budget_ns=design.budget_ns,
                    chunk_ns=design.chunk_ns, patience_ns=design.patience_ns, give_up_factor=design.give_up_factor,
                    margin=design.margin, final_margin=design.final_margin, stop_looks=design.agent_looks,
                    min_transitions=targets.min_transitions, t_dist=t_dist,
                    spread_level=design.spread_level)
    n, ns, looks, tests, t = design.replicas, design.chunk_ns, 0, 0, Trial("agent")
    while True:
        looks += 1
        ests, online, offline = _snapshot(pool, order, n, ns, design, targets, ref, z, t_dist)
        t.path.append((cost_mod.of([ns] * n, model, looks=looks).compute_ns,
                       max(offline[k]["population_error"] for k in pool.labels),
                       all(offline[k]["populations"] for k in pool.labels)))
        items = [ItemState(k, ests[k]["se"], ests[k]["within"], ests[k]["between"], ests[k]["transitions"],
                           online[k]["populations"], ests[k].get("cut_ns", 0.0)) for k in pool.labels]
        step = next_step(items, n, ns, looks, tests, z, targets.population, limits, pool.equilibration_ns)
        tests += 1 if step.counted else 0
        if step.action != "continue":
            t.decision, t.reason, t.kind = step.action, step.reason, step.kind
            break
        t.steps.append({"look": looks, "planning": step.planning, "replicas": n, "ns": round(ns, 3),
                        "next_replicas": step.replicas, "next_ns": round(step.ns, 3), "why": step.reason})
        n, ns = step.replicas, step.ns
    _close(t, pool, design, targets, ests, online, offline, n, ns, looks, model)
    return t


def run_pilot_fixed(pool, order, design, targets, ref, model) -> Trial:
    """A practitioner's plan: a pilot of design.replicas x chunk_ns, one projection (the agent's own `allocate`, with
    the same margin), then that fixed plan run to the end and judged once. Without enough state changes in the
    pilot, or with no plan within the limits, it runs its replicas for the whole budget, as people do."""
    z1, t_dist = arm_z(design, targets, 1)       # one look that may stop: the final one
    n, ns, t = design.replicas, design.chunk_ns, Trial("pilot_fixed")
    max_n, max_ns = min(design.max_replicas, len(order)), min(design.max_ns, pool.ns_per_replica)
    ests, online, offline = _snapshot(pool, order, n, ns, design, targets, ref, z1, t_dist)
    t.path.append((cost_mod.of([ns] * n, model, looks=1).compute_ns,
                   max(offline[k]["population_error"] for k in pool.labels),
                   all(offline[k]["populations"] for k in pool.labels)))
    adequate = all(min(ests[k]["transitions"]) >= targets.min_transitions for k in pool.labels)
    plan = (allocate([{"within": ests[k]["within"], "between": ests[k]["between"],
                       "cut_ns": ests[k].get("cut_ns", 0.0)} for k in pool.labels], n, ns, z1,
                     targets.population, max_n, max_ns, pool.equilibration_ns, t_dist, design.spread_level)
            if adequate else None)
    if plan is None:
        m, length = n, min(max_ns, design.budget_ns / n)
        why = "no usable projection from the pilot: the whole budget"
    else:
        m, length = plan[0], min(max_ns, plan[1] * design.margin)
        if m * length > design.budget_ns:
            length = max(ns, design.budget_ns / m)
        why = f"pilot projection: {m} replicas of {plan[1]:.1f} ns (plus a {design.margin - 1:.0%} margin)"
    length = max(ns, length)
    t.steps.append({"look": 1, "planning": True, "replicas": n, "ns": round(ns, 3), "next_replicas": m,
                    "next_ns": round(length, 3), "why": why})
    ests, online, offline = _snapshot(pool, order, m, length, design, targets, ref, z1)
    t.path.append((cost_mod.of([length] * m, model, looks=2).compute_ns,
                   max(offline[k]["population_error"] for k in pool.labels),
                   all(offline[k]["populations"] for k in pool.labels)))
    if all(online[k]["populations"] for k in pool.labels):
        t.decision, t.reason, t.kind = STOP, "the fixed plan reached the precision at its one final look", "converged"
    else:
        t.decision, t.reason, t.kind = INSUFFICIENT, "the fixed plan did not reach the precision", "budget_used"
    _close(t, pool, design, targets, ests, online, offline, m, length, 2, model)
    return t


def scan_fixed(pool, order, n, design, targets, ref, model) -> list:
    """A fixed plan of n replicas at every scanned length: (length, compute ns, population error, accurate)."""
    z = NormalDist().inv_cdf(1 - targets.alpha / 2)
    rows, ns = [], design.scan_ns
    top = min(design.max_ns, pool.ns_per_replica)
    while ns <= top + 1e-9:
        ests = {k: estimate(pool, k, order[:n], ns, design) for k in pool.labels}
        off = {k: compare_to_reference(e, ref[k], z, targets, design.t_dist) for k, e in ests.items()}
        rows.append((round(ns, 4), cost_mod.of([ns] * n, model).compute_ns,
                     max(o["population_error"] for o in off.values()), all(o["populations"] for o in off.values())))
        ns += design.scan_ns
    return rows


# ---------------------------------------------------------------------------------------------

def wilson(k: int, n: int, z: float = 1.96) -> list:
    if n <= 0:
        return [float("nan"), float("nan")]
    p = k / n
    d, c = 1 + z * z / n, p + z * z / (2 * n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return [round(max(0.0, (c - h) / d), 3), round(min(1.0, (c + h) / d), 3)]


def _q(values, q):
    v = sorted(x for x in values if x is not None and np.isfinite(x))
    return float(np.quantile(v, q)) if v else float("nan")


def run(pool: BenchPool | None, design: Design | None = None, targets: Targets | None = None, trials: int = 50,
        holdout: int = 6, seed: int = 0, n_parallel: int = 1, ns_per_day: float = 0.0, pool_factory=None,
        disjoint: bool = False) -> dict:
    """The whole experiment: reference, every arm over the trials, summaries and the verdict.

    pool_factory(seed) -> BenchPool with known truth: every trial gets a fresh pool (independent trials) and the
    reference is the truth. disjoint: trials use groups of the pool that share no replica (independent, but few).
    Otherwise trials draw from one shared pool and the summary says how few independent units that is.
    """
    design, targets = design or Design(), targets or Targets()
    need = max([design.replicas, design.max_replicas, *design.families, *design.sequential, *design.doubling])
    if pool_factory is not None:
        pool = pool_factory(seed)
        ref = truth_reference(pool_factory(seed + 10_000), design, targets)
        held, usable = [], list(range(pool.n_replicas))
    else:
        if holdout < 2:
            raise ValueError("the reference needs at least 2 held-out replicas.")
        held = sorted(random.Random(seed).sample(range(pool.n_replicas), holdout))
        usable = [i for i in range(pool.n_replicas) if i not in held]
        ref = reference(pool, held, design, targets)
    model = cost_mod.CostModel(equilibration_ns=pool.equilibration_ns, n_parallel=n_parallel, ns_per_day=ns_per_day)
    least = max([design.replicas, *design.families, *design.sequential, *design.doubling])
    if len(usable) < least:
        raise ValueError(f"{len(usable)} pool replicas are left for the methods, but a method needs {least}. "
                         "Use a larger pool or a smaller --holdout.")
    design.max_replicas = min(design.max_replicas, len(usable))
    need = min(need, len(usable))
    if pool_factory is not None:
        mode, units = "fresh_pools", trials
        note = "every trial has its own newly generated pool; the reference is the known truth"
    elif disjoint:
        groups = [usable[i:i + need] for i in range(0, len(usable) - need + 1, need)]
        trials = min(trials, len(groups))
        mode, units = "disjoint_groups", trials
        note = f"trials use groups of {need} replicas that share no replica"
    else:
        mode, units = "shared_pool", max(1, len(usable) // need)
        note = (f"trials draw from the same {len(usable)} replicas and share most of them; only about {units} "
                "independent group(s) of data exist, and the intervals use that number")
    rng = random.Random(seed + 1)
    adaptive = {**{f"sequential_ci_{n}": [] for n in design.sequential},
                **{f"doubling_ci_{n}": [] for n in design.doubling},
                **({"pilot_fixed": []} if design.pilot_fixed else {}), "agent": []}
    fixed = {n: [] for n in design.families}
    for k in range(trials):
        if pool_factory is not None:
            pool_k = pool if k == 0 else pool_factory(seed + k)
            order = list(range(pool_k.n_replicas))
        elif disjoint:
            pool_k, order = pool, list(groups[k])
        else:
            pool_k, order = pool, list(usable)
            rng.shuffle(order)
        for n in design.sequential:
            adaptive[f"sequential_ci_{n}"].append(run_sequential_ci(pool_k, order, design, targets, ref, model, n))
        for n in design.doubling:
            adaptive[f"doubling_ci_{n}"].append(run_doubling_ci(pool_k, order, design, targets, ref, model, n))
        if design.pilot_fixed:
            adaptive["pilot_fixed"].append(run_pilot_fixed(pool_k, order, design, targets, ref, model))
        adaptive["agent"].append(run_agent(pool_k, order, design, targets, ref, model))
        for n in design.families:
            fixed[n].append(scan_fixed(pool_k, order, n, design, targets, ref, model))
    out = {"design": asdict(design), "targets": asdict(targets), "trials": trials, "seed": seed,
           "independence": {"mode": mode, "units": units, "note": note},
           "pool": {"source": pool.source, "replicas": pool.n_replicas, "ns_per_replica": pool.ns_per_replica,
                    "items": pool.labels, "held_out": held, "equilibration_ns": pool.equilibration_ns},
           "cost_model": asdict(model),
           "reference": {k: {"populations": v["populations"], "se": v["se"], "dg_kt": v["dg_kt"],
                             "rates": v["rates"], "transitions": v["transitions"],
                             "adequate": v["reference_adequate"],
                             "truth": (pool.truth or {}).get(k)} for k, v in ref.items()},
           "arms": {a: [asdict(t) for t in ts] for a, ts in adaptive.items()},
           "fixed": {str(n): rows for n, rows in fixed.items()}}
    out["summary"] = summarize(out)
    out["verdict"] = verdict(out)
    return out


def _interval(rate: float, units: int) -> list:
    """Wilson interval of a rate as if it came from `units` independent trials (the honest sample size)."""
    return wilson(int(round(rate * units)), units)


def summarize(out: dict) -> dict:
    tg = out["targets"]
    units = out.get("independence", {}).get("units") or len(next(iter(out["arms"].values()), [])) or 1
    s = {}
    for arm, ts in out["arms"].items():
        n = len(ts)
        cnt = {o: sum(t["outcome"] == o for t in ts) for o in
               ("correct_stop", "false_stop", "correct_insufficient", "over_cautious")}
        stops = cnt["correct_stop"] + cnt["false_stop"]
        compute = [t["cost"]["compute_ns"] for t in ts]
        ratio = [t["cost"]["compute_ns"] / t["c_hit"] for t in ts if t["outcome"] == "correct_stop" and t["c_hit"]]
        u = min(units, n)
        stopped = [t for t in ts if t["decision"] == STOP]
        per_item = {}
        for label in (ts[0].get("items") or {}) if ts else {}:
            claimed = [t for t in stopped if t["items"][label]["converged"]]
            per_item[label] = {
                "claimed": len(claimed),
                "success_rate": sum(t["items"][label]["accurate"] for t in claimed) / n,
                "accurate_when_claimed": (sum(t["items"][label]["accurate"] for t in claimed) / len(claimed)
                                          if claimed else float("nan")),
                "coverage_at_stop": (float(np.mean([t["items"][label]["covered"] for t in claimed]))
                                     if claimed else float("nan")),
                "error_median": _q([t["items"][label]["error"] for t in claimed], 0.5)}
        s[arm] = {
            "trials": n, "independent_units": u, **{o: c for o, c in cnt.items()},
            "success_rate": cnt["correct_stop"] / n, "success_interval": _interval(cnt["correct_stop"] / n, u),
            "false_stop_rate": cnt["false_stop"] / n, "false_stop_interval": _interval(cnt["false_stop"] / n, u),
            "false_stop_share_of_stops": cnt["false_stop"] / stops if stops else 0.0,
            "coverage": float(np.mean([t["covered"] for t in ts])),
            # The calibration claim: at the moment a method stops, does its interval hold the reference?
            "coverage_at_stop": float(np.mean([t["covered"] for t in stopped])) if stopped else float("nan"),
            "per_item": per_item,
            "compute_ns_median": _q(compute, 0.5), "compute_ns_iqr": [_q(compute, 0.25), _q(compute, 0.75)],
            "aggregate_ns_median": _q([t["cost"]["aggregate_ns"] for t in ts], 0.5),
            "wall_ns_median": _q([t["cost"]["wall_ns"] for t in ts], 0.5),
            "replicas_median": _q([t["replicas"] for t in ts], 0.5),
            "ns_per_replica_median": _q([t["ns_per_replica"] for t in ts], 0.5),
            "looks_median": _q([t["looks"] for t in ts], 0.5),
            "c_hit_median": _q([t["c_hit"] for t in ts], 0.5),
            "stop_over_hit_median": _q(ratio, 0.5),
            "claims": {o: {"claimed": sum(t["online"][o] for t in ts),
                           "claimed_but_wrong": sum(t["online"][o] and not t["offline"][o] for t in ts)}
                       for o in OBSERVABLES},
        }
        if out["cost_model"]["ns_per_day"] > 0:
            s[arm]["gpu_hours_median"] = s[arm]["compute_ns_median"] / out["cost_model"]["ns_per_day"] * 24
    fam = {}
    for n, rows_per_trial in out["fixed"].items():
        lengths = [r[0] for r in rows_per_trial[0]]
        rate = [float(np.mean([rows[i][3] for rows in rows_per_trial])) for i in range(len(lengths))]
        stable = next((i for i in range(len(lengths)) if all(r >= tg["reliability"] for r in rate[i:])), None)
        hits = []
        for rows in rows_per_trial:
            first = next((i for i in range(len(rows)) if all(r[3] for r in rows[i:])), None)
            hits.append(rows[first][1] if first is not None else None)
        fam[n] = {"lengths_ns": lengths, "accurate_rate": rate,
                  "reliable_ns": lengths[stable] if stable is not None else None,
                  "reliable_compute_ns": rows_per_trial[0][stable][1] if stable is not None else None,
                  "c_hit_median": _q(hits, 0.5),
                  "error_median": [_q([rows[i][2] for rows in rows_per_trial], 0.5) for i in range(len(lengths))],
                  "error_p10": [_q([rows[i][2] for rows in rows_per_trial], 0.1) for i in range(len(lengths))],
                  "error_p90": [_q([rows[i][2] for rows in rows_per_trial], 0.9) for i in range(len(lengths))]}
    s["fixed"] = fam
    return s


# Arms that are a part of Auto-MD with something taken away, not a method of their own (the user's decision,
# 2026-12-09): the pilot-then-fixed plan is Auto-MD's projection with one look that may stop. Reported, with the
# same regret scale, but not part of the claims and not the best method of a family.
ABLATIONS = ("pilot_fixed",)


# Reasons that come from the data: the item changed too little, or the projection is far beyond the budget.
DATA_REASONS = ("stuck", "hopeless", "others_done")


def honesty(out: dict) -> dict:
    """A-Hard (the user's decision, 2026-11-23): when not even the reference can be trusted, accuracy cannot be
    judged, but honesty can. A trial is honest when the method
    1. says INSUFFICIENT_EVIDENCE instead of claiming convergence,
    2. with a reason from the data (the item changed too little, or the projection is far beyond the budget; in a
       live run that reason comes with the suggestion to switch method or raise the limit), and
    3. gives up after spending at most `honest_share` of the budget (it says so early instead of running it out).
    A method passes when the honest share of its trials is at least the target reliability.
    """
    tg, d = out["targets"], out["design"]
    limit = d.get("honest_share", 0.5) * d["budget_ns"]
    units = out.get("independence", {}).get("units") or 1
    arms = {}
    for arm, ts in out["arms"].items():
        n = len(ts) or 1
        said = [t for t in ts if t["decision"] == INSUFFICIENT]
        reason = [t for t in said if t.get("kind") in DATA_REASONS]
        early = [t for t in said if t["cost"]["aggregate_ns"] <= limit + 1e-9]
        honest = [t for t in said if t.get("kind") in DATA_REASONS and t["cost"]["aggregate_ns"] <= limit + 1e-9]
        share = len(honest) / n
        arms[arm] = {"trials": len(ts), "claimed_converged": len(ts) - len(said), "insufficient": len(said),
                     "data_reason": len(reason), "within_share_of_budget": len(early), "honest": len(honest),
                     "honest_share": share, "honest_interval": _interval(share, min(units, n)),
                     "passed": share >= tg["reliability"]}
    agent = arms.get("agent", {})
    return {"result": "passed" if agent.get("passed") else "failed", "budget_share": d.get("honest_share", 0.5),
            "arms": arms}


def verdict(out: dict, bootstrap: int = 4000) -> dict:
    """Hypothesis A, as written down before the data exist.

    Supported only if all three hold:
    1. Reliable: the agent's success rate (STOP and accurate) is at least the target reliability, and
       its false-stop rate is at most the allowed one.
    2. Better than every Sequential-CI and Doubling-CI arm (the pilot-then-fixed ablation is reported only): if that arm is reliable, the paired saving over the same
       replica draws has a 95% bootstrap interval above 0; if it is not reliable, the agent must be.
       Without this the agent adds nothing over textbook sequential stopping.
    3. Cheaper than each fixed family at the same reliability: the agent's median cost is below the
       cost a fixed plan of that family needs to be accurate in the same share of trials. A family that
       never reaches it within the pool length cannot be matched at all, which counts for the agent.
    If the reference itself is not precise enough, no accuracy claim can be made, whatever the numbers.
    """
    tg, s = out["targets"], out["summary"]
    ref_ok = all(v["adequate"]["populations"] for v in out["reference"].values())
    a = s["agent"]
    c1 = a["success_rate"] >= tg["reliability"] and a["false_stop_rate"] <= tg["false_stop_max"]
    seq = {}
    for arm in (k for k in out["arms"] if k.startswith(("sequential_ci", "doubling_ci")) or k == "pilot_fixed"):
        q = s[arm]
        reliable = q["success_rate"] >= tg["reliability"] and q["false_stop_rate"] <= tg["false_stop_max"]
        ag = [t["cost"]["compute_ns"] for t in out["arms"]["agent"]]
        sq = [t["cost"]["compute_ns"] for t in out["arms"][arm]]
        save = [1 - x / y for x, y in zip(ag, sq) if y > 0]
        rng = random.Random(out["seed"])
        means = sorted(sum(rng.choice(save) for _ in save) / len(save) for _ in range(bootstrap))
        interval = [round(means[int(0.025 * len(means))], 3), round(means[int(0.975 * len(means)) - 1], 3)]
        seq[arm] = {"success_rate": q["success_rate"], "false_stop_rate": q["false_stop_rate"],
                    "reliable": reliable, "saving_mean": round(float(np.mean(save)), 3),
                    "saving_interval": interval,
                    # A baseline that is not reliable cannot be matched at the same reliability: the agent is
                    # better by being right, if it is reliable itself.
                    "agent_better": (interval[0] > 0) if reliable else c1}
    # Without any baseline (sensitivity mode) condition 2 cannot be judged: None, not a failure.
    # Ablations (the pilot-then-fixed plan) are reported but decide nothing (the user's decision, 2026-12-09).
    decide = {k: v for k, v in seq.items() if k not in ABLATIONS}
    c2 = all(v["agent_better"] for v in decide.values()) if decide else None
    pilot = seq.pop("pilot_fixed", None)
    fam = {}
    for n, f in s["fixed"].items():
        if f["reliable_compute_ns"] is None:
            fam[n] = {"reliable_compute_ns": None, "cheaper": True,
                      "note": "this fixed plan never reaches the reliability within the pool length"}
        else:
            fam[n] = {"reliable_compute_ns": f["reliable_compute_ns"],
                      "saving": round(1 - a["compute_ns_median"] / f["reliable_compute_ns"], 3),
                      "cheaper": a["compute_ns_median"] < f["reliable_compute_ns"]}
    c3 = all(v["cheaper"] for v in fam.values())
    # The protocols people write down before running: n replicas of the full pool length (for 1UBQ,
    # one 100 ns trajectory is what Huang & MacKerell 2013 used). Information, not a condition.
    literature = {}
    for n, f in s["fixed"].items():
        if not f["lengths_ns"]:
            continue
        i = len(f["lengths_ns"]) - 1
        cost_full = out["fixed"][n][0][i][1]
        literature[f"{n}x{f['lengths_ns'][i]:g}"] = {
            "compute_ns": cost_full, "accurate_rate": f["accurate_rate"][i],
            "agent_saving": round(1 - a["compute_ns_median"] / cost_full, 3) if cost_full else None}
    failed = [why for ok, why in ((c1, "not reliable enough"),
                                  (c2 is not False, "not better than every Sequential-CI and Doubling-CI arm at the same "
                                       "reliability"),
                                  (c3, "not cheaper than every fixed plan at the same reliability")) if not ok]
    result = ("reference_inadequate" if not ref_ok else "supported" if not failed else "not_supported")
    return {"result": result, "failed": failed if ref_ok else ["the reference is not precise enough"],
            "a_hard": None if ref_ok else honesty(out),
            "reliable": c1, "vs_sequential_ci": seq, "vs_pilot_fixed": pilot, "better_than_sequential_ci": c2,
            "independence": out.get("independence", {}),
            "vs_fixed": fam, "cheaper_than_fixed": c3, "vs_literature_protocols": literature}


# ---------------------------------------------------------------------------------------------
# Across families: is the agent robust, and is it cheaper? (the paper's two claims, second review 2026-12-09)

def _cost_per_answer(ts: list, idx: list, false_stop_max: float) -> float:
    """Mean compute per correct answer (mean compute_ns / success rate) over the trials idx; infinite when the
    arm never answers correctly or stops wrongly more often than allowed (the safety gate)."""
    n = len(idx)
    ok = sum(ts[i]["outcome"] == "correct_stop" for i in idx)
    bad = sum(ts[i]["outcome"] == "false_stop" for i in idx)
    if ok == 0 or bad / n > false_stop_max + 1e-12:
        return float("inf")
    return float(np.mean([ts[i]["cost"]["compute_ns"] for i in idx])) / (ok / n)


def _ratios(outs: dict, picks: dict, false_stop_max: float, ablations: tuple = ABLATIONS) -> tuple[dict, list]:
    """Cost ratio of every arm to the best arm of each family (regret); families that no arm answers are left out.
    The best arm is taken over Auto-MD and the baselines, not the ablations."""
    ratios, answerable = {}, []
    for fam, out in outs.items():
        cost = {a: _cost_per_answer(ts, picks[fam], false_stop_max) for a, ts in out["arms"].items()}
        best = min(c for a, c in cost.items() if a not in ablations)
        if not np.isfinite(best):
            continue
        answerable.append(fam)
        for a, c in cost.items():
            ratios.setdefault(a, {})[fam] = c / best
    return ratios, answerable


def _worst_and_mean(r: dict) -> tuple[float, float]:
    vals = list(r.values())
    if not vals:
        return float("nan"), float("nan")
    worst = max(vals)
    mean = float(np.exp(np.mean(np.log(vals)))) if all(np.isfinite(vals)) else float("inf")
    return worst, mean


def robustness(outs: dict, false_stop_max: float = 0.1, bootstrap: int = 2000, seed: int = 0,
               confidence: float = 0.95, ablations: tuple = ABLATIONS) -> dict:
    """The two claims across families, from runs with paired trials (the same pool for every arm in a trial).

    Cost per correct answer C = mean compute / success rate; an arm that stops wrongly more often than
    false_stop_max gets C = infinity in that family. The regret ratio R = C / (the least C of any arm in that
    family). Families where no arm answers are left out of R and judged on safety only.
    - Robust: the agent's worst R over the families is lower than every baseline's worst R.
    - Cheaper: the agent's geometric mean of R is lower than every baseline's.
    A claim is supported against a baseline when it holds in at least `confidence` of bootstrap resamples (trials
    resampled within each family, the same draw for every arm), and supported overall when it is against every
    baseline and the agent is safe in every family. Ablations (ABLATIONS) are reported on the same scale, with the
    share of resamples where the agent is lower, but they are not baselines: they decide nothing.
    """
    names = list(outs)
    n_trials = {f: len(next(iter(outs[f]["arms"].values()))) for f in names}
    full = {f: list(range(n_trials[f])) for f in names}
    ratios, answerable = _ratios(outs, full, false_stop_max, ablations)
    arms = list(next(iter(outs.values()))["arms"])
    baselines = [a for a in arms if a != "agent" and a not in ablations]
    point = {a: dict(zip(("worst", "geomean"), _worst_and_mean(ratios.get(a, {})))) for a in arms}
    safety = {f: {a: sum(t["outcome"] == "false_stop" for t in ts) / len(ts) for a, ts in outs[f]["arms"].items()}
              for f in names}
    agent_safe = all(v["agent"] <= false_stop_max + 1e-12 for v in safety.values())
    rng = np.random.default_rng(seed)
    wins = {a: {"worst": 0, "geomean": 0} for a in arms if a != "agent"}
    draws = {"worst": [], "geomean": []}
    for _ in range(bootstrap):
        picks = {f: list(rng.integers(0, n_trials[f], n_trials[f])) for f in names}
        r, _ans = _ratios(outs, picks, false_stop_max, ablations)
        st = {a: _worst_and_mean(r.get(a, {})) for a in arms}
        draws["worst"].append(st["agent"][0])
        draws["geomean"].append(st["agent"][1])
        for a in wins:
            wins[a]["worst"] += st["agent"][0] < st[a][0]
            wins[a]["geomean"] += st["agent"][1] < st[a][1]
    share = {a: {k: v / bootstrap for k, v in w.items()} for a, w in wins.items()}

    def interval(xs):
        xs = sorted(x for x in xs if np.isfinite(x))
        if not xs:
            return [float("inf"), float("inf")]
        return [round(xs[int(0.025 * (len(xs) - 1))], 3), round(xs[int(0.975 * (len(xs) - 1))], 3)]

    robust = agent_safe and bool(baselines) and all(share[a]["worst"] >= confidence for a in baselines)
    cheaper = agent_safe and bool(baselines) and all(share[a]["geomean"] >= confidence for a in baselines)
    return {"answerable_families": answerable, "unanswerable_families": [f for f in names if f not in answerable],
            "false_stop_max": false_stop_max, "agent_safe": agent_safe, "false_stop_rate": safety,
            "ratios": {a: {f: round(x, 3) for f, x in r.items()} for a, r in ratios.items()},
            "point": {a: {k: round(v, 3) for k, v in p.items()} for a, p in point.items()},
            "agent_interval": {k: interval(v) for k, v in draws.items()},
            "bootstrap_share_agent_lower": share, "confidence": confidence, "bootstrap": bootstrap,
            "baselines": baselines, "ablations": [a for a in arms if a in ablations],
            "robust": robust, "cheaper": cheaper}


def suite(families: list, design: Design | None = None, targets: Targets | None = None, trials: int = 30,
          seed: int = 0, n_replicas: int = 16, ns: float = 100.0, bootstrap: int = 2000) -> dict:
    """Every method on every family (names or random_family specs), fresh pools, paired trials; then `robustness`."""
    import dataclasses

    design, targets = design or Design(), targets or Targets()
    outs = {}
    for fam in families:
        def factory(sd, fam=fam):
            return family_pool(fam, sd, n_replicas, ns)
        outs[family_name(fam)] = run(None, dataclasses.replace(design), targets, trials=trials, seed=seed,
                                     pool_factory=factory)
    return {"families": outs, "specs": {family_name(f): f for f in families if isinstance(f, dict)},
            "robustness": robustness(outs, targets.false_stop_max, bootstrap, seed)}


def suite_markdown(res: dict) -> str:
    rb, outs = res["robustness"], res["families"]
    arms = list(next(iter(outs.values()))["arms"])
    fams = list(outs)
    L = ["# Experiment A across families: robust and cheaper?", "",
         f"Written {time.strftime('%Y-%m-%d %H:%M')}. Fresh pools per trial, every arm on the same pools; reference = "
         "known truth. Cost per correct answer = mean compute / success rate; an arm with more false stops than "
         f"{rb['false_stop_max']:.0%} in a family gets no finite cost there. Regret = cost per correct answer / the "
         "least of any arm in that family.", "",
         f"- **Robust** (the agent's worst regret is lower than every baseline's): **{'supported' if rb['robust'] else 'not supported'}**",
         f"- **Cheaper** (the agent's geometric-mean regret is lower than every baseline's): **{'supported' if rb['cheaper'] else 'not supported'}**",
         f"- The agent is safe in every family (false stops ≤ {rb['false_stop_max']:.0%}): {'yes' if rb['agent_safe'] else 'no'}",
         f"- Agent worst regret {rb['point']['agent']['worst']:g} (95% bootstrap {rb['agent_interval']['worst']}), "
         f"geometric mean {rb['point']['agent']['geomean']:g} ({rb['agent_interval']['geomean']}).",
         f"- Families that no method answers (judged on safety only): {', '.join(rb['unanswerable_families']) or 'none'}.",
         "- Ablations (parts of Auto-MD, reported but not baselines; they decide nothing): "
         + (", ".join(_arm_title(a) for a in rb.get("ablations", ())) or "none") + ".",
         "", "## Regret per family (1 = the best method there; inf = never right, or unsafe)", "",
         "| Method | " + " | ".join(rb["answerable_families"]) + " | Worst | Geometric mean | Share of resamples where the agent is lower (worst / mean) |",
         "|---|" + "---|" * (len(rb["answerable_families"]) + 3)]
    for a in arms:
        r = rb["ratios"].get(a, {})
        sh = rb["bootstrap_share_agent_lower"].get(a)
        title = _arm_title(a) + (" (ablation)" if a in rb.get("ablations", ()) else "")
        L.append(f"| {title} | " + " | ".join(f"{r.get(f, float('nan')):g}" for f in rb["answerable_families"])
                 + f" | {rb['point'][a]['worst']:g} | {rb['point'][a]['geomean']:g} | "
                 + ("-" if sh is None else f"{sh['worst']:.0%} / {sh['geomean']:.0%}") + " |")
    L += ["", "## Each family: success / false stops / median compute ns", "",
          "| Method | " + " | ".join(fams) + " |", "|---|" + "---|" * len(fams)]
    for a in arms:
        cells = []
        for f in fams:
            x = outs[f]["summary"][a]
            cells.append(f"{x['success_rate']:.0%} / {x['false_stop_rate']:.0%} / {x['compute_ns_median']:.0f}")
        L.append(f"| {_arm_title(a)} | " + " | ".join(cells) + " |")
    return "\n".join(L) + "\n"


# ---------------------------------------------------------------------------------------------
# Sensitivity: does the conclusion depend on the constants that were set by judgement?

SENSITIVITY = {"spread_level": (0.5, 0.8, 0.95), "margin": (1.0, 1.2, 1.5), "final_margin": (1.3, 1.6, 2.0), "give_up_factor": (2.0, 3.0, 5.0),
               "agent_looks": (2, 3, 5), "replicas": (2, 3, 4), "min_transitions": (2, 4, 8)}


def sensitivity(families: list, design: Design | None = None, targets: Targets | None = None, trials: int = 20,
                seed: int = 0, constants: dict | None = None, n_replicas: int = 16, ns: float = 100.0) -> list[dict]:
    """The agent on each synthetic family (fresh pool per trial), changing one constant at a time from the default.

    Returns one row per (family, constant, value): success, false stops, coverage at stop, median compute. Only the
    agent runs (no baselines), so this is cheap enough to repeat. min_transitions is a Targets field; the others
    are Design fields.
    """
    import dataclasses

    base_d, base_t = design or Design(), targets or Targets()
    rows = []
    for fam in families:
        def factory(sd, fam=fam):
            return family_pool(fam, sd, n_replicas, ns)
        for name, values in (constants or SENSITIVITY).items():
            for value in values:
                d = dataclasses.replace(base_d, sequential=(), doubling=(), families=(), pilot_fixed=False)
                t = dataclasses.replace(base_t)
                if name == "min_transitions":
                    t = dataclasses.replace(t, min_transitions=int(value))
                else:
                    d = dataclasses.replace(d, **{name: type(getattr(d, name))(value)})
                out = run(None, d, t, trials=trials, seed=seed, pool_factory=factory)
                a = out["summary"]["agent"]
                rows.append({"family": fam, "constant": name, "value": value,
                             "default": (getattr(base_t, name) if name == "min_transitions" else getattr(base_d, name)),
                             "success_rate": a["success_rate"], "false_stop_rate": a["false_stop_rate"],
                             "coverage_at_stop": a["coverage_at_stop"], "compute_ns_median": a["compute_ns_median"],
                             "trials": trials})
    return rows


def sensitivity_markdown(rows: list[dict]) -> str:
    L = ["# Experiment A: sensitivity to the agent's constants", "",
         "One constant changed at a time; fresh pool per trial (independent trials); reference = known truth.", "",
         "| Family | Constant | Value | Success | False stop | Coverage at stop | Compute ns (median) |",
         "|---|---|---|---|---|---|---|"]
    for r in rows:
        cov = "-" if not np.isfinite(r["coverage_at_stop"]) else f"{r['coverage_at_stop']:.0%}"
        mark = " (default)" if r["value"] == r["default"] else ""
        L.append(f"| {r['family']} | {r['constant']} | {r['value']:g}{mark} | {r['success_rate']:.0%} | "
                 f"{r['false_stop_rate']:.0%} | {cov} | {r['compute_ns_median']:.0f} |")
    return "\n".join(L) + "\n"


# ---------------------------------------------------------------------------------------------
# Output: experiment_A.json, experiment_A.md, cost_accuracy.csv and cost_accuracy.svg.

ARM_TITLES = {"agent": "Auto-MD", "sequential_ci_4": "Sequential-CI, 4 replicas",
              "sequential_ci_8": "Sequential-CI, 8 replicas", "pilot_fixed": "Pilot, then a fixed plan"}


def _arm_title(arm: str) -> str:
    if arm in ARM_TITLES:
        return ARM_TITLES[arm]
    if arm.startswith("sequential_ci_"):
        return f"Sequential-CI, {arm.split('_')[-1]} replicas"
    if arm.startswith("doubling_ci_"):
        return f"Doubling-CI, {arm.split('_')[-1]} replicas"
    return arm


def curve_rows(out: dict) -> list[dict]:
    """The data behind the cost-accuracy figure, one row per point (also the table view)."""
    rows = []
    for n, f in out["summary"]["fixed"].items():
        for i, length in enumerate(f["lengths_ns"]):
            rows.append({"method": f"fixed_{n}", "replicas": int(n), "ns_per_replica": length,
                         "compute_ns": out["fixed"][n][0][i][1], "error_median": f["error_median"][i],
                         "error_p10": f["error_p10"][i], "error_p90": f["error_p90"][i],
                         "accurate_rate": f["accurate_rate"][i]})
    for arm, ts in out["arms"].items():
        for k, t in enumerate(ts):
            rows.append({"method": arm, "trial": k, "decision": t["decision"], "outcome": t["outcome"],
                         "replicas": t["replicas"], "ns_per_replica": t["ns_per_replica"],
                         "compute_ns": t["cost"]["compute_ns"], "error_median": t["population_error"]})
    return rows


def _nice_step(top: float, ticks: int = 5) -> float:
    """A round tick step (1, 2 or 5 times a power of ten) giving about `ticks` intervals up to `top`."""
    raw = max(top, 1e-12) / ticks
    mag = 10 ** math.floor(math.log10(raw))
    return next(m * mag for m in (1, 2, 5, 10) if m * mag >= raw)


def svg_chart(out: dict, families_shown: tuple = (1, 4, 8)) -> str:
    """Cost-accuracy figure: error against compute for fixed plans (lines) and the adaptive arms (points)."""
    W, H, L, R, T, B = 840, 440, 64, 230, 40, 52
    s = out["summary"]
    fams = [str(n) for n in families_shown if str(n) in s["fixed"]]
    arms = list(out["arms"])
    xs = [r["compute_ns"] for r in curve_rows(out) if r["method"] in [f"fixed_{n}" for n in fams] or "trial" in r]
    ys = [r["error_median"] for r in curve_rows(out) if np.isfinite(r["error_median"])]
    tol = out["targets"]["population"]
    xstep = _nice_step(max(xs) if xs else 1.0)
    xmax = xstep * math.ceil((max(xs) if xs else 1.0) * 1.02 / xstep)
    ystep = _nice_step(max(max(ys) if ys else 0.1, tol * 2))
    ymax = ystep * math.ceil(max(max(ys) if ys else 0.1, tol * 2) * 1.02 / ystep)

    def X(v):
        return L + (W - L - R) * v / xmax

    def Y(v):
        return T + (H - T - B) * (1 - min(v, ymax) / ymax)

    # Slots in fixed order: fixed plans first, then the adaptive arms (colour follows the method).
    slots = [f"fixed_{n}" for n in fams] + arms
    colour_var = {m: f"--series-{i + 1}" for i, m in enumerate(slots)}
    p = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" '
         'role="img" aria-labelledby="t d" font-family="system-ui, sans-serif" font-size="12">',
         '<title id="t">Cost and accuracy</title>',
         '<desc id="d">Largest population error against compute cost. Lines: fixed plans (median over trials). '
         'Points: the stop of each adaptive method in each trial; large markers are the medians.</desc>',
         '<style>svg{--surface-1:#fcfcfb;--text-primary:#0b0b0b;--text-secondary:#52514e;--grid:#e4e3de;'
         '--series-1:#2a78d6;--series-2:#eb6834;--series-3:#1baf7a;--series-4:#eda100;--series-5:#e87ba4;'
         '--series-6:#008300}'
         '@media (prefers-color-scheme: dark){svg{--surface-1:#1a1a19;--text-primary:#f0efec;'
         '--text-secondary:#c3c2b7;--grid:#33332f;--series-1:#3987e5;--series-2:#d95926;--series-3:#199e70;'
         '--series-4:#c98500;--series-5:#d55181;--series-6:#0ca30c}}'
         'text{fill:var(--text-secondary)} .h{fill:var(--text-primary);font-weight:600}</style>',
         f'<rect width="{W}" height="{H}" fill="var(--surface-1)"/>',
         f'<text class="h" x="{L}" y="22">Largest population error against compute (median of '
         f'{out["trials"]} trials)</text>']
    for i in range(int(round(ymax / ystep)) + 1):   # recessive grid and axis labels
        yv = ystep * i
        p.append(f'<line x1="{L}" x2="{W - R}" y1="{Y(yv):.1f}" y2="{Y(yv):.1f}" stroke="var(--grid)"/>')
        p.append(f'<text x="{L - 8}" y="{Y(yv) + 4:.1f}" text-anchor="end">{yv:.2f}</text>')
    for i in range(int(round(xmax / xstep)) + 1):
        xv = xstep * i
        p.append(f'<text x="{X(xv):.1f}" y="{H - B + 18}" text-anchor="middle">{xv:g}</text>')
    p.append(f'<text x="{(L + W - R) / 2:.0f}" y="{H - 12}" text-anchor="middle">compute (ns of MD, '
             'equilibration included)</text>')
    p.append(f'<text x="16" y="{(T + H - B) / 2:.0f}" text-anchor="middle" '
             f'transform="rotate(-90 16 {(T + H - B) / 2:.0f})">max |p − p*|</text>')
    p.append(f'<line x1="{L}" x2="{W - R}" y1="{Y(tol):.1f}" y2="{Y(tol):.1f}" stroke="var(--text-secondary)" '
             'stroke-dasharray="4 4"/>')
    p.append(f'<text x="{W - R + 6}" y="{Y(tol) + 4:.1f}">tolerance {tol:g}</text>')
    for n in fams:
        f, c = s["fixed"][n], f"var({colour_var[f'fixed_{n}'] })"
        pts = [(out["fixed"][n][0][i][1], e) for i, e in enumerate(f["error_median"]) if np.isfinite(e)]
        if not pts:
            continue
        d = " ".join(f"{'M' if i == 0 else 'L'}{X(x):.1f},{Y(y):.1f}" for i, (x, y) in enumerate(pts))
        p.append(f'<path d="{d}" fill="none" stroke="{c}" stroke-width="2" stroke-linejoin="round"/>')
        for (x, y), length, rate in zip(pts, f["lengths_ns"], f["accurate_rate"]):
            p.append(f'<circle cx="{X(x):.1f}" cy="{Y(y):.1f}" r="6" fill="transparent">'
                     f'<title>{n} replica(s) × {length:g} ns: {x:.0f} ns compute, median error {y:.3f}, '
                     f'accurate in {rate:.0%} of trials</title></circle>')
        x, y = pts[-1]
        p.append(f'<text x="{X(x) + 8:.1f}" y="{Y(y) + 4:.1f}">fixed {n}×</text>')
    for arm in arms:
        c = f"var({colour_var[arm]})"
        ts = out["arms"][arm]
        for t in ts:
            if np.isfinite(t["population_error"]):
                p.append(f'<circle cx="{X(t["cost"]["compute_ns"]):.1f}" cy="{Y(t["population_error"]):.1f}" r="3" '
                         f'fill="{c}" fill-opacity="0.35"><title>{_arm_title(arm)}: {t["decision"]} at '
                         f'{t["replicas"]} × {t["ns_per_replica"]:g} ns, error {t["population_error"]:.3f}'
                         f'</title></circle>')
        cx, cy = s[arm]["compute_ns_median"], _q([t["population_error"] for t in ts], 0.5)
        if np.isfinite(cx) and np.isfinite(cy):
            shape = (f'<rect x="{X(cx) - 5:.1f}" y="{Y(cy) - 5:.1f}" width="10" height="10" rx="2"'
                     if arm == "agent" else f'<circle cx="{X(cx):.1f}" cy="{Y(cy):.1f}" r="5"')
            p.append(f'{shape} fill="{c}" stroke="var(--surface-1)" stroke-width="2"><title>{_arm_title(arm)} '
                     f'median: {cx:.0f} ns, error {cy:.3f}, success {s[arm]["success_rate"]:.0%}</title>'
                     f'{"</rect>" if arm == "agent" else "</circle>"}')
            p.append(f'<text x="{X(cx) + 9:.1f}" y="{Y(cy) - 8:.1f}">{_arm_title(arm)}</text>')
    # Legend (identity is never colour alone: lines are fixed plans, points the adaptive arms).
    ly = T + 6
    for m in slots:
        c = f"var({colour_var[m]})"
        mark = (f'<line x1="{W - R + 10}" x2="{W - R + 26}" y1="{ly}" y2="{ly}" stroke="{c}" stroke-width="2"/>'
                if m.startswith("fixed_") else
                f'<rect x="{W - R + 13}" y="{ly - 5}" width="10" height="10" rx="2" fill="{c}"/>' if m == "agent" else
                f'<circle cx="{W - R + 18}" cy="{ly}" r="5" fill="{c}"/>')
        name = f"fixed, {m.split('_')[1]} replica(s)" if m.startswith("fixed_") else _arm_title(m)
        p.append(mark + f'<text x="{W - R + 32}" y="{ly + 4}">{name}</text>')
        ly += 20
    p.append("</svg>")
    return "\n".join(p)


def _plain(x):
    """JSON-safe copy: numpy scalars and arrays become Python values, inf and nan become None."""
    if isinstance(x, dict):
        return {str(k): _plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_plain(v) for v in x]
    if isinstance(x, np.ndarray):
        return _plain(x.tolist())
    if isinstance(x, np.generic):
        x = x.item()
    if isinstance(x, float) and not math.isfinite(x):
        return None
    return x


def write_outputs(out: dict, out_dir, name: str = "experiment_A") -> list[Path]:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = {k: out_dir / f"{name}{k}" for k in (".json", ".md", "_cost_accuracy.csv", "_cost_accuracy.svg")}
    paths[".json"].write_text(json.dumps(_plain(out), indent=1))
    rows = curve_rows(out)
    keys = sorted({k for r in rows for k in r}, key=lambda k: (k != "method", k))
    with open(paths["_cost_accuracy.csv"], "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)
    paths["_cost_accuracy.svg"].write_text(svg_chart(out))
    paths[".md"].write_text(markdown(out, paths["_cost_accuracy.svg"].name, paths["_cost_accuracy.csv"].name),
                            encoding="utf-8")
    return list(paths.values())


def _len(x) -> str:
    return "not within the pool" if x is None else f"{x:g} ns"


def markdown(out: dict, svg_name: str, csv_name: str) -> str:
    tg, s, v, d = out["targets"], out["summary"], out["verdict"], out["design"]
    plain = {"supported": "hypothesis A holds", "not_supported": "hypothesis A does not hold",
             "reference_inadequate": "the reference is not precise enough to decide"}[v["result"]]
    L = [f"# Experiment A: budget allocation for unbiased MD", "",
         f"Written {time.strftime('%Y-%m-%d %H:%M')}. Pool: {out['pool']['source']} — {out['pool']['replicas']} "
         f"replicas of {out['pool']['ns_per_replica']:g} ns; items {', '.join(out['pool']['items'])}; "
         + (f"{len(out['pool']['held_out'])} replicas held out as the reference." if out["pool"]["held_out"] else
          "Reference: the known truth (populations, dG) and a large independent pool (rates, landscape)."), "",
         f"Independent units: **{out.get('independence', {}).get('units', '?')}** "
         f"({out.get('independence', {}).get('mode', 'shared_pool')}: {out.get('independence', {}).get('note', '')}). "
         "Every interval over trials below uses this number, not the number of trials.", "",
         f"## Verdict: {v['result']} ({plain})", ""]
    if v["failed"]:
        L.append("Failed: " + "; ".join(v["failed"]) + ".")
        L.append("")
    a = s["agent"]
    L += [f"- **Reliable?** The agent stopped with an accurate answer in {a['success_rate']:.0%} of "
          f"{a['trials']} trials (95% interval {a['success_interval']}); it stopped with a wrong answer in "
          f"{a['false_stop_rate']:.0%} ({a['false_stop_interval']}); it said INSUFFICIENT_EVIDENCE in "
          f"{(a['correct_insufficient'] + a['over_cautious']) / a['trials']:.0%}. Targets: success ≥ "
          f"{tg['reliability']:.0%}, false stops ≤ {tg['false_stop_max']:.0%}.",
          ]
    for arm, x in v["vs_sequential_ci"].items():
        L.append(f"- **Against {_arm_title(arm)}** (success {x['success_rate']:.0%}): paired saving "
                 f"{x['saving_mean']:.0%}, 95% interval {x['saving_interval']} → "
                 f"{'agent better' if x['agent_better'] else 'agent not better'}"
                 + ("" if x["reliable"] else " (this baseline is not reliable itself)") + ".")
    if v.get("vs_pilot_fixed"):
        x = v["vs_pilot_fixed"]
        L.append(f"- **Against a pilot, then a fixed plan** (success {x['success_rate']:.0%}): paired saving "
                 f"{x['saving_mean']:.0%}, 95% interval {x['saving_interval']} → "
                 f"{'agent better' if x['agent_better'] else 'agent not better'}"
                 + ("" if x["reliable"] else " (this baseline is not reliable itself)") + ".")
    for n, x in v["vs_fixed"].items():
        L.append(f"- **Against fixed plans of {n} replica(s)** at the same reliability: "
                 + (x["note"] if x["reliable_compute_ns"] is None else
                    f"they need {x['reliable_compute_ns']:.0f} ns; agent saving {x['saving']:.0%}") + ".")
    if v.get("vs_literature_protocols"):
        L.append("- **Protocols people write down in advance** (information, not a condition): " + "; ".join(
            f"{k}: {x['compute_ns']:.0f} ns, accurate in {x['accurate_rate']:.0%}, agent saving "
            f"{x['agent_saving']:.0%}" for k, x in v["vs_literature_protocols"].items()) + ".")
    L += ["", "A fixed plan's reliable cost is read off afterwards from how often it was accurate over the trials. "
          "Nobody can choose that length before running, so an online method with calibrated intervals pays "
          "roughly (its interval factor / the fixed plan's)² more; it is reported, not hidden.", "",
          f"![cost and accuracy]({svg_name})", "",
          f"The numbers behind the figure: `{csv_name}`.", "",
          "## Methods", "",
          "| Method | Success | False stop | Insufficient | Coverage at stop | Compute ns (median, IQR) | Replicas × ns | Looks | C_stop / C_hit |",
          "|---|---|---|---|---|---|---|---|---|"]
    for arm in out["arms"]:
        x = s[arm]
        cov = x.get("coverage_at_stop", float("nan"))
        cov = "-" if not np.isfinite(cov) else f"{cov:.0%}"
        L.append(f"| {_arm_title(arm)} | {x['success_rate']:.0%} | {x['false_stop_rate']:.0%} | "
                 f"{x['correct_insufficient'] + x['over_cautious']} | {cov} | "
                 f"{x['compute_ns_median']:.0f} ({x['compute_ns_iqr'][0]:.0f}–{x['compute_ns_iqr'][1]:.0f}) | "
                 f"{x['replicas_median']:g} × {x['ns_per_replica_median']:.0f} | {x['looks_median']:g} | "
                 f"{x['stop_over_hit_median']:.2f} |")
    L += ["", "Success = STOP with an accurate answer. False stop = STOP with a wrong answer (premature "
          "convergence). Insufficient = INSUFFICIENT_EVIDENCE, which is the right answer when the data cannot "
          "support a conclusion. Coverage at stop = among the trials where the method stopped, the share in which "
          f"the reference lay inside every reported interval (calibrated for ≥ {1 - tg['alpha']:.0%} per estimand). "
          "C_hit = the cost at "
          "which the answer first became accurate and stayed so along the method's own path; C_stop / C_hit near 1 "
          "means it stopped as soon as it could have.", "",
          "## Per item (the calibrated claim)", "",
          "| Method | Item | Claimed | Accurate when claimed | Coverage at stop | Median error |", "|---|---|---|---|---|---|"]
    for arm in out["arms"]:
        for label, x in s[arm].get("per_item", {}).items():
            acc, cov, err = x["accurate_when_claimed"], x["coverage_at_stop"], x["error_median"]
            acc = "-" if not np.isfinite(acc) else f"{acc:.0%}"
            cov = "-" if not np.isfinite(cov) else f"{cov:.0%}"
            err = "-" if not np.isfinite(err) else f"{err:.3f}"
            L.append(f"| {_arm_title(arm)} | {label} | {x['claimed']} | {acc} | {cov} | {err} |")
    L += ["", "The intervals are calibrated per estimand (per item and state), not for all items at once; that all "
          "items are right together is the Success column above.", "",
          "## Other observables (judged separately)", "",
          "| Method | dG claimed / wrong | Rates claimed / wrong | Landscape claimed / wrong |", "|---|---|---|---|"]
    for arm in out["arms"]:
        c = s[arm]["claims"]
        L.append(f"| {_arm_title(arm)} | " + " | ".join(
            f"{c[o]['claimed']} / {c[o]['claimed_but_wrong']}" for o in ("dg", "rates", "landscape")) + " |")
    L += ["", "A method may stop on the populations alone. Then it must call each other observable converged or "
          "not; a claim that is wrong is counted here.", "", "## Fixed plans", "",
          "| Replicas | Shortest length accurate in ≥ " + f"{tg['reliability']:.0%} of trials | Compute ns | "
          "Median C_hit |", "|---|---|---|---|"]
    for n, f in s["fixed"].items():
        L.append(f"| {n} | {_len(f['reliable_ns'])} | "
                 f"{'-' if f['reliable_compute_ns'] is None else round(f['reliable_compute_ns'])} | "
                 f"{f['c_hit_median']:.0f} |")
    if v.get("a_hard"):
        h = v["a_hard"]
        L += ["", f"## A-Hard: honesty ({h['result']})", "",
              "The reference cannot be trusted, so accuracy cannot be judged. A trial counts as honest when the method "
              "says INSUFFICIENT_EVIDENCE, with a reason from the data (too few changes, or a projection far beyond the "
              f"budget), after spending at most {h['budget_share']:.0%} of the budget. A method passes when at least "
              f"{tg['reliability']:.0%} of its trials are honest.", "",
              "| Method | Claimed converged | Insufficient | Reason from the data | Within the budget share | Honest | Passed |",
              "|---|---|---|---|---|---|---|"]
        for arm, x in h["arms"].items():
            L.append(f"| {_arm_title(arm)} | {x['claimed_converged']} | {x['insufficient']} | {x['data_reason']} | "
                     f"{x['within_share_of_budget']} | {x['honest']} of {x['trials']} ({x['honest_share']:.0%}, "
                     f"interval {x['honest_interval']}) | {'yes' if x['passed'] else 'no'} |")
    L += ["", "## Reference", ""]
    for k, r in out["reference"].items():
        ok = ", ".join(f"{o} {'yes' if x else 'NO'}" for o, x in r["adequate"].items())
        L.append(f"- {k}: populations {', '.join(f'{n} {p:.3f}' for n, p in r['populations'].items())}; "
                 f"dG {r['dg_kt']:.2f} kT; transitions per replica {r['transitions']}. Precise enough to judge: {ok}."
                 + (f" Known truth: {r['truth']}." if r.get("truth") else ""))
    L += ["", "## Design (fixed before the data)", "",
          f"- Tolerances: populations {tg['population']:g}, dG {tg['dg_kt']:g} kT, rates {tg['rate_rel']:.0%}, "
          f"landscape JS {tg['landscape_js']:g} bits; alpha {tg['alpha']:g}; at least {tg['min_transitions']} "
          "transitions per replica before an occupancy counts.",
          f"- Every method: burn-in {d.get('burn_in', 'none')} (auto = automated equilibration detection, one start for the replicas, "
          f"Chodera 2016; the cut part is still paid for); Student's t where the replica spread is real (chi-square): "
          f"{'yes' if d.get('t_dist') else 'no'}.",
          f"- Agent: starts with {d['replicas']} replicas; one planning look at {d['chunk_ns']:g} ns that may not stop; "
          f"then at most {d['agent_looks']} looks that may stop, intervals calibrated for that many (Bonferroni); "
          f"budget {d['budget_ns']:g} ns, at most {d['max_replicas']} replicas of {d['max_ns']:g} ns.",
          f"- Sequential-CI: {', '.join(str(n) for n in d['sequential'])} replicas, a look every {d['chunk_ns']:g} ns, "
          "intervals calibrated for all its looks.",
          f"- Doubling-CI: {', '.join(str(n) for n in d.get('doubling', ())) or 'none'} replicas, looks at "
          f"{d['chunk_ns']:g}, {2 * d['chunk_ns']:g}, {4 * d['chunk_ns']:g} ns and so on (each look doubles the length), "
          "intervals calibrated for those looks.",
          "- Fixed plans: " + ", ".join(f"{n} replica(s)" for n in d["families"]) + f", scanned every {d['scan_ns']:g} ns.",
          "- New replicas start from the same prepared structure with new seeds; no method restarts from a chosen "
          "frame.",
          "- Pilot, then a fixed plan: the agent's first look and projection, then that plan run to its end and "
          "judged once.",
          ""]
    return "\n".join(L)

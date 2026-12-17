# Development families: every method on the same ruler

Measured 2026-12-17 with the rules as they stand after section 9.2 of [preregistration.md](preregistration.md):
the agent looks every 5 ns per replica with no limit on the number of looks, starts with 5 replicas, and every
arm that looks more than once reports a confidence sequence. Command:

```bash
python -m mdagent experiment-a --suite equilibrium,biased_start,two_timescale,hidden_slow_start \
  --trials 30 --seed 1 --out runs/dev_families
```

**Verdict: the preregistered claims do not hold on these families.** Sequential-CI with 8 replicas is both more
robust and cheaper per correct answer than Auto-MD. Auto-MD never stopped wrongly; it answers less often because
it gives up when its projection does not reach the precision inside the budget. The one-look ablation is the
cheapest arm and the only unsafe one. Section 9.2 says what the paper claims from here.

The report of the run follows unchanged.

# Experiment A across families: robust and cheaper?

Written 2026-12-17 11:11. Fresh pools per trial, every arm on the same pools; reference = known truth. Cost per correct answer = mean compute / success rate; an arm with more false stops than 10% in a family gets no finite cost there. Regret = cost per correct answer / the least of any arm in that family.

- **Robust** (the agent's worst regret is lower than every baseline's): **not supported**
- **Cheaper** (the agent's geometric-mean regret is lower than every baseline's): **not supported**
- The agent is safe in every family (false stops ≤ 10%): yes
- Agent worst regret 2.614 (95% bootstrap [1.067, 4.438]), geometric mean 1.438 ([1.032, 1.826]).
- Families that no method answers (judged on safety only): hidden_slow_start.
- Ablations (parts of Auto-MD, reported but not baselines; they decide nothing): Pilot, then a fixed plan.

## Regret per family (1 = the best method there; inf = never right, or unsafe)

| Method | equilibrium | biased_start | two_timescale | Worst | Geometric mean | Share of resamples where the agent is lower (worst / mean) |
|---|---|---|---|---|---|---|
| Sequential-CI, 4 replicas | 1.24 | 1 | inf | inf | inf | 66% / 66% |
| Sequential-CI, 8 replicas | 1 | 1.167 | 1 | 1.167 | 1.053 | 11% / 8% |
| Doubling-CI, 4 replicas | 1.449 | 1.418 | inf | inf | inf | 67% / 67% |
| Doubling-CI, 8 replicas | 1.204 | 1.304 | 1.005 | 1.304 | 1.164 | 16% / 18% |
| Pilot, then a fixed plan (ablation) | 1.778 | 0.714 | 0.09 | 1.778 | 0.485 | 27% / 1% |
| Auto-MD | 1.064 | 1.069 | 2.614 | 2.614 | 1.438 | - |

## Each family: success / false stops / median compute ns

| Method | equilibrium | biased_start | two_timescale | hidden_slow_start |
|---|---|---|---|---|
| Sequential-CI, 4 replicas | 80% / 0% / 302 | 37% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 |
| Sequential-CI, 8 replicas | 100% / 0% / 285 | 53% / 0% / 705 | 13% / 0% / 805 | 0% / 0% / 805 |
| Doubling-CI, 4 replicas | 77% / 0% / 322 | 27% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 |
| Doubling-CI, 8 replicas | 100% / 0% / 325 | 53% / 0% / 805 | 13% / 0% / 805 | 0% / 0% / 805 |
| Pilot, then a fixed plan | 47% / 0% / 68 | 67% / 0% / 503 | 87% / 0% / 503 | 3% / 10% / 503 |
| Auto-MD | 100% / 0% / 303 | 27% / 0% / 240 | 3% / 0% / 577 | 0% / 0% / 215 |

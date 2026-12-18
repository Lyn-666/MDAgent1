# Held-out synthetic test on `paper-freeze-2`

Run on 2026-12-17 on the desktop CPU (34 minutes), with the preregistered command of section 4 of
[preregistration.md](preregistration.md) and only the commit changed to the tag `paper-freeze-2`:

```bash
git checkout paper-freeze-2
python -m mdagent experiment-a --suite equilibrium,biased_start,two_timescale,hidden_slow_start \
  --heldout 20 --heldout-commit e690965b9f2e9ca145a7aefe5463945b7237ceb9 --trials 30 --seed 1 \
  --out runs/paper_synthetic_freeze2
```

The hash seeds 20 new random families (seed 3868235355), none of which any earlier run has seen. The result for
`paper-freeze-1` stays as it was in [results_heldout_synthetic.md](results_heldout_synthetic.md); its families are
different ones, so the two cannot be compared family by family.

**Verdict: robust = not supported, cheaper = not supported.** Sequential-CI with 8 replicas has worst regret 1.167
and geometric mean 1.018; Auto-MD has 2.614 and 1.217, and is lower in only 1 % of the paired bootstrap resamples.

**What did hold.** No arm that looks more than once stopped wrongly in any of the 24 families (30 trials each): all
of them now report the same confidence sequence, and the guarantee it gives held throughout. The only false stops
came from the one-look ablation (10 % in hidden_slow_start, 3 % in three held-out families). On the first freeze
Auto-MD had stopped wrongly in 20 % of one held-out family. Auto-MD and Sequential-CI with 8 replicas answer the same
13 families. In 10 of them Auto-MD is the cheapest or within 8 % of it; in the other three it is far behind
(two_timescale 2.6x, heldout_16 2.1x, heldout_7 1.8x), because there it gives up before the data can decide.
Eleven families are answered by no method.

So the measurement says the same thing on unseen families as on the development ones (section 9.2): stopping at any
moment is safe, and it costs; Auto-MD wins small where it wins and loses large where it loses.

The report of the run follows unchanged.

# Experiment A across families: robust and cheaper?

Written 2026-12-17 21:21. Fresh pools per trial, every arm on the same pools; reference = known truth. Cost per correct answer = mean compute / success rate; an arm with more false stops than 10% in a family gets no finite cost there. Regret = cost per correct answer / the least of any arm in that family.

- **Robust** (the agent's worst regret is lower than every baseline's): **not supported**
- **Cheaper** (the agent's geometric-mean regret is lower than every baseline's): **not supported**
- The agent is safe in every family (false stops ≤ 10%): yes
- Agent worst regret 2.614 (95% bootstrap [1.364, 5.719]), geometric mean 1.217 ([1.06, 1.328]).
- Families that no method answers (judged on safety only): hidden_slow_start, heldout_4, heldout_5, heldout_8, heldout_9, heldout_10, heldout_12, heldout_15, heldout_17, heldout_18, heldout_19.
- Ablations (parts of Auto-MD, reported but not baselines; they decide nothing): Pilot, then a fixed plan.

## Regret per family (1 = the best method there; inf = never right, or unsafe)

| Method | equilibrium | biased_start | two_timescale | heldout_0 | heldout_1 | heldout_2 | heldout_3 | heldout_6 | heldout_7 | heldout_11 | heldout_13 | heldout_14 | heldout_16 | Worst | Geometric mean | Share of resamples where the agent is lower (worst / mean) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Sequential-CI, 4 replicas | 1.24 | 1 | inf | inf | 1.072 | 3.519 | 1.557 | 1.103 | inf | 1.279 | 18.917 | 1.152 | inf | inf | inf | 39% / 39% |
| Sequential-CI, 8 replicas | 1 | 1.167 | 1 | 1.03 | 1 | 1.017 | 1 | 1 | 1 | 1 | 1.037 | 1 | 1 | 1.167 | 1.018 | 1% / 1% |
| Doubling-CI, 4 replicas | 1.449 | 1.418 | inf | inf | 1.333 | 3.554 | 1.851 | 1.249 | inf | 1.407 | 18.948 | 1.339 | inf | inf | inf | 39% / 39% |
| Doubling-CI, 8 replicas | 1.204 | 1.304 | 1.005 | 1.217 | 1.363 | 1.386 | 1.354 | 1.254 | 1.128 | 1.192 | 1.245 | 1.293 | 1.349 | 1.386 | 1.249 | 4% / 33% |
| Pilot, then a fixed plan (ablation) | 1.778 | 0.714 | 0.09 | 0.86 | 1.538 | 1.181 | 1.712 | 1.469 | 0.259 | 1.398 | 0.823 | 1.728 | 0.105 | 1.778 | 0.751 | 10% / 1% |
| Auto-MD | 1.064 | 1.069 | 2.614 | 1 | 1.006 | 1 | 1.042 | 1.013 | 1.766 | 1.003 | 1 | 1.078 | 2.124 | 2.614 | 1.217 | - |

## Each family: success / false stops / median compute ns

| Method | equilibrium | biased_start | two_timescale | hidden_slow_start | heldout_0 | heldout_1 | heldout_2 | heldout_3 | heldout_4 | heldout_5 | heldout_6 | heldout_7 | heldout_8 | heldout_9 | heldout_10 | heldout_11 | heldout_12 | heldout_13 | heldout_14 | heldout_15 | heldout_16 | heldout_17 | heldout_18 | heldout_19 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Sequential-CI, 4 replicas | 80% / 0% / 302 | 37% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 | 97% / 0% / 252 | 23% / 0% / 402 | 63% / 0% / 382 | 0% / 0% / 402 | 0% / 0% / 402 | 87% / 0% / 282 | 0% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 | 80% / 0% / 322 | 0% / 0% / 402 | 3% / 0% / 402 | 87% / 0% / 272 | 0% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 |
| Sequential-CI, 8 replicas | 100% / 0% / 285 | 53% / 0% / 705 | 13% / 0% / 805 | 0% / 0% / 805 | 90% / 0% / 525 | 100% / 0% / 245 | 97% / 0% / 465 | 100% / 0% / 325 | 0% / 0% / 805 | 0% / 0% / 805 | 100% / 0% / 285 | 33% / 0% / 805 | 0% / 0% / 805 | 0% / 0% / 805 | 0% / 0% / 805 | 100% / 0% / 325 | 0% / 0% / 805 | 87% / 0% / 525 | 100% / 0% / 285 | 0% / 0% / 805 | 13% / 0% / 805 | 0% / 0% / 805 | 0% / 0% / 805 | 0% / 0% / 805 |
| Doubling-CI, 4 replicas | 77% / 0% / 322 | 27% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 | 97% / 0% / 322 | 23% / 0% / 402 | 57% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 | 87% / 0% / 322 | 0% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 | 77% / 0% / 322 | 0% / 0% / 402 | 3% / 0% / 402 | 87% / 0% / 322 | 0% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 |
| Doubling-CI, 8 replicas | 100% / 0% / 325 | 53% / 0% / 805 | 13% / 0% / 805 | 0% / 0% / 805 | 90% / 0% / 645 | 100% / 0% / 325 | 97% / 0% / 645 | 100% / 0% / 485 | 0% / 0% / 805 | 0% / 0% / 805 | 100% / 0% / 325 | 30% / 0% / 805 | 0% / 0% / 805 | 0% / 0% / 805 | 0% / 0% / 805 | 100% / 0% / 325 | 0% / 0% / 805 | 87% / 0% / 645 | 100% / 0% / 325 | 0% / 0% / 805 | 10% / 0% / 805 | 0% / 0% / 805 | 0% / 0% / 805 | 0% / 0% / 805 |
| Pilot, then a fixed plan | 47% / 0% / 68 | 67% / 0% / 503 | 87% / 0% / 503 | 3% / 10% / 503 | 60% / 0% / 428 | 50% / 0% / 55 | 43% / 3% / 81 | 33% / 0% / 73 | 0% / 0% / 503 | 0% / 0% / 503 | 53% / 0% / 71 | 60% / 0% / 503 | 0% / 0% / 503 | 10% / 0% / 503 | 0% / 0% / 503 | 43% / 0% / 72 | 0% / 0% / 503 | 63% / 0% / 503 | 33% / 0% / 60 | 83% / 3% / 503 | 70% / 0% / 503 | 0% / 3% / 503 | 0% / 0% / 503 | 70% / 0% / 503 |
| Auto-MD | 100% / 0% / 303 | 27% / 0% / 240 | 3% / 0% / 577 | 0% / 0% / 215 | 90% / 0% / 533 | 100% / 0% / 222 | 97% / 0% / 478 | 100% / 0% / 353 | 0% / 0% / 203 | 0% / 0% / 203 | 100% / 0% / 289 | 10% / 0% / 369 | 0% / 0% / 209 | 0% / 0% / 203 | 0% / 0% / 203 | 100% / 0% / 328 | 0% / 0% / 203 | 87% / 0% / 529 | 100% / 0% / 299 | 0% / 0% / 233 | 3% / 0% / 365 | 0% / 0% / 203 | 0% / 0% / 211 | 0% / 0% / 333 |

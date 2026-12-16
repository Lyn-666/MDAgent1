# Held-out synthetic test: result

Step 4 of section 8 of [preregistration.md](preregistration.md), run on 2026-12-16 on the user's desktop computer
(CPU only, about 2 hours). The twenty held-out families were generated from the hash of the frozen commit, so
they were never seen while the rules were tuned:

```bash
python -m mdagent experiment-a \
  --suite equilibrium,biased_start,two_timescale,hidden_slow_start \
  --heldout 20 --heldout-commit c2d90c2ae98fb9f96cfa18db5c9a5581c8d6a54b \
  --trials 30 --seed 1 --out runs/paper_synthetic
```

**Verdict: neither preregistered claim holds on the held-out families.** Two families decide it. In heldout_11
Auto-MD never gave a correct answer in 30 trials, while Doubling-CI with 8 replicas did in 1 of 30, which under the
preregistered rule makes Auto-MD's regret there infinite. In heldout_14 Auto-MD stopped wrongly in 6 of 30 trials
(20 %), above the 10 % safety limit; three of the five other arms fail there too (Doubling-CI 8 replicas 20 %,
the pilot ablation 20 %, Sequential-CI 8 replicas 13 %). In the other fifteen answerable families Auto-MD has the
lowest cost per correct answer in nine and is within 12 % of the lowest in the other six.

The report of the run follows unchanged.

# Experiment A across families: robust and cheaper?

Written 2026-12-16 13:20. Fresh pools per trial, every arm on the same pools; reference = known truth. Cost per correct answer = mean compute / success rate; an arm with more false stops than 10% in a family gets no finite cost there. Regret = cost per correct answer / the least of any arm in that family.

- **Robust** (the agent's worst regret is lower than every baseline's): **not supported**
- **Cheaper** (the agent's geometric-mean regret is lower than every baseline's): **not supported**
- The agent is safe in every family (false stops ≤ 10%): no
- Agent worst regret inf (95% bootstrap [1.112, 1.576]), geometric mean inf ([1.019, 1.092]).
- Families that no method answers (judged on safety only): hidden_slow_start, heldout_1, heldout_5, heldout_6, heldout_8, heldout_12, heldout_13, heldout_14.
- Ablations (parts of Auto-MD, reported but not baselines; they decide nothing): Pilot, then a fixed plan.

## Regret per family (1 = the best method there; inf = never right, or unsafe)

| Method | equilibrium | biased_start | two_timescale | heldout_0 | heldout_2 | heldout_3 | heldout_4 | heldout_7 | heldout_9 | heldout_10 | heldout_11 | heldout_15 | heldout_16 | heldout_17 | heldout_18 | heldout_19 | Worst | Geometric mean | Share of resamples where the agent is lower (worst / mean) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Sequential-CI, 4 replicas | 1.251 | 1.223 | inf | 17.918 | 1.113 | 1.108 | 1.163 | inf | inf | inf | inf | 1.911 | inf | inf | inf | 1.27 | inf | inf | 35% / 35% |
| Sequential-CI, 8 replicas | 1 | 1.983 | 1.313 | 1.752 | 1.104 | 1.112 | 1 | inf | 1.145 | inf | inf | 1.161 | 1.744 | 1.201 | 1.215 | 1.103 | inf | inf | 35% / 35% |
| Doubling-CI, 4 replicas | 1.105 | 1.015 | 6.798 | 8.899 | 1.126 | 1.173 | 1.106 | inf | 3.223 | inf | inf | 1 | 16.115 | inf | 9.223 | 1.397 | inf | inf | 35% / 35% |
| Doubling-CI, 8 replicas | 1.039 | 1.892 | 1 | 1.298 | 1.087 | 1.007 | 1.031 | 2.498 | 1.167 | 1.563 | 1 | 1.058 | 1.067 | 1 | 1 | 1.08 | 2.498 | 1.189 | 35% / 35% |
| Pilot, then a fixed plan (ablation) | 1.231 | 0.751 | 0.895 | 2.768 | 2.318 | 1.576 | 1.285 | inf | 0.899 | inf | inf | 0.951 | 2.575 | 0.929 | 2.57 | 1.539 | inf | inf | 35% / 35% |
| Auto-MD | 1.113 | 1 | 1.07 | 1 | 1 | 1 | 1.047 | 1 | 1 | 1 | inf | 1.109 | 1 | 1.068 | 1.007 | 1 | inf | inf | - |

## Each family: success / false stops / median compute ns

| Method | equilibrium | biased_start | two_timescale | hidden_slow_start | heldout_0 | heldout_1 | heldout_2 | heldout_3 | heldout_4 | heldout_5 | heldout_6 | heldout_7 | heldout_8 | heldout_9 | heldout_10 | heldout_11 | heldout_12 | heldout_13 | heldout_14 | heldout_15 | heldout_16 | heldout_17 | heldout_18 | heldout_19 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Sequential-CI, 4 replicas | 93% / 0% / 222 | 53% / 0% / 392 | 0% / 0% / 402 | 0% / 0% / 402 | 3% / 0% / 402 | 0% / 0% / 402 | 100% / 0% / 162 | 97% / 0% / 272 | 87% / 0% / 302 | 0% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 | 0% / 3% / 402 | 0% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 | 57% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 | 97% / 0% / 162 |
| Sequential-CI, 8 replicas | 100% / 0% / 185 | 60% / 0% / 665 | 83% / 0% / 565 | 0% / 0% / 805 | 60% / 0% / 765 | 0% / 0% / 805 | 100% / 0% / 165 | 100% / 0% / 285 | 100% / 0% / 285 | 0% / 0% / 805 | 0% / 0% / 805 | 0% / 0% / 805 | 0% / 0% / 805 | 87% / 0% / 605 | 0% / 0% / 805 | 0% / 0% / 805 | 0% / 0% / 805 | 0% / 0% / 805 | 0% / 13% / 805 | 100% / 0% / 365 | 53% / 0% / 785 | 80% / 0% / 725 | 83% / 0% / 625 | 100% / 0% / 165 |
| Doubling-CI, 4 replicas | 100% / 0% / 162 | 67% / 0% / 402 | 10% / 0% / 402 | 0% / 0% / 402 | 7% / 3% / 402 | 0% / 0% / 402 | 97% / 0% / 162 | 97% / 0% / 322 | 93% / 0% / 322 | 0% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 | 0% / 0% / 402 | 20% / 0% / 402 | 0% / 0% / 402 | 0% / 3% / 402 | 0% / 0% / 402 | 0% / 0% / 402 | 0% / 7% / 402 | 100% / 0% / 322 | 3% / 0% / 402 | 0% / 0% / 402 | 7% / 3% / 402 | 97% / 0% / 162 |
| Doubling-CI, 8 replicas | 100% / 0% / 165 | 67% / 0% / 725 | 93% / 0% / 645 | 0% / 3% / 805 | 77% / 3% / 645 | 0% / 0% / 805 | 100% / 0% / 165 | 100% / 0% / 325 | 100% / 0% / 325 | 0% / 3% / 805 | 0% / 0% / 805 | 10% / 0% / 805 | 0% / 0% / 805 | 90% / 3% / 645 | 17% / 0% / 805 | 3% / 0% / 805 | 0% / 0% / 805 | 0% / 0% / 805 | 0% / 20% / 805 | 97% / 3% / 325 | 83% / 3% / 645 | 93% / 0% / 645 | 100% / 0% / 645 | 97% / 3% / 165 |
| Pilot, then a fixed plan | 50% / 0% / 63 | 77% / 0% / 302 | 50% / 0% / 302 | 0% / 7% / 302 | 10% / 3% / 116 | 0% / 0% / 302 | 33% / 0% / 51 | 40% / 0% / 75 | 50% / 0% / 278 | 0% / 3% / 302 | 0% / 0% / 302 | 0% / 0% / 302 | 0% / 0% / 302 | 43% / 0% / 302 | 0% / 0% / 302 | 0% / 7% / 302 | 0% / 0% / 302 | 0% / 0% / 302 | 0% / 20% / 49 | 77% / 0% / 302 | 13% / 0% / 302 | 40% / 3% / 302 | 13% / 3% / 302 | 47% / 3% / 61 |
| Auto-MD | 97% / 0% / 186 | 67% / 0% / 302 | 73% / 0% / 476 | 0% / 3% / 400 | 77% / 0% / 481 | 0% / 0% / 560 | 97% / 0% / 128 | 97% / 0% / 217 | 90% / 0% / 238 | 0% / 3% / 568 | 0% / 0% / 325 | 20% / 0% / 700 | 0% / 0% / 536 | 80% / 0% / 483 | 20% / 0% / 647 | 0% / 7% / 361 | 0% / 0% / 380 | 0% / 0% / 357 | 0% / 20% / 245 | 87% / 0% / 300 | 63% / 3% / 432 | 60% / 0% / 503 | 80% / 3% / 503 | 97% / 3% / 119 |

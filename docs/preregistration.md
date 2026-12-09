# Auto-MD: preregistration of the evaluation (draft)

**Status: draft.** This plan becomes binding when the rules are frozen with a git tag (for example `paper-freeze-1`).
After that tag, the code and every number below stay fixed until all held-out runs are done. If a bug is found
after the freeze, fix it, make a new tag, run everything again, and report both runs.

## 1. Claims

The paper makes three claims about the agent (`allocation.next_step`, the projection allocation of live runs).

1. **Safe.** In every family and on every system, the agent stops with a wrong answer in at most 10 % of the trials
   (`false_stop_max`). When plain MD cannot answer within the budget, the agent says INSUFFICIENT_EVIDENCE.
2. **Robust.** No method with a fixed number of replicas is good on every kind of system. The agent's worst-case
   regret over the families is lower than the worst-case regret of every baseline.
3. **Cheaper.** The agent's geometric-mean regret over the families is lower than that of every baseline.

**Definitions.** The baselines are the conventional rules of section 2 (Sequential-CI and Doubling-CI). The cost per correct answer of a method in a family is its mean compute (ns, equilibration
included) divided by its success rate. A method whose false-stop rate is above 10 % gets an infinite cost in that
family. The regret is this cost divided by the least cost of Auto-MD and the baselines in that family. A family that no method
answers is left out of the regret and is judged on safety only.

**Decision rule.** A claim holds against a baseline when it holds in at least 95 % of 2000 bootstrap resamples.
The resamples draw trials within each family, with the same draw for every method. Claims 2 and 3 hold overall
only if they hold against every baseline and claim 1 holds. The code is `experiment_a.robustness`.

## 2. Methods compared

All methods run unbiased MD from the same prepared structure. They use the same estimates, the same automated
burn-in and the same success criterion.

| Method | What it does |
|---|---|
| Auto-MD | Starts with 3 replicas. One planning look, then at most 3 looks that may stop. It chooses replicas and length by projection. |
| Sequential-CI, 4 and 8 replicas | Fixed replicas. A look every 5 ns, with intervals corrected for all those looks. |
| Doubling-CI, 4 and 8 replicas | Fixed replicas. A look at 5, 10, 20, 40, 80 and 100 ns, with intervals corrected for those looks. |

**Ablation (the user's decision, 2026-12-09).** "Pilot, then a fixed plan" runs a 3 × 5 ns pilot, makes one
projection with Auto-MD's own rule, runs that plan to its end and judges it once. It is Auto-MD without the repeated
looks, so it is an ablation, not a baseline. It is reported on the same scale (regret against the best of Auto-MD and
the baselines), but it does not decide claims 2 and 3. On the development families it shows that the projection is
where most of the saving comes from, and that the repeated looks buy reliability: it answers in 50 %, 77 % and 50 %
of the trials, Auto-MD in 97 %, 67 % and 73 %.

Fixed plans of 1, 3, 4, 5 and 8 replicas are scanned over their length for information only. Their best length is
known only after all trials, so no one can run them in practice.

## 3. Fixed settings

| Setting | Value | Note |
|---|---|---|
| Population tolerance | 0.05 | largest allowed error of a basin population |
| alpha | 0.05 | per item; Bonferroni over the looks of each method |
| Reliability target | 90 % | reported per family; not part of claims 2 and 3 |
| Largest false-stop rate | 10 % | the safety gate of claim 1 |
| Budget | 800 ns of production in all; at most 8 replicas of 100 ns | |
| Agent constants | margin 1.2, last-look margin 1.6, give-up factor 3, spread level 0.8, at least 4 changes per replica | |
| Burn-in | automated, one start for all replicas of a method | the cut part still counts as cost |

alpha and the reliability target measure different things. alpha sets the width of each item's interval. The
reliability target is the share of trials that must succeed. On the development families, alpha 0.10 made the agent
cheaper, but it raised false stops on `hidden_slow_start` to 10 %. So alpha stays 0.05. **The user confirms these
values before the freeze.**

## 4. Evaluation sets

**Development (reported as such).** The four synthetic families `equilibrium`, `biased_start`, `two_timescale` and
`hidden_slow_start`. The rules were tuned on them, so they do not test the claims. Run: 30 trials each, seed 1.

**Held-out synthetic.** 20 families with random rates (`experiment_a.random_family`). The seed is the first 8 hex
digits of the frozen tag's commit, so nobody can choose it. Each family has one or two hidden groups and reversible
rates. Half of the families start in equilibrium, and half start in one hidden state. Run: 30 trials each, seed 1.

```bash
python -m mdagent experiment-a --suite equilibrium,biased_start,two_timescale,hidden_slow_start --heldout 20 \
    --heldout-commit <commit of the frozen tag> --trials 30 --seed 1 --out runs/paper_synthetic
```

**Calibration (reported as such).** 1UBQ, 181L and HP35. They were already used during development.

**Held-out real systems.** Three or four systems. Each system is chosen by a different computational biologist who
did not develop Auto-MD. Each person names the system, the quantity (for example the basin populations of some
residues, or some distances) and the reason for the choice. The list is committed as `docs/heldout_systems.md`
before the first run on any of them, and the commit hash is quoted in the paper.

For each real system:
- a data pool of 40 replicas × 100 ns with independent seeds (4 µs; about 5 to 7 days on one fast GPU);
- 8 replicas held out as the reference; the reference must itself be precise enough (`reference_adequate`),
  otherwise accuracy on that system is reported as undecidable and only safety (claim 1) is judged;
- the other 32 replicas form 4 disjoint groups of 8 (`--disjoint`), so 4 independent trials per system.

Four trials per system cannot support claims 2 and 3 on their own. The real systems test whether safety, interval
coverage and the direction of the cost differences carry over from the synthetic families. The paper says so.

## 5. What is reported

For every method, family and system: success rate, false-stop rate, INSUFFICIENT_EVIDENCE rate, interval coverage at
the stop (per item), compute (median and interquartile range), aggregate ns, replicas, ns per replica, and waiting
time. Every run is reported, including the failures. Intervals over trials use the number of independent units.

## 6. Language-model translation (for an AI venue)

Auto-MD lets a language model translate one sentence into a fixed settings form; the model makes no numerical
decision. To evaluate that step:
- 60 to 100 requests, written by testers who did not develop Auto-MD;
- the expected form for each request, written by a second person;
- metrics: accuracy per field and per whole form, the share of requests with missing information where the model
  asks instead of guessing, and the share of requests for unsupported features where it says so;
- backends: Claude and Codex.

The tool is ready: `python -m mdagent translation-bench --cases <file> --backend claude` (and `codex`). It sends each
request through the same path as the chat, in a fresh project folder, and checks the form field by field. The case
format is in `mdagent/translation_bench.py`; `docs/translation_cases.example.jsonl` shows four examples. The real
cases still have to be written by testers.

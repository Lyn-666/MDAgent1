# Ubiquitin (1UBQ): step 5 validation, 10 scenarios

**Status:** done (2026-11-19 to 2026-11-20)

**Machine:** the test machine (RTX 4090, about 854 ns per day for 1UBQ). Run with `taskset -c 0-7,10-31`.

**What it tests:** whether the stop rules decide correctly in ten planned situations: the target is reached, all replicas are trapped, the budget runs out, the agent may extend, and enhanced sampling takes over. Three scenarios are reference runs for comparison.

## Prompt

No chat sentence. The runs came from the developer script, one command per scenario:

```bash
bash scripts/step5_validation.sh 1UBQ
```

Common settings: `--pdb structures/1UBQ.pdb --uniprot P0CG48 --termini charged --replicas 3 --allocation rounds`.

| Scenario | Items | Extra settings | Expected |
|---|---|---|---|
| reach_chi1 | χ1 of A:16, A:32, A:63 | first 1 ns, extend 2 ns, max 10 ns | target reached |
| ref_reach_chi1 | same | 10 ns, no decisions, seed 7 | reference |
| reach_dist | Lys11 NZ – Glu34 CD, 0.45 nm | first 1 ns, extend 2 ns, max 10 ns | target reached |
| ref_reach_dist | same | 10 ns, no decisions, seed 7 | reference |
| trapped_chi1 | χ1 of A:26 (buried) | guided, max 6 ns | trapped, stalled |
| trapped_dist | Lys27 NZ – Asp52 CG, 0.45 nm | max 6 ns | expected trapped |
| budget_chi1 | χ1 of A:16, A:32, A:63 | precision 0.01, max 2 ns, may switch method | budget used up |
| extend_chi1 | same | precision 0.01, max 2 ns, may also extend | extends past 2 ns |
| enhanced_chi1 | χ1 of A:26 | max 3 ns, enhanced 20 ns, may switch method | enhanced sampling reaches the target |
| ref_enhanced_chi1 | same | same, seed 7 | reference |

## Result

All 10 scenarios finished in about 20 hours. Every stop reason matched what really happened.

- **reach_chi1:** Asp32 reached the target in plain MD. Lys63 and Glu16 each had one replica that almost never flipped (the rule needs at least 4 flips per replica). So plain MD used the 20 ns limit, switched to enhanced sampling and reached the target. Lys63 is about 89 % g+ after reweighting. This matches the main state in 5 plain MD replicas, so the reweighting is correct. Lys63 flips slowly, so it is a poor example of "plain MD reaches the target".
- **trapped_dist:** judged "target reached", and this is correct. The Lys27–Asp52 distance went back and forth 5, 4 and 8 times in the three replicas, mostly "near", with error 0.012. The salt bridge was expected not to break, but it did.
- The other scenarios: the stop reason matched the expected one. The per-scenario numbers are in `runs/val_1UBQ_summary.txt` on the test machine and are not copied here yet.

## Problems found (all fixed)

1. The `diagnose` command treated distance runs as χ1 runs. It now shares `agent.diagnose_run` with the runs.
2. A state that never appears had a block error of 0, so `compare` reported "disagree" (Lys63 g−, z = 3.5; Val26, z = inf). An error floor was added, and a difference below 0.01 now counts as agreement.
3. In `budget_chi1`, the plain MD budget was 2 ns, but enhanced sampling went back to the default 20 ns. This broke the rule that the user's values are limits.

Earlier, in the first attempt of reach_chi1 (2026-11-19):

4. The rule for adding replicas was too aggressive: the replicas grew from 3 to 10. Now replicas are added only when they clearly disagree and less than half the budget is used.
5. The speed fell from 646 to 4 ns per day, because OpenMM silently moved to the CPU. Now the platform is always set, and the run stops with an error when the GPU cannot be used.

## Files

Run folders on the test machine: `~/lynn/MDAgent1/runs/val_1UBQ_<scenario>/`, logs `runs/val_1UBQ_<scenario>.log`, summary `runs/val_1UBQ_summary.txt`. Copy them into `results/` with `scripts/collect_case.sh` (see `../README.md`).

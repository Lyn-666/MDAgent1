# Case studies

This folder tracks real-MD test cases for Auto-MD. **One case is one folder.** A finished case keeps its reports and numbers in its own `results/` folder. Nothing here has been run yet.

Each case gives one sentence to type in the chat (`mdagent start`). Then check two kinds of results:

- **Behaviour checks.** The program can guarantee these. A failed check is a bug.
- **Outcome checks.** These depend on the system. The case lists the acceptable outcomes. Any listed outcome is a pass. Write down which one you got.

## Folder layout

```
case_studies/
  README.md                     this file: status of all cases
  _template/README.md           copy this to start a new case
  case1-sidechains-3htb/
    README.md                   the case: sentence, checks, log, result summary
    results/<run-name>/         added after a run (see "Save a finished run")
  case2-peptide-helicity/
  case3-stability-1yrf/
  case4-hard-small-budget/
  case5-refusal-binding-free-energy/
```

## Status

Run the cases in this order: 5, 4, 2, 3, 1. The cheap ones come first. Run one at a time: one GPU runs the replicas of a round in turn, and two runs at once slow each other and spoil the GPU-hour numbers. Total: about 2 to 7 GPU days at 300 to 1000 ns per day.

| Case | Order | Largest cost | Status | Run name | GPU hours | Aggregate ns | Stop reason | Pass / fail |
|---|---|---|---|---|---|---|---|---|
| [5 Refusal](case5-refusal-binding-free-energy/README.md) | 1 | none | not run | | | | | |
| [4 Hard case](case4-hard-small-budget/README.md) | 2 | 10 ns | not run | | | | | |
| [2 Peptide](case2-peptide-helicity/README.md) | 3 | 600 ns | not run | | | | | |
| [3 Stability](case3-stability-1yrf/README.md) | 4 | about 600 ns | not run | | | | | |
| [1 Side chains](case1-sidechains-3htb/README.md) | 5 | 1000 ns | not run | | | | | |

## Machine and version

| Item | Value |
|---|---|
| Computer name | |
| GPU and driver | |
| Auto-MD version and commit (`git log -1 --oneline`) | |
| Start date | |

## Save a finished run

After a run ends, copy its reports and numbers into the case folder. Do not copy trajectories: they are large and stay on the computer that ran the simulation.

```bash
CASE=case3-stability-1yrf; RUN=<run-name>
mkdir -p case_studies/$CASE/results/$RUN
cp runs/$RUN/report.en.md runs/$RUN/report.zh.md runs/$RUN/run.json runs/$RUN/messages.jsonl case_studies/$CASE/results/$RUN/
```

`run.json` holds the computer name and folder paths. Remove them if you do not want them in the repository.

Then fill in the case's `README.md`: the log table and the result summary. Copy the key numbers into the status table above:

- the stop reason, and the reason text the report gives;
- the number of replicas and the length of each at the end;
- compute ns, aggregate ns and wall-clock (the report's cost section);
- the item that held the run back, if the report names one;
- whether the plan card matched the sentence you typed.

The test machine can only pull, not push. Copy the files to a computer that can push, or hand them to the maintainer.

Use `"development test"` only to check that the workflow runs. It replaces your limits with 2 replicas and 0.3 ns at most, so it cannot test early stopping, 300 ns stability or the 5 ns case.

## Add a new case

1. Copy `_template/` to a new folder named `caseN-short-name`.
2. Fill in the sentence, the behaviour checks and the outcome checks before the run. Do not change them after you have seen the result.
3. Add a row to the status table above.

## Cases still missing

- A structure check that stops the run, and the answer "continue even if the structure check finds problems".
- During a run: ask "How far is run1?", stop it, and continue it with a longer limit.
- A method switch that you allow: for example 181L, the Val111 side chain, "you may switch to enhanced sampling yourself".

## Problems found

| Case | What happened | What you expected | Issue link |
|---|---|---|---|
| | | | |

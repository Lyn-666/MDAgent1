# T4 lysozyme (3HTB): side-chain populations near ligand JZ4

**Status:** planned, not run

**What it tests:** plain MD, automatic PDB download, a region defined by a ligand, uncertainty, stopping.

## Prompt

> Download 3HTB and characterize the side-chain rotamer populations (χ1) of residues within 5 Å of ligand JZ4. Use at most 5 replicas of 200 ns each.

## Behaviour checks (a failed check is a bug)

1. The plan shows the ligand JZ4 and the 5 Å cut-off. The run or the report names the residues it chose. Write down where the list appears.
2. The first round uses a few short replicas. It does not start 5 × 200 ns at once.
3. The run never goes past 5 replicas or 200 ns per replica.
4. The run writes `report.en.md` and `report.zh.md`.
5. If the structure check stops the run, the message is clear. You answer in one sentence and the run goes on.

## Outcome checks (any one is a pass)

- The run stops before the limits. The report names the stop reason and gives the errors.
- The run uses the whole budget. The report names the residues that held it back and gives the errors it has.

You set the limits, so the agent does not give up early. If one side chain never flips, the run can use the whole 1000 ns (about 1 to 3 days).

**Open point.** The report may not say that the ligand is removed from the simulation. Write down whether it does.

## Log

| Date | Run name | Replicas × ns at end | Stop reason | Residues that held it back | Notes |
|---|---|---|---|---|---|
| | | | | | |

## Result

Fill in after the run: verdict, which outcome applied, whether the card matched the sentence, stop reason, compute, what was hard to understand.

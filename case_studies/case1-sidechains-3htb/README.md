# Case 1: side-chain populations near a ligand (3HTB)

**Status:** not run

**Tests:** plain MD, automatic PDB download, a region defined by a ligand, uncertainty, stopping.

**Sentence:** `Download 3HTB and characterize the side-chain rotamer populations (χ1) of residues within 5 Å of ligand JZ4. Use at most 5 replicas of 200 ns each.`

## Behaviour checks

The program can guarantee these. A failed check is a bug.

1. The plan shows the ligand JZ4 and the 5 Å cut-off. The run or the report names the residues it chose. Write down where the list appears.
2. The first round uses a few short replicas. It does not start 5 × 200 ns at once.
3. The run never goes past 5 replicas or 200 ns per replica.
4. The run writes `report.en.md` and `report.zh.md`.
5. If the structure check stops the run, the message is clear. You answer in one sentence and the run goes on.

## Outcome checks (any one is a pass)

- The run stops before the limits. The report names the stop reason and gives the errors.
- The run uses the whole budget. The report names the residues that held it back and gives the errors it has.

You set the limits, so the agent does not give up early. If one side chain never flips, the run can use the whole 1000 ns.

**Open point.** The report may not say that the ligand is removed from the simulation. Write down whether it does.

## Cost

Up to 1000 ns. About 1 to 3 days on a recent GPU.

## Log

| Date | Run name | Replicas × ns at end | Stop reason | Residues that held it back | Notes |
|---|---|---|---|---|---|
| | | | | | |

## Result summary

Fill in after the run. Reports and numbers are in `results/<run-name>/`.

- Verdict (pass / fail), and which outcome check applied:
- What the plan card showed, and whether it matched the sentence:
- Stop reason and the reason text in the report:
- Replicas and length at the end; compute ns, aggregate ns, wall-clock:
- What was hard to understand or hard to believe in the report:

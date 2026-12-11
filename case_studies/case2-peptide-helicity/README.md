# Case 2: peptide helicity from a sequence

**Status:** not run

**Tests:** sequence input, end caps, DSSP, plan confirmation, limits.

**Sentence:** `Simulate the peptide Ac-AAKAAAAKAA-NH2 from an extended conformation and tell me the helix content of each residue. Use at most 3 replicas of 200 ns each.`

## Behaviour checks

The program can guarantee these. A failed check is a bug.

1. The card shows the sequence with the Ac and NH2 caps. The start is extended, which is the default.
2. Nothing starts before you confirm.
3. The report gives helix, strand and coil fractions with errors for each residue. The report covers 8 of the 10 residues. DSSP gives no helix or strand for the two chain ends, so they are left out. This is expected.
4. The run never goes past 3 replicas or 200 ns per replica.
5. The card shows a force-field note.

## Outcome checks

The helix fractions can be any value. They depend on the force field, and the start is extended. Write the values down. A second run with another force field (for example `amber19`) shows how large the force-field effect is.

## Cost

Up to 600 ns. About half a day to one day on a recent GPU (not timed yet).

## Log

| Date | Run name | Force field | Replicas × ns at end | Stop reason | Helix fraction range | Notes |
|---|---|---|---|---|---|---|
| | | | | | | |

## Result summary

Fill in after the run. Reports and numbers are in `results/<run-name>/`.

- Verdict (pass / fail):
- What the plan card showed, and whether it matched the sentence:
- Stop reason and the reason text in the report:
- Replicas and length at the end; compute ns, aggregate ns, wall-clock:
- Helix content per residue (short table):
- What was hard to understand or hard to believe in the report:

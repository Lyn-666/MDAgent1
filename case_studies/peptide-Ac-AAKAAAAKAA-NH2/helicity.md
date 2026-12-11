# Peptide Ac-AAKAAAAKAA-NH2: helix content per residue

**Status:** planned, not run

**What it tests:** sequence input, end caps, DSSP, plan confirmation, limits.

## Prompt

> Simulate the peptide Ac-AAKAAAAKAA-NH2 from an extended conformation and tell me the helix content of each residue. Use at most 3 replicas of 200 ns each.

## Behaviour checks (a failed check is a bug)

1. The card shows the sequence with the Ac and NH2 caps. The start is extended, which is the default.
2. Nothing starts before you confirm.
3. The report gives helix, strand and coil fractions with errors for each residue. It covers 8 of the 10 residues: DSSP gives no helix or strand for the two chain ends, so they are left out. This is expected.
4. The run never goes past 3 replicas or 200 ns per replica.
5. The card shows a force-field note.

## Outcome checks

The helix fractions can be any value. They depend on the force field, and the start is extended. Write the values down. A second run with another force field (for example `amber19`) shows how large the force-field effect is.

Cost: up to 600 ns, about half a day to one day on a recent GPU (not timed yet).

## Log

| Date | Run name | Force field | Replicas × ns at end | Stop reason | Helix fraction range | Notes |
|---|---|---|---|---|---|---|
| | | | | | | |

## Result

Fill in after the run: verdict, whether the card matched the sentence, stop reason, compute, a short table of helix content per residue, what was hard to understand.

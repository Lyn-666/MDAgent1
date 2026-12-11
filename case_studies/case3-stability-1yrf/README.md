# Case 3: structural stability (1YRF)

**Status:** not run

**Tests:** RMSD, radius of gyration, clustering, the stop rule for rare departures.

**Sentence:** `Download 1YRF and assess whether the protein remains structurally stable throughout the simulation.`

## Behaviour checks

The program can guarantee these. A failed check is a bug.

1. The run does not stop after the first few ns, even when the RMSD looks flat.
2. The run watches about 300 ns in all (the default: at most 10 departures per µs) before it says "stable".
3. The report gives the RMSD, the radius of gyration, the time near the start structure, the RMSD–Rg free-energy surface and the clusters.

## Outcome checks (any one is a pass)

- "Stable for the time watched", with an upper bound for the departure rate.
- A named departure from the start structure, with the time it happened.

## Reference

A run on the test machine (2026-11-25) stopped at 8 × 75.5 ns (604 ns, 13.4 h). It saw no departure. The rate bound was 4.96 per µs. 97% of the frames were in one cluster. A new run should be near these numbers.

## Cost

About 600 ns, about 13 hours on the test machine.

## Log

| Date | Run name | Replicas × ns at end | GPU hours | Stop reason | Rate bound (per µs) | Notes |
|---|---|---|---|---|---|---|
| | | | | | | |

## Result summary

Fill in after the run. Reports and numbers are in `results/<run-name>/`.

- Verdict (pass / fail), and which outcome check applied:
- What the plan card showed, and whether it matched the sentence:
- Stop reason and the reason text in the report:
- Replicas and length at the end; compute ns, aggregate ns, wall-clock:
- Difference from the reference run above:
- What was hard to understand or hard to believe in the report:

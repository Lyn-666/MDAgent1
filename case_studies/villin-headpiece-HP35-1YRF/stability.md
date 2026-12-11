# Villin headpiece HP35 (1YRF): structural stability

**Status:** done (two runs; the second on 2026-11-25). A repeat with the current code is planned.

**Machine:** the test machine (RTX 4090).

**What it tests:** RMSD, radius of gyration, clustering, and the stop rule for rare departures from the start structure.

## Prompt

Chat run `1yrf-stability`. The exact sentence was not recorded. The README example for this test is:

> Download 1YRF and assess whether the protein remains structurally stable throughout the simulation.

## Run 1 (before 2026-11-24): stopped too early

The first stability run stopped after 1.2 ns per replica, because the means of RMSD and Rg were already precise. Precise means do not show that a structure is stable.

**Fix:** the RMSD item is now ok only when the 95 % upper bound of the departure rate is at most 10 per µs (about 300 ns in all without a departure). `RULE_VERSION` 9.

## Run 2 (2026-11-25): passed

- Look 1 extended straight to about 300 ns in all.
- Look 2 added 3 replicas. The replica means of RMSD were 0.097 to 0.138 nm. Five replicas gave a half-width of about 0.025 nm, more than the 0.02 nm asked for.
- Stopped at 8 × 75.5 ns (604 ns, 13.4 h). No departure. Departure-rate bound 4.96 per µs. 97 % of the frames were in one cluster.

**What changed after this run:** half of the cost went to the 0.02 nm precision of the mean RMSD. The user loosened it to 0.03 nm.

## Planned repeat

Repeat run 2 with the current code and the same sentence. With the 0.03 nm precision it should need less compute. Behaviour checks: no stop in the first few ns; about 300 ns watched in all before "stable"; the report gives RMSD, Rg, time near the start, the RMSD–Rg surface and clusters. Acceptable outcomes: "stable for the time watched" with a rate bound, or a named departure with its time.

| Date | Run name | Replicas × ns at end | GPU hours | Stop reason | Rate bound (per µs) | Notes |
|---|---|---|---|---|---|---|
| | | | | | | |

## Files

Run folders on the test machine: `~/lynn/MDAgent1/runs/1yrf-stability/` (run 2). Copy them into `results/` with `scripts/collect_case.sh` (see `../README.md`).

# Villin headpiece HP35 (1YRF): Phe core distances

**Status:** done (2026-11-24). A bug was found and fixed.

**Machine:** the test machine (RTX 4090).

**What it tests:** distances between atoms, the agent's own plan (projection allocation), and the automatic burn-in.

## Prompt

Chat run `hp35-core`. The exact sentence was not recorded. The settings were: the CZ–CZ distances between Phe47, Phe51 and Phe58 of chain A, "near" below 0.7 nm, 3 replicas, projection allocation, a budget of 20 µs.

## Result

- Stopped with "target reached" at 3 × 256 ns (768 ns of the 20 µs budget). All three distances were mostly "near". The largest half-width was 0.014.
- Looks 1 to 8 all said "too few state changes" and doubled the length.

## Problem found (fixed)

`mdagent diagnose --each-round` showed that the counts of state changes per replica fell between looks (for example 50 → 2). The automatic burn-in rated a stretch without changes as many independent samples and cut away the part with the changes.

**Fix:** `uncertainty.indicator_samples` caps the independent samples of a 0/1 series at the number of stays (changes + 1). `RULE_VERSION` 8. A regression test is in `tests/test_uncertainty.py`.

**Check with the fix, same data:** the counts only grow. All three items are ok at look 8 (128 ns per replica), so the fixed agent stops there: half the compute (384 instead of 768 ns). At look 7 one replica still had only 2 changes, so that look rightly could not stop. The last round took about 9.4 GPU hours.

## Files

Run folder on the test machine: `~/lynn/MDAgent1/runs/hp35-core/`. Copy it into `results/` with `scripts/collect_case.sh` (see `../README.md`).

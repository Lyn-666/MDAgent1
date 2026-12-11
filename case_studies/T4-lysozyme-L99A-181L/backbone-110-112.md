# T4 lysozyme L99A (181L): backbone φ/ψ of A:110–112, stop by budget

**Status:** done (2026-11-23, code `3dd46d8`)

**What it tests:** whether plain MD stops on its own when the remaining budget cannot show enough basin changes. The three residues sit in a helix.

## Prompt

Not recorded. The settings were: backbone φ/ψ of A:110, A:111, A:112; 3 replicas; limit 1 µs per replica; 50 ns per round. The documented chat sentence for this kind of run is:

> Use 181L, estimate the Ramachandran basin populations, transition statistics and φ/ψ free-energy surface of A:110–112. You decide the number of replicas, the length and when to stop, at most 8 replicas, at most 1 µs each. Use as little compute as possible while keeping the result accurate, and continue even if there are problems.

## Result

- All three residues stayed in alpha_R and never changed basin.
- At 151 ns per replica, the rule judged that running on was still worth it (3 × 849 / 151 ≈ 16.9 ≥ 12).
- At 201 ns per replica, it judged that it was not (≈ 11.9 < 12). Plain MD stopped there and saved about 80 % of the budget, as expected.
- A later simulation confirmed that `resume --enhanced-sampling` sends the three residues to φ/ψ enhanced sampling.

## Files

The run folder is on the computer that ran it. Copy it into `results/` with `scripts/collect_case.sh` (see `../README.md`).

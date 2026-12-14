# 1YRF: packing of the hydrophobic core of HP35

**Ask in the chat:** *Download 1YRF and tell me whether the core phenylalanines A:47, A:51 and A:58 stay packed (CZ–CZ distance below 0.7 nm).*

**System:** villin headpiece HP35 (PDB 1YRF), CHARMM36m, 300 K, 0.15 M NaCl. Three distances: 47–51, 47–58, 51–58, each "near" (< 0.7 nm) or "far".

**What Auto-MD did:** It started with 3 replicas and doubled their length at each look until each distance had changed between near and far often enough in every replica to trust the populations. Then it stopped with "target reached".

**Result:**
- All three pairs are mostly near: the core stays packed.
- Largest error (half-width of the interval): 0.014.

**Cost:** 3 replicas × 256 ns = 768 ns (the budget was 20 µs). The last round took about 9.4 GPU hours.

**What this case found:** Looks 1–8 all reported "too few state changes". The cause was a bug in the automatic removal of the start of the trajectories: it cut away the part where the distances changed. After the fix, a replay on the same data stops at 3 × 128 ns, half the compute, with the same answer.

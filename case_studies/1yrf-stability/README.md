# 1YRF: structural stability of villin headpiece HP35

**Ask in the chat:** *Download 1YRF and check whether it stays stable.*

**System:** villin headpiece subdomain HP35 (PDB 1YRF), 35 residues, CHARMM36m, 300 K, 0.15 M NaCl.

**What Auto-MD did:** It started with 3 replicas. The first look showed no departure from the folded structure, but too little time to bound the departure rate, so it extended to about 300 ns in all. At the second look the mean RMSD of the replicas differed (0.097–0.138 nm), so it added replicas instead of making them longer. It stopped when the mean RMSD and Rg were precise and the departure rate was below the limit.

**Result:**
- Stable: no replica left the folded state (RMSD < 0.3 nm all the time).
- Departure rate below 4.96 per µs (95 % upper bound; the limit is 10 per µs).
- 97 % of the frames are in one conformational cluster.

**Cost:** 8 replicas × 75.5 ns = 604 ns, 13.4 GPU hours.

**Note:** This run used a precision of 0.02 nm for the mean RMSD, and half of the compute went into it. The default is now 0.03 nm, so the same request costs less today.

# 181L: backbone conformations of helix residues A:110–112

**Ask in the chat:** *Use 181L and estimate the Ramachandran basin populations of residues A:110–112 with plain MD, at most 3 replicas of 1 µs each.*

**System:** T4 lysozyme L99A (PDB 181L). Residues 110–112 are in an α-helix.

**What Auto-MD did:** It ran 3 replicas in rounds of 50 ns. The three residues stayed in the α-helix basin and never changed. After each round it estimated whether the rest of the budget could still show enough changes. At 151 ns per replica the answer was yes; at 201 ns it was no, so it stopped plain MD and suggested enhanced sampling on φ/ψ.

**Result:**
- All three residues: α-helix basin all the time.
- Populations of the other basins and transition rates: insufficient evidence, because plain MD saw no transition.

**Cost:** 3 × 201 ns = 603 ns, about 20 % of the 3 µs budget.

**Note:** Since 2026-12-03, limits you set yourself are run to the end. With the same sentence, Auto-MD now runs the full 1 µs per replica. Leave out the limits to let it stop early as in this case.

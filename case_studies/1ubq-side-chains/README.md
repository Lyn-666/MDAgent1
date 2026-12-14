# 1UBQ: side chains and salt bridges of ubiquitin

**Ask in the chat:** *Download 1UBQ and give the χ1 populations of Glu16, Asp32 and Lys63.*

**System:** human ubiquitin (PDB 1UBQ), 76 residues, about 17,000 atoms. Charged chain ends (free ubiquitin ends at Gly76).

**What Auto-MD did:** These runs are the 10 validation scenarios of `scripts/step5_validation.sh` (developer script, about 20 GPU hours in all). Each scenario checks one stop decision: precision reached, all replicas trapped, budget used up, extend, and switch to enhanced sampling. The sentence above repeats the first scenario.

**Result:**
- Asp32 reached the precision in plain MD.
- Glu16 and Lys63 each had one replica that almost never flipped. Plain MD used its 20 ns limit, then enhanced sampling reached the precision.
- Lys63 is about 89 % g+, the same main state as in the 5 plain MD replicas, so the reweighting is correct.
- Lys27–Asp52 salt bridge: it broke and formed 5, 4 and 8 times in the three replicas and is mostly formed (error 0.012), so "target reached" is correct.
- All 10 stop reasons matched what happened in the trajectories.

**What this case found:** three bugs, all fixed: `diagnose` treated distance runs as χ1 runs; a state that never appears had an error of 0, so `compare` reported false disagreements; a 2 ns budget was replaced by 20 ns after the switch to enhanced sampling.

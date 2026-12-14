# 181L: side chains in the benzene pocket of T4 lysozyme L99A

**Ask in the chat:** *Use 181L and give the side-chain conformations of the residues around benzene (BNZ).*

**System:** T4 lysozyme L99A with benzene (PDB 181L). The ligand only selects the residues; it is removed for the simulation. The structure differs from its UniProt sequence at two positions (R12G, I137R), so Auto-MD asks you to confirm before it continues.

**What Auto-MD did:** It ran plain MD, 3 replicas of 20 ns. Most pocket side chains flipped often enough. Val111 never flipped in any replica, so plain MD could not give its populations. Auto-MD sent the side chains that were not sampled to enhanced sampling (metadynamics on χ1, at most 10 side chains at a time) and reweighted the result to equilibrium populations.

**Result:**
- Plain MD: Val111 stayed in one χ1 state in all 3 × 20 ns. This agrees with the literature: Val111 rarely flips in conventional MD.
- Enhanced sampling: Val111 flipped 373 times in 5 ns in replica 1 and visited all three χ1 states.

**Cost:** 3 × 20 ns plain MD, then enhanced sampling.

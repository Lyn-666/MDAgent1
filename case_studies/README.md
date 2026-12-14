# Case studies

Real runs of Auto-MD on a GPU (RTX 4090). Each folder is one case: the sentence typed in the chat, what Auto-MD did, the result and the compute it used. The run's own reports (`report.en.md`, `report.zh.md`) go into the same folder.

| Case | Question | Outcome |
|---|---|---|
| [1yrf-stability](1yrf-stability/) | Does villin headpiece HP35 stay folded? | Stable; 8 × 75.5 ns |
| [1yrf-core-distances](1yrf-core-distances/) | Do the three core Phe side chains stay packed? | Packed; 3 × 256 ns, 3 × 128 ns after a fix |
| [181l-val111-pocket](181l-val111-pocket/) | Side chains in the benzene pocket of T4 lysozyme L99A | Val111 needs enhanced sampling |
| [181l-backbone-helix](181l-backbone-helix/) | Backbone basins of helix residues A:110–112 | Never left the helix; stopped at 20 % of the budget |
| [1ubq-side-chains](1ubq-side-chains/) | Side chains and salt bridges of ubiquitin | All 10 stop decisions correct |

To repeat a case, run `mdagent start` and type the sentence from its folder.

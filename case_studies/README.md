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

## The five test case studies (planned, not run yet)

These five are the real-MD test of Auto-MD, fixed in section 5 of
[../docs/preregistration.md](../docs/preregistration.md) and frozen with the git tag `paper-freeze-4`, which is also the test release `v0.1.0b6` (it was `paper-freeze-1` until a rule changed on 2026-12-17, `paper-freeze-2` until the features for new users were merged on 2026-12-22, and `paper-freeze-3` until installing as a new user found faults on the same day; no case ran on the third). Each system
is one that other groups have already simulated and measured. Start with
[HOW_TO_RUN.md](HOW_TO_RUN.md); each folder's page begins with the prompt to send, and then gives the control run
and the pass criteria.

| Case | Folder | What it tests | System |
|---|---|---|---|
| 1 | [case1-ala5-basins](case1-ala5-basins/) | stops early and is still right | Ala5 peptide, backbone basins (Graf 2007 J couplings) |
| 2 | [case2-aaqaa-helix](case2-aaqaa-helix/) | adds replicas when they disagree | (AAQAA)3 helicity (the CHARMM36m benchmark) |
| 3 | [case3-ubiquitin-turn](case3-ubiquitin-turn/) | says "insufficient evidence", early and with a reason | ubiquitin Asp52-Gly53 turn (NMR 13-15 us) |
| 4 | [case4-t4l-val111](case4-t4l-val111/) | switches to metadynamics and answers | T4 lysozyme L99A apo (4W51), Val111 chi1 |
| 5 | [case5-ala-dipeptide-adaptive](case5-ala-dipeptide-adaptive/) | adaptive restarts beat plain MD at equal compute | alanine dipeptide (the AdaptivePy system) |

Cases 1 to 3 and 5 compare Auto-MD with a longer or equal plain MD run of the user's own; case 3 has no control,
because no affordable run can answer it. The cases are independent and can run on different computers.

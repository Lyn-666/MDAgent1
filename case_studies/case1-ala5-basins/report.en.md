# Auto-MD result report: ala5_rama_custom

Written 2026-12-24 04:55 on computer 'lynn', folder /home/lynn/Desktop/MDAgent1/runs/ala5_rama_custom, Auto-MD 0.1.0b6.

## The question

- Quantity: backbone basins (rama:A:2, rama:A:3, rama:A:4): basin populations, transition statistics between basins (rates and dwell times), free-energy difference and the free-energy landscape.
- In the user's words: Build the peptide Ac-AAAAA-NH2 and give the Ramachandran basin populations of residues 2, 3 and 4 using the five specified custom regions.
- Requested precision: half-width of the 95% confidence sequence (any number of looks) at most 0.05 for every population.
- Transition rates: relative error of the leading transitions at most 0.25; landscape: error of every low free-energy bin at most 0.5 kcal/mol.
- Ramachandran basins (phi from,to,psi from,to in degrees): alpha_R:-180,0,-120,50;ppII:-100,0,50,-120;beta:-180,-100,50,-120;alpha_L:0,180,-60,100;other:0,180,100,-60; core margin 10 deg. Beta turns use the centres of type I and type II.
- The agent could by itself: stop_early, add_replicas.
- Target: residues A:2-4

## What was simulated

- Input /home/lynn/Desktop/MDAgent1/structures/peptide_Ac-AAAAA-NH2_extended.pdb; force field charmm36m; pH 7.0; 0.15 M Na+Cl; cube box, padding 1.0 nm. Ligands were removed: the protein was simulated without them.
- 300 K; plain MD with 10 replicas of 169 ns each.
- Force field: CHARMM36m. CHARMM36m (Huang 2017, doi:10.1038/nmeth.4067) and ff19SB with OPC (Tian 2020, doi:10.1021/acs.jctc.9b00591) were both built to describe flexible and disordered chains. Helix and strand populations of peptides still depend strongly on the force field. If the answer matters, run the other one too and compare.
- Resolution: all-atom with explicit water, because phi/psi angles need the backbone atoms N, CA and C; coarse-grained models fix the backbone dihedrals.
- Cost: 1691 ns of production (all replicas added up) plus 6 ns to equilibrate 10 replicas, 1697 ns in total, which took 35.9 hours.

## Conclusion

All 3 items reached the requested precision. The populations below can be quoted as equilibrium populations for this force field and these conditions, with their errors.

| Item | Population ± standard error | From | Goal met | Verdict |
|---|---|---|---|---|
| rama:A:3 | alpha_R 0.19 ± 0.02, ppII 0.59 ± 0.01, beta 0.17 ± 0.01, alpha_L 0.02 ± 0.01, other 0.02 ± 0.01 | plain MD | yes | ok |
| rama:A:4 | alpha_R 0.21 ± 0.01, ppII 0.59 ± 0.01, beta 0.18 ± 0.00, alpha_L 0.02 ± 0.01, other 0.01 ± 0.00 | plain MD | yes | ok |
| rama:A:2 | alpha_R 0.22 ± 0.02, ppII 0.58 ± 0.01, beta 0.17 ± 0.00, alpha_L 0.01 ± 0.00, other 0.01 ± 0.00 | plain MD | yes | ok |

## Backbone basins: every observable judged on its own

Intervals are half-widths of the 95% interval (factor 3.66). "Converged" is the agent's judgement from its own trajectories only; an observable that did not converge is said so on its own, never claimed together with the others.

### rama:A:2 (phi of residue 2, psi of residue 2)

| Observable | Result | Judgement |
|---|---|---|
| Basin populations | alpha_R 0.224 ± 0.059, ppII 0.578 ± 0.048, beta 0.173 ± 0.015, alpha_L 0.015 ± 0.011, other 0.010 ± 0.011 | not converged |
| Free-energy difference G(ppII) − G(alpha_R) | -0.95 ± 0.35 kT | converged |
| Rate alpha_R->ppII | 0.667 ± 0.153 /ns (seen 253 times) | not converged |
| Rate ppII->alpha_R | 0.253 ± 0.0588 /ns (seen 247 times) | not converged |
| phi/psi free-energy landscape | ![rama:A:2](landscape_rama_A_2.svg) | converged (split-half JS divergence 0.004 bit) |

State changes per replica: [2880, 3114, 3341, 3215, 3025, 2985, 3196, 3394, 2954, 2892]. A replica with fewer than 4 cannot support a population estimate.

### rama:A:3 (phi of residue 3, psi of residue 3)

| Observable | Result | Judgement |
|---|---|---|
| Basin populations | alpha_R 0.190 ± 0.059, ppII 0.595 ± 0.055, beta 0.173 ± 0.018, alpha_L 0.023 ± 0.018, other 0.019 ± 0.018 | not converged |
| Free-energy difference G(ppII) − G(alpha_R) | -1.14 ± 0.40 kT | converged |
| Rate alpha_R->ppII | 0.745 ± 0.176 /ns (seen 240 times) | not converged |
| Rate ppII->alpha_R | 0.244 ± 0.0569 /ns (seen 245 times) | not converged |
| phi/psi free-energy landscape | ![rama:A:3](landscape_rama_A_3.svg) | converged (split-half JS divergence 0.003 bit) |

State changes per replica: [2887, 2925, 2565, 2877, 2770, 2576, 2895, 2605, 2640, 2778]. A replica with fewer than 4 cannot support a population estimate.

### rama:A:4 (phi of residue 4, psi of residue 4)

| Observable | Result | Judgement |
|---|---|---|
| Basin populations | alpha_R 0.207 ± 0.051, ppII 0.587 ± 0.044, beta 0.177 ± 0.015, alpha_L 0.017 ± 0.018, other 0.012 ± 0.011 | not converged |
| Free-energy difference G(ppII) − G(alpha_R) | -1.04 ± 0.32 kT | converged |
| Rate alpha_R->ppII | 0.798 ± 0.174 /ns (seen 280 times) | not converged |
| Rate ppII->alpha_R | 0.29 ± 0.0626 /ns (seen 288 times) | not converged |
| phi/psi free-energy landscape | ![rama:A:4](landscape_rama_A_4.svg) | converged (split-half JS divergence 0.004 bit) |

State changes per replica: [2756, 2723, 2969, 2904, 2849, 2701, 2911, 2974, 2793, 3278]. A replica with fewer than 4 cannot support a population estimate.

## The agent's decisions

- **Start:** 5 replicas of 1 ns. This look only plans and may not stop, so it spends none of alpha. After it, a look every 5 ns, as often as needed; the intervals are a confidence sequence, which holds however often it is read. Limits: 10000 ns in total, 2000 ns per replica, 10 replicas.
- **Look** (2026-12-22 17:03:49): Look 1 (planning only) at 5 × 1 ns: the data so far projects no allocation within the limits that reaches the precision, and it is too little to give up on: running 5 replicas to 6 ns and looking again. Next: 5 × 6 ns.
- **Look** (2026-12-22 17:29:45): Look 2 at 5 × 6 ns: the data so far projects no allocation within the limits that reaches the precision, and it is too little to give up on: running 5 replicas to 11 ns and looking again. Next: 5 × 11 ns.
- **Look** (2026-12-22 17:52:55): Look 3 at 5 × 11 ns: the data so far projects no allocation within the limits that reaches the precision, and it is too little to give up on: running 5 replicas to 16 ns and looking again. Next: 5 × 16 ns.
- **Look** (2026-12-22 18:29:46): Look 4 at 5 × 16 ns: the data so far projects no allocation within the limits that reaches the precision, and it is too little to give up on: running 5 replicas to 21 ns and looking again. Next: 5 × 21 ns.
- **Look** (2026-12-22 19:05:31): Look 5 at 5 × 21 ns: the data so far projects no allocation within the limits that reaches the precision, and it is too little to give up on: running 5 replicas to 26 ns and looking again. Next: 5 × 26 ns.
- **Look** (2026-12-22 19:30:17): Look 6 at 5 × 26 ns: the data so far projects no allocation within the limits that reaches the precision, and it is too little to give up on: running 5 replicas to 31 ns and looking again. Next: 5 × 31 ns.
- **Look** (2026-12-22 19:52:53): Look 7 at 5 × 31 ns: the spread between 5 replicas is too uncertain to project from; adding replicas to measure it (10 replicas of 34.1 ns). Next: 10 × 34.1 ns.
- **Look** (2026-12-22 22:43:58): Look 8 at 10 × 34.1 ns: projected: 10 replicas of 118 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 39.1 ns.
- **Look** (2026-12-22 23:30:12): Look 9 at 10 × 39.1 ns: projected: 10 replicas of 118 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 44.1 ns.
- **Look** (2026-12-23 00:28:37): Look 10 at 10 × 44.1 ns: projected: 10 replicas of 157 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 49.1 ns.
- **Look** (2026-12-23 02:09:42): Look 11 at 10 × 49.1 ns: projected: 10 replicas of 146 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 54.1 ns.
- **Look** (2026-12-23 04:02:53): Look 12 at 10 × 54.1 ns: projected: 10 replicas of 146 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 59.1 ns.
- **Look** (2026-12-23 05:42:32): Look 13 at 10 × 59.1 ns: projected: 10 replicas of 1.87e+03 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 64.1 ns.
- **Look** (2026-12-23 07:20:18): Look 14 at 10 × 64.1 ns: projected: 10 replicas of 149 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 69.1 ns.
- **Look** (2026-12-23 08:05:50): Look 15 at 10 × 69.1 ns: projected: 10 replicas of 157 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 74.1 ns.
- **Look** (2026-12-23 08:51:21): Look 16 at 10 × 74.1 ns: projected: 10 replicas of 161 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 79.1 ns.
- **Look** (2026-12-23 09:36:54): Look 17 at 10 × 79.1 ns: projected: 10 replicas of 165 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 84.1 ns.
- **Look** (2026-12-23 10:22:28): Look 18 at 10 × 84.1 ns: projected: 10 replicas of 214 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 89.1 ns.
- **Look** (2026-12-23 11:15:10): Look 19 at 10 × 89.1 ns: projected: 10 replicas of 223 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 94.1 ns.
- **Look** (2026-12-23 13:00:07): Look 20 at 10 × 94.1 ns: projected: 10 replicas of 201 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 99.1 ns.
- **Look** (2026-12-23 13:49:28): Look 21 at 10 × 99.1 ns: projected: 10 replicas of 214 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 104 ns.
- **Look** (2026-12-23 14:34:58): Look 22 at 10 × 104 ns: projected: 10 replicas of 196 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 109 ns.
- **Look** (2026-12-23 15:20:32): Look 23 at 10 × 109 ns: projected: 10 replicas of 205 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 114 ns.
- **Look** (2026-12-23 16:06:06): Look 24 at 10 × 114 ns: projected: 10 replicas of 207 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 119 ns.
- **Look** (2026-12-23 16:51:39): Look 25 at 10 × 119 ns: projected: 10 replicas of 214 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 124 ns.
- **Look** (2026-12-23 17:37:13): Look 26 at 10 × 124 ns: projected: 10 replicas of 200 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 129 ns.
- **Look** (2026-12-23 18:24:38): Look 27 at 10 × 129 ns: projected: 10 replicas of 207 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 134 ns.
- **Look** (2026-12-23 19:51:34): Look 28 at 10 × 134 ns: projected: 10 replicas of 206 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 139 ns.
- **Look** (2026-12-23 20:37:32): Look 29 at 10 × 139 ns: projected: 10 replicas of 211 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 144 ns.
- **Look** (2026-12-23 21:23:11): Look 30 at 10 × 144 ns: projected: 10 replicas of 215 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 149 ns.
- **Look** (2026-12-23 22:31:25): Look 31 at 10 × 149 ns: projected: 10 replicas of 220 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 154 ns.
- **Look** (2026-12-23 23:17:05): Look 32 at 10 × 154 ns: projected: 10 replicas of 205 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 159 ns.
- **Look** (2026-12-24 00:03:00): Look 33 at 10 × 159 ns: projected: 10 replicas of 209 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 164 ns.
- **Look** (2026-12-24 02:14:42): Look 34 at 10 × 164 ns: projected: 10 replicas of 238 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 169 ns.
- **Look** (2026-12-24 04:55:38): STOP at look 35 (10 × 169 ns): every item that plain MD can answer is precise enough and adequately sampled.
- **Stop:** STOP. Every item that plain MD can answer is precise enough and adequately sampled.

**Cost:** 1691 ns of production (all replicas together), 1697 ns with equilibration, 35.9 hours of wall-clock. That is 17% of the budget, 83% less than running it out. The saving is against the budget, not against a fixed plan that reaches the same accuracy; that needs a benchmark like experiment A.

## Transitions between basins and the free-energy landscape

Rate errors are Poisson errors of the counts (they assume Markovian jumps between basin cores and are too small if visits are correlated). Mean dwell time = time in the basin / number of exits. A transition never seen has rate 0 and an error of about one event.

**rama:A:2**
- alpha_R→ppII 0.667 ± 0.042 /ns; alpha_R→beta 1.06 ± 0.053 /ns; alpha_R→alpha_L 0.0422 ± 0.011 /ns; alpha_R→other 0.0158 ± 0.0065 /ns
- ppII→alpha_R 0.253 ± 0.016 /ns; ppII→beta 14.8 ± 0.12 /ns; ppII→alpha_L 0.0737 ± 0.0087 /ns; ppII→other 0.0276 ± 0.0053 /ns
- beta→alpha_R 1.42 ± 0.07 /ns; beta→ppII 49.6 ± 0.41 /ns; beta→alpha_L 0.0376 ± 0.011 /ns; beta→other 0.451 ± 0.039 /ns
- alpha_L→alpha_R 0.508 ± 0.14 /ns; alpha_L→ppII 2.81 ± 0.33 /ns; alpha_L→beta 0.508 ± 0.14 /ns; alpha_L→other 3.4 ± 0.36 /ns
- other→alpha_R 0.242 ± 0.12 /ns; other→ppII 0.846 ± 0.23 /ns; other→beta 9.01 ± 0.74 /ns; other→alpha_L 5.14 ± 0.56 /ns
- Mean dwell time (number of exits): alpha_R 0.559 ± 0.021 ns (678); ppII 0.0659 ± 0.00054 ns (14831); beta 0.0194 ± 0.00016 ns (15050); alpha_L 0.138 ± 0.01 ns (185); other 0.0656 ± 0.0041 ns (252)
- Lowest free energy in each basin (phi, psi): alpha_R 0.73 ± 0.04 kcal/mol (-67.5°, -37.5°); ppII 0 ± 0.01 kcal/mol (-67.5°, 142.5°); beta 1.08 ± 0.02 kcal/mol (-142.5°, 157.5°); alpha_L 2.38 ± 0.08 kcal/mol (67.5°, 22.5°); other 2.69 ± 0.14 kcal/mol (52.5°, -157.5°)
- Landscape (plain MD): /home/lynn/Desktop/MDAgent1/runs/ala5_rama_custom/backbone/rama_A_2_fes.csv (also .npz)

**rama:A:3**
- alpha_R→ppII 0.745 ± 0.048 /ns; alpha_R→beta 1.2 ± 0.061 /ns; alpha_R→alpha_L 0.0435 ± 0.012 /ns; alpha_R→other 0.0217 ± 0.0082 /ns
- ppII→alpha_R 0.244 ± 0.016 /ns; ppII→beta 12.7 ± 0.11 /ns; ppII→alpha_L 0.0666 ± 0.0081 /ns; ppII→other 0.0189 ± 0.0043 /ns
- beta→alpha_R 1.32 ± 0.067 /ns; beta→ppII 43.8 ± 0.39 /ns; beta→alpha_L 0.00685 ± 0.0048 /ns; beta→other 0.404 ± 0.037 /ns
- alpha_L→alpha_R 0.287 ± 0.087 /ns; alpha_L→ppII 1.75 ± 0.21 /ns; alpha_L→beta 0.0783 ± 0.045 /ns; alpha_L→other 2.95 ± 0.28 /ns
- other→alpha_R 0.154 ± 0.069 /ns; other→ppII 0.553 ± 0.13 /ns; other→beta 3.78 ± 0.34 /ns; other→alpha_L 3.41 ± 0.32 /ns
- Mean dwell time (number of exits): alpha_R 0.498 ± 0.02 ns (646); ppII 0.0767 ± 0.00067 ns (13120); beta 0.022 ± 0.00019 ns (13301); alpha_L 0.198 ± 0.014 ns (194); other 0.127 ± 0.0079 ns (257)
- Lowest free energy in each basin (phi, psi): alpha_R 0.84 ± 0.06 kcal/mol (-67.5°, -37.5°); ppII 0 ± 0.01 kcal/mol (-67.5°, 142.5°); beta 1.1 ± 0.03 kcal/mol (-142.5°, 157.5°); alpha_L 2.15 ± 0.11 kcal/mol (67.5°, 22.5°); other 2.35 ± 0.13 kcal/mol (52.5°, -157.5°)
- Landscape (plain MD): /home/lynn/Desktop/MDAgent1/runs/ala5_rama_custom/backbone/rama_A_3_fes.csv (also .npz)

**rama:A:4**
- alpha_R→ppII 0.798 ± 0.048 /ns; alpha_R→beta 1.37 ± 0.062 /ns; alpha_R→alpha_L 0.0399 ± 0.011 /ns; alpha_R→other 0.0143 ± 0.0064 /ns
- ppII→alpha_R 0.29 ± 0.017 /ns; ppII→beta 13.5 ± 0.12 /ns; ppII→alpha_L 0.0544 ± 0.0074 /ns; ppII→other 0.00907 ± 0.003 /ns
- beta→alpha_R 1.59 ± 0.073 /ns; beta→ppII 44.5 ± 0.39 /ns; beta→alpha_L 0.02 ± 0.0082 /ns; beta→other 0.427 ± 0.038 /ns
- alpha_L→alpha_R 0.415 ± 0.12 /ns; alpha_L→ppII 1.93 ± 0.26 /ns; alpha_L→beta 0.242 ± 0.091 /ns; alpha_L→other 3.56 ± 0.35 /ns
- other→alpha_R 0.306 ± 0.12 /ns; other→ppII 0.56 ± 0.17 /ns; other→beta 6.26 ± 0.56 /ns; other→alpha_L 5.3 ± 0.52 /ns
- Mean dwell time (number of exits): alpha_R 0.45 ± 0.016 ns (779); ppII 0.0724 ± 0.00062 ns (13699); beta 0.0215 ± 0.00018 ns (13958); alpha_L 0.163 ± 0.012 ns (178); other 0.0805 ± 0.0052 ns (244)
- Lowest free energy in each basin (phi, psi): alpha_R 0.8 ± 0.05 kcal/mol (-67.5°, -37.5°); ppII 0 ± 0.01 kcal/mol (-67.5°, 142.5°); beta 1.09 ± 0.02 kcal/mol (-142.5°, 157.5°); alpha_L 2.32 ± 0.19 kcal/mol (67.5°, 22.5°); other 2.58 ± 0.13 kcal/mol (52.5°, -157.5°)
- Landscape (plain MD): /home/lynn/Desktop/MDAgent1/runs/ala5_rama_custom/backbone/rama_A_4_fes.csv (also .npz)

## Why it stopped

- Plain MD: goal reached, after 169 ns per replica (budget 2000 ns)

Actions the agent took or suggested:

- 2026-12-22 17:03:49 plain_md extend (done): Look 1 (planning only) at 5 × 1 ns: the data so far projects no allocation within the limits that reaches the precision, and it is too little to give up on: running 5 replicas to 6 ns and looking again. Next: 5 × 6 ns.
- 2026-12-22 17:29:45 plain_md extend (done): Look 2 at 5 × 6 ns: the data so far projects no allocation within the limits that reaches the precision, and it is too little to give up on: running 5 replicas to 11 ns and looking again. Next: 5 × 11 ns.
- 2026-12-22 17:52:55 plain_md extend (done): Look 3 at 5 × 11 ns: the data so far projects no allocation within the limits that reaches the precision, and it is too little to give up on: running 5 replicas to 16 ns and looking again. Next: 5 × 16 ns.
- 2026-12-22 18:29:46 plain_md extend (done): Look 4 at 5 × 16 ns: the data so far projects no allocation within the limits that reaches the precision, and it is too little to give up on: running 5 replicas to 21 ns and looking again. Next: 5 × 21 ns.
- 2026-12-22 19:05:31 plain_md extend (done): Look 5 at 5 × 21 ns: the data so far projects no allocation within the limits that reaches the precision, and it is too little to give up on: running 5 replicas to 26 ns and looking again. Next: 5 × 26 ns.
- 2026-12-22 19:30:17 plain_md extend (done): Look 6 at 5 × 26 ns: the data so far projects no allocation within the limits that reaches the precision, and it is too little to give up on: running 5 replicas to 31 ns and looking again. Next: 5 × 31 ns.
- 2026-12-22 19:52:53 plain_md add_replicas (done): Look 7 at 5 × 31 ns: the spread between 5 replicas is too uncertain to project from; adding replicas to measure it (10 replicas of 34.1 ns). Next: 10 × 34.1 ns.
- 2026-12-22 22:43:58 plain_md extend (done): Look 8 at 10 × 34.1 ns: projected: 10 replicas of 118 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 39.1 ns.
- 2026-12-22 23:30:12 plain_md extend (done): Look 9 at 10 × 39.1 ns: projected: 10 replicas of 118 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 44.1 ns.
- 2026-12-23 00:28:37 plain_md extend (done): Look 10 at 10 × 44.1 ns: projected: 10 replicas of 157 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 49.1 ns.
- 2026-12-23 02:09:42 plain_md extend (done): Look 11 at 10 × 49.1 ns: projected: 10 replicas of 146 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 54.1 ns.
- 2026-12-23 04:02:53 plain_md extend (done): Look 12 at 10 × 54.1 ns: projected: 10 replicas of 146 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 59.1 ns.
- 2026-12-23 05:42:32 plain_md extend (done): Look 13 at 10 × 59.1 ns: projected: 10 replicas of 1.87e+03 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 64.1 ns.
- 2026-12-23 07:20:18 plain_md extend (done): Look 14 at 10 × 64.1 ns: projected: 10 replicas of 149 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 69.1 ns.
- 2026-12-23 08:05:50 plain_md extend (done): Look 15 at 10 × 69.1 ns: projected: 10 replicas of 157 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 74.1 ns.
- 2026-12-23 08:51:21 plain_md extend (done): Look 16 at 10 × 74.1 ns: projected: 10 replicas of 161 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 79.1 ns.
- 2026-12-23 09:36:54 plain_md extend (done): Look 17 at 10 × 79.1 ns: projected: 10 replicas of 165 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 84.1 ns.
- 2026-12-23 10:22:28 plain_md extend (done): Look 18 at 10 × 84.1 ns: projected: 10 replicas of 214 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 89.1 ns.
- 2026-12-23 11:15:10 plain_md extend (done): Look 19 at 10 × 89.1 ns: projected: 10 replicas of 223 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 94.1 ns.
- 2026-12-23 13:00:07 plain_md extend (done): Look 20 at 10 × 94.1 ns: projected: 10 replicas of 201 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 99.1 ns.
- 2026-12-23 13:49:28 plain_md extend (done): Look 21 at 10 × 99.1 ns: projected: 10 replicas of 214 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 104 ns.
- 2026-12-23 14:34:58 plain_md extend (done): Look 22 at 10 × 104 ns: projected: 10 replicas of 196 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 109 ns.
- 2026-12-23 15:20:32 plain_md extend (done): Look 23 at 10 × 109 ns: projected: 10 replicas of 205 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 114 ns.
- 2026-12-23 16:06:06 plain_md extend (done): Look 24 at 10 × 114 ns: projected: 10 replicas of 207 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 119 ns.
- 2026-12-23 16:51:39 plain_md extend (done): Look 25 at 10 × 119 ns: projected: 10 replicas of 214 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 124 ns.
- 2026-12-23 17:37:13 plain_md extend (done): Look 26 at 10 × 124 ns: projected: 10 replicas of 200 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 129 ns.
- 2026-12-23 18:24:38 plain_md extend (done): Look 27 at 10 × 129 ns: projected: 10 replicas of 207 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 134 ns.
- 2026-12-23 19:51:34 plain_md extend (done): Look 28 at 10 × 134 ns: projected: 10 replicas of 206 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 139 ns.
- 2026-12-23 20:37:32 plain_md extend (done): Look 29 at 10 × 139 ns: projected: 10 replicas of 211 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 144 ns.
- 2026-12-23 21:23:11 plain_md extend (done): Look 30 at 10 × 144 ns: projected: 10 replicas of 215 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 149 ns.
- 2026-12-23 22:31:25 plain_md extend (done): Look 31 at 10 × 149 ns: projected: 10 replicas of 220 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 154 ns.
- 2026-12-23 23:17:05 plain_md extend (done): Look 32 at 10 × 154 ns: projected: 10 replicas of 205 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 159 ns.
- 2026-12-24 00:03:00 plain_md extend (done): Look 33 at 10 × 159 ns: projected: 10 replicas of 209 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 164 ns.
- 2026-12-24 02:14:42 plain_md extend (done): Look 34 at 10 × 164 ns: projected: 10 replicas of 238 ns reach the precision for the least compute (plus a 20% margin). Next: 10 × 169 ns.
- 2026-12-24 04:55:38 plain_md stop (done): STOP at look 35 (10 × 169 ns): every item that plain MD can answer is precise enough and adequately sampled.

## Trust and limits

- Errors allow for time correlation (block averaging) and the spread between replicas. These checks can show poor sampling but cannot prove good sampling.
- The result holds for the force field, temperature and system used.

## Files

```
Output files are on computer 'lynn', in folder /home/lynn/Desktop/MDAgent1/runs/ala5_rama_custom
  status.json                          latest plain MD diagnosis: populations, errors and verdict of every item (1 file)
  landscape_*.svg                      phi/psi free-energy landscape of a backbone observable (figure) (3 files)
  landscape_*.csv                      phi/psi free-energy landscape of a backbone observable (every 10 degree bin) (3 files)
  protein.pdb                          topology for all .dcd files (protein atoms only) (1 file)
  replica_<i>_part<k>.dcd              plain MD trajectory of replica i, round k (350 files)
  backbone/*_fes.csv                   phi/psi free-energy landscape of a residue: F and its error per bin (kcal/mol) (3 files)
  backbone/*_fes.npz                   the same landscape as numpy arrays (edges_deg, free_energy_kcal, error_kcal, probability) (3 files)
  backbone/*_fes.png                   a picture of the landscape (only if matplotlib is installed) (3 files)
  backbone/*.json                      transition counts, rates and dwell times between basins, and the lowest F in each basin (3 files)
  report.zh.md, report.en.md           this report
```

## Open questions

None.

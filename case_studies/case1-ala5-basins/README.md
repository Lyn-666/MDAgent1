# Case 1: Ala5 backbone basins — the prompt to send

Plain MD, easy. Auto-MD should stop early and still give the right answer.
Plan: section 5, case 1 of [../../docs/preregistration.md](../../docs/preregistration.md).

## Send this

Start the chat (`mdagent start`, choose Claude or Codex, choose the web page or the terminal), then send the text
in the box below. Send it as one message, word for word; it is the whole prompt, so do not add to it.

```text
Build the peptide Ac-AAAAA-NH2 and give the Ramachandran basin populations of residues 2, 3 and 4. Use these regions (phi from, phi to, psi from, psi to in degrees): alpha_R:-180,0,-120,50; ppII:-100,0,50,-120; beta:-180,-100,50,-120; alpha_L:0,180,-60,100; other:0,180,100,-60
```

The sentence is fixed by the preregistration and may not be reworded. It quotes the five regions so that the
language model only has to copy them. If the chat asks a question before it shows a plan, answer with the default it proposes, and write the question and your answer into the result below.

## Check the plan before you confirm

Auto-MD answers with a plan card. Confirm only when it shows:

- backbone basins of `rama:A:2`, `rama:A:3`, `rama:A:4`;
- the five regions above, unchanged;
- that Auto-MD plans the number of replicas and the length itself (projection), not a fixed number of rounds;
- the defaults everywhere else: CHARMM36m, 300 K, 0.15 M NaCl, pH 7, 1.0 nm cubic box, precision 0.05.

Confirm, and leave it running. Closing the page does not stop the run. The chat chooses the run name and shows it on the card (a card has no field to change it, and a second message would add to the prompt). The real run of this case is `ala5_rama_custom`, so the commands below use that name.

## Then run the control

Read `compute_ns` from the Auto-MD report ("Cost: ... ns in total"). Call it **C**. The control uses 8 replicas
and at least 4 C of production, so the length per replica is

    L = C / 2, rounded up to the next 10 ns  (never more than 2500 ns)

Example: C = 240 ns gives L = 120 ns, that is 8 x 120 = 960 ns of production, 4 times Auto-MD.

```bash
python -m mdagent run \
  --sequence "Ac-AAAAA-NH2" \
  --quantity backbone --backbone "rama:A:2-4" \
  --basins "alpha_R:-180,0,-120,50; ppII:-100,0,50,-120; beta:-180,-100,50,-120; alpha_L:0,180,-60,100; other:0,180,100,-60" \
  --replicas 8 --first-ns <L> --max-ns <L> \
  --mode guided --allocation rounds --allow none --burn-in auto --no-enhanced-sampling \
  --seed 2 --out runs/case1_control
```

`--allow none` means the control never stops early: it runs its whole fixed plan. `--seed 2` makes its
trajectories independent of the Auto-MD run.

## Collect

```bash
python -m mdagent compare --run runs/ala5_rama_custom --reference runs/case1_control | tee case_studies/case1-ala5-basins/compare.txt
python -m mdagent diagnose --run runs/ala5_rama_custom --each-round | tee case_studies/case1-ala5-basins/diagnose.txt
```

## Passes when

- Auto-MD stops with **target reached**, and
- `compare` says the two runs give the same answer within 0.05 for **every basin of every residue**.

**Report:** Auto-MD's compute, the control's compute, and Auto-MD's compute as a share of its budget. As context only (other force field, so not a criterion): the populations Graf 2007 fitted from the J couplings.

## Why this system

The peptide is Ac-AAAAA-NH2, built from its sequence, with no structure file. Its residues are chain A, numbered 1 to 5; the caps get no number. Measured: the Ramachandran basin populations of residues 2, 3 and 4. Short alanine peptides are the standard test of backbone sampling. Graf et al. (J. Am. Chem. Soc. 2007, 129, 1179,[doi:10.1021/ja0660406](https://doi.org/10.1021/ja0660406)) measured the J couplings of Ala3 to Ala7 and fitted the backbone populations, and force-field papers reuse those data. Graf reports about 90 % PPII and about 10 % extended beta, so this case separates PPII from beta at phi = -100 degrees; with Auto-MD's default regions PPII sits inside beta and one basin would hold almost everything.

## Result

**First attempt, 2026-12-17, on `paper-freeze-1`: abandoned, and it changed a rule.** The chat filled in exactly
the preregistered settings and asked nothing back (`rama:A:2;rama:A:3;rama:A:4`, the five regions unchanged,
projection allocation, all other settings default). Round 1 ran its 1 ns per replica. The agent then committed
**3 replicas x 1999 ns in a single round** — the whole per-replica limit, about four days on one GPU, for a
question that tens of nanoseconds answer — and nothing looks at the data inside a round, so it could not have
stopped earlier.

The cause and the rule change are in section 9.1 of [../../docs/preregistration.md](../../docs/preregistration.md):
after a 1 ns look the three replicas had not mixed, no allocation within the limits was projected to reach 0.05,
and the branch for "too little data to give up on" asked for a quarter of the budget per replica. Since
`RULE_VERSION` 11 a decision that rests on less than one chunk of data may commit at most one chunk, so the same
look asked for 101 ns. Since `RULE_VERSION` 12 (section 9.2) a round is one look interval of 5 ns per replica.

This attempt is not the case's run: the case runs again on `paper-freeze-4`. Nothing about the system, the
sentence or the pass criteria changed.

**The real run: 2026-12-22 16:56 to 2026-12-24 04:55. Auto-MD stopped with target reached. The control run has not started, so the case is not judged yet.**

| | |
|---|---|
| Code | tag `paper-freeze-4` (commit `73f09348c6bd5393763d0e8ec267658bcfde0d4e`, release 0.1.0b6) |
| Computer | the development desktop (computer name `lynn`), one RTX 4090, OpenMM 8.2.0 with CUDA 11.8, in the environment that `scripts/install.sh` made |
| Started | 2026-12-22 16:56, in the chat with the Codex backend; the sentence above was sent once |
| What the chat did | asked nothing; showed a plan card |
| Plan card | the preregistered plan: all 73 settings of the command equal those of section 5 (backbone basins of `rama:A:2-4`, the five regions unchanged, the agent plans, defaults everywhere else) |
| Plan as the run printed it | 5 replicas of 1 ns (a look that only plans), then a look every 5 ns; limits 10 replicas, 2000 ns per replica, 20000 ns in all; half-width of the 95 % confidence sequence at most 0.05 for every population |
| Run | `ala5_rama_custom` (the name the chat chose), folder `/home/lynn/Desktop/MDAgent1/runs/ala5_rama_custom` on that computer |
| CPUs | started with `taskset -c 0-7,12-31` (the precaution of section 9.5 of the preregistration) |
| Speed | about 1500 to 1640 ns per day for one replica in most rounds; slower in about a third of the rounds (down to about 440 ns per day), most likely because other work shared the GPU (not checked at the time) |
| Ended | 2026-12-24 04:55:48, by itself (last log line "Process 2946209 ended by itself"); no crash, no continuation |

### What Auto-MD did

| Looks | Replicas x length at the look | Decision |
|---|---|---|
| 1 (planning only) | 5 x 1 ns | no allocation within the limits is projected to reach the precision, too little data to give up: 5 ns more |
| 2 to 6 | 5 x 6 ns to 5 x 26 ns | the same, 5 ns more each time |
| 7 | 5 x 31 ns | the spread between 5 replicas is too uncertain to project from: add 5 replicas (10 x 34.1 ns) |
| 8 to 34 | 10 x 34.1 ns to 10 x 164.1 ns | projected need 118 to 238 ns per replica (one look, 13, said 1870 ns): 5 ns more each time |
| 35 | 10 x 169.1 ns | **stop, target reached**: every item precise enough and adequately sampled |

No item was set aside, no method switch was suggested, and the run asked the user nothing. A residue's verdict went
back and forth near the limit before the stop (`rama:A:3` was "ok" at look 31, "imprecise" at looks 32 to 34 and
"ok" at look 35; `rama:A:4` was "ok" from look 28 on, `rama:A:2` from look 32 on). The run stops at the first look
where all three are "ok".

### Result at the stop (look 35, 10 x 169.1 ns)

Population, with its standard error and the half-width of the 95 % confidence sequence that decided the stop
(from `status.json`; the limit is 0.05):

| Residue | alpha_R | ppII | beta | alpha_L | other |
|---|---|---|---|---|---|
| `rama:A:2` | 0.224 (0.016; 0.049) | 0.578 (0.013; 0.040) | 0.173 (0.004; 0.013) | 0.015 (0.003; 0.009) | 0.010 (0.003; 0.009) |
| `rama:A:3` | 0.190 (0.016; 0.049) | 0.595 (0.015; 0.046) | 0.173 (0.005; 0.016) | 0.023 (0.005; 0.015) | 0.019 (0.005; 0.015) |
| `rama:A:4` | 0.207 (0.014; 0.042) | 0.587 (0.012; 0.037) | 0.177 (0.004; 0.013) | 0.017 (0.005; 0.015) | 0.012 (0.003; 0.009) |

The largest half-width is 0.049, so the stop was close to the limit. The other two criteria of a backbone item
also passed: the slowest leading transitions (alpha_R to ppII and back, seen 240 to 288 times per direction and
residue) have a relative error of 0.22 to 0.24 with the interval factor (limit 0.25), and the error of the free-energy
landscape where F is at most 2 kcal/mol is 0.19 to 0.25 kcal/mol with the interval factor (limit 0.5). The
automatic burn-in cut nothing (0 to 0.0005 ns per replica). Every replica changed basin 2565 to 3394 times, about
once every 55 to 61 ps.

Context only, not a criterion: Graf 2007 fitted about 90 % PPII and about 10 % beta from the J couplings. This run
(CHARMM36m) gives about 58 to 60 % ppII, 17 to 18 % beta and 19 to 22 % alpha_R.

### Cost

| | |
|---|---|
| Production, all replicas added up | 1691 ns |
| Compute, with the equilibration of 10 replicas (this is **C**) | 1697 ns |
| Wall-clock | 35.9 hours (the same simulation takes about 26 hours when nothing else uses the GPU) |
| Share of the budget | 8.5 % of the run's limit of 20000 ns (10 replicas x 2000 ns) |

### Two things the report prints differently from what decided the stop

Both are in the report text of `paper-freeze-4`; neither changes a decision. They are left as they are, because
the code is frozen, and they are written here so that the report is not misread.

1. The section "Backbone basins: every observable judged on its own" marks the populations and the rates of all
   three residues "not converged", while the conclusion of the same report says that all three items reached the
   precision. That section uses the judge of the offline benchmark (`basins.judge`): the fixed factor 3.656 for
   every population (largest value 0.059) and a rate limit of 0.2. The run's verdict (`backbone.diagnose_backbone`
   with `Precision.halfwidth`) uses the width of the confidence sequence at each population's own amount of data
   (about 3.1 standard errors here, largest value 0.049) and the run's own rate limit of 0.25. The log line
   "largest half-width 0.059 (asked 0.05)" beside the verdict "ok" has the same cause.
2. The report says the run used "17 % of the budget". It counts the 5 starting replicas x 2000 ns = 10000 ns. The
   limit the run printed at its start, and could have used, is 10 replicas x 2000 ns = 20000 ns, so the share is
   8.5 %.

### Still open

- **Control run:** C = 1697 ns, so L = 850 ns: 8 replicas x 850 ns = 6800 ns of production (4.0 C), about 4.3 days
  on this GPU when nothing else uses it. Not started.
- **`compare`** against the control, and with it the second pass criterion.
- Pass criterion 1 (Auto-MD stops with target reached): met. Pass criterion 2 (the same answer within 0.05 for
  every basin of every residue): waits for the control run.

Files in this folder: `report.en.md` and `report.zh.md` (the run's own reports, with the three landscape
pictures), `diagnose.txt` (`diagnose --each-round`, run on a copy of the run folder so that the run's own files
stay untouched). Its looks 8 to 35 give the same verdicts as the run gave at the time. Its looks 1 to 7 list 10
replicas, because the replay cuts every replica at the look's length, also the five that were added at look 7;
the run itself had 5 replicas at those looks. The trajectories are only on the computer that ran them.

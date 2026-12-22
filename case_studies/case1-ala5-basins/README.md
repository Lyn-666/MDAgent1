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

**The real run: started 2026-12-22, still running.**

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
| Speed | about 1500 to 1640 ns per day for one replica |

Looks, decisions, stop reason, compute, the control run and the comparison: (to be filled in when the run ends)

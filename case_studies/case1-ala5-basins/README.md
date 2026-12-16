# Case 1: Ala5 backbone basins (plain MD, easy — Auto-MD should stop early)

**What this case tests:** that Auto-MD stops early on a question it can answer quickly, and still gets the right
answer. Plan: section 5, case 1 of [../../docs/preregistration.md](../../docs/preregistration.md).

**System:** the peptide Ac-AAAAA-NH2, built from its sequence (no structure file). Residues are chain A, numbered
1 to 5; the caps get no number. Measured: the Ramachandran basin populations of residues 2, 3 and 4.

**Why this system:** short alanine peptides are the standard test of backbone sampling. Graf et al. (J. Am. Chem.
Soc. 2007, 129, 1179, [doi:10.1021/ja0660406](https://doi.org/10.1021/ja0660406)) measured the J couplings of Ala3
to Ala7 and fitted the backbone populations, and force-field papers reuse those data. Graf reports about 90 % PPII
and about 10 % extended beta, so this case separates PPII from beta at phi = -100 degrees; with Auto-MD's default
regions PPII sits inside beta and one basin would hold almost everything.

## Step 1. The Auto-MD run

`mdagent start`, then type this sentence, exactly:

> Build the peptide Ac-AAAAA-NH2 and give the Ramachandran basin populations of residues 2, 3 and 4. Use these regions (phi from, phi to, psi from, psi to in degrees): alpha_R:-180,0,-120,50; ppII:-100,0,50,-120; beta:-180,-100,50,-120; alpha_L:0,180,-60,100; other:0,180,100,-60

**Before you confirm, check the plan shows:** backbone basins of `rama:A:2-4`, the five regions above unchanged,
and that Auto-MD plans the replicas and the length itself (projection). Everything else stays at its defaults
(CHARMM36m, 300 K, 0.15 M NaCl, pH 7, 1.0 nm cubic box, precision 0.05). Name the run `case1_automd`.

## Step 2. The control run

Read `compute_ns` from the Auto-MD report ("Cost: ... ns in total"). Call it **C**. The control uses 8 replicas and
at least 4 C of production, so the length per replica is

    L = C / 2, rounded up to the next 10 ns  (never more than 2500 ns)

Example: C = 240 ns gives L = 120 ns, which is 8 x 120 = 960 ns of production, 4 times Auto-MD.

```bash
python -m mdagent run \
  --sequence "Ac-AAAAA-NH2" \
  --quantity backbone --backbone "rama:A:2-4" \
  --basins "alpha_R:-180,0,-120,50; ppII:-100,0,50,-120; beta:-180,-100,50,-120; alpha_L:0,180,-60,100; other:0,180,100,-60" \
  --replicas 8 --first-ns <L> --max-ns <L> \
  --mode guided --allocation rounds --allow none --burn-in auto --no-enhanced-sampling \
  --seed 2 --out runs/case1_control
```

`--allow none` means the control never stops early: it runs its whole fixed plan. `--seed 2` makes it independent
of the Auto-MD run.

## Step 3. Compare

```bash
python -m mdagent compare --run runs/case1_automd --reference runs/case1_control | tee case_studies/case1-ala5-basins/compare.txt
python -m mdagent diagnose --run runs/case1_automd --each-round | tee case_studies/case1-ala5-basins/diagnose.txt
```

## Passes when

- Auto-MD stops with **target reached**, and
- `compare` says the two runs give the same answer within 0.05 for **every basin of every residue**.

**Report:** Auto-MD's compute, the control's compute, and Auto-MD's compute as a share of its budget. As context
only (other force field, so not a criterion): the populations Graf 2007 fitted from the J couplings.

## Result

(to be filled in after the run)

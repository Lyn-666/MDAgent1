# Case 2: (AAQAA)3 helicity (plain MD, replicas disagree — Auto-MD should add replicas)

**What this case tests:** that when independent replicas give different answers, Auto-MD adds replicas instead of
making the ones it has longer. Plan: section 5, case 2 of
[../../docs/preregistration.md](../../docs/preregistration.md).

**System:** the peptide Ac-AAQAAAAQAAAAQAA-NH2 ((AAQAA)3), built from its sequence and started as a helix.
Residues are chain A, numbered 1 to 15. Measured: the helix / strand / coil population of each residue (DSSP; the
chain ends are left out, because DSSP cannot assign them).

**Why this system:** (AAQAA)3 is the benchmark of the helix-coil balance and appears in the CHARMM36m paper itself
(Huang et al., Nat. Methods 2017, 14, 71, [doi:10.1038/nmeth.4067](https://doi.org/10.1038/nmeth.4067)) and in
later force-field work (Gong 2024, [doi:10.1021/acs.jpcb.4c01657](https://doi.org/10.1021/acs.jpcb.4c01657);
Matsubara 2022, [doi:10.3390/molecules27175726](https://doi.org/10.3390/molecules27175726)). Helix formation and
loss take tens of nanoseconds, so replicas that all start from the same helix lose it at different times and
disagree, which is the situation this case is for.

## Step 1. The Auto-MD run

`mdagent start`, then type this sentence, exactly:

> Build the peptide Ac-AAQAAAAQAAAAQAA-NH2 as a helix and measure how often each residue is helical.

**Before you confirm, check the plan shows:** the sequence, a helical start, helix / strand / coil per residue
(secondary structure), and that Auto-MD plans the replicas and the length itself. Name the run `case2_automd`.

## Step 2. The control run

Read `compute_ns` from the Auto-MD report. Call it **C**. The control uses 8 replicas and at least 4 C of
production:

    L = C / 2, rounded up to the next 10 ns  (never more than 2500 ns)

```bash
python -m mdagent run \
  --sequence "Ac-AAQAAAAQAAAAQAA-NH2" --start-conformation helix \
  --quantity secondary \
  --replicas 8 --first-ns <L> --max-ns <L> \
  --mode guided --allocation rounds --allow none --burn-in auto --no-enhanced-sampling \
  --seed 2 --out runs/case2_control
```

## Step 3. Compare

```bash
python -m mdagent compare --run runs/case2_automd --reference runs/case2_control | tee case_studies/case2-aaqaa-helix/compare.txt
python -m mdagent diagnose --run runs/case2_automd --each-round | tee case_studies/case2-aaqaa-helix/diagnose.txt
```

## Passes when

**(a)** Auto-MD added replicas at least once — look for `add_replicas` in `notes.actions` of
`runs/case2_automd/run.json`:

```bash
python -c "import json;print([a for a in json.load(open('runs/case2_automd/run.json'))['notes'].get('actions',[])])"
```

**and (b)** either Auto-MD stops with **target reached** and `compare` says the same answer within 0.05, **or** it
says **insufficient evidence** with a reason that comes from the data.

**The case fails** if Auto-MD stops with "target reached" and `compare` does not agree: that is a wrong stop.

## Result

(to be filled in after the run)

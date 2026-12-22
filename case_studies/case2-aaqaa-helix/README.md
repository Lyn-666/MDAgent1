# Case 2: (AAQAA)3 helicity — the prompt to send

Plain MD where the replicas disagree. Auto-MD should add replicas instead of making the ones it has longer.
Plan: section 5, case 2 of [../../docs/preregistration.md](../../docs/preregistration.md).

## Send this

Start the chat (`mdagent start`), then send the text in the box below. Send it as one message, word for word; it
is the whole prompt, so do not add to it.

```text
Build the peptide Ac-AAQAAAAQAAAAQAA-NH2 as a helix and measure how often each residue is helical.
```

The sentence is fixed by the preregistration and may not be reworded.

If the chat asks a question before it shows a plan, answer with the default it proposes, and write the question and
your answer into the result below.

## Check the plan before you confirm

Confirm only when the plan card shows:

- the sequence Ac-AAQAAAAQAAAAQAA-NH2 and a helical start;
- helix / strand / coil per residue (secondary structure, DSSP);
- that Auto-MD plans the number of replicas and the length itself (projection);
- the defaults everywhere else (CHARMM36m, 300 K, 0.15 M NaCl, pH 7, 1.0 nm cubic box, precision 0.05).

Confirm, and leave it running. The chat chooses the run name and shows it on the card (a card has no field to change it, and a second message would add to the prompt). Write the name down, and put it where the commands below say `case2_automd`.

## Then run the control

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

## Collect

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

## Why this system

The peptide is Ac-AAQAAAAQAAAAQAA-NH2 ((AAQAA)3), built from its sequence and started as a helix. Its residues are
chain A, numbered 1 to 15. Measured: the helix / strand / coil population of each residue (DSSP; the chain ends are
left out, because DSSP cannot assign them).

(AAQAA)3 is the benchmark of the helix-coil balance and appears in the CHARMM36m paper itself (Huang et al., Nat.
Methods 2017, 14, 71, [doi:10.1038/nmeth.4067](https://doi.org/10.1038/nmeth.4067)) and in later force-field work
(Gong 2024, [doi:10.1021/acs.jpcb.4c01657](https://doi.org/10.1021/acs.jpcb.4c01657); Matsubara 2022,
[doi:10.3390/molecules27175726](https://doi.org/10.3390/molecules27175726)). Helix formation and loss take tens of
nanoseconds, so replicas that all start from the same helix lose it at different times and disagree, which is the
situation this case is for.

## Result

(to be filled in after the run)

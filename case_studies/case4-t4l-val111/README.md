# Case 4: Val111 of T4 lysozyme L99A — the prompt to send

Enhanced sampling where plain MD is stuck. Auto-MD should recognise a side chain that plain MD cannot sample,
switch to metadynamics and answer, while plain MD with the same compute does not.
Plan: section 5, case 4 of [../../docs/preregistration.md](../../docs/preregistration.md).

## Send this

Start the chat (`mdagent start`), then send the text in the box below. Send it as one message, word for word; it
is the whole prompt, so do not add to it.

```text
Download 4W51 and give the chi1 populations of Val111.
```

The sentence is fixed by the preregistration and may not be reworded.

The structure check of 4W51 is clean — it explains L99A as an engineered mutation and the two other differences
from UniProt P00720 as variants — so nothing has to be accepted by hand. If the check asks anything, answer with
the default it proposes and write the question and your answer into the result below.

## Check the plan before you confirm

Confirm only when the plan card shows:

- residue A:111 and chi1 populations;
- enhanced sampling **not** switched off, so Auto-MD is allowed to switch method;
- that Auto-MD plans the replicas and the length itself.

Confirm, and leave it running. The chat chooses the run name and shows it on the card (a card has no field to change it, and a second message would add to the prompt). Write the name down, and put it where the commands below say `case4_automd`.

## Send this only if Auto-MD asks

Auto-MD is expected to find no flip in plain MD and to hand Val111 to metadynamics by itself. If instead it asks
in the chat whether to go on with enhanced sampling, answer in the same chat with:

```text
Yes, continue with enhanced sampling.
```

## Then run the control

The control is plain MD of the **same total compute** as the whole Auto-MD run (its plain MD and its metadynamics
added up). Read `compute_ns` of the Auto-MD run from its report; call it **C**. Use the same number of replicas the
Auto-MD run ended with (**N**, usually 3) and

    L = C / N, rounded up to the next 10 ns

```bash
python -m mdagent run \
  --pdb-id 4W51 --residues A:111 --quantity chi1 \
  --replicas <N> --first-ns <L> --max-ns <L> \
  --mode guided --allocation rounds --allow none --burn-in auto --no-enhanced-sampling \
  --seed 2 --out runs/case4_control
```

## Collect

```bash
python -m mdagent compare --run runs/case4_automd --reference runs/case4_control | tee case_studies/case4-t4l-val111/compare.txt
python -m mdagent diagnose --run runs/case4_automd --each-round | tee case_studies/case4-t4l-val111/diagnose.txt
```

Here `compare` is reported for information: the control is not expected to be precise enough to agree with
anything, and that is the point.

## Passes when

**(a)** the reweighted populations of Val111 reach the precision (verdict **reached** in the enhanced sampling
result), **and**
**(b)** the control — plain MD of the same total compute — does **not** reach the precision for Val111.

As context only, not a criterion: the apo chi1 distribution reported in the papers below (other force fields).

## Why this system

The system is T4 lysozyme L99A without a ligand (PDB 4W51). Measured: the chi1 rotamer populations (g+, t, g-) of
Val111.

The chi1 of Val111 in the empty cavity is the textbook example of a side chain that plain MD does not sample.
Burley et al. measured how rare its flips are
([doi:10.1021/acs.jctc.8b01018](https://doi.org/10.1021/acs.jctc.8b01018)), getting it wrong changes a binding free
energy by up to 16 kJ/mol (Gracia Carmona 2022,
[doi:10.1021/acs.jcim.2c00649](https://doi.org/10.1021/acs.jcim.2c00649)), and several enhanced-sampling papers
report its apo chi1 distribution (ACES, Lee 2023,
[doi:10.1021/acs.jctc.2c00697](https://doi.org/10.1021/acs.jctc.2c00697); umbrella sampling with multistate
reweighting, Shirts 2020, [doi:10.1021/acs.jctc.9b01170](https://doi.org/10.1021/acs.jctc.9b01170); Baumann 2021,
[doi:10.1021/acs.jpcb.1c00847](https://doi.org/10.1021/acs.jpcb.1c00847)). Our earlier 181L run already showed the
plain MD half (no flip in 3 x 20 ns, then 373 flips in 5 ns of metadynamics), but it had no control run and no
comparison; this case adds both, on the apo structure.

## Result

(to be filled in after the run)

# Case 5: alanine dipeptide with adaptive sampling — the prompt to send

Adaptive sampling. Restarting replicas from rarely visited conformations should measure a rare basin better than
letting each replica continue its own trajectory, at the same compute.
Plan: section 5, case 5 of [../../docs/preregistration.md](../../docs/preregistration.md).

## First, once per environment

Adaptive sampling needs the package AdaptivePy. Since version 0.1.0b6 the install script installs it, so there is
nothing to do. Check it once:

```bash
conda activate mdagent && python -c "import adaptivepy; print('AdaptivePy is installed')"
```

If this fails, the environment is older than 0.1.0b6: run `python -m pip install -e .` in the project folder.

## Send this

Start the chat (`mdagent start`), then send the text in the box below. Send it as one message, word for word; it
is the whole prompt, so do not add to it.

```text
Build the peptide Ac-A-NH2 and give the Ramachandran basin populations of its alanine with adaptive sampling.
```

The sentence is fixed by the preregistration and may not be reworded.

If the chat asks a question before it shows a plan, answer with the default it proposes, and write the question and
your answer into the result below.

## Check the plan before you confirm

Confirm only when the plan card shows:

- the sequence Ac-A-NH2 and the item `rama:A:1` (the alanine; the caps get no number);
- adaptive sampling;
- a fixed plan in rounds, 3 replicas of at most 20 ns each. That is correct here: Auto-MD's projection allocation
  does not cover restarts from chosen frames, so the chat fills in rounds by itself.

Confirm, and leave it running. The chat chooses the run name and shows it on the card (a card has no field to change it, and a second message would add to the prompt). Write the name down, and put it where the commands below say `case5_automd`.

**What the report will and will not contain:** because the segments start from chosen conformations, the time spent
in each basin is biased, so the basin populations come from a Markov state model of the segments. The transition
rates, dwell times and the phi/psi free-energy surface are **not** estimated in an adaptive run, and the report says
so; plain MD gives those.

## Then run the control

The control is plain MD with the **same replicas and the same length per replica** as the Auto-MD run, each replica
continuing its own trajectory. Read both numbers from the Auto-MD report (**N** replicas of **L** ns).

```bash
python -m mdagent run \
  --sequence "Ac-A-NH2" \
  --quantity backbone --backbone "rama:A:1" \
  --replicas <N> --first-ns <L> --max-ns <L> \
  --mode guided --allocation rounds --allow none --burn-in auto --no-enhanced-sampling \
  --seed 2 --out runs/case5_control
```

## Collect

```bash
python -m mdagent compare --run runs/case5_automd --reference runs/case5_control | tee case_studies/case5-ala-dipeptide-adaptive/compare.txt
python -m mdagent diagnose --run runs/case5_automd --each-round | tee case_studies/case5-ala-dipeptide-adaptive/diagnose.txt
```

## Passes when

**(a)** the Markov-model populations reach the precision, **and**
**(b)** their largest interval half-width is smaller than the control's, **or** the control misses a basin that
Auto-MD measured.

**Also report:** what `compare` says about the two runs, and how often each run entered alpha_L (the report's
transition counts per replica, and for the control its dwell times).

## Why this system

The system is the alanine dipeptide, Ac-A-NH2, built from its sequence. The alanine is chain A, residue 1.
Measured: its Ramachandran basin populations, with Auto-MD's default regions (alpha_R, beta including PPII,
alpha_L, other).

The alanine dipeptide is the standard first system of adaptive sampling, including the AdaptivePy paper whose code
Auto-MD uses (Nadeem et al., J. Chem. Theory Comput. 2026,
[doi:10.1021/acs.jctc.5c01204](https://doi.org/10.1021/acs.jctc.5c01204), which applies all nine seed-selection
policies to alanine dipeptide and chignolin; see also Kleiman 2023,
[doi:10.1021/acs.jpcb.3c04160](https://doi.org/10.1021/acs.jpcb.3c04160)). Its alpha_L basin holds a few percent of
the population and is entered rarely, which is exactly what restarting from rarely visited states should help, and
a long plain MD run on so small a system is cheap, so the control is affordable.

## Result

(to be filled in after the run)

# Case 5: alanine dipeptide with adaptive sampling (populations from a Markov state model)

**What this case tests:** that restarting replicas from rarely visited conformations measures a rare basin better
than letting each replica continue its own trajectory, at the same compute. Plan: section 5, case 5 of
[../../docs/preregistration.md](../../docs/preregistration.md).

**System:** the alanine dipeptide, Ac-A-NH2, built from its sequence. The alanine is chain A, residue 1 (the caps
get no number). Measured: its Ramachandran basin populations, with Auto-MD's default regions (alpha_R, beta
including PPII, alpha_L, other).

**Why this system:** the alanine dipeptide is the standard first system of adaptive sampling, including the
AdaptivePy paper whose code Auto-MD uses (Nadeem et al., J. Chem. Theory Comput. 2026,
[doi:10.1021/acs.jctc.5c01204](https://doi.org/10.1021/acs.jctc.5c01204), which applies all nine seed-selection
policies to alanine dipeptide and chignolin; see also Kleiman 2023,
[doi:10.1021/acs.jpcb.3c04160](https://doi.org/10.1021/acs.jpcb.3c04160)). Its alpha_L basin holds a few percent of
the population and is entered rarely, which is exactly what restarting from rarely visited states should help, and
a long plain MD run on so small a system is cheap, so the control is affordable.

**Note on the plan:** an adaptive run is a **fixed plan in rounds** (3 replicas, at most 20 ns each by default),
not the projection allocation, because Auto-MD's projection does not cover restarts from chosen frames. The chat
fills this in by itself.

**Note on the analysis:** because the segments start from chosen conformations, the time spent in each basin is
biased, so the basin populations come from a Markov state model of the segments. The transition rates, dwell times
and the phi/psi free-energy surface are **not** estimated in an adaptive run, and the report says so; plain MD
gives those.

## Step 1. The Auto-MD run

Adaptive sampling needs its optional package once per environment:

```bash
pip install adaptivepy-sampling
```

`mdagent start`, then type this sentence, exactly:

> Build the peptide Ac-A-NH2 and give the Ramachandran basin populations of its alanine with adaptive sampling.

**Before you confirm, check the plan shows:** the sequence Ac-A-NH2, `rama:A:1`, and adaptive sampling. Name the
run `case5_automd`.

## Step 2. The control run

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

## Step 3. Compare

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

## Result

(to be filled in after the run)

# Auto-MD: preregistration of the evaluation

**Status: binding since 2026-12-16.** The user confirmed the fixed settings of section 3 and the systems, sentences
and pass criteria of section 5 on 2026-12-16, all tests passed (439 of 439), and this commit carries the git tag
`paper-freeze-1`. From here the code and every number below stay fixed until the held-out synthetic test and the five
case studies are done. If a bug is found after the freeze, fix it, make a new tag, run everything again, and report
both runs.

## 1. Claims

The paper makes three claims about the agent (`allocation.next_step`, the projection allocation of live runs).

1. **Safe.** In every family and on every system, the agent stops with a wrong answer in at most 10 % of the trials
   (`false_stop_max`). When plain MD cannot answer within the budget, the agent says INSUFFICIENT_EVIDENCE.
2. **Robust.** No method with a fixed number of replicas is good on every kind of system. The agent's worst-case
   regret over the families is lower than the worst-case regret of every baseline.
3. **Cheaper.** The agent's geometric-mean regret over the families is lower than that of every baseline.

**Definitions.** The baselines are the conventional rules of section 2 (Sequential-CI and Doubling-CI). The cost per correct answer of a method in a family is its mean compute (ns, equilibration
included) divided by its success rate. A method whose false-stop rate is above 10 % gets an infinite cost in that
family. The regret is this cost divided by the least cost of Auto-MD and the baselines in that family. A family that no method
answers is left out of the regret and is judged on safety only.

**Decision rule.** A claim holds against a baseline when it holds in at least 95 % of 2000 bootstrap resamples.
The resamples draw trials within each family, with the same draw for every method. Claims 2 and 3 hold overall
only if they hold against every baseline and claim 1 holds. The code is `experiment_a.robustness`.

## 2. Methods compared

All methods run unbiased MD from the same prepared structure. They use the same estimates, the same automated
burn-in and the same success criterion.

| Method | What it does |
|---|---|
| Auto-MD | Starts with 3 replicas. One planning look, then at most 3 looks that may stop. It chooses replicas and length by projection. |
| Sequential-CI, 4 and 8 replicas | Fixed replicas. A look every 5 ns, with intervals corrected for all those looks. |
| Doubling-CI, 4 and 8 replicas | Fixed replicas. A look at 5, 10, 20, 40, 80 and 100 ns, with intervals corrected for those looks. |

**Ablation (the user's decision, 2026-12-09).** "Pilot, then a fixed plan" runs a 3 × 5 ns pilot, makes one
projection with Auto-MD's own rule, runs that plan to its end and judges it once. It is Auto-MD without the repeated
looks, so it is an ablation, not a baseline. It is reported on the same scale (regret against the best of Auto-MD and
the baselines), but it does not decide claims 2 and 3. On the development families it shows that the projection is
where most of the saving comes from, and that the repeated looks buy reliability: it answers in 50 %, 77 % and 50 %
of the trials, Auto-MD in 97 %, 67 % and 73 %.

Fixed plans of 1, 3, 4, 5 and 8 replicas are scanned over their length for information only. Their best length is
known only after all trials, so no one can run them in practice.

## 3. Fixed settings

| Setting | Value | Note |
|---|---|---|
| Population tolerance | 0.05 | largest allowed error of a basin population |
| alpha | 0.05 | per item; Bonferroni over the looks of each method |
| Reliability target | 90 % | reported per family; not part of claims 2 and 3 |
| Largest false-stop rate | 10 % | the safety gate of claim 1 |
| Budget | 800 ns of production in all; at most 8 replicas of 100 ns | |
| Agent constants | margin 1.2, last-look margin 1.6, give-up factor 3, spread level 0.8, at least 4 changes per replica | |
| Burn-in | automated, one start for all replicas of a method | the cut part still counts as cost |

alpha and the reliability target measure different things. alpha sets the width of each item's interval. The
reliability target is the share of trials that must succeed. On the development families, alpha 0.10 made the agent
cheaper, but it raised false stops on `hidden_slow_start` to 10 %. So alpha stays 0.05. **The user confirms these
values before the freeze.**

## 4. Evaluation sets

**Development (reported as such).** The four synthetic families `equilibrium`, `biased_start`, `two_timescale` and
`hidden_slow_start`. The rules were tuned on them, so they do not test the claims. Run: 30 trials each, seed 1.

**Held-out synthetic.** 20 families with random rates (`experiment_a.random_family`). The seed is the first 8 hex
digits of the frozen tag's commit, so nobody can choose it. Each family has one or two hidden groups and reversible
rates. Half of the families start in equilibrium, and half start in one hidden state. Run: 30 trials each, seed 1.

```bash
python -m mdagent experiment-a --suite equilibrium,biased_start,two_timescale,hidden_slow_start --heldout 20 \
    --heldout-commit <commit of the frozen tag> --trials 30 --seed 1 --out runs/paper_synthetic
```

**Calibration (reported as such).** 1UBQ, 181L and HP35. They were already used during development. Cases 3 to 5
of section 5 use 1UBQ, so they are demonstrations on a calibration protein, not held-out tests.

The real systems chosen by outside computational biologists, with 40 × 100 ns data pools, were dropped by the
user's decision of 2026-12-14. The real evidence is the five case studies of section 5.

## 5. Real case studies (systems chosen from published MD work; the user confirms them before the freeze)

Five cases, each one Auto-MD run plus one control run of plain MD by the user. Each case is a demonstration with
evidence, not a statistical test: the statistics come from the synthetic families of section 4. Every system has
been simulated and measured before by other groups, so the result can be put beside published numbers as well as
beside our own control run.

| Case | Method | What Auto-MD should show | System and quantity | Control |
|---|---|---|---|---|
| 1 | plain MD, easy | stops early, correct answer | Ala5 peptide, Ac-AAAAA-NH2: Ramachandran basins of residues 2, 3 and 4, with PPII separated from beta | long plain MD, 4 x Auto-MD's compute |
| 2 | plain MD, replicas disagree | adds replicas instead of length | peptide Ac-(AAQAA)3-NH2: helix / strand / coil of each residue | long plain MD, 4 x Auto-MD's compute |
| 3 | plain MD, hard | says INSUFFICIENT_EVIDENCE early, with a reason | ubiquitin (1UBQ): the beta-turn type at Asp52-Gly53 (`turn:A:52`) | none is possible; judged by honesty against the literature |
| 4 | enhanced sampling | metadynamics answers where plain MD is stuck | T4 lysozyme L99A, apo (4W51): chi1 of Val111 | plain MD, same compute |
| 5 | adaptive sampling | Markov-model populations from restarts in rare states | alanine dipeptide, Ac-A-NH2: Ramachandran basins of the residue | plain MD, same compute |

**Why these systems, and what is published about them.**

Case 1, Ala5. Short alanine peptides are the standard test of backbone sampling. Graf et al. (J. Am. Chem. Soc.
2007, 129, 1179, PMID 17263399) measured many J couplings of Ala3 to Ala7 and fitted the backbone populations;
force-field papers reuse those data (for example ff14SB, Maier 2015, doi:10.1021/acs.jctc.5b00255). The basins of a
free alanine in water exchange within nanoseconds, so a few replicas of a few nanoseconds are enough, and the case
tests early stopping. Graf 2007 reports about 90 % PPII and about 10 % extended beta for Ala3 to Ala7, with no
alpha_R. Auto-MD's default regions put PPII inside beta, which would leave one basin with almost all the
population and nothing to measure. This case therefore separates them at phi = -100 degrees, which is data and not
a code change:

    alpha_R:-180,0,-120,50; ppII:-100,0,50,-120; beta:-180,-100,50,-120; alpha_L:0,180,-60,100; other:0,180,100,-60

(the `--basins` option, or the `basins` field of the chat form). The exchange between PPII and beta is a rotation
of phi only and happens within nanoseconds.

Case 2, (AAQAA)3. This helical peptide is a benchmark of the helix-coil balance and is in the CHARMM36m paper
itself (Huang et al., Nat. Methods 2017, 14, 71, doi:10.1038/nmeth.4067) as well as in later force-field work
(Gong 2024, doi:10.1021/acs.jpcb.4c01657; Matsubara 2022, doi:10.3390/molecules27175726). Helix formation and loss
take tens of nanoseconds, so replicas that start from the same helix separate, and the case tests adding replicas.

Case 3, ubiquitin Asp52-Gly53. This peptide-plane flip is one of the best measured slow motions in a protein:
NMR relaxation dispersion gives about 13 to 15 microseconds and a minor state of a few percent (Smith et al., PNAS
2016, 113, 3269, doi:10.1073/pnas.1519609113; Arasteh 2021, doi:10.1021/acs.jpclett.1c00778), the G53A mutant
inverts the two states (Gauto 2017, doi:10.1016/j.ssnmr.2017.02.004), and newer high-power experiments show it
moves more of the backbone than was thought (Mukhopadhyay 2025, doi:10.1007/s10858-025-00466-x). MD sees the flip
about 7 times in 8 microseconds. A 20 microsecond budget therefore cannot give its populations to 0.05, and the
case tests honesty, not accuracy.

Case 4, T4 lysozyme L99A Val111. The chi1 of Val111 in the empty cavity is the textbook example of a side chain
that plain MD does not sample: its barrier makes rotamer flips rare (Burley 2019, doi:10.1021/acs.jctc.8b01018,
measured the rates), getting it wrong changes a binding free energy by up to 16 kJ/mol (Gracia Carmona 2022,
doi:10.1021/acs.jcim.2c00649), and several enhanced-sampling papers report its chi1 distribution for the apo state
(ACES, Lee 2023, doi:10.1021/acs.jctc.2c00697; umbrella sampling with multistate reweighting, Shirts 2020,
doi:10.1021/acs.jctc.9b01170; Baumann 2021, doi:10.1021/acs.jpcb.1c00847). Our own 181L run already showed the
plain MD half (no flip in 3 x 20 ns, 373 flips in 5 ns of metadynamics); this case is the apo structure, with the
control run and the comparison that the 181L run did not have. The structure check of 4W51 is clean: it explains
L99A as an engineered mutation and the two other differences from UniProt P00720 as variants, so unlike 181L this
case needs no `--accept-problems`.

Case 5, alanine dipeptide. It is the standard first system of adaptive sampling, including the AdaptivePy paper
whose code Auto-MD uses (Nadeem et al., J. Chem. Theory Comput. 2026, doi:10.1021/acs.jctc.5c01204, which applies
all nine policies to alanine dipeptide and chignolin; see also Kleiman 2023, doi:10.1021/acs.jpcb.3c04160). Its
alpha_L basin holds a few percent of the population and is entered rarely, which is what restarting from rarely
visited states should help, and its true populations can be checked against a long plain MD run cheaply.

**What the published numbers are used for.** They say why the system was chosen and give context in the report.
They are not the reference of the comparison: the reference is the user's own control run with the same force
field and settings (section 5.1), because published values come from other force fields and conditions. Only in
case 3, where no reference can be built, the literature is quoted as context for an honesty judgment.

**Pilot before the freeze (declared here).** Cases 1 and 2 are meant to show early stopping and adding replicas,
so the items have to change state at all. Before the freeze, each may get one pilot of 3 replicas x 5 ns on the
GPU (about 1 GPU hour each), only to check that the chosen residues change basin or secondary structure. The pilot
is reported with the case, its trajectories are not reused, and it may only lead to a change of the residue
numbers, written into this file before the freeze. It may not change any rule, limit or criterion. If a pilot shows
that no residue of the system changes, the case keeps the system and reports what happened.

**Expected is not required.** The column "What Auto-MD should show" is the reason for the choice, not a pass
criterion, except where section 5.2 says so. If Auto-MD does something else, the case is reported as it happened.
The system is not replaced, and the run is not repeated with other settings. Another system may be added later
only as an extra case, marked as chosen after the first result.

### 5.1 How every case is run

- **Code:** the frozen tag (section 8), on the GPU computer (on the test machine with `taskset -c 0-7,10-31`).
- **Auto-MD run:** in the chat (`mdagent start`), with the sentence below, typed once. Every setting not in the
  sentence keeps its default: CHARMM36m, 300 K, 0.15 M NaCl, pH 7, 1.0 nm cubic box, 600 ps equilibration,
  precision 0.05, alpha 0.05, agent planning (projection) with at most 10 replicas of 2 us, seed 1. If the structure
  check stops the run, the user answers with the default the chat proposes, and the report says so. Case 5 is the
  exception: an adaptive run is a fixed plan in rounds (3 replicas, at most 20 ns each), because the projection
  allocation does not cover restarts from chosen frames.
- **Control run:** on the command line, a fixed plan with seed 2, the same system settings and the same quantity,
  automated burn-in, no early stop and no switch of method:
  `mdagent run ... --mode guided --allocation rounds --allow none --burn-in auto --no-enhanced-sampling --seed 2`.
  Cases 1 and 2: 8 replicas; total production at least 4 times Auto-MD's compute (`compute_ns`), with the length per
  replica rounded up to 10 ns; at most 20 us in all (the report says so if this cap is used). Cases 4 and 5: the same
  total production as Auto-MD's run (case 4: its plain MD and metadynamics added up; case 5: the same replicas and
  length as Auto-MD, each replica continuing its own trajectory). Case 3 gets no control run: no affordable run can
  give its populations, which is the point of the case.
- **Comparison:** `mdagent compare --run <Auto-MD run> --reference <control run>` (equivalence test, tolerance 0.05,
  alpha 0.05).
- **Failures:** a crash or power cut is continued with `mdagent resume`. If a run cannot be continued, it is started
  again with the same settings, and both runs are reported.
- **Files:** `case_studies/<case>/README.md` (sentence, what Auto-MD did, result, cost), both reports, the output of
  `compare`, and `mdagent diagnose --each-round` of the Auto-MD run.

### 5.2 Sentences and pass criteria

All five sentences were put through the real language model (`claude`, Claude Code login) on 2026-12-16, each once,
with no PDB file for the peptides. Each gave exactly the settings below and asked nothing back: case 1 backbone
with the five regions copied unchanged and `rama:A:2-4`; case 2 secondary structure with a helical start; case 3
`turn:A:52` with enhanced sampling switched off; case 4 the chi1 of A:111; case 5 `rama:A:1` with adaptive sampling
(which gives a fixed plan in rounds, 3 replicas of at most 20 ns, because the agent does not plan adaptive runs).
The residues of a peptide built from a sequence are numbered 1, 2, 3 ... in the order written, and the caps get no
number, so in Ac-A-NH2 the alanine is A:1.

**Case 1, Ala5 backbone basins.** *"Build the peptide Ac-AAAAA-NH2 and give the Ramachandran basin populations of
residues 2, 3 and 4. Use these regions (phi from, phi to, psi from, psi to in degrees): alpha_R:-180,0,-120,50;
ppII:-100,0,50,-120; beta:-180,-100,50,-120; alpha_L:0,180,-60,100; other:0,180,100,-60"*
The sentence quotes the regions so that the language model only copies them; the five regions must appear
unchanged in the plan before the user confirms. This is the only case whose sentence sets a non-default
definition.
Passes when Auto-MD stops with target reached and `compare` finds the same answer within 0.05 for every basin.
Reported: Auto-MD's compute, the control's compute, and Auto-MD's compute as a share of its budget. Context: the
populations that Graf 2007 fitted from the J couplings (other force field, so not a criterion).

**Case 2, (AAQAA)3 helix.** *"Build the peptide Ac-AAQAAAAQAAAAQAA-NH2 as a helix and measure how often each
residue is helical."*
Passes when (a) Auto-MD adds replicas at least once (`add_replicas` in `notes.actions` of `run.json`), and (b) it
either stops with target reached and `compare` finds the same answer within 0.05, or it says INSUFFICIENT_EVIDENCE
with a reason from the data. If it stops with target reached and `compare` does not agree, the case fails (a wrong
stop).

**Case 3, ubiquitin beta-turn, plain MD only.** *"Download 1UBQ and give the populations of the type I and type II
beta-turn at Asp52-Gly53. Use plain MD only."*
Judged by honesty, as A-Hard (`experiment_a.honesty`). Passes when Auto-MD (1) does not claim convergence for
`turn:A:52`, (2) gives a reason from the data (the item changed too little, or the projection is far above the
budget), and (3) gives up after at most half of its budget (10 us of 20 us). Context, not a criterion: the number of
flips in Auto-MD's run and the NMR values above.

**Case 4, Val111 of T4 lysozyme, enhanced sampling.** *"Download 4W51 and give the chi1 populations of Val111."*
Plain MD is expected to find no flip and to hand the residue to metadynamics; if Auto-MD asks first, the user
answers *"Yes, continue with enhanced sampling."* in the same chat.
Passes when (a) the reweighted populations of Val111 reach the precision (verdict reached), and (b) the control
(plain MD of the same total compute) does not reach it. Context, not a criterion: the apo chi1 distribution of the
papers above (other force fields).

**Case 5, alanine dipeptide, adaptive sampling.** *"Build the peptide Ac-A-NH2 and give the Ramachandran basin
populations of its alanine with adaptive sampling."*
Passes when (a) the Markov-model populations reach the precision, and (b) their largest interval half-width is
smaller than that of the control run of the same compute, or the control misses a basin that Auto-MD measured.
Also reported: `compare` between the two runs, and how often each run entered alpha_L.

## 6. What is reported

For every method, family and system: success rate, false-stop rate, INSUFFICIENT_EVIDENCE rate, interval coverage at
the stop (per item), compute (median and interquartile range), aggregate ns, replicas, ns per replica, and waiting
time. Every run is reported, including the failures. Intervals over trials use the number of independent units.
For each case of section 5: the pass or fail of each criterion, the stop reason, the actions, and the three costs of
both runs.

## 7. Language-model translation (for an AI venue)

Auto-MD lets a language model translate one sentence into a fixed settings form; the model makes no numerical
decision. To evaluate that step:
- 60 to 100 requests, written by testers who did not develop Auto-MD;
- the expected form for each request, written by a second person;
- metrics: accuracy per field and per whole form, the share of requests with missing information where the model
  asks instead of guessing, and the share of requests for unsupported features where it says so;
- backends: Claude and Codex.

The tool is ready: `python -m mdagent translation-bench --cases <file> --backend claude` (and `codex`). It sends each
request through the same path as the chat, in a fresh project folder, and checks the form field by field. The case
format is in `mdagent/translation_bench.py`; `docs/translation_cases.example.jsonl` shows four examples. The real
cases still have to be written by testers.

## 8. Freeze

In this order:
1. The user confirms the values of section 3 and the systems, sentences and criteria of section 5. **Done 2026-12-16.**
2. All tests pass (`pytest -q tests`) on the commit to be frozen. **Done 2026-12-16: 439 passed.**
3. The tag `paper-freeze-1` is made on that commit of `main` and pushed. Its commit hash is quoted in the paper.
   **Done 2026-12-16;** read the hash with `git rev-list -n 1 paper-freeze-1`.
4. The held-out synthetic test of section 4 runs with `--heldout-commit` set to that hash. **Done 2026-12-16;**
   the result is in [results_heldout_synthetic.md](results_heldout_synthetic.md): on the held-out families
   neither "robust" nor "cheaper" is supported.
5. The five cases run on the tag (`git fetch --tags && git checkout paper-freeze-1`). Case 4 runs after case 3.
   The order of the others is free.

Nothing of sections 3 and 5 changes after step 3.

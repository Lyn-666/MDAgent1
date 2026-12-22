# Auto-MD: preregistration of the evaluation

**Status: binding since 2026-12-16.** The user confirmed the fixed settings of section 3 and the systems, sentences
and pass criteria of section 5 on 2026-12-16, all tests passed (439 of 439), and this commit carries the git tag
`paper-freeze-1`. From here the code and every number below stay fixed until the held-out synthetic test and the five
case studies are done. If a bug is found after the freeze, fix it, make a new tag, run everything again, and report
both runs.

**Since 2026-12-17 the binding tag is `paper-freeze-2`** (commit `e690965b9f2e9ca145a7aefe5463945b7237ceb9`, 441 of
441 tests passed). The first real case study found a fault in the rules; section 9 says what changed and why.
Sections 3 and 5 did not change.

**Since 2026-12-22 the binding tag is `paper-freeze-3`** (read its hash with `git rev-list -n 1 paper-freeze-3`;
477 of 477 tests passed; the same commit is the test release `v0.1.0b5`). It adds features for new users and fixes
two faults that the first end-to-end run of the merged code found. The files that decide and estimate are
byte-identical to `paper-freeze-2`. Section 9.3 says what changed. Sections 3 and 5 did not change.

**Three faults were found in `paper-freeze-3` on the same day (section 9.4). One of them stops case 4: enhanced
sampling did not start when the user asked for it. Trying every other function the same way found two more, both
in the goal "stop when a given change is seen", which no case uses (section 9.5). No case ran on `paper-freeze-3`.

**Since 2026-12-22, with the user's approval, the binding tag is `paper-freeze-4`** (read its hash with
`git rev-list -n 1 paper-freeze-4`; the same commit is the test release `v0.1.0b6`; 472 tests passed and 6 were
skipped in an environment made by the install script, and 484 of 484 passed with OpenMM 8.6.1). It holds the fixes
of sections 9.4 and 9.5. The files that decide and estimate are byte-identical to `paper-freeze-2`, except the
give-up rule of the goal "stop when a given change is seen". Section 9.6 says what was checked. Sections 3 and 5 did
not change. The five cases run on this tag.**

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
   neither "robust" nor "cheaper" is supported. **Repeated on `paper-freeze-2`, 2026-12-17** (new families from
   the new hash): [results_heldout_synthetic_freeze2.md](results_heldout_synthetic_freeze2.md). Again neither is
   supported; no arm that looks more than once stopped wrongly in any of the 24 families. **Not drawn again for
   `paper-freeze-3` or `paper-freeze-4`:** the files it exercises are byte-identical to `paper-freeze-2` (sections
   9.3 and 9.6).
5. The five cases run on the tag (`git fetch --tags && git checkout paper-freeze-4`; it was `paper-freeze-1` until
   section 9 changed the rules on 2026-12-17, `paper-freeze-2` until section 9.3 on 2026-12-22, and
   `paper-freeze-3` until sections 9.4 and 9.5 on the same day). Case 4 runs after case 3.
   The order of the others is free.

Nothing of sections 3 and 5 changes after step 3.

## 9. Deviations from this plan

Every departure from the plan above is written here, with its date, its reason and what was done, so that the
record is complete. Nothing is removed from the earlier sections.

### 9.1 One rule changed after the first freeze (2026-12-17)

**What happened.** Case 1 (Ala5) started on the test machine with the preregistered sentence. The language model
filled in exactly the preregistered settings, the plan was confirmed, and round 1 ran its 1 ns per replica. The
agent then committed **3 replicas x 1999 ns in a single round**, about 6 us of plain MD: the whole per-replica
limit, around four days on one GPU, for a question that a few tens of nanoseconds answer. Nothing looks at the
data inside a round, so the run could not have stopped earlier. That attempt is reported with case 1 as the
observation that led to this change; it is not the case's run.

**Why.** After the 1 ns look the three replicas had not mixed, so the spread between them was far larger than the
target half-width (0.05 / 7.65 = 0.0065: the confidence criterion with Bonferroni over three looks, and Student's
t with two degrees of freedom because there are three replicas). No allocation within 10 replicas x 2 us was
projected to reach 0.05, not even optimistically, so `allocation._next_step` took its "too little data to give up
on" branch, which asks for **a quarter of the budget per replica**. That branch was tuned on the synthetic
families of section 4, where a look is 5 ns, a replica may run 100 ns and the budget is 800 ns: a quarter of the
budget is then two thirds of one replica's limit, and the run still looks again afterwards. The live defaults are
a hundred times longer (1 ns look, 2 us per replica, 20 us budget), and there the same line commits a replica's
whole length at once. The benchmark could not have caught it: it counts aggregate nanoseconds per correct answer,
and 1667 ns costs the same there whether it is taken in one round or in twenty. Wall-clock time and the number of
decision points are not among its measures.

**What was tried first, and rejected.** The obvious fix is to cap every round at one chunk (`--extend-ns`, a
twentieth of the per-replica limit). Measured on the four development families, 30 trials, seed 1, it costs far
too much, because only three looks may stop a run and small steps spend them before the data can decide:

| Family | before (success / false stops / median compute) | with every round capped at one chunk |
|---|---|---|
| equilibrium | 97 % / 0 % / 186 ns | 93 % / 0 % / 180 ns |
| biased_start | 67 % / 0 % / 302 ns | 27 % / 0 % / 225 ns |
| two_timescale | 73 % / 0 % / 476 ns | 40 % / 0 % / 279 ns |
| hidden_slow_start | 0 % / 3 % / 400 ns | 0 % / 3 % / 137 ns |

**The change that was made (`RULE_VERSION` 11).** Only the first decision is capped: a decision that rests on
**less than one chunk of data per replica** may commit at most one chunk per replica. With the live defaults that
is the look at 1 ns, whose plan would otherwise reach two thousand times past its own data; the case 1 round
becomes 101 ns instead of 2000 ns. A decision made from a chunk or more of data is still executed in one round,
because three stopping looks really do call for large steps. On the development families the first look is one
chunk long by construction (5 ns of 100 ns), so the rule never fires there. The suite was run again with the same
seed to check it: the four families gave 97 % / 0 % / 186 ns, 67 % / 0 % / 302 ns, 73 % / 0 % / 476 ns and
0 % / 3 % / 400 ns, and the agent's worst regret 1.113 and geometric mean 1.06, each identical to the numbers
before the change. The chat message of that branch no longer calls itself
a projection; its step kind is `too_little_data`. Regression tests: `tests/test_allocation.py`.

**Known limitation, not fixed here.** Once a chunk of data is behind it, the same branch may again ask for a
quarter of the budget in one round. The deeper cause is that a decision point and a chance to stop are the same
thing in this design, so looks are scarce and steps must be large. Separating the two (re-plan freely, stop only
at a look that spends alpha) is the real fix and is left for after the paper.

**What this costs.** The change touches the rules that `paper-freeze-1` froze, so that freeze no longer describes
the code the cases run on. Therefore: the development suite was measured again with the same seed (unchanged); the
tag `paper-freeze-2` is made; the held-out synthetic test runs again against the new commit, whose hash seeds a
new set of held-out families, and the result for `paper-freeze-1` stays in `results_heldout_synthetic.md` as it
is; and case 1 starts again on the new tag.

**What did not change.** Sections 3 and 5: the fixed values, the five systems, the five sentences and the pass
criteria are untouched.

### 9.2 The agent looks at a fixed interval, as often as it needs (2026-12-17)

**The user's decision.** Do not fix how many times the agent may look. Fix how often it looks, and put no limit on
the number of looks: every 5 ns per replica (`--look-every`, 1 ns is also sensible) the run stops, judges whether
the goal is reached, and then goes on, adds replicas or stops. This makes the fault of 9.1 impossible by
construction rather than merely bounded: a round is one look interval, so no run can ever commit more than 5 ns
per replica of simulation that nothing looks at.

**What it forces.** An interval that may be read at any moment has to hold at any number of readings. The run
therefore reports a confidence sequence (Robbins normal mixture, `uncertainty.Precision` criterion `sequence`,
factor 3.656) instead of alpha split over a known number of looks (2.394 over three looks). The Student-t
inflation of the Bonferroni interval disappears, because the sequence does not assume the standard error is well
known; with three replicas that inflation was the factor 7.649 that caused 9.1. It is also the only usable choice
here: Bonferroni over the largest number of looks the budget allows (20 in the benchmark) is 3.023 on its own, but
3.023 with Student's t for three replicas is 19.96.

**The same ruler for every arm.** Sequential-CI and Doubling-CI were given the confidence sequence as well
(`experiment_a.arm_z`, `Design.criterion`), so that Auto-MD is not the only method held to an anytime-valid
standard. An arm with a single look (the pilot ablation, the fixed plans) keeps the plain 95 % factor, because one
look needs no correction for multiplicity.

**Measured on the four development families (30 trials, seed 1), everything on the same ruler.** Success / false
stops / median compute, and the regret across families:

| Method | equilibrium | biased_start | two_timescale | hidden_slow_start | Worst regret | Geometric mean |
|---|---|---|---|---|---|---|
| Sequential-CI, 8 replicas | 100 % / 0 % / 285 | 53 % / 0 % / 705 | 13 % / 0 % / 805 | 0 % / 0 % / 805 | 1.167 | 1.053 |
| Doubling-CI, 8 replicas | 100 % / 0 % / 325 | 53 % / 0 % / 805 | 13 % / 0 % / 805 | 0 % / 0 % / 805 | 1.304 | 1.164 |
| Auto-MD | 100 % / 0 % / 303 | 27 % / 0 % / 240 | 3 % / 0 % / 577 | 0 % / 0 % / 215 | 2.614 | 1.438 |
| Pilot, then a fixed plan (ablation, one look) | 47 % / 0 % / 68 | 67 % / 0 % / 503 | 87 % / 0 % / 503 | 3 % / 10 % / 503 | 1.778 | 0.485 |

The agent starts with 5 replicas here, which is also the new default of a live run (the user's decision,
2026-12-17; it was 3). With 3 the same measurement gave Auto-MD 2.688 and 1.502, so the starting number moves the
numbers a little and changes nothing about the verdict.

**What this means, and what the paper claims from here on (the user's decision, 2026-12-17).** Under a common
anytime-valid ruler the preregistered claims do not hold: Auto-MD is neither robust nor cheaper than
Sequential-CI with 8 replicas on these families (Auto-MD is lower in 5 to 13 % of the paired bootstrap resamples,
against the 95 % the claim needs). It never stopped wrongly in any family; it answers less often because it gives
up honestly when its projection does not reach the precision within the budget. The ablation that looks only once
is the cheapest arm of all by a wide margin (and the only arm that stopped wrongly too often: 10 % on
hidden_slow_start, above the 10 % line, which is what looking once buys you). Together these say one thing plainly: **with a fixed precision
target, almost all of what Auto-MD costs above a fixed plan is the price of being allowed to stop at any moment.**
That price is now measured, which is the result the paper reports. The give-up rule was *not* re-tuned to recover
the lost answers: its thresholds were set before the freeze, and changing them against these same families would
be fitting the benchmark.

The contribution the paper stands on is therefore stated as: Auto-MD turns one sentence into a plan, runs it,
judges it while it runs with intervals that stay valid however often they are read, and switches method (adaptive
sampling, metadynamics) when plain MD cannot answer. A fixed plan cannot do any of that, and the case studies of
section 5 (4 and 5 above all) are where that is shown. The cost of the stopping freedom is reported honestly
beside it.

**What did not change.** Sections 3 and 5: the fixed values, the five systems, the five sentences and the pass
criteria. Section 4's claims stay as they were written, and are reported as not supported.

### 9.3 Features for new users merged, two faults fixed, third freeze (2026-12-22)

**The user's decision.** Auto-MD is for people who have not learned MD: they describe what they want and it runs.
The computer that runs the cases is in effect such a new user, so it must run a fixed version that could be
released as it is. Two branches with work from tester feedback (2026-12-09 and 2026-12-11) had never been merged
into `main`. They were merged first, and the result is frozen as `paper-freeze-3`; the same commit is the test
release `v0.1.0b5`.

**What was merged.** (1) The install script runs at low priority, unpacks one package at a time and warns when
memory is short or conda has only its old solver. (2) `mdagent start` offers to install the language-model program
and to log in when the computer has neither. (3) Precision levels: one word (`--precision-level rough`, `standard`
or `careful`) scales the precision targets together. The default is `standard`, which is every value of section 3
and of the case sentences unchanged; a level applies only when the user asks for one in words. (4)
`--numeric-precision`: by default nothing is set. (5) Notes on the plan card and in the report (which force field
runs, why the run is all-atom). They inform; they change no setting. Not merged: an older layout of the case-study
folders, which the layout of 2026-12-14 had replaced.

**What the merge did not touch.** The files that decide and estimate (`allocation.py`, `uncertainty.py`,
`experiment_a.py`, `policy.py`, `agent.py`, `basins.py`, `backbone.py`, `diagnose.py`, `observables.py`,
`stability.py`, `msm.py`, `adaptive.py`, `enhanced.py`, `reweight.py`, `budget.py`, `cost.py`, `core/`) and the
files that build the system (`build.py`, `peptide.py`, `protonation.py`) are byte-identical to `paper-freeze-2`:
`git diff paper-freeze-2 paper-freeze-3 -- <these files>` prints nothing. The development suite of section 9.2 was
run again with the same seed on the frozen commit; its report is identical line by line to
[results_dev_families.md](results_dev_families.md) (Auto-MD 100 % / 0 % / 303, 27 % / 0 % / 240, 3 % / 0 % / 577,
0 % / 0 % / 215; worst regret 2.614, geometric mean 1.438).

**Two faults, found by the first end-to-end run of the merged code. Both were already in `paper-freeze-2`.**

1. *A run started from the command line could stop with a text-encoding error.* The decision log holds the sign
   "×". Python takes the encoding of a text file from the system locale unless its UTF-8 mode is on, and a GPU
   library reset the locale to "C" (ASCII only) in the middle of a run; the next line written to `decisions.log`
   then stopped the run (seen on the OpenCL platform, a peptide, 2 x 0.1 ns). Runs started from the chat were
   never affected, because the chat starts them in UTF-8 mode. The control runs of the cases are started from the
   command line, so the fault had to go before any case ran. Fix: the command line starts once more in UTF-8 mode
   when it is not on (`cli.main`). Tests: `tests/test_oscompat.py`.
2. *A fixed plan started with 5 replicas, where section 5.1 fixes 3 for case 5.* Section 9.2 raised the starting
   number from 3 to 5 for a run that the agent plans. The code of `paper-freeze-2` raised it for every run, also for
   the fixed plan in rounds that an adaptive run uses, so case 5 would have started 5 replicas and its plan could
   not have matched its page. Fix: when `--replicas` is not given, a run that the agent plans starts with 5
   (`cli.PLANNED_REPLICAS`) and a fixed plan with 3 (`cli.FIXED_REPLICAS`). Section 5.1 is unchanged; the code
   follows it again.

**The five sentences after the merge.** The merge added two paragraphs to the chat prompt (precision in words;
force field and resolution advice). All five sentences were put through the chat again on 2026-12-22, each once, in
a fresh project folder, with the Codex backend (the Claude Code login on the development computer had expired, so
the check with `claude` of 2026-12-16 could not be repeated there). Each gave the settings of section 5.2: case 1
backbone with the five regions unchanged and `rama:A:2-4`; case 2 secondary structure with a helical start; case 3
`turn:A:52` with enhanced sampling switched off; case 4 the chi1 of A:111; case 5 `rama:A:1` with adaptive sampling
in guided mode. No sentence set a force field, a precision level or a numeric precision. As before, the user
compares the plan card with the case page before confirming.

**Seen in that check, and unchanged since `paper-freeze-2`:** for case 3 the structure check of 1UBQ stops before
the plan, because the file names the UniProt entry P62988, which is no longer active (it was split into P0CG47,
P0CG48, P62979 and P62987). The check asks the user either to choose one of the four entries or to say that it
should go on. Section 5.1 covers this ("the user answers ..., and the report says so"): what the user answered is
written into the result of case 3.

**The held-out synthetic test was not drawn again.** Its code and the rules it tests are byte-identical to
`paper-freeze-2`, so its result stands as recorded in
[results_heldout_synthetic_freeze2.md](results_heldout_synthetic_freeze2.md). A new commit hash would only draw
another 20 random families for the same rules. It can still be run for the new hash (about 35 minutes on a desktop
CPU); if it is, all three results are reported.

**What did not change.** Sections 3 and 5: the fixed values, the five systems, the five sentences and the pass
criteria.

### 9.4 Faults found by installing as a new user, after the third freeze (2026-12-22)

**The user's decision.** "A new user" is any computer: the user creates a new environment with the install script,
and after that every sampling method must work with nothing installed by hand. The development computer was set
up this way on the same day (a new environment; NVIDIA driver 550, so the script chose CUDA 11.8 with OpenMM
8.2.0, the first install of that combination on real hardware), and each method was started the way a user starts
it: one sentence in the chat, then "yes" on the plan card.

**Three faults were found. All three are in `paper-freeze-3`.**

1. *Enhanced sampling did not start when the user asked for it.* A run that Auto-MD plans itself may not switch
   method without the user's yes. When plain MD cannot answer, the run says so and tells the user to say "continue
   with enhanced sampling". The user's answer reached the run (`resume --enhanced-sampling`), but the run then
   restored what it had decided for every item at its last look, and that had been decided without the answer: "set
   aside". Enhanced sampling never started, and the run ended after a few seconds with "Enhanced sampling did not
   run". **This is the path of case 4** (Val111 is expected not to flip, and the user answers "Yes, continue with
   enhanced sampling"), so case 4 could not have been completed on `paper-freeze-3`. Fix: the answer makes the run
   decide its last look again (`cli._answer_enhanced_sampling`). The rule itself (`policy.allocation_next`) already
   handed the items to enhanced sampling once it was asked again; no file that decides or estimates changed. Test:
   `test_asking_for_enhanced_sampling_afterwards_really_starts_it`.
2. *A new install could not run adaptive sampling.* The package AdaptivePy was optional and had to be installed by
   hand (the page of case 5 said so). It is now a requirement: every install holds it. Plain MD and enhanced
   sampling need nothing beyond OpenMM, mdtraj and numpy, which every install always had.
3. *The tests failed the first time they ran on a computer* (23 of 471 in the new environment; 24 when repeated
   with an empty kernel cache; none on a second run). The cause is the cause of fault 1 of section 9.3, now found:
   the CUDA compiler of the NVIDIA driver leaves the calling thread in the "C" locale whenever it compiles a kernel
   that is not yet in its cache, and outside UTF-8 mode Python then reads and writes text files as ASCII. The
   program was already protected (section 9.3). The tests call the program inside their own process, so they now
   start in UTF-8 mode, too (`tests/conftest.py`).

**What was run to check, on the new environment (OpenMM 8.2.0, CUDA).** The install script twice from nothing.
The complete tests on an empty kernel cache: 24 failures without the fix of fault 3, none with it. Four chat
conversations, each with its limits lowered to a few minutes: backbone basins by plain MD (`Ac-AAAAA-NH2`, 2 x 0.3
ns) and then "continue with enhanced sampling" (metadynamics on phi and psi of three residues, 2 x 1 ns,
reweighted populations written); backbone basins by adaptive sampling (`Ac-A-NH2`, 3 x 2 ns; AdaptivePy chose the
starting frames of round 2); chi1 populations by plain MD and then "Yes, continue with enhanced sampling"
(`Ac-AAVAA-NH2`, metadynamics on chi1 of Val3, 2 x 1 ns). Every run ended with its reports written.

**Declared, because two of these peptides are case systems.** The plain MD and metadynamics test used the peptide
of case 1 and the adaptive test the peptide of case 5, with the program's default basins and for 0.3 to 2 ns per
replica. These runs tested whether the software runs. No rule, setting, sentence or criterion was changed after
looking at them, and their numbers are not results (every one ended as "not enough data", as it had to).

**What did not change.** Sections 3 and 5. The files that decide and estimate are still byte-identical to
`paper-freeze-2`.

### 9.5 Every other function tried as a new user (2026-12-22)

**Why.** Section 9.4 tried three sampling methods and found three faults. Before a new freeze tag the user asked for
the rest to be tried the same way: in the new environment, one sentence in the chat (Codex backend), "yes" on the
card, limits of a few minutes. No case system was used: the peptides `Ac-AAKAA-NH2`, `Ac-AAVAA-NH2`,
`Ac-AASAA-NH2` and `Ac-AAKAAAAKAA-NH2`, and the proteins 1YRF and 181L.

**What ran, each to its reports.** Secondary structure per residue (helix start). Structure stability with
clustering on a downloaded protein whose structure check passes (1YRF). A distance between two atoms. Side-chain
populations on a protein, and then "Yes, continue with enhanced sampling" (metadynamics on chi1, the path of case
4, now on a protein). A structure check that stops and asks (181L differs from its UniProt entry at two
positions): the chat showed the problem and no card, and after "I know these differences, go on as it is" it
showed a card with `--accept-problems`. A run the agent plans with the five regions of case 1 quoted in the
sentence and a look every 0.25 ns (4 looks), followed by the control run of the case pages typed on the command
line (8 replicas, `--seed 2`, `--allow none`), `mdagent compare`, `mdagent diagnose --each-round` and
`mdagent report`. A planned run that reached the user's length limit and then added a replica (5 to 6 replicas).
A temperature other than the default, the precision level "rough" and clustering from one sentence. Stop and
continue from the chat. The web page through `mdagent start` (page, history, run card, file and zip downloads; a
path outside the run is refused) and the terminal chat with its local commands.

**Two faults were found, both in the goal "stop when a given change is seen" (`--observe`). No case uses this
goal, and both faults are in every freeze so far.**

1. *Started from the chat, such a run planned itself.* The documented default for this goal is the fixed plan in
   rounds. The defaults were set before `--observe` was read, so the chat's command (`--observe` alone) got the
   agent's own planning: limits of 10 replicas and 2 us, and the change judged like a population with a precision.
   Fix: `cli.resolve_defaults` reads `--observe`. The existing test had set the internal value directly; the new one
   parses the command the chat writes.
2. *With the fixed plan, the run gave up at half of the length the user had allowed.* The rule that gives up on an
   item that never changes (`agent.no_change_hopeless`, used by the fixed plan in rounds) counted the changes a
   population needs for its precision: 4 in every replica, and more for the tolerance. A change to watch for needs
   one sighting. A run allowed 2 ns per replica stopped after 1 ns with "stalled". Fix: for this goal the rule asks
   whether the rest of the budget could still show one sighting at the fastest rate the data allow. **This is a
   change in a file that decides, limited to the goal `event_seen`.** For every other goal the function returns
   what it returned before (`test_a_change_to_watch_for_is_not_given_up_by_the_rule_for_populations` checks both).
   The fixed plan is run by case 5 and by the control runs of the cases; the goal of each is a population.

**Three smaller corrections, none of which changes a decision.** (a) The advice at the end of a run offered "run
it again with adaptive sampling" for every quantity, also where the run command refuses adaptive sampling
(structure stability, distances) and to a run that already was adaptive (noted in 9.4). It is now offered only for
side-chain and backbone populations of a run that was not adaptive (`agent._advice`, text only). (b) The Chinese
message "the change was seen" carried one English sentence; it is now Chinese. (c) A run that the computer breaks
off told the user nothing (next paragraph).

**A crash, and what the chat now says.** One of the chat runs ended with a segmentation fault inside an OpenMM
step. The development computer has an Intel Core i9-13900K; its system log holds 55 segmentation faults since
2026-11-04, and 26 of the 41 that name a CPU are on logical CPUs 8 to 11 (physical cores 16 and 20), the pattern
of the unstable cores that `scripts/find_bad_cores.py` exists for. That script, run on the same day for 60 s on
each CPU, found no fault, so the cause is likely but not proven. The run card said "stopped" and the
conversation said nothing. "Continue <run>" in the chat went on from the finished parts and the run ended
normally. The chat now adds a message when a run of the conversation crashed in C code or vanished without a word
(`chat.Runs.broke_off`): what happened, that nothing finished is lost, and the sentence that goes on. A stop the
user asked for is not reported. **For the cases this means:** a run of several days on this computer can break off
through no fault of Auto-MD; it is continued with "continue <run>", and the break is written into the case result.
Keeping the runs off CPUs 8 to 11 (`taskset -c 0-7,12-31`) is a precaution.

**What did not change.** Sections 3 and 5. `allocation.py`, `uncertainty.py`, `policy.py`, `experiment_a.py`,
`basins.py`, `backbone.py`, `diagnose.py`, `observables.py`, `stability.py`, `msm.py`, `adaptive.py`, `enhanced.py`,
`reweight.py`, `budget.py`, `cost.py` and `core/` are still byte-identical to `paper-freeze-2`. `agent.py` differs
from it in exactly the three places named above: the give-up rule for the goal `event_seen`, the text of the
advice, and the text of the "seen" message.

### 9.6 Fourth freeze (2026-12-22)

**Why.** Sections 9.4 and 9.5 found five faults in `paper-freeze-3`, and one of them stops case 4. All are fixed.
The user approved a new tag on 2026-12-22: `paper-freeze-4`, the same commit as the test release `v0.1.0b6`. Every
case runs on it, in an environment that the install script made (section 9.4).

**What differs from `paper-freeze-3`** (`git diff --stat paper-freeze-3 paper-freeze-4`). In the program: `cli.py`
(the answer "continue with enhanced sampling" is run; `--observe` alone gives the fixed plan; a run writes a last
line to its log when it ends by itself), `agent.py` (the three places of section 9.5), `chat.py` and `messages.py`
(the message about a run that broke off). In the install: AdaptivePy and its requirements (`pyproject.toml`,
`environment.yml`). In the tests: they start in UTF-8 mode (`tests/conftest.py`), and each fault has a test. The
rest is documents.

**Checked on the commit of the tag.**

1. *Tests.* 472 pass and 6 are skipped in the environment that the install script made on the development computer
   (OpenMM 8.2.0, CUDA 11.8; the skipped tests need OpenMM 8.3 or the `anthropic` package, which that install does
   not hold). 484 of 484 pass in the older environment with OpenMM 8.6.1.
2. *Rule files.* The files listed at the end of section 9.5 are byte-identical to `paper-freeze-2`
   (`git diff paper-freeze-2 paper-freeze-4 -- <these files>` prints nothing). `agent.py` differs from it in the
   three places of section 9.5, of which one decides, and only for the goal `event_seen`.
3. *Development suite.* The suite of section 9.2 was run again with the same seed, this time in the new
   environment (about 12 minutes). Its raw data file, which holds every trial of every method, is byte-identical
   to that of the run of section 9.3, and its report differs from that report only in the line that says when it
   was written. So the numbers of [results_dev_families.md](results_dev_families.md) hold for this tag.
4. *The five sentences.* The two prompt texts and the two forms that go to the language model are byte-identical to
   `paper-freeze-3` (compared by hash), so the sentences were not sent to a model again: the same input gives the
   check of section 9.3. What could have changed is how the program reads the command on the plan card. The five
   commands of that check were therefore resolved with the code of both tags (parser and defaults), and all 75
   settings of each command are equal. Case 3 had no card in that check, because the structure check of 1UBQ asks
   first; its command was written from the saved form.

**The held-out synthetic test was not drawn again**, for the reason given in section 9.3: its code and the rules it
tests are byte-identical to `paper-freeze-2`, and a new commit hash would only draw other random families.

**No case has run on an earlier tag**, apart from the abandoned first attempt at case 1 that section 9.1 reports.
So there is no earlier case result to report next to the new ones.

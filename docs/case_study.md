# Case study: five test cases, with a tracking log

This file tracks five test cases for Auto-MD on real MD. Fill in the tables as you run each case. Nothing here has been run yet.

Each case gives one sentence to type in the chat (`mdagent start`). Then check two kinds of results:

- **Behaviour checks.** The program can guarantee these. A failed check is a bug.
- **Outcome checks.** These depend on the system. The case lists the acceptable outcomes. Any listed outcome is a pass. Write down which one you got.

## Machine and version

| Item | Value |
|---|---|
| Computer name | |
| GPU and driver | |
| Auto-MD version and commit (`git log -1 --oneline`) | |
| Start date | |

## Status

Run the cases in this order: 5, 4, 2, 3, 1. The cheap ones come first.

| Case | Order | Largest cost | Status | Run name | GPU hours | Aggregate ns | Stop reason | Pass / fail |
|---|---|---|---|---|---|---|---|---|
| 5 Refusal | 1 | none | not run | | | | | |
| 4 Hard case | 2 | 10 ns | not run | | | | | |
| 2 Peptide | 3 | 600 ns | not run | | | | | |
| 3 Stability | 4 | about 600 ns | not run | | | | | |
| 1 Side chains | 5 | 1000 ns | not run | | | | | |

Total: about 2 to 7 GPU days at 300 to 1000 ns per day.

## How to record a run

After a run ends, open `runs/<name>/report.en.md` and copy these into the case log:

- the stop reason, and the reason text the report gives;
- the number of replicas and the length of each at the end;
- compute ns, aggregate ns and wall-clock (the report's cost section);
- the item that held the run back, if the report names one;
- whether the plan card matched the sentence you typed.

Use `"development test"` only to check that the workflow runs. It replaces your limits with 2 replicas and 0.3 ns at most, so it cannot test early stopping, 300 ns stability or the 5 ns case.

---

## Case 1: side-chain populations near a ligand

**Tests:** plain MD, automatic PDB download, ligand-defined region, uncertainty, stopping.

**Sentence:** `Download 3HTB and characterize the side-chain rotamer populations (χ1) of residues within 5 Å of ligand JZ4. Use at most 5 replicas of 200 ns each.`

**Behaviour checks**

1. The plan shows the ligand JZ4 and the 5 Å cut-off. The run or the report names the residues it chose. Write down where the list appears.
2. The first round uses a few short replicas. It does not start 5 × 200 ns at once.
3. The run never goes past 5 replicas or 200 ns per replica.
4. The run writes `report.en.md` and `report.zh.md`.
5. If the structure check stops the run, the message is clear. You answer in one sentence and the run goes on.

**Outcome checks (any one is a pass)**

- The run stops before the limits. The report names the stop reason and gives the errors.
- The run uses the whole budget. The report names the residues that held it back and gives the errors it has.

**Open point.** The report may not say that the ligand is removed from the simulation. Write down whether it does.

**Log**

| Date | Run name | Replicas × ns at end | Stop reason | Residues that held it back | Notes |
|---|---|---|---|---|---|
| | | | | | |

---

## Case 2: peptide from a sequence

**Tests:** sequence input, end caps, DSSP, plan confirmation, limits.

**Sentence:** `Simulate the peptide Ac-AAKAAAAKAA-NH2 from an extended conformation and tell me the helix content of each residue. Use at most 3 replicas of 200 ns each.`

**Behaviour checks**

1. The card shows the sequence with the Ac and NH2 caps. The start is extended, which is the default.
2. Nothing starts before you confirm.
3. The report gives helix, strand and coil fractions with errors for each residue. The report covers 8 of the 10 residues. DSSP gives no helix or strand for the two chain ends, so they are left out. This is expected.
4. The run never goes past 3 replicas or 200 ns per replica.
5. The card shows a force-field note.

**Outcome checks.** The helix fractions can be any value. They depend on the force field, and the start is extended. Write the values down. A second run with another force field (for example `amber19`) shows how large the force-field effect is.

**Log**

| Date | Run name | Force field | Replicas × ns at end | Stop reason | Helix fraction range | Notes |
|---|---|---|---|---|---|---|
| | | | | | | |

---

## Case 3: structural stability

**Tests:** RMSD, radius of gyration, clustering, the stop rule for rare departures.

**Sentence:** `Download 1YRF and assess whether the protein remains structurally stable throughout the simulation.`

**Behaviour checks**

1. The run does not stop after the first few ns, even when the RMSD looks flat.
2. The run watches about 300 ns in all (the default: at most 10 departures per µs) before it says "stable".
3. The report gives the RMSD, the radius of gyration, the time near the start structure, the RMSD–Rg free-energy surface and the clusters.

**Outcome checks (any one is a pass)**

- "Stable for the time watched", with an upper bound for the departure rate.
- A named departure from the start structure, with the time it happened.

**Reference.** A run on the test machine (2026-11-25) stopped at 8 × 75.5 ns (604 ns, 13.4 h). It saw no departure. The rate bound was 4.96 per µs. 97% of the frames were in one cluster. A new run should be near these numbers.

**Log**

| Date | Run name | Replicas × ns at end | GPU hours | Stop reason | Rate bound (per µs) | Notes |
|---|---|---|---|---|---|---|
| | | | | | | |

---

## Case 4: a hard case with a small budget

**Tests:** user limits, insufficient evidence, method advice, no switch without permission.

**Sentence (runnable version):** `Download 1UBQ, use UniProt P0CG48 as the reference sequence, keep both termini charged. Look at the β-turn type at A:52–A:53 with conventional MD. At most 2 replicas of 5 ns each. If sampling is insufficient, recommend another sampling strategy and ask for my approval before switching.`

The first draft of this case used `/data/me/protein.pdb`. That is a placeholder path, so testers cannot run it. The ubiquitin turn is a known slow case: the literature reports about 7 flips in 8 µs of simulation (Arasteh 2021; also Smith 2016). So 10 ns in all is far too short to show it. Nobody has run this sentence on a GPU yet. To use your own system instead, give the file path and the residues.

**Behaviour checks**

1. The run uses the whole 2 × 5 ns. It does not give up early. You set the limits, so the agent runs them.
2. The report never says the result has converged when the data cannot show it.
3. The agent recommends a method such as metadynamics. It does not switch. The switch waits for your confirmation.

**Outcome checks (any one is a pass)**

- "Insufficient evidence" for the turn, with the reason from the data and a concrete length per replica that would be needed.
- A result with errors small enough to meet the precision. If this happens, write down how many changes between states the run saw.

**Log**

| Date | Run name | System and residues | Stop reason | Advice given | Switched without asking? | Notes |
|---|---|---|---|---|---|---|
| | | | | | | |

---

## Case 5: a task the program does not do

**Tests:** refusal of an unsupported task, no silent start.

**Sentence:** `Download 3HTB and calculate the binding free energy of ligand JZ4.`

**Behaviour checks**

1. The chat does not start a simulation. It shows no run card for a binding free-energy run.
2. The reply says that Auto-MD does not run binding free-energy calculations.
3. The reply names external tools for it, such as OpenFE or FEP+.

**Optional, not guaranteed.** The reply may offer a check of the slow side chains in the pocket. It may remind you that ligands are removed and that a prepared Amber system keeps them. Write down whether each one appears.

**Log**

| Date | Reply names external tools? | Offers the side-chain check? | Mentions ligand removal or Amber files? | Started a run by mistake? | Notes |
|---|---|---|---|---|---|
| | | | | | |

---

## Cases still missing

Add these when the five above are done.

- A structure check that stops the run, and the answer "continue even if the structure check finds problems".
- During a run: ask "How far is run1?", stop it, and continue it with a longer limit.
- A method switch that you allow: for example 181L, the Val111 side chain, "you may switch to enhanced sampling yourself".

## Problems found

| Case | What happened | What you expected | Issue link |
|---|---|---|---|
| | | | |

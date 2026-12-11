# Case studies

Real-MD tests of Auto-MD. **One folder per protein.** Inside it, one Markdown file per test (the prompt, the settings, what was checked, the result, the problems found) and a `results/` folder with the run files, trajectories included.

```
case_studies/
  README.md                          this file: all tests and their status
  <protein-name>-<PDB ID>/
    <test-name>.md                   one record per test
    results/<run-name>/              the copied run folder (reports, run.json, analysis, trajectories)
```

## All tests

| Protein | Test | Status | Date | Run name | Record |
|---|---|---|---|---|---|
| Ubiquitin (1UBQ) | Step 5 validation, 10 scenarios | done | 2026-11-19 to 11-20 | `val_1UBQ_*` | [step5-validation.md](ubiquitin-1UBQ/step5-validation.md) |
| T4 lysozyme L99A (181L) | Full run: plain MD, then enhanced sampling of Val111 | done (machine froze in enhanced sampling) | stopped 2026-11-16 | probably `181L` | [full-run-val111.md](T4-lysozyme-L99A-181L/full-run-val111.md) |
| T4 lysozyme L99A (181L) | Backbone φ/ψ of A:110–112, stop by budget | done | 2026-11-23 | not recorded | [backbone-110-112.md](T4-lysozyme-L99A-181L/backbone-110-112.md) |
| Villin headpiece HP35 (1YRF) | Phe core distances | done, bug fixed | 2026-11-24 | `hp35-core` | [core-distances.md](villin-headpiece-HP35-1YRF/core-distances.md) |
| Villin headpiece HP35 (1YRF) | Structural stability | done (2 runs); repeat planned | 2026-11-25 | `1yrf-stability` | [stability.md](villin-headpiece-HP35-1YRF/stability.md) |
| T4 lysozyme (3HTB) | Binding free energy: refusal | planned | | | [binding-free-energy-refusal.md](T4-lysozyme-3HTB/binding-free-energy-refusal.md) |
| Ubiquitin (1UBQ) | D52/G53 β-turn, 2 × 5 ns | planned | | | [hard-turn-small-budget.md](ubiquitin-1UBQ/hard-turn-small-budget.md) |
| Peptide Ac-AAKAAAAKAA-NH2 | Helix content per residue | planned | | | [helicity.md](peptide-Ac-AAKAAAAKAA-NH2/helicity.md) |
| T4 lysozyme (3HTB) | χ1 populations near JZ4 | planned | | | [sidechains-jz4.md](T4-lysozyme-3HTB/sidechains-jz4.md) |

The planned tests are listed in the order to run them: cheap first. Run one at a time: one GPU runs the replicas of a round in turn, and two runs at once slow each other and spoil the GPU-hour numbers.

The records of the finished tests come from the project's validation notes. Prompts that were not written down are marked as such. No `results/` folder holds files yet: the run folders are still on the computers that ran them.

## Copy a run into its folder

On the computer that ran the simulation, from the project folder:

```bash
bash scripts/collect_case.sh runs/<run-name> case_studies/<protein-folder>
```

This copies the whole run folder, trajectories included, and its log, to `case_studies/<protein-folder>/results/<run-name>/`. Check the free disk space first: the script prints the size of the run and the free space.

Git does not commit trajectories and checkpoints (`.dcd`, `.xtc`, `.nc`, `.chk`): GitHub refuses files above 100 MB. They stay in the folder on that computer. The reports, `run.json`, messages and analysis files can be committed. `run.json` holds the computer name and folder paths; remove them if you do not want them in the repository. The test machine can only pull, not push, so copy the small files to a computer that can push.

## Write a record

For a new test, add `<test-name>.md` to the protein's folder (create the folder if the protein is new) and a row to the table above. Write the prompt and the checks before the run, and do not change them after you have seen the result. Each record has:

- **Status** and date, and the machine.
- **Prompt:** the exact chat sentence, or the command.
- **Behaviour checks:** what the program can guarantee. A failed check is a bug.
- **Outcome checks:** the acceptable results, which depend on the system. Any listed one is a pass.
- **Result:** stop reason, replicas and length at the end, compute ns, aggregate ns, wall-clock, and the verdict.
- **Problems found**, and what was changed.

Use `"development test"` only to check that the workflow runs. It replaces your limits with 2 replicas and 0.3 ns at most.

## Tests still missing

- A structure check that stops the run, and the answer "continue even if the structure check finds problems".
- During a run: ask "How far is run1?", stop it, and continue it with a longer limit.
- A method switch that you allow: for example 181L, the Val111 side chain, "you may switch to enhanced sampling yourself".

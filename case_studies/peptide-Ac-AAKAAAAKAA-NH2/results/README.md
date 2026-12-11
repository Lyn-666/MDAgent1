# Results

One folder per run, copied with:

```bash
bash scripts/collect_case.sh runs/<run-name> case_studies/<this-protein-folder>
```

Each run folder holds everything the run wrote: reports, `run.json`, messages, analysis files, `protein.pdb` and the trajectories (`replica_*_part*.dcd`, `enhanced/replica_*_chunk*.dcd`). Git does not commit trajectories and checkpoints (`.dcd`, `.xtc`, `.nc`, `.chk`); they stay on the computer that ran the simulation.

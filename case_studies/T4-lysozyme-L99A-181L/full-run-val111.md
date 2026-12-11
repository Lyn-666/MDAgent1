# T4 lysozyme L99A with benzene (181L): full run, plain MD then enhanced sampling

**Status:** done, with one machine freeze (stopped 2026-11-16)

**Machine:** a Linux GPU computer of the developer. 181L has about 35,000 atoms and runs about 470 ns per day on a consumer GPU.

**What it tests:** the whole default path. Plain MD looks at the side chains around benzene. Side chains that do not flip go to enhanced sampling (metadynamics), and reweighting gives their populations.

## Prompt

The exact command was not recorded. It was most likely the documented default run:

```bash
python -m mdagent run --pdb examples/181L.pdb --around-ligand BNZ --out runs/181L --accept-problems
```

181L has two unexplained differences from UniProt P00720 (R12G, I137R), so `--accept-problems` is needed.

## Result

- **Plain MD: passed.** Val111 did not flip in 3 × 20 ns. The agent sent it to enhanced sampling. The limit of 10 biased side chains took effect.
- **Enhanced sampling: passed.** Val111 flipped 373 times in 5 ns in replica 1 and visited all three χ1 states.
- **Interrupted:** the run stopped at about 00:23 on 2026-11-16, at 5.4 ns of the first enhanced sampling trajectory. The log had no error. The system log had no entries from 00:22:54 until the reboot at 08:47 on 2026-11-17, so the whole machine froze. This was not a program or memory problem; the GPU, driver, power supply or cooling are possible causes.

## Changes made after this test

Run and resume now write the process ID, the start time and the call stack (on a crash or SIGTERM) to the log. Progress lines have time stamps.

## Files

The run folder is on the computer that ran it (probably `runs/181L/`). Copy it into `results/` with `scripts/collect_case.sh` (see `../README.md`).

# How to run the five test case studies

These five cases are the real-MD test of Auto-MD. The plan they follow is section 5 of
[../docs/preregistration.md](../docs/preregistration.md), which is binding: do not change a system, a sentence or a
criterion. Each case folder holds its own page: it starts with the prompt to send, word for word, and then gives
the control run and what to collect.

| Case | Folder | System | GPU time, rough |
|---|---|---|---|
| 1 | [case1-ala5-basins](case1-ala5-basins/) | Ala5 peptide, backbone basins | hours |
| 2 | [case2-aaqaa-helix](case2-aaqaa-helix/) | (AAQAA)3 peptide, helicity | 1 to 3 days |
| 3 | [case3-ubiquitin-turn](case3-ubiquitin-turn/) | ubiquitin beta-turn, plain MD only | up to a few days |
| 4 | [case4-t4l-val111](case4-t4l-val111/) | T4 lysozyme L99A, Val111 chi1 | 1 to 2 days |
| 5 | [case5-ala-dipeptide-adaptive](case5-ala-dipeptide-adaptive/) | alanine dipeptide, adaptive sampling | hours |

The cases are independent and can run on different computers, except that **case 4 may continue from case 3's
chat only if you run them on the same computer**; otherwise run case 4 on its own, which is how its page is written.

## On a new server

The computer that runs the cases is set up as a new user would set it up: the fixed release, installed with the
install script. The tag `paper-freeze-4` and the test release `v0.1.0b6` are the same commit.

```bash
git clone https://github.com/Lyn-666/MDAgent1.git
cd MDAgent1
git checkout paper-freeze-4        # the frozen code (= release v0.1.0b6); every case runs on this tag
bash scripts/install.sh            # reads the driver, installs a matching CUDA and OpenMM, offers Claude or Codex
conda activate mdagent
python -m openmm.testInstallation  # CUDA must pass
```

`scripts/install.sh` picks the CUDA and OpenMM versions that the driver on that machine supports, so a server with
an older driver is fine. If it says a driver is too old, it says which one is needed.

On a computer that already has the repository, use `git fetch --tags && git checkout paper-freeze-4` instead of
cloning, then `MDAGENT_FRESH=1 bash scripts/install.sh` once: it deletes the conda environment `mdagent` and
creates it again, so the computer has exactly what a new user gets, with every sampling method. Only the
environment is deleted; runs and structures stay.

`git checkout paper-freeze-4` leaves you on a detached HEAD, which is what you want: the code must not move while
the cases run. `git status` will say so; ignore it.

## Running one case

Start the chat and send the prompt from the case's page, copied word for word out of its box:

```bash
python -m mdagent start      # or: mdagent start
```

Read the plan the chat shows, confirm it, and leave it running (closing the page does not stop a run).
On the test machine put `taskset -c 0-7,10-31` in front of the command. On the development desktop
`taskset -c 0-7,12-31` is a precaution (section 9.5 of the preregistration).

Then run that case's control run from the command line, with the length its page tells you to compute from the
finished Auto-MD run. Control runs use `--seed 2`, so they are new independent trajectories.

## What to collect for each case

In the case folder:

- `report.en.md` and `report.zh.md` of the Auto-MD run, and of the control run (`report_control.*.md`);
- the output of `mdagent compare --run <auto-md run> --reference <control run>` as `compare.txt`;
- the output of `mdagent diagnose --run <auto-md run> --each-round` as `diagnose.txt`;
- `run.json` of both runs (it holds the decisions, the actions and the measured seconds);
- the three cost numbers of both runs (the report prints them) and the stop reason.

Write the result into the case's `README.md` under "Result": what Auto-MD did, what the control gave, which pass
criteria were met, and the compute of both. Report what happened even when it is not what the case expected: the
preregistration forbids changing the system or repeating the run with other settings.

## If a run stops

When the computer breaks a run off (a crash, memory used up, a power cut), the chat says so in the conversation
that started the run. Say "continue <run name>" there, or type:

```bash
python -m mdagent resume --run runs/<name>
```

Either way the run goes on from its last finished part. Write the break into the case result. If a run cannot be
continued, start it again with the same settings and report both runs.

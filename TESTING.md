# Testing Auto-MD (version 0.1.0b6, closed beta)

Thank you for helping. Auto-MD runs molecular dynamics from one sentence. You say what you want to know. The agent builds the system, runs and analyses the simulations, stops when the answer is reliable, and gives you a report. Its goal is to run no unnecessary simulation.

This test asks three questions:

1. Can the agent do what you want **on a system you choose**, from one sentence?
2. Does it stop at sensible times? Does it waste time, or conclude too early?
3. Can you understand its explanations in the chat and its final report?

**Time:** about 30 minutes to install and 10 minutes for the workflow test. A real test on one system usually takes a few hours to two days of GPU time. You do not need to watch it.

**You need:**

- a Linux computer with an NVIDIA GPU and conda. The NVIDIA driver must support CUDA 11.8 or newer: `nvidia-smi` shows "CUDA Version: 11.8" or higher in its top line (driver 520 or newer, released from October 2022). Step 1 checks this for you. Other computers also work but are new and untested on real hardware (see "Other computers" in step 1): Linux with an AMD GPU (ROCm 6 or 7), a Mac, or Windows 10/11 with an NVIDIA GPU;
- a Claude account (Pro, Max, Team or Enterprise plan) or a ChatGPT account (Plus, Pro, Team or Enterprise plan). You do not need to install anything for it yourself: the install script in step 1 installs Claude Code or Codex and helps you log in;
- a GitHub account. Send your username to the person who invited you. You need it to accept the invitation and to send feedback.

**New in 0.1.0b6** (if you tested an earlier version, update as in "Update before each test"; the cleanest way is a new environment: `MDAGENT_FRESH=1 bash scripts/install.sh`):

- **Every sampling method works right after the install.** Adaptive sampling needed a package (AdaptivePy) that you had to install by hand; the install now includes it. Plain MD and enhanced sampling never needed anything extra.
- **Pictures of the φ/ψ free-energy surface** (`backbone/*_fes.png`) are now drawn in every install.
- **Fixed: "continue with enhanced sampling" did nothing.** When a run that Auto-MD planned itself ended with the advice to continue with enhanced sampling, and you said so, no enhanced sampling started. It starts now.
- **The tests no longer fail on their first run on a computer.** The GPU compiler switched the text encoding to ASCII the first time it compiled; the tests now start in UTF-8 mode, as the program does.
- **Fixed: "stop as soon as this change is seen" ran the wrong plan.** Started from the chat, such a run planned itself and judged the change like a population. It now runs the fixed plan it was meant to: 3 replicas, at most 20 ns each unless you give the numbers, and it stops when the change is seen.
- **The chat says when a run crashed.** A run that the computer broke off (a crash in the GPU software, an unstable CPU core, memory used up, a power cut) only showed "stopped". The conversation now says what happened and how to go on: say "continue <run name>", and it goes on from the last finished part.
- **The advice at the end of a run** names adaptive sampling only for the questions it can answer (side-chain and backbone populations), and not to a run that already used it.

**New in 0.1.0b5:**

- **The agent checks as often as it needs:** every 5 ns per replica it checks whether the goal is reached, then goes on, adds replicas or stops. It starts with 5 replicas when it plans. The intervals it reports stay valid however often they are read.
- **Precision in one word:** say "a rough look" (targets twice as wide, about 1/4 of the sampling) or "as precise as possible" (0.6 times as wide, about 2.8 times the sampling). A number you give wins.
- **Notes on the plan card:** before you confirm, the card says which force field runs and why the run is all-atom. Auto-MD does not change the force field by itself.
- **`mdagent start` installs the language model:** when the computer has neither Claude Code nor Codex, it offers to install one, and to log in.
- **The install script keeps the computer responsive:** it runs at low priority and warns when memory is short.
- **Adaptive sampling** now also gives backbone φ/ψ basin populations, and a peptide of one residue (`Ac-A-NH2`) can be built.
- **Fixed:** after its first 1 ns look the agent could commit a replica's whole length limit in one round. A run started from the command line could stop with a text-encoding error.

**New in 0.1.0b4:**

- **Phone and other computers:** the chat web page can also be opened on your phone or another computer in the same network, with a link and QR code shown in the terminal (`mdagent start` asks). The page now fits phone screens.
- **Several GPUs:** on a computer with several NVIDIA or AMD GPUs, the replicas of each round run at the same time, one per GPU. You wait less; the total compute stays the same.
- **AMD GPUs, Macs and native Windows** can now be installed (see "Other computers" in step 1). None of them has been tried on real hardware yet, so reports are especially welcome.

**New in 0.1.0b3:**

- **Installation fixed for all NVIDIA drivers from October 2022 on (driver 520 or newer):** the install script reads your driver and installs one of three fixed, tested CUDA and OpenMM combinations. This fixes CUDA errors such as `CUDA_ERROR_UNSUPPORTED_PTX_VERSION`.
- **The install script also installs the chat's language model** (Claude Code or Codex) and helps you log in, also on a server without a browser.
- **Peptides from a sequence:** say for example "simulate the peptide Ac-AAKAAAAKAA-NH2 and tell me the helix content of each residue". No PDB file is needed.

**New in 0.1.0b2:**

- **Structural stability:** ask whether a protein or a region stays folded. You get backbone RMSD, radius of gyration, an RMSD–Rg free-energy surface and conformational clusters. "Stable" means the structure was watched long enough: by default the rate of leaving the start structure is at most 10 per µs (about 300 ns in total). You can add clustering to any other question too.
- **Temperature** can be set in your sentence (default 300 K).
- **Fixed:** the agent could discard the part of a trajectory with the most changes and then run much longer than needed. On a real test run this halved the compute.
- **Clearer messages:** when the agent runs longer, it now names the item and the replica that hold it back.

## Step 1: Accept the invitation and install

**1. Accept the invitation.** GitHub sends you an email. Click the link in it, or log in to GitHub and open https://github.com/Lyn-666/MDAgent1/invitations. The repository is private, so you cannot see it until you accept.

**2. Let this computer download the private repository.** GitHub does not accept passwords for downloading code. The easiest way is GitHub's command-line tool `gh` with a one-time browser login:

```bash
conda install -n base -c conda-forge gh -y
```

```bash
gh auth login
```

Choose GitHub.com → HTTPS → Yes (authenticate git with your GitHub credentials) → Login with a web browser. The screen shows an 8-character code and a web address. Open the address in a browser on any computer or phone, log in to GitHub, and enter the code. The server itself does not need a browser.

**3. Download the code and check this computer:**

```bash
gh repo clone Lyn-666/MDAgent1 && cd MDAgent1
```

```bash
bash scripts/install.sh --check
```

This only looks and installs nothing. It shows your GPUs and which CUDA version it will install. If it says the driver is too old, update the NVIDIA driver first (or ask your system administrator). If anything looks wrong, send its output to the person who invited you before you go on.

**4. Install:**

```bash
bash scripts/install.sh && conda activate mdagent
```

It reads your NVIDIA driver, installs one of three fixed and tested combinations (A: CUDA 12.9 + OpenMM 8.6.1; B, drivers 560 to 574: CUDA 12.6/12.8 + OpenMM 8.4.0; C, drivers 520 to 559: CUDA 11.8 + OpenMM 8.2.0), and checks at the end that OpenMM really runs on the GPU. Please mention which combination you got when you send feedback.

At the end it asks whether you use Claude or ChatGPT, installs that program (Claude Code or Codex) into the environment, and starts the login. On a server without a browser, the login shows a link: open it in a browser on your own computer or phone, sign in, and paste the code back into the terminal if you are asked for one.

**Other computers** (new, not yet tried on real hardware; please tell us how it went):

- **Linux with an AMD GPU:** install ROCm 6 or 7 first ([AMD's instructions](https://rocm.docs.amd.com)), then run the same `bash scripts/install.sh`. It installs OpenMM with AMD's HIP platform.
- **Mac:** run the same `bash scripts/install.sh`. OpenMM uses the GPU through OpenCL, which is slower; it is good for small systems.
- **Windows with an NVIDIA GPU:** install [Miniforge](https://github.com/conda-forge/miniforge) and [Git](https://git-scm.com/download/win). In the "Miniforge Prompt", run `conda install -n base -c conda-forge gh -y`, `gh auth login` and `gh repo clone Lyn-666/MDAgent1` as above, then in PowerShell, in the MDAgent1 folder:

```powershell
powershell -ExecutionPolicy Bypass -File scripts\install.ps1
```

  It installs the same CUDA combinations as on Linux. WSL2 with the Linux steps also works.

## Step 2: Check the installation

```bash
python -m openmm.testInstallation
```

The CUDA line (HIP on AMD, OpenCL on a Mac) should say "Successfully computed forces".

```bash
pytest -q tests -m "not slow"
```

This takes about 4 minutes, and all tests should pass. If a step fails, look at "Troubleshooting" at the end of this file first. If that does not help, report it as in step 6. A failed step is a useful test result too.

## Step 3: Workflow test (about 10 minutes)

```bash
conda activate mdagent && mdagent start
```

Choose the interface language, the language model (Claude or ChatGPT), and a web or terminal chat. Then type:

> Download 181L, look at the side chain of A:111, development test, continue despite structure problems.

You should see the following. The agent checks the structure. Then it shows a card with the task and the settings as it understood them. After you confirm, the run finishes within a few minutes, and the chat tells you where the report is. A "development test" is very short, so its results have no scientific meaning. It only shows that the whole workflow runs.

## Step 4: The real test (your own system)

Choose a question **that you care about and whose answer you partly know**. Then you can judge whether the results and the stopping point make sense. Tell the agent in one sentence, for example:

> Download XXXX and look at the side chains within 5 Å of ligand YYY. At most 3 replicas of 100 ns.

> Use my file /path/to/protein.pdb and look at the backbone conformations and φ/ψ free-energy surface of A:45 to A:48. At most 3 replicas of 100 ns.

> Download XXXX and look at the distance between Lys11 NZ and Glu34 CD of chain A; within 0.45 nm counts as formed. At most 3 replicas of 100 ns.

> Download XXXX and check the stability of the whole protein (backbone RMSD, radius of gyration, free-energy surface and clusters). At most 3 replicas of 100 ns.

> Simulate the peptide Ac-XXXXXXXX-NH2 (your sequence) and tell me the helix content of each residue. At most 3 replicas of 100 ns.

### Which system should I use?

Use a system you know. If you have none, start with one of these. A good first system has **one protein chain, no metal ions, no unusual residues, and fewer than about 150 residues**. Avoid membrane proteins, large complexes and anything above 300 residues for the first test: they need days of GPU time.

**Tried by the developers on a GPU** (the sentences below are known to work):

| System | What it is | Sentence to say | Time on a recent GPU |
|---|---|---|---|
| 181L | T4 lysozyme L99A with benzene. The Val111 side chain in the pocket rarely flips. | Download 181L, look at the side chain of A:111. Continue even if the structure check finds problems. At most 3 replicas of 20 ns. | a few hours |
| 1UBQ | Ubiquitin, 76 residues, no ligand. | Download 1UBQ, use UniProt P0CG48 as the reference sequence, keep both termini charged. Look at the side-chain conformations of A:16, A:32 and A:63, error at most 5%. 3 replicas, at most 10 ns each. | a few hours |
| 1UBQ (distance) | The Lys11–Glu34 salt bridge on the surface. | Use 1UBQ (UniProt P0CG48, charged termini), look at the distance between NZ of Lys11 and CD of Glu34, within 0.45 nm counts as near. 3 replicas, at most 10 ns each. | a few hours |
| 1YRF | Villin headpiece HP35, 35 residues, folds fast. | Download 1YRF and check whether the protein stays structurally stable. At most 3 replicas of 100 ns. | up to about 7 hours |
| Peptide | A short helix-forming peptide built from the sequence. | Simulate the peptide Ac-AAKAAAAKAA-NH2 and tell me the helix content of each residue. At most 3 replicas of 100 ns. | not timed yet |

**Not tried yet.** These are small, well-known systems from the literature. We expect them to work, but we have not run them. Please tell us what happens, also when it fails. NMR files hold many models; the agent uses the first one.

| System | Why it is a good test |
|---|---|
| 1UAO (chignolin, 10 residues) | The smallest β-hairpin. It folds and unfolds fast, so "does it stay structurally stable?" should give a clear answer. |
| 1L2Y (Trp-cage, 20 residues) | A small, fast-folding miniprotein. Good for the stability question and for backbone φ/ψ. |
| 1PGA (protein G B1 domain, 56 residues) | A helix packed on a four-strand β-sheet. Good for the stability question or backbone φ/ψ of a few residues. |
| 5PTI (BPTI, 58 residues) | Has three disulfide bonds. It tests the structure check and the disulfide handling. |

If the structure check stops on any of them, answer in one sentence or report it as in step 6. That is useful feedback too.

#### Test case: NTL9 (PDB 2HBA, from the DE Shaw fast-folding set)

NTL9 is the N-terminal domain of ribosomal protein L9: a small α/β protein, one chain, no ligand. The DE Shaw group used it in their long folding simulations, so it is a well-known system. **We have not run it yet.** The file may hold more residues than the 39 used in that study, and it may carry the K12M mutation, so the structure check can report a difference. Read what it says. Say "continue even if the structure check finds problems" only if you agree with the difference.

Run the two sentences below as two separate runs. Both start from the folded structure and need about 7 to 12 hours on a recent GPU (an estimate from HP35, not measured).

1. **Stability:** "Download 2HBA and check whether the protein stays structurally stable. At most 3 replicas of 100 ns."
2. **Secondary structure:** "Download 2HBA and tell me the helix, strand and coil content of each residue. At most 3 replicas of 100 ns."

What a sensible result looks like:

- At 300 K a folded protein should stay near its start structure. The report should say "stable for the time watched" and give an upper bound for the rate of leaving the start structure (about 10 per µs for 300 ns in total). It should not say "stable forever".
- The RMSD should rise in the first nanoseconds and then stay flat. A floppy chain end can raise it. The clusters and the RMSD–Rg surface show whether one structure dominates.
- In the secondary-structure run, the helix and strand residues of the start structure should keep their state. Loop residues and residues near the chain ends can change often.

Please report: (1) did the structure check stop, and with which message; (2) did the card match your sentence; (3) the stop reason and the compute used; (4) one thing in the report that you did not understand or do not believe.

Tips:

- **For the first test, add "at most 3 replicas of 100 ns".** That is at most 300 ns, which is less than a day on a recent GPU. Without it, the default limit is 10 replicas × 2 µs, and slow questions can run for a long time.
- **Use the residue numbers from the PDB file.** If you are not sure, the agent asks you.
- **The structure check may stop and ask you**, for example "Several identical chains: which one should I keep?". Answer in one sentence. If you get stuck at this step, please report it.
- **Ligands are removed**, and only the protein is simulated. To keep a ligand, prepare an Amber system yourself (`.prmtop` and `.inpcrd`) and give the agent the two file paths in the chat.
- You can close the terminal or web page after the run starts. The simulation keeps running. Run `mdagent start` again to ask about progress in the same chat, for example "How far is run1?".

If you have time, do a second test. For example, give no limits and let the agent decide everything. Or add "switch to enhanced sampling if plain MD fails".

## Step 5: Take notes as you go

- **Translation:** Are the settings on the card what you wanted? Did the agent misunderstand anything?
- **Structure check:** Did it stop you? Was the explanation clear? Did you know how to answer?
- **During the run:** Did the chat explain each decision (extend, add replicas, stop)? Was there a moment when you thought it was wasting time or stopping too early?
- **At the end:** Was the stop reason sensible? Do the results match your experience or the literature? Was the report clear?
- **Cost:** The report states how much compute was used. Was it worth it? How long would you have run yourself?

## Step 6: Send feedback

Open an issue in the GitHub repository:

- If something failed, or did not behave as described, choose "Problem report".
- If nothing failed but you have impressions or suggestions, choose "Test feedback" and answer the questions from step 5.

**Please do not push code to the repository.** As a collaborator you technically can, but during the test please give feedback only through issues.

Please attach:

- the sentence you typed in the chat;
- the log file `runs/<run name>.log` (its first line gives the Auto-MD version);
- the report `runs/<run name>/report.en.md`.

The trajectories are large, so do not upload them.

**Your data:** structures, trajectories and results stay on your own computer, and the program uploads nothing. The language model in the chat sees only three things: your sentences, a summary of the PDB file (chains, residue number ranges, ligand names), and a summary of the run list (names, status, progress). It cannot see coordinates or trajectories, and it cannot run commands.

## Update before each test

```bash
cd MDAgent1 && git pull && conda activate mdagent && python -m pip install -e .
```

If `git pull` says `Permission denied` or asks for a password, run `gh auth setup-git` once and try again.

If the chat is still running, stop it with Ctrl+C and run `mdagent start` again. This stops only the chat, not the simulations.

## Known limitations (this is a beta)

- The agent's default planning (extend, add replicas, stop when done) has been checked on synthetic models and in automated tests, but has little experience with real proteins yet. That is exactly where we need your help.
- Ligands are removed unless you provide a prepared Amber system.
- Distances cannot use enhanced sampling yet, and have no free-energy surface yet.
- Several GPUs at the same time have been tested only in automated tests, not on a real multi-GPU computer. Enhanced sampling still runs its replicas one after another.
- The main target is Linux with an NVIDIA GPU. AMD GPUs (Linux, ROCm 6 or 7) and Macs (GPU through OpenCL) are new and not yet tested on real hardware: if you have one, your feedback is very welcome. Native Windows (NVIDIA GPU) passes the automated tests on Windows but has not run a real simulation yet.
- The chat with a ChatGPT (Codex) login has not been tried in a real setup yet. If you use it, please watch it closely and report what you see.

## Troubleshooting

- **No Claude Code or Codex on the computer** when you run `mdagent start`: it asks whether to install one now (into the `mdagent` environment, no administrator rights). Say yes, then log in when it asks.
- **"is not logged in"** when you run `mdagent start`: it asks whether to log in now. If you say no, run the command it shows (`claude auth login` or `codex login --device-auth`) after `conda activate mdagent`, then start again. To install the other program later, run `bash scripts/install.sh` again and choose it.
- **CUDA does not work** (for example `CUDA_ERROR_UNSUPPORTED_PTX_VERSION`, or the CUDA line of `python -m openmm.testInstallation` fails): in the MDAgent1 folder, run `bash scripts/install.sh` again. It reads the CUDA version of your NVIDIA driver (`nvidia-smi`) and installs matching CUDA components into the existing environment. If it says your driver is too old, update the NVIDIA driver and run it once more. If it says it could not change the existing environment, run `MDAGENT_FRESH=1 bash scripts/install.sh` (this deletes and recreates only the conda environment; your runs stay).
- **`No module named 'mdagent'`:** reinstall in the current folder with `python -m pip install -e .`.
- **conda hangs at "Collecting package metadata":** add `--solver=libmamba`.
- **The computer stops responding during `bash scripts/install.sh`:** it has run out of memory; conda needs several GB while it resolves and unpacks the packages. Close other programs and run the script again; it continues where it stopped. The script runs at low priority, unpacks one package at a time, and warns when less than 4 GB is free or when conda has only its old "classic" solver (then first run `conda install -n base -c conda-forge conda-libmamba-solver`, or use Miniforge). In WSL2, give WSL more memory in `.wslconfig`.
- **A run crashed ("Segmentation fault"):** the chat says so. Say "continue <run name>"; nothing that was finished is lost. If it happens again and again, some CPU cores may be unstable (some Intel 13th and 14th generation CPUs have this fault). `python scripts/find_bad_cores.py` finds them and prints a `taskset` command that avoids them; start Auto-MD with that command in front (`taskset -c ... mdagent start`), and the runs it starts stay on the good cores.

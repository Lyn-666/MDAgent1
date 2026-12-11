# Auto-MD: Molecular Dynamics from a Single Sentence

**An autonomous, uncertainty-aware agent for molecular dynamics simulations.**

Describe what you want to learn about a molecular system in natural language. Auto-MD handles structure retrieval, system preparation, simulation execution, trajectory analysis, and scientific reporting — all within your specified computational budget.

Unlike conventional MD workflows that require predefined simulation lengths and replica counts, Auto-MD continuously evaluates simulation progress and statistical uncertainty to determine whether additional sampling is needed.

**The goal is simple: simulate only as much as necessary to answer your scientific question.**

## Key Features

- **Natural language interface** — Describe your scientific question without writing simulation scripts or configuration files.
- **Automated MD workflow** — Retrieve and validate structures, prepare molecular systems, execute simulations, and analyze trajectories.
- **Uncertainty-aware decision-making** — Evaluate statistical convergence and sampling adequacy throughout the simulation.
- **Dynamic resource allocation** — Decide whether to extend existing trajectories, launch additional replicas, or terminate sampling.
- **Intelligent sampling strategy** — Identify sampling bottlenecks and recommend or initiate alternative sampling methods when permitted.
- **Budget-aware execution** — Respect user-defined limits on simulation length and replica count.
- **Transparent scientific reporting** — Document results, uncertainties, methodological decisions, and stopping criteria.
- **Human-in-the-loop control** — Review simulation plans, monitor progress, and intervene at any time.

## How It Works

Auto-MD transforms a natural language scientific question into an iterative, evidence-driven simulation workflow:

1. **Understand** — Interpret the scientific question, identify target observables, and establish sampling requirements.
2. **Prepare** — Retrieve or load the molecular structure, validate the system, and prepare simulation inputs.
3. **Plan** — Propose simulation protocols, analysis methods, convergence criteria, and computational limits.
4. **Simulate** — Launch an initial set of independent MD replicas.
5. **Analyze** — Monitor target observables, statistical uncertainty, conformational transitions, and sampling progress.
6. **Decide** — Extend trajectories, allocate additional replicas, recommend alternative sampling methods, or stop.
7. **Report** — Summarize scientific findings, remaining uncertainties, computational costs, and the rationale behind each decision.

By default, Auto-MD starts with three short independent replicas (never more than the replica limit you give) and iteratively allocates additional sampling based on the accumulated evidence.

The default computational limit is 10 replicas, each with a maximum simulation length of 2 µs. Users can override these limits according to their scientific objectives and available resources. When you set the limits yourself (for example "at most 2 replicas, 5 ns each"), Auto-MD may still stop early once the results are precise enough, but it does not give up early: it runs up to your limits and then reports what the data show, with their uncertainty.

## Supported Scientific Questions

| Scientific Question | Analysis and Output |
|---|---|
| Which side-chain conformations are populated? | χ1 rotamer populations (g+, t, g−) with uncertainty estimates. |
| How does an interatomic distance fluctuate? | Distance distributions and populations of near and far states, applicable to salt bridges, pocket opening, and other structural interactions. |
| Which backbone conformations are sampled? | Ramachandran basin populations, transition rate estimates, and φ/ψ free-energy surfaces, where sampling is sufficient. |
| Does a specific conformational transition occur? | The first observed transition time and the corresponding replica. Sampling can terminate once the predefined event is observed. |
| Does the structure remain stable? | RMSD, radius of gyration, structural stability assessment, RMSD–Rg free-energy surfaces, and conformational clustering. |
| How much helix or strand does a peptide or region form? | Helix, strand and coil populations of each residue (DSSP) with uncertainty estimates. |

**Peptides** can be given as a sequence instead of a structure file, for example `Ac-AAKAAAAKAA-NH2`. `Ac-` and `-NH2` give capped ends; without them the ends are charged. Auto-MD builds the peptide in an extended conformation (or a helix, if you ask) and then treats it like a protein. Only the 20 standard amino acids are supported; modified residues, D-amino acids and cyclic peptides need a prepared Amber system.

For structural stability assessments, Auto-MD evaluates both structural fluctuations and the amount of accumulated sampling. By default, the stability criterion corresponds to a target upper departure rate of 10 events per µs, requiring approximately 300 ns of aggregate observation when no departures are detected under the assumed event-rate model.

More stringent requirements can be specified directly in natural language, for example:

> Assess structural stability over a 1 µs timescale.

### Supported Sampling Methods

- **Conventional molecular dynamics (MD)** — The default sampling method.
- **Enhanced sampling** — Metadynamics with reweighting for supported equilibrium observables.
- **Adaptive sampling** — Optional sampling strategy.

When conventional MD fails to provide sufficient evidence within the allocated budget, Auto-MD identifies the sampling limitation and recommends an appropriate alternative when supported.

Auto-MD currently does not support binding free-energy calculations.

## Installation

### Requirements

- Linux with an NVIDIA GPU (the main, tested target), or
- Linux (x86-64, glibc 2.34 or newer, for example Ubuntu 22.04) with an AMD GPU and ROCm 6 or 7 (not yet tested on real hardware), or
- macOS, Apple silicon or Intel (uses the GPU through OpenCL; slower, good for tests and small systems; not yet tested on real hardware), or
- Windows 10 or 11 with an NVIDIA GPU (native, new; WSL2 with the Linux steps also works)
- Conda (for example [Miniforge](https://github.com/conda-forge/miniforge))
- A Claude account (Pro, Max, Team or Enterprise plan) or a ChatGPT account (Plus, Pro, Team or Enterprise plan)

You do not need an API key, and you do not need to install the terminal programs yourself. The install script asks which account you use, installs Claude Code or Codex into the Auto-MD environment, and helps you log in. If neither program is on your computer when you run `mdagent start` (for example you skipped that step), `mdagent start` offers to install one right then, and to log in if you are not logged in yet. Login works on a server without a browser: it shows a link that you open on any computer or phone.

### 1. Clone the Repository

```bash
git clone https://github.com/Lyn-666/MDAgent1.git
cd MDAgent1
```

### 2. Create the Environment

```bash
bash scripts/install.sh
conda activate mdagent
```

On Windows, in PowerShell:

```powershell
powershell -ExecutionPolicy Bypass -File scripts\install.ps1
conda activate mdagent
```

The script checks your NVIDIA driver and installs one of three fixed, tested combinations, so everyone runs the same versions:

| NVIDIA driver supports | Installed |
|---|---|
| CUDA 12.9 or newer (driver 575 or newer, including all CUDA 13 drivers) | CUDA 12.9 + OpenMM 8.6.1 |
| CUDA 12.6 to 12.8 (driver 560 to 574) | CUDA 12.6 or 12.8 + OpenMM 8.4.0 |
| CUDA 11.8 to 12.5 (driver 520 to 559) | CUDA 11.8 + OpenMM 8.2.0 |

Drivers older than 520 (from before October 2022) must be updated first. GPUs from Maxwell (2014) to Blackwell (RTX 50 series) are supported. To see first what it would install, run `bash scripts/install.sh --check`. Running it again repairs an existing `mdagent` environment.

On other computers the same command chooses for you:

| Computer | Installed |
|---|---|
| Linux with an AMD GPU and ROCm 6 or 7 | OpenMM 8.6.1 with its HIP platform for your ROCm version (official pip packages) |
| macOS | OpenMM 8.6.1 from conda-forge, using the GPU through OpenCL |
| Windows | the same three NVIDIA combinations as on Linux; without an NVIDIA GPU, OpenCL (AMD and Intel drivers usually provide it) or the CPU |

Install ROCm yourself first ([AMD's instructions](https://rocm.docs.amd.com)); the script finds its version. With ROCm 5 or older, update ROCm.

### 3. Verify the Installation

```bash
python -m openmm.testInstallation
```

Confirm that the CUDA platform (HIP on AMD, OpenCL on a Mac) reports:

```text
Successfully computed forces
```

## Quick Start

Launch Auto-MD:

```bash
conda activate mdagent
mdagent start
```

Select your preferred language, language model, and interaction interface.

Auto-MD supports both terminal-based interaction and a local web interface:

http://localhost:8765

**On a server you reach with SSH:** `localhost` on your laptop is not the server. Auto-MD sees the SSH login and suggests "the same network" by default, so the terminal shows a link with the server's address that works on the laptop. If you choose "only this server", the terminal shows the port-forwarding command to run on the laptop (for example `ssh -N -L 8765:localhost:8765 you@server`); then open `http://localhost:8765` in the laptop's browser. From outside the server's network, use "from anywhere" (`--tunnel`).

**On your phone or another computer:** when `mdagent start` asks, choose to let other devices in the same network open the page (or run `mdagent start --network`). The terminal then shows a link and a QR code; scan it with your phone. Only devices with this link can open the page. The web page also works well on phone screens. Use this only in a network you trust, because the connection is not encrypted.

**From anywhere (also a phone on mobile data):** choose "from anywhere" when `mdagent start` asks (or run `mdagent start --tunnel`). Auto-MD opens a free Cloudflare quick tunnel: the terminal shows an `https://….trycloudflare.com` link with the access code and a QR code. No Cloudflare account is needed and no port is opened on your computer. The first time, Auto-MD downloads Cloudflare's program `cloudflared` (about 40 MB) into `~/.mdagent/bin/`. The connection is encrypted (HTTPS), but anyone with the whole link can use the chat, so do not share it. The address changes at every start. Large downloads (trajectories) can be slow through the tunnel.

**The same conversation everywhere:** the web page on every device and the terminal chat show the same conversations. A message typed on the phone appears on the computer within a few seconds, and the other way round. Messages from running simulations appear in all places. A proposal (start, stop or continue a run) can be confirmed in any place, but only once. In the terminal, type `/chats` to list the conversations, `/open N` to continue one that was started on the web page, and `/confirm` to answer a proposal that was made there. When you choose the terminal, `mdagent start` asks whether to show the conversation as a web page too (only this computer, the same network, or from anywhere). The terminal then shows the link and QR code above the chat, and the page closes when you leave the terminal (`/quit`). `mdagent start --tunnel` or `--network` with the terminal skips this question. You can also keep the web server running in one terminal window and chat in a second terminal window.

To start a simulation, describe your molecular system and scientific question in natural language.

### Example 1: Side-Chain Conformations Near a Binding Site

> Download 3HTB and characterize the side-chain rotamer populations of residues within 5 Å of ligand JZ4.

### Example 2: Backbone Conformational Sampling

> Use /data/me/protein.pdb to investigate the backbone conformations of residues A:45–A:48. Use at most 3 replicas of 100 ns each.

### Example 3: Structural Stability

> Download 1YRF and assess whether the protein remains structurally stable throughout the simulation.

### Example 4: Peptide Helicity

> Simulate the peptide Ac-AAKAAAAKAA-NH2 and tell me the helix content of each residue. Use at most 3 replicas of 200 ns each.

### Example 5: Automated Sampling Strategy

> Investigate the conformational populations of the selected residues using conventional MD. If sampling is insufficient, recommend an alternative sampling strategy before exceeding the computational budget.

Auto-MD first validates the molecular structure and requests clarification if necessary. It then presents a proposed simulation plan for your approval.

**No simulation is launched until you confirm the plan.**

Once launched, simulations continue independently of the chat interface. You can return later to monitor or modify the workflow using natural language:

- "What is the current status of run1?"
- "Show the latest convergence analysis for run1."
- "Add two replicas to run1."
- "Stop run1."

## Simulation Configuration

Simulation parameters and scientific requirements can be specified directly in natural language.

| Parameter | Default or Supported Configuration |
|---|---|
| Sampling method | Conventional MD |
| Initial replicas | 3 |
| Maximum replicas | 10 |
| Maximum simulation length per replica | 2 µs |
| Temperature | 300 K |
| Ionic concentration | 0.15 M NaCl |
| Force field | CHARMM36m |
| System preparation pH | 7.0 |
| Sampling precision | Configurable (`rough`, `standard`, `careful`, or your own numbers) |
| Numeric precision | Single (32-bit) on GPUs; `mixed` and `double` on request |
| Method switching | Subject to user authorization |
| Output directory | Configurable |

### Fixed Simulation Protocol

You can request a predefined simulation protocol:

> Run exactly 3 independent replicas of 100 ns each using CHARMM36m at 310 K.

### Autonomous Resource Allocation

Alternatively, allow Auto-MD to dynamically allocate computational resources:

> Estimate the conformational populations with sufficient statistical precision. Decide how to allocate simulation time and replicas, but do not exceed my computational budget.

### User-Controlled Sampling Strategy

You can explicitly specify whether Auto-MD is allowed to change the sampling method:

> Start with conventional MD. If sampling is insufficient, recommend enhanced sampling and ask for my approval before switching methods.

Alternatively:

> Automatically select an appropriate sampling strategy to achieve the requested precision within my computational budget.

When required information is missing or ambiguous, Auto-MD requests clarification rather than silently making assumptions.

### Matching Precision and Cost to Your Question

A quick look needs less sampling than a result for a paper. Say how precise you need the answer to be:

> Give me a rough idea of the pocket side-chain populations. (a quick look)

> Measure the helicity of this peptide as precisely as you can. (a careful answer)

Auto-MD sets all its precision targets with one word, the *precision level*. Any number you give yourself (for example "within 3 %") wins over the level.

| Level | State populations within | RMSD / Rg means within | Sampling needed |
|---|---|---|---|
| `rough` | 0.10 | 0.06 nm | about 1/4 of the standard |
| `standard` (default) | 0.05 | 0.03 nm | standard |
| `careful` | 0.03 | 0.018 nm | about 2.8 times the standard |

The sampling column is a rule of thumb: a standard error falls with the square root of the simulated time, so a target twice as wide needs about a quarter of the time. How long a run takes still depends on the system. On the command line the option is `--precision-level`.

The plan card also shows two short notes before you confirm a run:

- **Force field.** The default stays CHARMM36m. For peptides, flexible or disordered chains, and helix or strand questions, the note says that Amber ff14SB with TIP3P water makes such chains too compact and underestimates helicity, and that CHARMM36m or Amber ff19SB with OPC (`--forcefield amber19`) is the better-tested choice. The helix and strand content of a peptide depends strongly on the force field, so the note suggests a second run with the other one. Auto-MD does not change the force field by itself: you decide.
- **Resolution.** Auto-MD runs all-atom MD with explicit water, and the note says why that fits your question. Side-chain rotamers, backbone φ/ψ angles, secondary structure and a "does it stay folded" question all need atoms. Coarse-grained models such as Martini 3 fit other questions (protein–protein assembly, membranes and lipids, very large systems, motions that take many microseconds). For those, use a Martini 3 workflow; Auto-MD does not run coarse-grained simulations yet.

**Numeric precision.** The GPU calculation runs in single precision (32-bit) by default. This is the fastest mode in OpenMM, so lowering the precision does not speed it up. `--numeric-precision mixed` or `double` is slower and does not change the physics; use it to check that a result does not depend on the precision. OpenMM has no 16-bit mode, and 16-bit numbers are too coarse for MD forces and energies.

## When Does Auto-MD Stop?

Auto-MD terminates sampling when one of the following conditions is met:

- **Target reached:** The requested event or scientific objective has been achieved.
- **Sufficient evidence:** The predefined statistical precision and sampling requirements have been satisfied.
- **Sampling stalled:** A sampling bottleneck is detected, and further conventional MD may be inefficient under the current allocation.
- **Budget exhausted:** The user-defined computational limit has been reached.
- **User intervention:** The user explicitly requests termination.

The stopping decision is accompanied by a documented scientific justification.

Importantly, Auto-MD distinguishes between obtaining a sufficiently supported result and simply completing a predefined simulation length.

## Practical Considerations

- For an initial investigation of a new molecular system, consider specifying a conservative computational budget, such as "at most 3 replicas of 100 ns each."
- Include "development test" in your request to perform a short end-to-end workflow test.
- Ligands are removed during default system preparation. Ligand-defined residue selections can be used to identify regions of interest, but simulations that retain ligands require a preparameterized system.
- To simulate a ligand-containing system, provide prepared Amber topology and coordinate files (`.prmtop` and `.inpcrd`).
- Actual simulation throughput depends on system size, hardware, and simulation settings.
- On a computer with several NVIDIA or AMD GPUs, the replicas of each round run at the same time, one per GPU. The total compute stays the same, but you wait about as many times less as there are GPUs. Nothing needs to be set. To use only some GPUs, say so in the chat (for example "use GPUs 0 and 2") or add `--gpus 0,2`; `--gpus 1` runs the replicas one after another on one GPU.

## Results and Reproducibility

Each simulation run generates a dedicated output directory:

```text
runs/<run_name>/
├── report.en.md
├── report.zh.md
├── protein.pdb
├── replica_*.dcd
└── ...
```

The scientific report includes:

- Target observables and estimated values.
- Statistical uncertainties and convergence assessments.
- Whether the requested scientific and precision criteria were satisfied.
- Simulation allocation and sampling decisions.
- The rationale for terminating or continuing sampling.
- Total computational resources used.
- Remaining limitations and recommended next steps.

Reports are available in both English and Chinese. Trajectories, structural files, analysis figures, and numerical results are retained for subsequent inspection and independent analysis.

### Insufficient Evidence Is a Valid Result

Not every scientific question can be answered within a finite simulation budget.

If the available trajectories do not provide sufficient statistical or conformational sampling, Auto-MD explicitly reports **INSUFFICIENT EVIDENCE** instead of presenting an unsupported conclusion.

The report identifies the unresolved scientific question, explains the sampling limitations, and recommends potential next steps.

## Project Philosophy

Traditional MD workflows often require users to determine simulation lengths and replica counts before knowing how difficult the underlying sampling problem will be.

This can lead to two common problems:

- **Oversampling:** Computational resources are spent on simulations that have already satisfied the scientific objective.
- **Undersampling:** Simulations terminate at a predefined length despite insufficient statistical evidence or inadequate conformational exploration.

Auto-MD takes a different approach: computational resources are allocated iteratively according to the scientific objective, accumulated evidence, and remaining uncertainty.

Rather than asking:

> How long should I run this simulation?

Auto-MD asks:

> What additional sampling is necessary to answer this scientific question?

The objective is not merely to automate molecular dynamics, but to make simulation workflows more scientifically informed, computationally efficient, transparent, and reproducible.

## Documentation

- [TESTING.md](TESTING.md) — Beta testing, example workflows, and feedback.
- [Developer Documentation](docs/developer.md) — Configuration options, algorithms, decision-making mechanisms, and validation procedures.

## License

Auto-MD is released under the MIT License.

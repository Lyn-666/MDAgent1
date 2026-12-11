# Auto-MD: Molecular Dynamics from a Single Sentence

Say in one sentence what you want to know about a protein or peptide. Auto-MD downloads and checks the structure, builds the system, runs MD, analyzes it while it runs, and stops when the answer is precise enough or your budget is used. It never runs anything before you confirm the plan.

## What it can answer

| Question | Output |
|---|---|
| Side-chain conformations | χ1 populations (g+, t, g−) with errors |
| An interatomic distance | near/far populations (salt bridges, pocket opening) |
| Backbone conformations | Ramachandran basin populations, transition rates, φ/ψ free-energy maps |
| Does a given change happen? | first time and replica it was seen; can stop when seen |
| Is the structure stable? | RMSD, Rg, departure rate, RMSD–Rg map, clustering |
| Helix/strand content | DSSP populations per residue |

**Sampling methods**
- **Plain MD** (default): Auto-MD decides how many replicas, how long, and when to stop.
- **Enhanced sampling**: well-tempered metadynamics on side chains or backbone φ/ψ, with reweighting to equilibrium populations.
- **Adaptive sampling**: restarts from selected conformations, populations from a Markov state model.
- Auto-MD switches method **only with your permission**.

**Input**
- A PDB ID (downloaded and checked against UniProt), your own PDB file, or a prepared Amber system (`.prmtop` + `.inpcrd`, keeps ligands).
- A peptide sequence, e.g. `Ac-AAKAAAAKAA-NH2` (20 standard amino acids, capped or charged ends).

**Not supported:** binding free energies; ligands without a prepared Amber system (they are removed).

## Install and start

### Step 1. Install Claude Code or Codex, and log in

Auto-MD talks to you through Claude Code (needs a Claude Pro, Max, Team or Enterprise plan) or Codex (needs a ChatGPT Plus, Pro, Team or Enterprise plan). No API key is needed. Install one of them:

```bash
curl -fsSL https://claude.ai/install.sh | bash
claude auth login
```

or

```bash
npm install -g @openai/codex
codex login --device-auth
```

The login shows a link: open it in a browser on any computer or phone, sign in, and paste the code back if asked. Check with `claude auth status` or `codex login status`. If you cannot install it here (for example, no Node.js for Codex), skip this step: the script in step 2 asks which one you use and installs it into the Auto-MD environment.

### Step 2. Install Auto-MD

You need conda (for example Miniforge).

```bash
git clone https://github.com/Lyn-666/MDAgent1.git
cd MDAgent1
bash scripts/install.sh
```

On Windows: `powershell -ExecutionPolicy Bypass -File scripts\install.ps1`. The script reads your GPU driver and installs one fixed combination (`bash scripts/install.sh --check` only shows it; running the script again repairs the environment):

| Your computer | Installed |
|---|---|
| NVIDIA, driver ≥ 575 (CUDA ≥ 12.9) | CUDA 12.9 + OpenMM 8.6.1 |
| NVIDIA, driver 560–574 | CUDA 12.6/12.8 + OpenMM 8.4.0 |
| NVIDIA, driver 520–559 | CUDA 11.8 + OpenMM 8.2.0 |
| Linux + AMD, ROCm 6/7, glibc ≥ 2.34 | OpenMM 8.6.1 (HIP) |
| macOS | OpenMM 8.6.1 (OpenCL) |

Older NVIDIA drivers must be updated. Linux + NVIDIA is the tested target; AMD, macOS and native Windows are not yet tested on real hardware.

### Step 3. Check the GPU

```bash
conda activate mdagent
python -m openmm.testInstallation
```

It must report `Successfully computed forces` for CUDA (HIP on AMD, OpenCL on Mac).

### Step 4. Start and ask

```bash
conda activate mdagent
mdagent start
```

Choose language, Claude or ChatGPT, and terminal or web page (`http://localhost:8765`). The page and the terminal show the same conversations.

- **Over SSH:** Auto-MD suggests "same network" and prints a link that works on your laptop, or the port-forwarding command.
- **Phone, same network:** `mdagent start --network`, scan the QR code. Not encrypted; use only in a trusted network.
- **From anywhere:** `mdagent start --tunnel` (free Cloudflare tunnel, HTTPS, new address each start). Do not share the link.

Then type your question in one sentence, for example:

- *Download 3HTB and give the rotamer populations of residues within 5 Å of ligand JZ4.*
- *Use /data/me/protein.pdb, backbone conformations of A:45–A:48, at most 3 replicas of 100 ns each.*
- *Download 1YRF and check whether it stays stable over 1 µs.*
- *Simulate Ac-AAKAAAAKAA-NH2 and give the helix content of each residue.*
- *Run exactly 3 replicas of 100 ns at 310 K.*

Runs continue in the background when you close the chat. Ask later: "status of run1", "add two replicas to run1", "stop run1". Add "development test" for a short end-to-end check.

## Defaults

3 starting replicas, at most 10 replicas × 2 µs; 300 K, CHARMM36m, 0.15 M NaCl, pH 7, 1.0 nm cubic box. Change any of them in your sentence. If you set limits yourself, Auto-MD runs up to them unless it is precise earlier. With several GPUs, replicas run in parallel (`--gpus 0,2` to choose).

## When it stops

Target reached, precision reached, budget used up, plain MD stalled, or you stop it. If the data cannot answer the question, the report says **insufficient evidence**, explains why, and names how much more simulation would be needed.

## Results

Each run is in `runs/<name>/`: `report.en.md`, `report.zh.md`, `protein.pdb`, trajectories (`replica_*.dcd`) and analysis files. The report gives each result with its error, the decisions taken, why it stopped, and the compute used. Files are only on the computer that ran the simulation; the web page has download links.

## More

[TESTING.md](TESTING.md) (beta testing) · [docs/developer.md](docs/developer.md) (options, algorithms, validation) · MIT License

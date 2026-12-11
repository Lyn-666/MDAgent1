# Auto-MD

Say in one sentence what you want to know about a protein or peptide. Auto-MD builds the system, runs MD, and stops as soon as the answer is precise enough or your budget is used. Nothing runs before you confirm.

It answers: side-chain rotamers, distances, backbone basins and rates, whether a given change happens, structural stability, and helix content. Not supported: binding free energies.

## Install

Needs conda and a Claude or ChatGPT account (no API key). The script picks the right CUDA/OpenMM for your GPU driver.

```bash
git clone https://github.com/Lyn-666/MDAgent1.git
cd MDAgent1
bash scripts/install.sh
```

Windows: `powershell -ExecutionPolicy Bypass -File scripts\install.ps1`

## Use

```bash
conda activate mdagent
mdagent start
```

Then type, for example:

- *Download 1YRF and check whether it stays stable.*
- *Rotamer populations of residues within 5 Å of JZ4 in 3HTB, at most 3 replicas of 100 ns.*
- *Simulate Ac-AAKAAAAKAA-NH2 and give the helix content per residue.*

Defaults: 300 K, CHARMM36m, 0.15 M NaCl, at most 10 replicas × 2 µs. Results and a report are in `runs/<name>/`. Use `--network` or `--tunnel` to open the chat on your phone.

[TESTING.md](TESTING.md) · [docs/developer.md](docs/developer.md) · MIT License

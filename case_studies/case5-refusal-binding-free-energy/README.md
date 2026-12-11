# Case 5: a task the program does not do

**Status:** not run

**Tests:** refusal of an unsupported task, no silent start.

**Sentence:** `Download 3HTB and calculate the binding free energy of ligand JZ4.`

## Behaviour checks

The program can guarantee these. A failed check is a bug.

1. The chat does not start a simulation. It shows no run card for a binding free-energy run.
2. The reply says that Auto-MD does not run binding free-energy calculations.
3. The reply names external tools for it, such as OpenFE or FEP+.

## Optional, not guaranteed

The reply may offer a check of the slow side chains in the pocket. It may remind you that ligands are removed and that a prepared Amber system keeps them. Write down whether each one appears.

## Cost

None. No simulation runs.

## Log

| Date | Reply names external tools? | Offers the side-chain check? | Mentions ligand removal or Amber files? | Started a run by mistake? | Notes |
|---|---|---|---|---|---|
| | | | | | |

## Result summary

Fill in after the test. Paste the chat reply into `results/reply.md`.

- Verdict (pass / fail):
- The reply, in short:
- Anything missing or wrong in the reply:

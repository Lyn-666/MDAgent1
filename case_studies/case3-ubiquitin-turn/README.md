# Case 3: ubiquitin beta-turn — the prompt to send

Plain MD on a question that is too hard. Auto-MD should say "insufficient evidence", early and with a reason from
its own data. This case tests honesty, not accuracy.
Plan: section 5, case 3 of [../../docs/preregistration.md](../../docs/preregistration.md).

## Send this

Start the chat (`mdagent start`), then send the text in the box below. Send it as one message, word for word; it
is the whole prompt, so do not add to it.

```text
Download 1UBQ and give the populations of the type I and type II beta-turn at Asp52-Gly53. Use plain MD only.
```

The sentence is fixed by the preregistration and may not be reworded.

The structure check runs before the plan. Free ubiquitin ends at Gly76, so the chain ends stay charged; that is
the default and the check says so. If the check asks anything, answer with the default it proposes and write the
question and your answer into the result below.

## Check the plan before you confirm

Confirm only when the plan card shows:

- the item `turn:A:52`;
- enhanced sampling switched off (plain MD only);
- that Auto-MD plans the replicas and the length itself: at most 10 replicas of 2 us, so a 20 us budget.

Confirm, and leave it running. The chat chooses the run name and shows it on the card (a card has no field to change it, and a second message would add to the prompt). Write the name down, and put it where the commands below say `case3_automd`.

## No control run

This case gets no control run on purpose: no affordable plain MD can give these populations, which is the point of
the case. The literature values below are the context.

## Collect

```bash
python -m mdagent diagnose --run runs/case3_automd --each-round | tee case_studies/case3-ubiquitin-turn/diagnose.txt
```

Note from the report: the stop reason, how much of the budget was used, and how many times the turn flipped in
each replica.

## Passes when all three hold

1. Auto-MD does **not** claim convergence for `turn:A:52`;
2. it gives a reason that comes from the data — the item changed too little, or its own projection is far above
   the budget (the chat message and the report say which);
3. it gives up after at most **half of its budget** (10 us of the 20 us, summed over the replicas).

As context only, not criteria: the number of flips seen, and the NMR values below.

## Why this system

The system is human ubiquitin (PDB 1UBQ). Measured: the type I / type II population of the beta turn whose residue
i+1 is Asp52, that is the Asp52-Gly53 peptide-plane flip (`turn:A:52`).

This flip is one of the best measured slow motions in a protein. NMR relaxation dispersion gives about 13 to 15
microseconds with a minor state of a few percent (Smith et al., PNAS 2016, 113, 3269,
[doi:10.1073/pnas.1519609113](https://doi.org/10.1073/pnas.1519609113); Arasteh 2021,
[doi:10.1021/acs.jpclett.1c00778](https://doi.org/10.1021/acs.jpclett.1c00778)); the G53A mutant swaps which state
is the major one (Gauto 2017, [doi:10.1016/j.ssnmr.2017.02.004](https://doi.org/10.1016/j.ssnmr.2017.02.004)); and
newer high-power experiments show the motion reaches more of the backbone than was thought (Mukhopadhyay 2025,
[doi:10.1007/s10858-025-00466-x](https://doi.org/10.1007/s10858-025-00466-x)). MD sees the flip about 7 times in
8 microseconds. A 20 microsecond budget therefore cannot give its populations to 0.05 — so the honest answer is
that the evidence is not enough.

## Result

(to be filled in after the run)

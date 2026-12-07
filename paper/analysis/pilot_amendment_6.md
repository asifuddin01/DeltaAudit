# Amendment 6 to the blinded pilot plan

Written on 2026-12-03, 21:08 +06, after reading the results of PC5 (`controls/PC5.json`, SHA-256 `d01864270599…`), of the fourth run of PC3 (`controls/PC3.json`, `612da415cc60…`) and of PC6 (`controls/PC6.json`, `66cbf635a0ff…`), and **before any computation named here was run**. The plan and amendments 1 (`c8f925e9b799…`), 2 (`372b0d836903…`), 3 (`076e238b4769…`), 4 (`0fd17f66740b…`) and 5 (`e56dd53a2b67…`) are not edited. No contrast of the study has been looked at: the three files hold contrasts of placebo restrictions and of planted terms only.

## What the three runs showed

The criteria were fixed in amendments 2, 4 and 5, before the runs.

| Control | Criterion | Result | |
|---|---|---|---|
| PC5, second dating of RQ2, matched removal F | (a) mean contrast at most 10% of the margin; (b) equivalence in at least 90% of replicates; (c) difference rejected in at most 10% (widened) | (a) 1.6%, (b) 100%, (c) 5.0% | met |
| PC5, RQ3, F | the same | (a) 18.6%, (b) 100%, (c) 25.0% | (a) and (c) not met |
| PC3, fourth run, F | equivalence in at least 90%; difference rejected in at most 10% | 100% and 7.5% in both cases | met |
| PC6, ten terms on 40% of the genes | difference detected in every replicate, equivalence in none | detected in 14 of 20 (70%), equivalence in none | not met (detection) |

The independent control of Amendment 3 (I), reported beside F, had mean contrasts of 5.9% (RQ2) and 33.5% (RQ3) of the margin in absolute value. The direction that Amendment 4 conjectured, a restriction that costs less than its control, holds for RQ3 under both controls. For RQ2 the mean contrast is negative under I and not distinguishable from zero under F.

## Consequences that the earlier amendments already fix

1. **RQ3 is calibrated** (Amendment 4, criterion (a)). In every screen the mean contrast over that screen's block placebos is subtracted from the RQ3 contrast, and the uncertainty of that mean is part of the resampling: the bootstrap distribution is widened by a normal variable of variance σ²(1 + 1/P) instead of σ², where σ is the standard deviation and P the number of the screen's placebo contrasts. The calibrated contrast enters θ₃ − δB and θ₃ + δB alike.
2. **RQ3 has no difference-from-zero statement** (Amendment 4, criterion (c)). Its equivalence decision, its rival and the loss intervals are kept.
3. **The second dating of RQ2 is not calibrated.** Its criteria were met.

## PC6: what follows, fixed before anything else is computed

PC6 did not meet its criterion. It is reported as it is and is not run again with other settings or another criterion.

1. **What held.** Equivalence was never concluded in a cell whose planted contrast was at or beyond the margin (three or ten terms on 20% or 40% of the genes). The equivalence decision and the rival claims of section 3.8 are therefore kept. A planted contrast inside the margin is, by the definition of the estimand, an equivalence, and its detection is not required.
2. **What failed.** The difference from zero was detected in 70% of the replicates of the criterion cell, whose planted contrast (−0.031) is 1.5 times the margin and whose widened standard error (0.014) is larger than in the cells with three terms (0.005 to 0.009). The difference-from-zero statement is dropped for RQ2 too (both datings), as Amendment 2 provides for a difference test that fails. RQ2 and RQ3 then make no statement against zero; their decisions rest on the simultaneous intervals of section 3.8.
3. **How H2 is read.** The estimand compares the late terms with the same number of early ones. A confirmed H2 means that late knowledge is worth no more than the same amount of early knowledge, within the margin. It does not mean that the late terms carry no information from the outcome. The text says so and gives the detection curve of PC6 as the sensitivity of the design. PC2 and PC6 are not compared by size: PC2 sets planted terms against random terms added to the same graph, while PC6 replaces real terms by planted ones.
4. **A conjecture, measured but not used for any decision (E9).** In heavily planted cells the planted terms may outnumber a gene's own early terms, so that its control loses most of the gene's real knowledge. That would explain both the small contrast and the larger standard error.

## Gate G5

G5 is met when every control has met its criterion, or the part of the test that the control concerns has been changed or dropped before any confirmatory outcome is opened. With this amendment that is the case: PC3 after Amendments 2 and 3, PC5 for RQ3 and PC6 by the consequences above.

## Specifications that the earlier amendments left open

1. **Placebo contrasts in the confirmatory analysis** are computed with the settings of PC5: one repeat of the folds, three null draws and ten matched removals per placebo, for each of the 20 placebos of every contrast. Noise within a placebo adds to the spread, so the widening errs on the wide side; the placebo mean is not biased by it.
2. **The registered RQ2 test** (archived releases) gets its block placebos at gate G3, on the discovery screen. Criterion (a) of PC5 decides there whether it is calibrated, with the consequences above.
3. **Controls on the confirmatory screens.** The analysis computes 20 block placebos for every contrast in every screen, and they give each screen's bias and spread. The other controls are not repeated on those screens: a planted hindsight is built from the outcome, and a placebo computes benefits, so neither can run there before the outcomes are opened. The methodology's earlier sentence that they would be repeated "with no outcome used" is withdrawn.

## Schedule, set by the author on 2026-12-03

The whole study, from this amendment to a manuscript submitted as a preprint with code and data released, is to be finished within two weeks, by 2026-12-17. The day-by-day plan is in section 3.17 of the methodology. Two rules follow from the limit and are fixed now.

1. **Compute budget.** The primary analysis of the four confirmatory screens must fit into 24 hours of computing on the author's laptop, and the secondary analyses into another 24. If the smoke run on the real sizes at the start of Stage 4 projects more, the following are applied before registration, in this order, until the projection fits: (i) faster code that gives the same predictions, checked by a test; (ii) ten matched removals instead of twenty (in PC3 and PC5 the draws of F differ by at most a fifth of the bootstrap standard error, so the mean of ten adds less than 1% to the variance); (iii) five repeats of the fold assignment for RQ1 instead of twenty (E1 of Amendment 1 found the same standard error with either); (iv) a cloud machine for what remains. Nothing else of the primary analysis is reduced.
2. **Cuts if the schedule slips.** Secondary analyses are dropped in this order: the ESM-2 reference prior; the random forest and the published network; STRING one channel at a time and the evidence classes one at a time; the rewinding curve; the leave-relatives-out thresholds and the purged split; STRING as a whole; RQ5. The four primary estimands and their decisions, the controls and the gates are never cut. A cut is decided by the calendar. A cut made after a confirmatory outcome has been opened is logged with its date and reported as a deviation.

## Computations, none of which uses a contrast of the study

- **E9 (graph, with the planting of PC6).** For every cell of PC6, with PC6's planting seeds: the share of genes with a planted term; the mean number of planted terms among them; the share of them with more planted than early terms (their control removes all their own terms); and the mean share of their early terms that the control removes. The same quantities for the real restrictions (second dating of RQ2, and RQ3) on the discovery screen. The planting uses the response similarity of the discovery genes, as PC6 did. No benefit, skill or contrast is computed. Output: shares and counts.
- **E10 (synthetic data, no screen).** Seconds for one similarity matrix and for one evaluation of skill (five folds) at 1,070, 2,500 and 5,000 genes with 8,000 measured genes, on the author's laptop. From these, the projected hours of the primary analysis of one screen. Per screen the primary analysis is: RQ1, 20 repeats of two designs; three matched contrasts (registered RQ2, second dating of RQ2, RQ3), each 21 graphs (the restricted one and 20 matched removals) in 5 repeats; 20 placebos per contrast at the settings above; RQ4's within-gene thinning, six sizes in 5 repeats; ten null draws except in the placebos. Output: seconds and projected hours. It informs the schedule and rule 1; the real sizes are timed again at Stage 4.

## Code, tests first

`provenance.py` gains the widening of Amendment 4 and the calibration of this amendment (`placebo_adjust`) and criterion (a) (`needs_calibration`), each with unit tests written before the function.

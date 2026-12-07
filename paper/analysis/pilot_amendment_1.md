# Amendment 1 to the blinded pilot plan

Written on 2026-12-03, 11:31 +06, after reading `pilot.json` (SHA-256 `052007ac63bd…`, which contains standard errors and public levels only) and **before any of the computations named here were run**. `pilot_plan.md` (SHA-256 `9bbd61fd5218…`) is not edited. Nothing here uses, prints or stores a contrast of the study.

## What triggered it

1. **RQ1.** The detectable distance of the retained share from one half is 0.172 on the discovery screen. Rule 2 of the plan says that above 0.15 the design is changed (more repeats, more screens) before registration.
2. **RQ2 and RQ3.** The equivalence test has power 1.00 at both margins, so rule 1 keeps the 5% margin. Because only part of the genes lose a term (RQ2: 229, RQ3: 424 of 1,070), the test must also be shown to be able to fail.
3. **Positive controls.** Stage 2 (section 2.9) promises a planted duplicate (a copy of a test gene in training). The plan does not contain it.

## What is fixed now

| | Decision | Why |
|---|---|---|
| A1 | RQ1 uses 20 repeats of the fold assignment instead of 5, and pools four screens as already proposed | rule 2 |
| A2 | Gate at registration of the results: the standard errors of the confirmatory contrasts are computed **blinded** (as here), pooled over the four screens. If the pooled detectable distance of RQ1 exceeds 0.15, RQ1 is reported as an estimate with its interval and is not part of the confirmatory family (rule 4 of the plan) | the confirmatory screens may be noisier than the discovery screen |
| A3 | Margins of RQ2 and RQ3 stay at 5% of the random-split benefit (rule 1) | not re-tuned after seeing the pilot |
| A4 | For RQ2 and RQ3 the following are reported beside the equivalence test: the loss among the genes that actually lose a term, with its interval; the smallest margin at which equivalence would be declared; and the largest loss that could occur if every affected gene lost all its benefit | dilution |
| A5 | Positive control PC4 (below) | Stage 2.9 |
| A6 | PC2 gets a second dimension: 1, 3 or 10 planted terms per planted gene, on 5%, 20% and 40% of genes. Number of replicates per cell 20. PC3 uses the real per-gene number of removed terms, with the flagged terms chosen at random (the placebo of the restriction itself); 40 replicates for each of RQ2 and RQ3 | one term in a large term set may be too weak to be a planted hindsight; the placebo should have the same affected genes as the restriction |

## Computations, all blinded

- **E1** Standard error of the RQ1 contrast with 5 and with 20 repeats.
- **E2** Standard error of the RQ1 contrast in subsamples of 50% and 75% of the clusters (50 draws each), to check that it falls as the square root of the number of clusters.
- **E3** Planning arithmetic: detectable distance for 273 (discovery), 357, 450 and 600 clusters, and for the mean of four screens whose contrasts correlate 0, 0.5 or 1 between screens.
- **E4** Ratio of the largest attainable loss to the margin for RQ2 and RQ3, from the affected share and the public level.

## PC4, planted duplicate

Synthetic responses as in PC1 (mix 0.5). A copy of a random 10% or 30% of the genes, with the same annotations and a response equal to the gene's response plus noise of half the gene's own standard deviation, is added to the data (and so to the training sets). Under random folds the copy is in training with probability 4/5; under cluster-disjoint folds never. Evaluation is on the original genes only. The same test is applied to the contrast with and without duplicates, paired on the same data. Expected: the duplicates lower the retained share, and the paired change is detected (cluster bootstrap interval below zero) in at least 80% of 40 replicates at 30% duplicates.

## If a control fails

If PC2 does not detect a planted hindsight of 10 terms on 40% of genes, or PC3 fails its criterion, or PC1 coverage of the interval is below 0.90, or PC4 is not detected, the corresponding test is redesigned before any confirmatory data are opened, and the original result of the control is reported as it is.

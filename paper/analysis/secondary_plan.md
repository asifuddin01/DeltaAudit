# Plan of the secondary analyses (written before the primary results were read)

Written on 2026-12-12, after the primary analysis had run (2026-12-09, `results/logs/primary.log`, output SHA-256 `305355ef9a8c…`) and before any of its results was opened (the author's decision of 2026-12-09, `docs/DECISIONS.md`). The code is `analysis/secondary.py`. Both are committed before the primary results are read. Every analysis here is declared as secondary in Stage 3 (sections 3.5 to 3.8): it is reported with an estimate and a 95% interval, makes no claim, and is not adjusted for multiplicity. The settings below fix what Stage 3 leaves open for these analyses. Where they are smaller than the primary analysis's, that is said, because the secondary analyses share a budget of 24 hours of computing (section 3.17) and are run on 12 December.

## Cuts decided by the calendar (section 3.17)

The primary analysis ended on 9 December. The author then held the work until 12 December, and the manuscript is due to start on 13 December. Section 3.17 fixes the order in which secondary analyses are dropped when the schedule slips. The first five are dropped now, before any result is read: the placebo date, the evidence classes one at a time, the rewinding curve, the leave-relatives-out thresholds, and STRING as a whole (P3 and the STRING versions). RQ5, the last in that order, is kept, at the reduced settings below.

## Common settings

The genes, folds, null priors, clusters, bootstrap (10,000 draws of union GO clusters, the same draw in every screen) and scored genes are those of the primary analysis (`confirmatory.py`), with the same seeds wherever a quantity is recomputed. The unit of inference stays the GO cluster, also when the folds use another definition of relatedness. A secondary RQ2 or RQ3 contrast is given with its bootstrap 95% interval. Where a block-placebo spread applies, the interval is also widened by the primary analysis's placebo spread of the same question (section 3.8), because new placebos for every version would exceed the budget. RQ2 left the confirmatory family at gate G3, so all its versions are estimates.

## The analyses, in the order they run

1. **From the primary per-gene results** (no new predictions):
   - θ₂ per date group (the 2021 screens, the 2024 screens), each calibrated by its own placebos.
   - *U* among the genes that have a late pair.
   - The retained share of RQ1 per screen, beside r₀.
   - RQ4 three ways: unadjusted, adjusted also for closeness (the mean over the five random-fold repeats of the largest similarity to a training gene), and with *x* counted in the pre-screen release (the early pairs of the base graph).
   - Every pooled estimate without the least reliable screen (the lowest median reliability of G7).
   - θ₁, θ₃ and *B* weighted by reliability, and corrected for attenuation (each gene's contrast divided by the square root of its reliability). Reliability is 1 − 1/(*n*·*v*) from the pseudobulk for every screen, as G7 computes it, clipped to [0.1, 1].
2. **CORUM split (RQ1).** Folds hold out whole CORUM 5.3 human complexes. A gene in several complexes goes to the largest; a gene in none is its own unit. The repeats (20) and null priors are the primary's.
3. **Versions of the RQ3 control** (five repeats, ten draws each):
   - the matched removal with substitutes of the same GO aspect as the removed term;
   - the unmatched removal of the same number of other terms (Amendment 3);
   - the block placebos themselves: the mean benefit over the first ten of the primary's placebo restrictions.
4. **Versions of the registered RQ2 test** (five repeats, ten draws):
   - with the matched removal of Amendment 4 instead of the block-matched control;
   - without the annotations whose reference is the screen's own paper (Replogle et al. 2022, PubMed 35688146; Nadig et al., preprint 39005298 and article 40259084), for θ₂ and *U*;
   - for HepG2 and Jurkat, dated at 2021-12-15 like the Replogle screens;
   - the second dating: the registered release without the annotations all of whose papers are later than the screen, against the matched removal from the annotations with a PubMed id that the restriction keeps. "Later" means a PubMed id at or above the 1st percentile of the ids created on the day after the screen's public date, as in the pilot: 34920475 for the Replogle screens (2021-12-18), and 38706110 for the Nadig screens. For 2024-05-06, PubMed lists 5,033 ids; 28 of them are older records, and the next ids run without a gap from 38706088. The percentile was found with range queries on 2026-12-12.
5. **Cluster-disjoint versions of RQ2 to RQ4.** Five repeats of shuffled cluster-disjoint folds, ten control draws.
6. **Within-gene thinning (RQ4).** Random subsets of 1, 2, 4, 8, 16 and 32 of a held-out gene's terms; the other genes are untouched. Each level is compared with the full set, among the genes that have more terms than the level. There are two repeats of random folds, the threshold is 0.1 and also 0, and the number of genes that fall back to the training mean is reported at each level. The null prior is thinned the same way.
7. **Settings of the neighbour average and propagation.** *k* = 5, 10 and 50; threshold 0, 0.05 and 0.2; and GO terms propagated to their ancestors (is_a and part_of of `go-basic.obo` 2026-05-19, the obo of the release nearest the registered one). Each setting gives *B* and θ₄ from one random-fold repeat, θ₁ from five repeats, and θ₃ from one repeat with ten draws.
8. **Secondary metrics.** The correlation over the 20 genes with the largest |*y* − μ|; the skill after the component along μ is removed from prediction and truth; and retrieval: one minus the normalized rank of the true profile among the fold's held-out genes, 0.5 at chance. Each gives *B*, θ₄, θ₁ and θ₃, at the settings of item 7.
9. **Other predictors.**
   - P1, kernel ridge on the Jaccard kernel (with ones on the diagonal), with the penalty chosen by exact leave-one-out error on the training genes from 0.1, 1, 10, 100 and 1,000.
   - P2, ridge on the spectral embedding of the GO graph. The graph is the released pipeline's: the 20 nearest genes at similarity 0.1 or more, symmetric, over all of the screen's genes. The dimension (8, 16, 32 or 64) and penalty are chosen by leave-one-out on the training genes.
   - Each gives *B*, θ₄, θ₁ (two repeats) and θ₃ (one repeat, five draws), with three null priors, its own null being the same predictor with the prior relabelled.
10. **PC8 beside each screen's RQ2 and RQ3 estimate.** The plantings of PC8 at the screen's own size, made from its own responses: five replicates of each configuration, with one fold repeat, three null draws and ten control draws. Each gives the mean planted contrast, minus the screen's placebo mean, as a share of the screen's margin.
11. **RQ5.** The skill of the neighbour average, P1, P2 and the mean predictor, under the standard evaluation (random folds, registered graph) and the restricted one (cluster-disjoint folds, early pairs of the base graph without phenotype and interaction evidence), with one repeat of each, and the order of the methods under each.

They run on the Mac in two processes at once, items 1 to 5 in one and items 6 to 11 in the other, each in the order above, so that both end well before the deadline. If the calendar does not allow every item, the items still running on 12 December at 22:00 +06 are stopped and reported as cut, in the order above, from the last of each process. Before anything else, item 1 recomputes θ₁, *B* and θ₄ from the primary's per-gene results and compares them with its pooled estimates, as a check that this code reads them as the primary wrote them.

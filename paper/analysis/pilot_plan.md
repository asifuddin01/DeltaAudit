# Blinded pilot: plan

Written on 2026-12-03, **before any pilot code was run**. Its purpose is to set margins and check power for the confirmatory analysis (Stage 3). It is not a test of any hypothesis and reports no estimate of any of the four contrasts.

## Data and scope

- Discovery screen only: Replogle K562 essential, the 1,070 single-gene perturbations of the released pipeline (at least 30 cells). No other screen is read.
- Outcome data of this screen have been seen before (v1.1.0), so the level of skill under a random split is known. What has **not** been seen is any contrast below. The pilot must not reveal them.
- Prior for the pilot: GO, release 2026-08-05 (the local one), all aspects and evidence codes, direct annotations. The archived releases and STRING are not downloaded.

## Fixed settings

- **Predictor (NA):** Jaccard-weighted mean of the responses of the 20 most similar *training* genes, similarity at least 0.1; fallback to the training mean. Ties are broken by a fixed random jitter.
- **Skill:** pspec_r, the Pearson correlation over genes (target gene excluded) of prediction and truth after subtracting the training mean of the same fold; 0 for a constant prediction.
- **Null prior:** genes relabelled at random within quintiles of annotation count; 10 draws, averaged. **Benefit** of a gene = skill with the prior minus mean skill with the null.
- **Splits:** 5 folds. Cluster-disjoint: GO clusters (average linkage on 1 - Jaccard, cut 0.8) assigned whole, largest first, to the smallest fold. Random: the same fold sizes. 5 repeats of each.
- **Matched removal (RQ2, RQ3):** per gene, the same number of randomly chosen annotated terms is removed as the restriction removes; 10 draws, averaged.
- **Inference:** cluster bootstrap over GO clusters, 10,000 resamples, seed 20261203.

## Quantities whose standard errors are computed

| | Contrast (per gene, then mean) |
|---|---|
| RQ1 | benefit under cluster-disjoint folds minus half the benefit under random folds |
| RQ2 (dated version) | benefit of the current graph without the annotations dated after the screen, minus benefit of the current graph after random removal of the same number of annotations that have a PubMed id |
| RQ3 | benefit without phenotype and genetic-interaction evidence (IMP, IGI, HMP, HGI), minus benefit after random removal of the same number of annotations |
| RQ4 | slope of the gene's benefit on log2(1 + number of annotations), and the same slope adjusted for effect size, number of cells and closest training gene |

## Blinding

The code computes the contrasts in memory and prints, saves and returns only their standard errors (and the number of genes and clusters). Means, confidence intervals, p-values and per-gene values of the contrasts are never printed, plotted or written. The only level printed is the mean benefit and skill under the random split, which is already public.

## Decision rules, fixed now

1. **Margin of RQ2 and RQ3.** 5% of the mean benefit under the random split if the equivalence test has at least 90% power at a true difference of zero with the pilot standard error; otherwise 10%. The confirmatory analysis pools several screens, so its standard error should be smaller than the pilot's, but the pilot's is used.
2. **RQ1.** The pilot reports the distance of the retained share from one half that can be detected with 80% power. If it is more than 0.15, the design is changed (more repeats, more screens) before registration.
3. **RQ4.** The pilot reports the slope that can be detected with 80% power, expressed as the difference in benefit between genes at the 10th and 90th percentile of annotation.
4. **If the standard error of any question makes the registered test unable to answer it, it is removed from the confirmatory family, not redefined.**

## Positive and negative controls (run together with the pilot)

They use planted effects of known size and do not involve any real contrast.

- **PC1, proximity.** Synthetic responses on the real genes, real GO similarity and real clusters, with a known share of the covariance explained by cluster membership and the rest by GO similarity. Measures coverage of the confidence interval and the rate of wrong decisions on either side of one half.
- **PC2, hindsight and evidence.** Real K562 responses. A term is planted on a fraction of genes and shared with their three most response-similar genes. The annotated graph with the planted terms is compared with the same graph carrying the same number of terms planted at random. Measures the fraction at which the equivalence test stops concluding "equivalent" and the difference test detects it.
- **PC3, placebo.** The same test with rows flagged at random. The equivalence conclusion should be reached in at least 90% of runs, and the difference test should reject in about 5%.

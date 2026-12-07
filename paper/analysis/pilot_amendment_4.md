# Amendment 4 to the blinded pilot plan

Written on 2026-12-03 after a last reading of the methodology and **before any computation named here that uses a response was run**. No contrast of the study has been looked at. `pilot_plan.md` (SHA-256 `9bbd61fd5218…`) and amendments 1 (`c8f925e9b799…`), 2 (`372b0d836903…`) and 3 (`076e238b4769…`) are not edited. The numbers in "What was found" come from the GO graph of the discovery screen only (no response is used) and were computed before this file was written; they are recomputed by `control_balance.py`.

## What was found

Stage 2 defines a matched control as the unrestricted case reduced until it has "the same density, coverage and training size" as the restricted case. The control of Amendment 3 removes the right *number* of terms per gene but not terms of the right kind.

1. *Rarer terms.* The terms the restrictions remove are shared with few other genes of the screen; a random other term is often a common one ("protein binding" is on 961 of 1,070 genes). Amendment 3's control touches about 80,000 (second dating of RQ2) and 170,000 (RQ3) gene pairs that share a removed term, the restrictions 7,600 and 11,000.
2. *Lost together.* A late paper or a complex entry annotates a group of genes at once, so the group loses the same term together. For a pair of genes that shares a term removed in at least one of them, both lose it in 37% (RQ2) and 11% (RQ3) of cases, against 2% and 3% for the control, which draws independently for each gene.
3. *Fewer neighbours.* Mean number of neighbours with Jaccard ≥ 0.1 is 345 (RQ2) and 364 (RQ3) in the restricted graph and about 315 and 300 in the control.

The control therefore disturbs the graph more than the restriction does, for reasons that have nothing to do with dates or evidence. The contrast is shifted towards "the restriction costs less than its control": equivalence gets easier to conclude and hindsight or restated evidence gets harder to see. The placebo control PC3 could not show this, because its flagged terms were drawn independently as well.

## What is changed (RQ2, both datings, and RQ3)

1. **Matched removal (F).** Per gene, every removed term is replaced by a removal of the *other* term of that gene (a term the restriction keeps, with a PubMed id for the second dating, early for the registered test) whose annotation frequency, the number of the screen's genes with it, is closest on the log scale. Ties are broken by one random order of the terms that is the same for all genes of a draw, so that genes that lose the same term tend to lose the same substitute. Substitutes are not reused within a gene. A gene with too few other terms then loses restricted terms at random until it keeps exactly as many terms as under the restriction. Every gene therefore keeps the same number of terms in both graphs.
2. **Registered test of RQ2.** The later release is the base graph for both arms. Restricted: its gene–term pairs that were already in the release before the screen. Control: the base graph after matched removal of as many of those early pairs. Random thinning of both graphs is dropped: thinning only the later graph at random is the same flaw as in 1 to 3. Nothing is downloaded yet, so this is fixed here and computed at gate G3.
3. **Widening.** Amendment 2 widened the bootstrap by the variance between random removals. The real restrictions remove whole papers, and how the contrast varies from one random set of papers to another is the variance that belongs there. The widening for RQ2 and RQ3 becomes σ², the variance over placebo restrictions of the contrast (below), instead of σ²(1 + 1/R) from the control draws.

## Choice of the control and its criterion

- *Balance (graph only, no outcome):* the control must have the mean number of neighbours with Jaccard ≥ 0.1 within 5% of the restricted graph, and exactly the same number of terms per gene. Candidates examined on the graph: F with the single closest substitute, F with one of the three closest, a version that substitutes the same term for a whole group of genes (no better), removal by random paper dates (worse). The simplest with the best balance, F with the single closest substitute, is adopted before any response is used.
- *Bias and error rate (PC5, below):* a placebo restriction that has the block structure of the real ones and no relation to date or evidence.

## PC5. Block placebo

Each replicate builds a placebo restriction from papers that are *not* restricted, and treats it exactly like the real one.

1. For the second dating of RQ2 and for RQ3: group the removed pairs by their first paper (smallest PubMed id) and take the block sizes.
2. Candidate blocks: for each paper, the pairs supported by that paper alone, all of them kept by the restriction (RQ2: early papers; RQ3: no phenotype or genetic-interaction code).
3. For every real block, in random order, pick at random one of the ten unused candidates that are closest in |log size difference| + |difference of mean log frequency|. Flag its pairs. The union of flagged pairs is the placebo restriction.
4. Contrast: benefit of the placebo restriction minus the mean benefit over ten control draws, for the independent control of Amendment 3 (I) and for F, with the same folds and null priors (one fold repeat, three null draws, as in PC3).
5. 40 replicates per case. The widening uses, for each replicate, the standard deviation over the other 39 replicates of the contrast; the cluster bootstrap uses 2,000 draws.

**Criteria, for F, in both cases:** (a) absolute mean contrast at most 10% of the margin (0.0021); (b) equivalence concluded in at least 90% of replicates; (c) difference rejected in at most 10% of replicates (widened). I is reported beside it, whatever it shows. If (a) fails, the confirmatory contrast is calibrated: the mean contrast over the placebo restrictions of the same screen is subtracted, and the estimate of the placebo mean is part of the resampling. If (b) or (c) fails, the difference statement is dropped from the report (Amendment 2) and the equivalence and loss intervals are kept.

## Other computations, all blinded

- **E7** Balance table (`control_balance.py`): terms removed, gene pairs touched, joint loss, mean number of neighbours, similarity to the 20 nearest genes and overlap of their sets with the unrestricted graph's, for the restricted graph, I and F (10 draws). Graph only.
- **E8** Standard errors of the RQ2 (second dating) and RQ3 contrasts with F (same folds, null priors and matched draws as Amendment 3's E5). Standard errors and counts only.
- **PC3 is repeated** (fourth run) with F: flagged terms at random, as before, 40 replicates, criterion as in Amendment 2.
- The placebo results of the earlier controls are kept and reported.

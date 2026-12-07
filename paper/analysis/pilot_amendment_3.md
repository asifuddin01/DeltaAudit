# Amendment 3 to the blinded pilot plan

Written on 2026-12-03 while the text of the methodology was being reconciled with the code, **before any computation named here was run** and with no outcome of any contrast looked at. `pilot_plan.md` (SHA-256 `9bbd61fd5218…`), `pilot_amendment_1.md` (SHA-256 `c8f925e9b799…`) and `pilot_amendment_2.md` (SHA-256 `372b0d836903…`) are not edited.

## What was found

Stage 2 and the methodology say that the matched control of RQ3 (and of the second dating of RQ2) removes the same number of *other* annotated terms. The pilot's control removed the same number of terms drawn from *all* of the gene's terms, so part of what it removed is the evidence the restriction removes. On the discovery screen, from annotation counts only (no outcome used), the share of the control's pool that is restricted is 13% for the second dating of RQ2 and 12% for RQ3, among the affected genes. The contrast is therefore shrunk towards zero by roughly a sixth (weighting genes by the number of terms they lose), and a shrunken contrast is easier to call equivalent. That favours H2 (second dating) and H3 and would be a fair criticism of the design.

## What is changed (second dating of RQ2, and RQ3)

1. The control removes terms that the restriction *keeps* (and, for the second dating, that have a PubMed id). The restricted terms stay in the control graph. Where a gene has fewer such terms than it loses, all of them are removed; in the discovery screen this concerns 2 genes for the second dating and none for RQ3.
2. The registered RQ2 test (thinned graphs) is not affected. RQ1 and RQ4 have no matched removal.
3. The margins stay as they are. They were set from the standard errors of the piloted control, and the standard error of the corrected control is computed here, blinded, to show that the power is not affected.

## Computations, all blinded

- **E5** Standard errors of the RQ2 (second dating) and RQ3 contrasts with the corrected control (same folds, null priors and 10 matched draws as the pilot) beside the piloted ones; the number of genes with fewer other terms than they lose. Output: standard errors and counts only. No mean, interval or p-value.
- **PC3 is repeated** with the corrected control and the widening of Amendment 2 (40 replicates, one fold repeat, three null draws, ten control removals). In this placebo a random set F of the same size is flagged in each gene and the control removes random terms from outside F. Criterion as before: equivalence in at least 90% of replicates and the difference rejected in at most 10%. If it fails, the test is redesigned again or the difference statement is dropped from the report, as in Amendment 2.
- The placebo results of the piloted control (first run and second run) are kept and reported.

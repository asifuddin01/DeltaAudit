# Amendment 2 to the blinded pilot plan

Written on 2026-12-03 after the first result of PC3 (the RQ2 case) and **before any redesigned test was run**. `pilot_plan.md` (SHA-256 `9bbd61fd5218…`) and `pilot_amendment_1.md` (SHA-256 `c8f925e9b799…`) are not edited. No contrast of the study is used. The PC3 results that triggered this are the placebo contrasts of random removals.

## What PC3 showed

With flagged terms chosen at random (RQ2 case, 40 replicates), equivalence was concluded in all replicates (criterion: at least 90%), and the difference-from-zero test rejected in 5 of 40 (12.5%; criterion: about 5%). The bootstrap standard error of the contrast (0.0015) is smaller than its standard deviation over replicates (0.0018). The cluster bootstrap resamples genes and treats the removal as fixed, so it does not see that the removal itself was drawn at random. The real restriction is not random, but its control is, and the question is whether the restricted graph differs from what a random removal of the same size gives. The variance of a random removal belongs in that comparison.

## What is changed (RQ2 and RQ3 only)

1. The bootstrap distribution of the restricted-minus-control contrast is widened by the between-draw component: a normal variable with variance σ²(1 + 1/R), where σ is the standard deviation over R control removals of the screen-level benefit. This applies to the interval, to the TOST and to any difference-from-zero statement of RQ2 and RQ3. RQ1 and RQ4 have no random removal and are unchanged. The component is conservative for the equivalence test.
2. The matched removal uses 20 random draws (R = 20) in the confirmatory analysis; the pilot used 10.
3. A difference-from-zero statement about RQ2 or RQ3 uses the widened interval. It remains secondary to the equivalence test; the decision rule is not changed (section 3.8).

## Check of the change

PC3 is repeated with the redesigned test: same replicates (40), one repeat of the folds, three null draws and ten control removals per replicate, for RQ2 and RQ3. Criterion as before: equivalence in at least 90% and difference rejected in about 5% (at most 10% of 40 replicates). The first PC3 results are kept (`controls/PC3_first_run.json`) and reported with the new ones. If the redesign still fails, the difference test is dropped from the report for RQ2 and RQ3 (it is not part of any decision) and the equivalence and the loss intervals are kept.

PC2 is not repeated. Its detection rates use the cluster bootstrap without the added component, so they are upper bounds for the redesigned difference test; its equivalence results are not affected by a component of this size relative to the margin.

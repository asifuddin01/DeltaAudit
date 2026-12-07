# Amendment 8 to the blinded pilot plan

Written on 2026-12-05, 23:39 +06, after Amendment 7 (`a33a065821b1…`) and PC7, and **before PC8 was run**. The plan and amendments 1 to 7 are not edited. No contrast of the study has been looked at. It answers an outside review of the methodology (dated 2026-12-04), whose author has since joined the study as a co-author. The author accepted the review's plan on 2026-12-05 and asked for this amendment and the rerun ("yes do it").

## What triggered it

Three faults of Amendment 7, found by the review and confirmed in the code and in `controls/PC7.json`:

1. **The level.** PC7 scored equivalence by two one-sided tests at 5%, a 90% interval (`ALPHA = 0.05` in `positive_controls.py`), not at the decision level of section 3.8 (98.75%, simultaneous). At the decision level the same replicates would conclude equivalence far less often.
2. **The question.** Rule 1 of Amendment 7 asked how often equivalence is concluded under planted hindsight. Where the planted contrast lies inside the margin, concluding equivalence is the correct answer, so that rate measures precision, not whether the test can detect hindsight. A gate has to ask whether hindsight of the real size can lie beyond the margin at all.
3. **The planting.** PC7 planted new terms only. Late annotations often attach an existing term, such as a complex, which links a gene to many others at once and reaches the neighbour threshold more easily: for two genes of 16 terms that share two, the Jaccard index is 0.067; one new shared term lifts it to 0.097, one existing term copied to 0.100.

## Rule G8, rewritten (replaces rule 1 of Amendment 7)

An equivalence question (the registered RQ2 test, RQ3) stays in the confirmatory family only if, for at least one planting kind and configuration of PC8, at the real size of its restriction:

- (a) the mean planted contrast lies beyond the margin (its absolute value exceeds the margin), and
- (b) under that planting, the decision rule of section 3.8 concludes equivalence in at most 10% of 100 replicates.

Otherwise the question is reported as an estimate with its simultaneous interval, beside the PC8 bound (the largest absolute mean planted contrast over kinds and configurations) and as a share of that bound; neither its hypothesis nor its rival is claimed. The questions that stay keep the level of section 3.8.

## PC8: planted hindsight at the decision level, with new and with copied terms

As PC7 (base graph; planted graph; restricted graph = base graph; control = the matched removal F from the planted graph with the planted pairs as the restricted ones, ten draws; for RQ2 drawing only on terms with a PubMed id; one fold repeat; three null draws; widened by the spread of PC5 (F) for the same restriction; RQ3 calibrated by PC5's mean, as the analysis will be), with these changes.

1. **Two planting kinds.** *New terms*: PC7's planting, m = 1, 3 or 10 new terms per planted gene, each shared with its three most response-similar genes (4m pairs per planted gene). *Copied terms*: m = 3 or 10 existing terms per planted gene that it does not have, taken from its most response-similar gene (then the second and the third, if those run out), the least frequent first, ties broken at random (m pairs per planted gene). In both kinds the planted pairs match the restriction's number of pairs.
2. **The decision level.** Each replicate is decided by the rule of section 3.8 at 98.75%. The interval is the estimate ± t·s, with s² the bootstrap variance plus σ²(1 + 1/P) (σ the PC5 spread, P = 20 placebos), and t the 98.75% quantile of Student's t with Satterthwaite's degrees of freedom (P − 1 for the placebo part, the number of clusters − 1 for the bootstrap part). The decision is "inside" if the interval lies within ±margin, "above" or "below" if it lies wholly beyond it, and otherwise "undecided". Recorded beside it for every replicate: the 98.75% percentile interval of the widened bootstrap (the rule as written before the review) and PC7's scoring (two one-sided tests at 5%), so that both scorings are reported.
3. **Replicates.** 20 replicates for every configuration. A configuration whose mean planted contrast lies beyond the margin after 20 replicates is extended to 100, with the seeds continuing, and (b) is judged on the 100. Each rate is reported with its exact 95% interval.
4. **Sizes.** Now: the discovery screen's restrictions of PC7 (the second dating of RQ2, 440 pairs; RQ3, 1,160 pairs). At gate G3, before any confirmatory outcome is opened, PC8 is run at each confirmatory screen's own restriction sizes (the archived restriction of RQ2, and RQ3), computed from the graphs and gene lists alone and expressed as pairs per gene of the discovery screen. A question is decided at its pooled size: if (a) fails at the largest screen's size, it fails; if (a) and (b) hold at the smallest screen's size, they hold; otherwise PC8 is run at every screen's size, and the equal-weight mean of the planted contrasts decides (a).
5. **The second dating of RQ2** stays secondary: its PC8 result is reported as the design's sensitivity and decides nothing, as in Amendment 7.

## What this changes now

- RQ3's place in the family is decided by PC8 (the discovery size now, the confirmatory sizes at G3). It returns to the family only if planting of either kind meets (a) and (b).
- The registered RQ2 test is decided at G3 by the same rule.
- PC7 is reported with both scorings; rule 1 of Amendment 7 is no longer used.
- Section 3.8 adopts the same interval (t quantiles with Satterthwaite's degrees of freedom) for the analysis itself before registration, so that the control and the analysis decide alike.

## Code, tests first

`provenance.py` gains `widened_t_interval` and `decide_interval`; `positive_controls.py` gains `planted_copies` and `pc8`. Each gets a unit test written before it.

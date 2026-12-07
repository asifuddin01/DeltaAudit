# Amendment 7 to the blinded pilot plan

Written on 2026-12-03, 22:21 +06, after Amendment 6 (`02f74da5baf5…`) and its computations E9 and E10, and **before PC7 was run**. The plan and amendments 1 (`c8f925e9b799…`), 2 (`372b0d836903…`), 3 (`076e238b4769…`), 4 (`0fd17f66740b…`), 5 (`e56dd53a2b67…`) and 6 are not edited. No contrast of the study has been looked at. The author delegated the decisions of section 3.16 of the methodology to the assistant on 2026-12-03 ("for the step 2 first see whats best then finish it"); this amendment belongs to decision 1, whether to accept the methodology.

## What triggered it

PC6 and E9 suggest that, at the size of the real restrictions, even knowledge built from the outcome moves the contrast by less than the margin: in the PC6 cells whose own-term removal is closest to the real restrictions, by 5% to 50% of the margin, with equivalence concluded in 75% to 100% of replicates. If that holds, the equivalence tests of RQ2 and RQ3 cannot fail at the real scale, and a confirmed H2 or H3 would follow from the size of the restriction rather than from the data. A test that cannot fail does not belong in a confirmatory family. PC6 cannot settle this, because its cells were not matched to the real sizes.

## PC7: planted hindsight of the real restriction's size

For each restriction of the discovery screen: the second dating of RQ2 (440 gene–term pairs removed, on 229 genes) and RQ3 (1,160 pairs on 424 genes).

1. **Base graph:** the graph that the restriction keeps (RQ2: terms with an early or undatable row; RQ3: terms with a row outside IMP, IGI, HMP and HGI).
2. **Planted graph:** the base graph with PC6's planting (every planted term on a gene and its three most response-similar genes), with m = 1, 3 or 10 terms per planted gene, on round(P / 4m) planted genes, so that the planted pairs (4m per planted gene) match the restriction's P pairs.
3. **Restricted graph:** the base graph. **Control:** the matched removal F from the planted graph, with the planted terms as the restricted ones (ten draws), drawing for RQ2 only on terms with a PubMed id, as the real control does.
4. **Contrast:** benefit of the restricted graph minus the mean benefit of the control draws; one fold repeat, three null draws, 20 replicates per configuration, planting seeds as in PC6. Widened by the spread of PC5 (F) for the same restriction; for RQ3, calibrated by PC5's RQ3 mean, as the analysis will be (Amendment 6). Equivalence by TOST at the 5% margin and the difference by the 95% interval, as in the other controls.

## Rule, fixed now

1. A question's equivalence test **can fail at the real scale** if, in at least one of the three configurations, equivalence is concluded in at most 10% of the replicates.
2. If it can fail, the question stays in the confirmatory family as planned.
3. If it cannot, the question leaves the confirmatory family before any confirmatory outcome is opened. It is reported as an estimate with its simultaneous interval, beside the bound from PC7 (the largest mean planted contrast over the configurations, as a share of the margin), and neither its hypothesis nor its rival is claimed. The questions that stay keep the level of section 3.8.
4. The rule decides RQ3 now. The second dating of RQ2 is secondary; its PC7 result is reported as the design's sensitivity and decides nothing. For the registered RQ2 test, PC7 is run at gate G3 on the discovery screen, with the number of pairs that the archived restriction removes, and the same rule decides there.
5. In every confirmatory screen the size of each restriction (pairs, genes, terms per gene and E9's share of own terms removed) is computed from the graph alone and reported beside the result.

## Code, tests first

`positive_controls.py` gains `pc7` and a helper that turns a number of pairs into a planted fraction, with a unit test written before it.

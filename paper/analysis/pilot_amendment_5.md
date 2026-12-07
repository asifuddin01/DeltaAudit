# Amendment 5 to the blinded pilot plan

Written on 2026-12-03 while PC5 of Amendment 4 was running and **before PC6 was run**. The plan and amendments 1 (`c8f925e9b799…`), 2 (`372b0d836903…`), 3 (`076e238b4769…`) and 4 (`0fd17f66740b…`) are not edited. No contrast of the study has been looked at. The progress lines of the first eight replicates of PC5 (RQ2 case) had been printed and seen.

## Two corrections to Amendment 4's reasoning

1. Amendment 4 says the unmatched control is "shifted towards the restriction costs less than its control", because it touches many more gene pairs. That is a conjecture from the graph; how much a removed term matters to the benefit also depends on which neighbours it changes. PC5 measures the direction. The text reports what PC5 shows and does not repeat the conjecture.
2. Amendment 4 replaces the independent control because it fails Stage 2's own definition of a matched control ("the same density"). That reason does not depend on the direction of any bias.

## PC6. Planted hindsight through the actual control

PC2 compares a graph with planted terms of hindsight with a graph that has the same number of terms planted at random. The confirmatory test does something else: it removes the late terms and compares with a matched removal of other terms. PC6 checks that the same planted hindsight is detected by that test.

1. Base graph: the early terms of the discovery screen, as in PC2. Planted: the terms of PC2 (1, 3 or 10 terms on 5%, 20% or 40% of the genes, each shared with the three genes whose responses are most similar), all of them labelled late.
2. Restricted graph: the base graph. Control: F, drawn from the planted graph with the planted terms as the restricted ones (ten draws).
3. Contrast: benefit of the restricted graph minus the mean benefit of the control draws, one fold repeat, three null draws, 20 replicates per cell, the same planting seeds as PC2. The bootstrap distribution is widened by the standard deviation between placebo replicates of PC5, control F, RQ2 case.
4. The cell with ten terms on 40% of the genes is the criterion: the difference is detected in every replicate and equivalence is concluded in none. The other cells are reported as a detection curve next to PC2's. Where PC5 showed a bias of more than 10% of the margin, the contrast of PC6 is calibrated in the same way as the confirmatory one.

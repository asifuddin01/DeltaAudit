# Amendment 10 to the blinded pilot plan

Written on 2026-12-07, 14:45 +06, after Amendment 9 (`488075cb2930…`), and **before any contrast with the control it defines was computed**. The plan and amendments 1 to 9 are not edited. No contrast of the study has been looked at. The author chose this control on a choice card at 14:4x +06 ("Block-matched control").

## What triggered it

A dry run of the gate code on the discovery screen, graph only (`gates_dry_run.py`, `rq2_archive_balance.py`; no response read):

- The registered RQ2 test (base: the last old-layout release, 2026-05-19; early: already in the 2021-12-15 release) removes 5,386 of the discovery screen's 20,299 gene–term pairs (27%), 999 of 1,070 genes lose one. 2,208 of the removed pairs have no PubMed id, and 1,731 rest on electronic annotation alone.
- Its matched removal (term by term, Amendment 4) leaves 22% fewer gene pairs at the neighbour threshold than the restricted graph (153,464 against 197,149, mean of 5 draws), far outside the 5% of gate G10. The matched removal works for the second dating of RQ2 and for RQ3 (−1.8% and −0.8%), which remove 2% and 6% of the pairs; at a quarter of the graph, removing terms gene by gene breaks the sharing between genes that the restriction, which removes whole papers and sources, keeps.
- The registered fallback of G10, the block placebo keyed by paper (section 3.10), puts the 2,208 pairs without a paper into one block that no paper can copy, and so removes only 2,557 pairs on average (47% of the restriction).

## The control of the registered RQ2 test (replaces the matched removal there)

**Block-matched removal.** Every gene–term pair of the base graph is keyed by its reference: its smallest PubMed id if one of its rows has one, otherwise its smallest other reference (a GO_REF identifier, which names the source of electronic and other paperless annotation). The late pairs form the real blocks, by reference. The candidates are the early pairs whose rows all carry the same reference, grouped by that reference. For each real block, in a random order, unused candidate blocks are added until the block's number of pairs is reached: each time the candidate nearest in shape (the logarithm of the pairs still needed, and the real block's mean logarithm of annotation frequency), drawn at random among the ten nearest, and never one with more pairs than are still needed; when none fits, the block is left short. The control is the base graph without the chosen early pairs; it keeps the late pairs. Twenty draws are averaged.

On the discovery screen (graph only, the gate code's dry run, mean of 20 draws; `gates/dry_run_discovery.json`) it removes 5,360 pairs (−0.5%) and leaves 196,780 neighbour pairs (−0.2% against the restricted graph); a first prototype, keyed by the alphabetically first reference, gave +2.0% and −1.1% (`rq2_archive_balance.json`). Unlike the matched removal, it does not keep each gene's number of terms; it keeps the amount and the structure of the loss.

**Gate G10 for this control** checks both: the pairs removed and the neighbour pairs each within 5% of the restriction's. A screen where either misses is reported and leaves the pooled RQ2 decision, as at G2; if every screen misses, RQ2 leaves the family.

**Block placebos of the registered test** (calibration and spread, section 3.8, and G3) are made the same way: early blocks keyed by reference, filled to the sizes of the real blocks, each compared with its own block-matched removal from the remaining early pairs.

**PC8 at G3 for the registered test.** Planted pairs form blocks as a paper would: a new term with its four genes is one block; the terms copied to one gene are one block. The control is the block-matched removal of early pairs against those blocks.

**The same control** serves the rewinding curve and the placebo date, which are built like the registered test.

**Unchanged.** The second dating of RQ2 and RQ3 keep the matched removal (Amendment 4). The matched removal of the registered test is computed as a declared sensitivity, and so is θ₂ without the genes that have no early pair (they have no terms in the restricted graph and keep their late ones in the control).

## Code, tests first

`archive.reference_key`; `provenance.blocks_by_reference` and `provenance.block_matched`; `gates` uses them in G10 and G3. Each gets a unit test written before it.

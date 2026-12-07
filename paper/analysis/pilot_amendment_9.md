# Amendment 9 to the blinded pilot plan

Written on 2026-12-06, 17:50 +06, after Amendment 8 (`96af053a51fa…`) and PC8, and **before the check it describes was run**. The plan and amendments 1 to 8 are not edited. No contrast of the study has been looked at.

## What triggered it

On 2026-12-05 the author decided that the response of every confirmatory screen is a pseudobulk of gem-group z-normalized expression: the authors' own for RPE1 and the genome-wide K562 screen, ours, made the same way, for HepG2 and Jurkat (section 3.2). The numbers on which the design rests (the benefit *B* = 0.4197 and the margin δ*B* = 0.021, the standard errors of section 3.9, the spread of PC5, PC8) were computed on GEARS's log-normalized responses of the discovery screen over its 5,000 genes. Section 3.2 promises that whether the margin holds on the z-normalized scale is checked, before registration, on the authors' z-normalized pseudobulk of the discovery screen. This amendment fixes how.

## What is computed (`scale_check.py`, discovery screen only)

- **Genes.** The pilot's 1,070 genes. Each is matched to its row of the authors' table (`K562_essential_normalized_bulk_01.h5ad`) by the rule that reproduces GEARS's 1,092 perturbations exactly (`gene_rule.json`): every one of them has exactly one row with more than 50 changed genes, more than 25 cells and a measured knockdown of more than 30%.
- **Responses.** *y*_log: the pilot's (GEARS, 5,000 genes). *y*_z: those rows of the authors' file, over all of its measured genes; a measured gene with a value that is not finite in any of the 1,070 rows is dropped, and the number dropped is reported. The target gene is left out of each perturbation's metric by its symbol, as in the pilot.
- **Settings.** As the pilot (`pilot.py`): the registered GO release, its clusters, *k* = 20, τ = 0.1, five fold repeats, ten null permutations within quintiles of annotation, ten random-removal draws per repeat, a cluster bootstrap of 10,000, seed 20261203. Both scales use the same folds, permutations and draws.
- **What leaves the code.** For each scale: *B* under random folds and its cluster-bootstrap standard error; the standard errors of θ₁ (RQ1), of the pilot's second dating of RQ2, of RQ3 and of the two RQ4 slopes; each standard error divided by the margin δ*B* of its own scale; and the ratio of the two scales. *B* is not a contrast, and its log-scale value is public since v1.1.0. The contrasts stay in memory, as in the pilot.

## Rules, fixed now

1. The margin keeps its definition on either scale: δ = 0.05 of *B* estimated in the same data (section 3.8). No benefit or margin of the log scale is carried into the confirmatory analysis.
2. Gate G4 uses *B*_z of this check in place of 0.420.
3. Gate G3 is computed on the z-normalized pseudobulk of the discovery screen: the standard error of the archived-release RQ2 contrast with its block placebos, and PC8 at the confirmatory sizes. Their log-scale values are reported beside them.
4. The design **holds** on the z scale if the 95% interval of *B*_z excludes zero and, for RQ2 and RQ3, the standard error divided by the margin on the z scale is at most 1.25 times its value on the log scale. Where the ratio is larger, the power statements of section 3.9 for that question are recomputed on the z scale and reported, and its gate decides with the z-scale values as rule 3 says; nothing else changes. If the interval of *B*_z includes zero, no confirmatory analysis begins and the authors decide.
5. PC1 to PC7 are not rerun on the z scale: they check the method on the discovery screen's log scale, and this is stated as a limitation. PC8 is rerun on the z scale at G3 (rule 3).

## Code, tests first

`scale_check.py` gains `rows_for_nodes` (each discovery gene to its single strong row) and `finite_columns`; each gets a unit test written before it.

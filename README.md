# DeltaAudit

**What the metric hides: predicting unseen gene knockdowns**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24752503.svg)](https://doi.org/10.5281/zenodo.24752503)

A pre-registered, leakage-checked audit of perturbation-response prediction on held-out CRISPRi knockdowns (Replogle et al. K562 essential), plus a controlled test of whether a gene-graph prior helps because of its biological content.

The finding that simple baselines rival deep models is from Ahlmann-Eltze, Huber and Anders (*Nat Methods*), and the perturbation-specific metric follows Systema (Viñas Torné et al., *Nat Biotechnol*). This repo recomputes both and adds the graph-prior test.

## Quick start

```bash
git clone https://github.com/asifuddin01/DeltaAudit.git && cd DeltaAudit
make env     # uv sync from the lockfile
make all     # download + verify + preprocess + fit + evaluate + report; skips up-to-date fits
make test
make tiny    # whole pipeline on the synthetic fixture
```

Needs [uv](https://docs.astral.sh/uv/). Raw data are downloaded from Harvard Dataverse and the GO release archive, and pinned by SHA-256 (`data/SOURCES.md`).

## Results

Filled in by `make report` from `results/summary/`. No number is typed by hand.

<!-- results:start -->

Held-out knockdowns, Replogle K562 essential, common support (n = 406). Mean [95% CI]; raw_r is the usual headline, pspec_r subtracts the average effect first.

| Model | raw_r | pspec_r | mse | centroid_acc | pds |
|---|---|---|---|---|---|
| B0 no change | 0.000 [0.000, 0.000] | 0.055 [0.024, 0.085] | 0.0081 [0.0075, 0.0087] | 0.012 [0.002, 0.025] | 0.490 [0.462, 0.519] |
| B1 train mean | 0.401 [0.384, 0.419] | 0.000 [0.000, 0.000] | 0.0068 [0.0063, 0.0073] | 0.017 [0.005, 0.030] | 0.487 [0.458, 0.517] |
| B2 ridge-linear | 0.443 [0.422, 0.464] | 0.191 [0.162, 0.221] | 0.0063 [0.0059, 0.0068] | 0.030 [0.015, 0.047] | 0.409 [0.380, 0.439] |
| B2-GO linear + GO | 0.505 [0.482, 0.528] | 0.423 [0.395, 0.452] | 0.0057 [0.0052, 0.0062] | 0.086 [0.059, 0.113] | 0.351 [0.322, 0.381] |
| B3 kNN-GO | 0.554 [0.530, 0.579] | 0.421 [0.392, 0.451] | 0.0049 [0.0046, 0.0054] | 0.131 [0.099, 0.163] | 0.256 [0.231, 0.283] |
| M1 MLP, no prior | 0.411 [0.389, 0.433] | 0.188 [0.161, 0.215] | 0.0073 [0.0068, 0.0080] | 0.055 [0.035, 0.076] | 0.393 [0.364, 0.422] |
| M2 GNN + GO | 0.527 [0.500, 0.552] | 0.406 [0.376, 0.436] | 0.0061 [0.0051, 0.0077] | 0.118 [0.089, 0.150] | 0.260 [0.234, 0.287] |
| M3 GNN + shuffled GO | 0.406 [0.387, 0.425] | 0.094 [0.073, 0.116] | 0.0085 [0.0069, 0.0109] | 0.022 [0.012, 0.034] | 0.458 [0.431, 0.486] |
| M3b GNN + rewired GO | 0.421 [0.400, 0.442] | 0.117 [0.091, 0.143] | 0.0071 [0.0062, 0.0084] | 0.027 [0.012, 0.043] | 0.443 [0.414, 0.473] |

Pre-registered comparisons (paired bootstrap over held-out perturbations, Holm-corrected):

| # | Comparison | Metric | n | mean d [CI] | p | p Holm | p Wilcoxon | median d | share d > 0 |
|---|---|---|---|---|---|---|---|---|---|
| C1 | M2 vs B1 | raw_r | 406 | +0.125 [+0.105, +0.145] | 0.0001 | 0.0006 | 4.6e-28 | +0.115 | 0.73 |
| C2 | B2 vs B1 | pspec_r | 406 | +0.191 [+0.162, +0.221] | 0.0001 | 0.0006 | 3.4e-27 | +0.162 | 0.72 |
| C3 | M1 vs B2 | pspec_r | 406 | -0.003 [-0.026, +0.019] | 0.79 | 0.79 | 0.86 | -0.005 | 0.49 |
| C4 | M2 vs M1 | pspec_r | 406 | +0.218 [+0.189, +0.246] | 0.0001 | 0.0006 | 4.2e-39 | +0.179 | 0.81 |
| C5 | M2 vs M3 | pspec_r | 406 | +0.312 [+0.283, +0.340] | 0.0001 | 0.0006 | 4.5e-53 | +0.278 | 0.88 |
| C6 | B2-GO vs B2 | pspec_r | 406 | +0.232 [+0.204, +0.259] | 0.0001 | 0.0006 | 1.4e-41 | +0.183 | 0.84 |

The same comparisons over all 1,070 knockdowns (registered secondary set). B2 cannot represent 664 of the targets and falls back to the train mean there, which affects C2, C3 and C6:

| # | Comparison | Metric | n | mean d [CI] | p | p Holm | p Wilcoxon | median d | share d > 0 |
|---|---|---|---|---|---|---|---|---|---|
| C1 | M2 vs B1 | raw_r | 1070 | +0.150 [+0.139, +0.161] | 0.0001 | 0.0006 | 1.3e-95 | +0.152 | 0.78 |
| C2 | B2 vs B1 | pspec_r | 1070 | +0.073 [+0.060, +0.085] | 0.0001 | 0.0006 | 3.4e-27 | +0.000 | 0.27 |
| C3 | M1 vs B2 | pspec_r | 1070 | +0.030 [+0.017, +0.043] | 0.0001 | 0.0006 | 8.4e-09 | +0.046 | 0.59 |
| C4 | M2 vs M1 | pspec_r | 1070 | +0.332 [+0.311, +0.354] | 0.0001 | 0.0006 | 5e-125 | +0.280 | 0.85 |
| C5 | M2 vs M3 | pspec_r | 1070 | +0.389 [+0.369, +0.409] | 0.0001 | 0.0006 | 1.2e-150 | +0.356 | 0.91 |
| C6 | B2-GO vs B2 | pspec_r | 1070 | +0.377 [+0.358, +0.395] | 0.0001 | 0.0006 | 9.2e-146 | +0.366 | 0.89 |

- **H1 not supported:** the train mean scores raw_r 0.401 while knowing nothing about the gene, but the best learned model beats it by 0.125, more than the registered margin of 0.05.
- **H2 supported:** ridge-linear has specific skill, at 37% of the noise ceiling.
- **H3 stands:** an MLP without a prior adds nothing over ridge-linear on common support.
- **H4a and H4b supported:** the GO graph helps, and its gene labels are what helps. A plain average over GO neighbours scores at least as high as the GNN. An exploratory refit with a higher epoch cap does not change that.
- **Replication on Norman (CRISPRa) is fragile.** See the write-up, including deviations and limitations.

![Headline and perturbation-specific scores](reports/figures/fig2_headline_replogle_k562.png)

Full write-up: [reports/writeup.md](reports/writeup.md). Pre-registration: [reports/preregistration.md](reports/preregistration.md). Decision log: [docs/DECISIONS.md](docs/DECISIONS.md).

<!-- results:end -->

## Layout

- `configs/`: datasets, models, evaluation (frozen at the `prereg` tag), secondary analyses, ladder
- `src/deltaaudit/`: the package and the `deltaaudit` CLI
- `results/summary/`: every number in the write-up
- `reports/`: pre-registration, write-up, site post, figures, templates
- `docs/DECISIONS.md`: running log of decisions, corrections and deviations

## Cite

Uddin, Md Asif. *DeltaAudit: What the metric hides: predicting unseen gene knockdowns.* Zenodo. [doi for all versions](https://doi.org/10.5281/zenodo.24752503); the page lists a doi for each version.

## Licence

The code is under the MIT licence (`LICENSE`). The data keep their own licences; see `data/SOURCES.md` for those and for the citations.

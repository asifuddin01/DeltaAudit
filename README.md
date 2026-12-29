# DeltaAudit

**What the metric hides: predicting unseen gene knockdowns**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24752503.svg)](https://doi.org/10.5281/zenodo.24752503)

A pre-registered, leakage-checked audit of perturbation-response prediction on held-out CRISPRi knockdowns (Replogle et al. K562 essential), plus a controlled test of whether a gene-graph prior helps because of its biological content.

The finding that simple baselines rival deep models is from Ahlmann-Eltze, Huber and Anders (*Nat Methods*), and the perturbation-specific metric follows Systema (Viñas Torné et al., *Nat Biotechnol*). This repo recomputes both and repeats, pre-registered and on a perturbation-specific metric, the shuffled-graph control that earlier work used (TxPert and others; see the caveats below).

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

## Caveats added after release

Added in December 2026, after a structured review of the literature for the follow-up study; the results above are unchanged.

1. **The shuffled-graph test is not new in kind.** Rewired, permuted or random graphs were used before, by TxPert (Wenkel et al., 2026), Ni et al. (2027, degree-matched), scLong (Bai et al., 2026) and GeneGeoFlow (Li et al., 2026). The label-permutation and rewired nulls here are a pre-registered replication on a perturbation-specific metric.
2. **The neighbour average matching the network is not new.** Fawkes et al. (2026) reported it first, on four cell lines.
3. **Pre-registration is not a first** in this field (Shoeibi and Yousefi, 2026; Weidener et al., 2026).
4. **raw_r is exposed to shared-control inflation** (Nicol et al., 2026). pspec_r is not exposed to control noise for predictions that are weighted means of training responses, because the control cancels in both prediction and truth; it does share the training mean between prediction and truth, which is why the no-change baseline scores above zero on it.
5. **The split-half ceiling is not simply conservative.** It is conservative with respect to cell number, but shared clones push the other way (Huang, 2026), so the direction of the net bias is not known here.
6. **Random splits leave near-duplicates in training.** Most held-out genes share a GO cluster with a training gene, so scores under random splits partly measure interpolation within known complexes. The follow-up study tests this directly (RQ1).
7. **The GO graph is later than both screens.** The release used (August 2026) postdates the Norman (2019) and Replogle (2021) screens, so it may contain knowledge learned from them. The follow-up study tests whether that matters (RQ2).

References:

- Wenkel F, et al. TxPert: using multiple knowledge graphs for prediction of transcriptomic perturbation effects. *Nat Biotechnol* (2026). [doi](https://doi.org/10.1038/s41587-026-03113-4)
- Ni J, et al. Benchmarking biological knowledge-graph priors against single-cell foundation models for Perturb-seq prediction. *Comput Biol Chem* (2027). [doi](https://doi.org/10.1016/j.compbiolchem.2026.109480)
- Bai D, et al. scLong: a billion-parameter foundation model for capturing long-range gene context in single-cell transcriptomics. *Nat Commun* (2026). [doi](https://doi.org/10.1038/s41467-026-69102-y)
- Li Q, et al. Control-anchored residual flow matching conditioned on gene geometry for virtual cell perturbation modeling. arXiv (2026). [arXiv](https://arxiv.org/abs/2608.06824)
- Fawkes J, et al. Knowledge graphs and reasoning LLMs for finding simple yet effective transcriptomic perturbation predictors. arXiv (2026). [arXiv](https://arxiv.org/abs/2606.08816)
- Shoeibi M, Yousefi N. Can we trust in-distribution success? Locked evaluation reveals transfer failure and sampling-depth entanglement in CRISPRi perturbation prediction. arXiv (2026). [arXiv](https://arxiv.org/abs/2608.00152)
- Weidener L, et al. VCBench: a multi-dimensional benchmark for single-cell foundation models. bioRxiv (2026). [doi](https://doi.org/10.64898/2026.06.18.733146)
- Nicol PB, et al. Spurious correlation inflates performance in single-cell perturbation prediction. bioRxiv (2026). [doi](https://doi.org/10.64898/2026.05.07.723486)
- Huang X. Shared clones make random cell halves look reproducible in pooled screens. arXiv (2026). [arXiv](https://arxiv.org/abs/2610.32962)

## Platform and a known numerical problem

The study was developed, run and reproduced on macOS (Apple M1, Python `3.11`). On Linux, continuous integration fails one test: `tests/test_confirmatory.py::test_whole_run_on_a_synthetic_world_is_deterministic` raises `numpy.linalg.LinAlgError: Singular matrix` from `np.linalg.solve` inside `pooled_slopes` (`paper/analysis/confirmatory.py`). Every other test passes on both platforms. That test is marked expected-to-fail on Linux, with the reason written into the test itself.

**This is not a platform preference, and macOS is not the one that is right.** Instrumenting the failing synthetic run on macOS shows that the matrices passed to `np.linalg.solve` are finite but severely ill-conditioned: a few of the cluster-bootstrap matrices have a condition number past `1e12`, and the worst is near `1e18`. At that conditioning a double-precision solution carries no correct digits. macOS inverts those systems without complaint and returns the result into the theta_4 bootstrap; Linux refuses them. The Linux failure is the accurate report.

What this does and does not touch, as currently established:

- It is a property of the cluster bootstrap for theta_4 (RQ4, attention). No other estimand uses this code path.
- It was measured on the synthetic world of the test, whose screens are far smaller than the real ones. **The real screens have since been checked and are clean.** Rebuilding the real theta_4 design matrices and every cluster-bootstrap system for all four screens gives no non-finite system and a worst condition number of about `6.9e4`, far below the level at which double precision loses its digits. The reported theta_4 null is not a numerical artefact.
- The registered results were produced and reproduced on macOS, and `primary.json` is byte-identical across two independent runs (`paper/analysis/results/reproduction.json`).
- `paper/analysis/confirmatory.py` is registered and hashed in the second registration step. It has **not** been changed to make the test pass; any change to it is a deviation and will be logged before it is made. The test file is not part of that hashed manifest, which is why the mark sits there and not in the analysis code.

Logged in `docs/DECISIONS.md` (`2026-12-30`).

## Layout

- `configs/`: datasets, models, evaluation (frozen at the `prereg` tag), secondary analyses, ladder
- `src/deltaaudit/`: the package and the `deltaaudit` CLI
- `results/summary/`: every number in the write-up
- `reports/`: pre-registration, write-up, site post, figures, templates
- `docs/DECISIONS.md`: running log of decisions, corrections and deviations
- `paper/`: the plan of a follow-up study of whether a knowledge prior's benefit depends on the provenance of its knowledge (when it was recorded, on what evidence, about how well-studied genes, and how close the test genes are to the training genes), registered in two steps, each a release of this repository archived by Zenodo, before any of its confirmatory data are opened; see `paper/03_methodology.md`

## Cite

Uddin, Md. Asif. *DeltaAudit: What the metric hides: predicting unseen gene knockdowns.* Zenodo. [doi for all versions](https://doi.org/10.5281/zenodo.24752503); the page lists a doi for each version.

## Licence

The code is under the MIT licence (`LICENSE`). The data keep their own licences; see `data/SOURCES.md` for those and for the citations.

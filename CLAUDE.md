# CLAUDE.md — standing rules for this repo

Project: **DeltaAudit**. The repo, Python package and CLI are all named `deltaaudit`.
Write-up title (fixed, do not change): *What the metric hides: predicting unseen gene knockdowns*.
The full plan is in `BUILD_GUIDE.md`. Read it before starting work, and work through its phases (Part H) in order.

## Where we are
Keep this block updated at the end of every session:
- Current phase: all phases done; released as `v1.0`, `v1.0.1` (DOI 10.5281/zenodo.24752504), `v1.1.0`, `v1.2.0` (registration step 1, 10.5281/zenodo.24967590), `v1.2.1` (step 2, 10.5281/zenodo.24993082) and `v1.3.0` (the finished follow-up study, 10.5281/zenodo.25427377) (all versions 10.5281/zenodo.24752503; a new GitHub release is archived by Zenodo automatically; MIT licence, `.zenodo.json`; ladder rung names kept by the user 2026-12-02). Do not bump the package version: pyproject's version is written into `uv.lock`, which is frozen by the prereg. `make report` renders reports/writeup.md, reports/site_post.md, the README results block and Figs 1–6 from results/summary (templates: `reports/*_template.md`; prose is guarded by `render.check_claims`, so a changed result stops the render). Design facts: results/summary/study.json. Fresh clone (2026-12-02, M1/MPS): `make env && make all && make test` in 36 min with real downloads; results/summary byte-identical. `make all` rewrites data/cards/*.json (their manifest holds git SHA and time). VCC, M4, GEARS-on-Colab, the Colab notebook and `import-results` not done (optional). `prereg` tag = 8f96e03; scoring commands call `require_prereg`.
- Last green commit: `main` at the DOI commit after `v1.3.0` (see `git log`); `prereg-step1` points at the same commit. `backup/prereg-step1-before-redact` is local only and **must never be pushed** (it still holds third-party e-mail addresses)
- **The follow-up study is finished and released** (2026-12-20). The manuscript (`paper/src/05_manuscript.tex`, 27 pages) and its two supporting documents (S1 Text, the REFORMS checklist, 4 pages; S2 Text, every gate, control and amendment, 3 pages) are committed, as are the primary analysis, the eleven secondary analyses, the post hoc check, the provenance card and the gate outputs. Both authors approved draft 8 on 2026-12-20; draft 9 adds only the version DOI. `python3 paper/build.py` renders everything from `paper/src/`, data files and checked references, and stops if a control result no longer supports the prose (`check_claims`); **edit the sources, never the rendered files**, and note that it deliberately does **not** re-render the four registered documents (`REGISTERED` in `build.py`), whose reference lists would otherwise drift from the v1.2.1 deposit. TeX is not installed on the Mac: compile through the cloud container (`cs-bridge latex build <dir>/main.tex xelatex`). Only standard errors of the design-screen contrasts ever leave the analysis code: keep it that way.
- **Reproduced from a clean copy before submission** (2026-12-19, clone at `1a5e16e`): `primary.json` byte-identical, 96/96 result files and 3/3 rewritten gate files identical, 244 tests passed, and 22/22 registered input checksums verified once `data/processed/replogle_k562/*.parquet` were rebuilt from the pinned raw h5ad (a clone has no `data/processed`; that first failed pass is why `all_reproduced` stays `false`, logged in DECISIONS). Comparison in `paper/analysis/results/reproduction.json`; run it again with `paper/analysis/compare_reproduction.py`. Launch any long run through `detach.py` (double fork + `setsid`), or it dies with the session that started it.
- Open items (2026-12-20): the author's own submission steps, in this order, are the bioRxiv preprint and then PLOS Computational Biology (Research article; Research4Life Group A waiver, Bangladesh). Submit **draft 9**, which carries the version DOI, not draft 8. Deferred to revision: the figures' smallest named type is 7 pt against PLOS's 8-12 pt rule (`SIZE` in `paper/figures/style.py`); PLOS accepts an initial submission as one PDF, so it does not block. Figure width 18.3 cm, heights at most 21.2 cm, 600 dpi, Arial are all within PLOS's limits. Section 1.10 of the review lists seven released statements that need qualification; **nothing public has been changed**. Dataset of the first study = Replogle K562 essential (user confirmed 2026-11-09). Dev box is an M1 with 8 GB RAM; preprocess peaked at 1.37 GB (Replogle, 113 s).
- Facts for later phases (from `data/cards/*.json`): Replogle has 1,092 single-gene perturbations, but only 412 targets are in the 5,000-gene panel (common support for B2), and 22 have fewer than 30 cells (dropped; 1,070 kept). GEARS lists `A+ctrl` and `ctrl+A` separately; `card.canonical_condition` merges them (Norman goes from 152 to 105 singles).
- GO coverage: Replogle 1,063/1,070 targets have a GO edge, Norman 98/105 (`results/summary/*_go_coverage.json`). B3/B2-GO reach pspec_r ≈ 0.42–0.46 on Replogle (label-permuted graph: 0.006). B3 beats the split-half ceiling for 49% of perturbations, so the ceiling is conservative (DECISIONS). This sets a high bar for M2 in C4/C5.
- Primary results (Replogle common support, n=406; read numbers from results/summary, never type them): C1 M2 > B1 on raw_r, so H1 not supported; H2 supported; C3 null (H3 stands); C4/C5 significant (H4a/H4b supported); C6 B2-GO > B2. Best learned = M2 by val raw_r on both datasets. On Norman, H1 is "supported" only because M2 is below B1 (one-sided rule, logged in DECISIONS). The cluster bootstrap (177 GO clusters) changes no primary conclusion (CI lower bounds stay > 0 for C1, C2, C4–C6; C3 still spans 0). Ladder top: M2 L6, B2-GO/B3 L5, B2/M1 L4.
- Sensitivity (results/summary/sensitivity.md): Replogle primary verdicts hold under μ_all, top-20 genes, cluster bootstrap and test-cell-free HVG selection; the full set makes C3 significant (B2 falls back to μ out of panel). The Norman replication is fragile: no comparison survives the cluster bootstrap, and C2/C4–C6 fail under μ_all (which includes the doubles). Logged in DECISIONS.
- `code_hash` covers every package .py except `report/`, so report edits do not invalidate fits; other code edits do (refit ≈ 15 min). Manifests of whole-project steps are in results/manifests/.
- M2 was stopped by the 300-epoch cap in 19 of 25 Replogle runs, but the exploratory 3,000-epoch refit (`make exploratory`, results/summary/longcap.*, plan committed first as d1cf56d) changes M2 by only about 0.002 pspec_r; the GO-average statement is kept. Registered results unchanged. Released in v1.1.0.
- B0 scores pspec_r > 0 (Replogle ~0.06–0.09) while B1 = 0 by construction; read pspec_r against B0 too (logged in DECISIONS as exploratory).

## Hard rules (never break these)
1. **No test peeking.** Nothing is scored on a test fold until `reports/preregistration.md` is committed and tagged `prereg`. Every hyperparameter or model choice uses inner-validation perturbations only.
2. **Split by whole perturbation.** Train and test must share zero target genes (both genes of a double count) and zero guides. Run `deltaaudit verify` (checksums + leakage asserts) before every fit and in CI.
3. **Train-only statistics.** μ, PCA embeddings, scalers, ridge weights and kNN neighbours are computed from `train` (+`val`) indices only. Pass index arrays explicitly; never fit on the full matrix "for convenience".
4. **No hand-typed numbers.** Every number in `reports/writeup.md`, `README.md` and the site post is rendered from `results/summary/*`. If a number is needed and not in a summary file, add it to the pipeline.
5. **The statistical unit is the held-out perturbation.** Use paired bootstrap over perturbations (B = 10,000, seeded) and Holm across the pre-registered family. Do not compute p-values over cells or genes.
6. **The target gene is excluded** from every evaluation metric.
7. **Data safety.** Downloads go into their own empty directory under `data/raw/`, are extracted with path-traversal protection, and are never executed or imported. Load no pickles unless the GAF route has failed and the pickle's checksum is pinned. Never modify `data/raw/`.
8. **Pinned integrity.** Every raw file has a SHA-256 in `data/checksums.sha256`. A mismatch is a hard failure; do not "update the checksum" to make it pass without telling the user.
9. **Mac memory.** Open h5ad files with `backed="r"` and pseudobulk in chunks. Never densify a full cell × gene matrix.
10. **Null results are results.** If the prior does not help, report that. Do not add unregistered comparisons to the primary family after seeing results; label anything new "exploratory".

## How to work
- One phase at a time. A phase is done when its **Accept** criteria in BUILD_GUIDE.md are met, `make test` is green, and you have committed (`phase-N: <summary>`).
- Write the test first for metrics, splits, leakage and statistics, using `tests/fixtures/tiny.h5ad` (synthetic, with known answers).
- Every pipeline step writes `MANIFEST.json` (git SHA, config hash, input hashes, device, versions, wall time). `make all` skips a step when its manifest is up to date.
- Device order: cuda > mps > cpu. Time a smoke run before launching any grid. If the projected time is over 3 h on the Mac, prepare the Colab bundle (`make colab-bundle`) and tell the user.
- Ask the user before deleting files, changing the pre-registered family, or downloading anything over 5 GB (VCC).
- Keep `docs/DECISIONS.md` as a running log: date, decision, reason, alternatives rejected.
- End each session by updating "Where we are" above.

## Commands
```
make env | data | verify | baselines | train | evaluate | stats | report | all | test | tiny
deltaaudit --help
```

## Style
Python 3.11; type hints; `ruff` + `black` defaults; small pure functions in `eval/` and `data/`; config in YAML, no magic numbers in code; figures produced only by `report/figures.py`.

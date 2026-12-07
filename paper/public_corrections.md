# Corrections to the released DeltaAudit statements: draft for the author's approval

**Status: approved by the author on 2026-12-06; applied locally on 2026-12-07 (commit c6e0004 on branch `prereg-step1`, after the project-page work in 9550166); not pushed. The push and release v1.1.1 wait for the author's OK on Tue 8 Dec, before the step-1 release.** Decision 6 of section 3.16 of the methodology: apply these qualifications before the analysis plan is deposited (day 4 of the schedule, Monday 7 December), as a documentation-only release, so that the deposited snapshot of the repository and the paper agree. They follow section 1.10 of the literature review. Publishing them changes public material, so it waits for the author's go-ahead.

## Where and how

- `README.md`: the introduction's last sentence (below) and a short section "Caveats added after release", outside the rendered results block.
- `reports/writeup_template.md` and `reports/site_post_template.md`: the same points in their limitations and closing paragraphs, rendered by `make report`. The points carry no numbers, so rule 4 (no hand-typed numbers) is not touched.
- Release: GitHub release `v1.1.1`, documentation only (the package version stays, as `CLAUDE.md` requires); Zenodo archives it.
- Commit the unfinished project-page work of 2–3 December separately, before this one, or set it aside: it also changes `README.md`.

## Introduction, last sentence

Now: "This repo recomputes both and adds the graph-prior test."

New: "This repo recomputes both and repeats, pre-registered and on a perturbation-specific metric, the shuffled-graph control that earlier work used (TxPert and others; see the caveats below)."

## Caveats added after release

1. **The shuffled-graph test is not new in kind.** Rewired, permuted or random graphs were used before, by TxPert (Wenkel et al., 2026), Ni et al. (2027, degree-matched), scLong (Bai et al., 2026) and GeneGeoFlow (Li et al., 2026). The label-permutation and rewired nulls here are a pre-registered replication on a perturbation-specific metric.
2. **The neighbour average matching the network is not new.** Fawkes et al. (2026) reported it first, on four cell lines.
3. **Pre-registration is not a first** in this field (Shoeibi and Yousefi, 2026; Weidener et al., 2026).
4. **raw_r is exposed to shared-control inflation** (Nicol et al., 2026). pspec_r is not exposed to control noise for predictions that are weighted means of training responses, because the control cancels in both prediction and truth; it does share the training mean between prediction and truth, which is why the no-change baseline scores above zero on it.
5. **The split-half ceiling is not simply conservative.** It is conservative with respect to cell number, but shared clones push the other way (Huang, 2026), so the direction of the net bias is not known here.
6. **Random splits leave near-duplicates in training.** Most held-out genes share a GO cluster with a training gene, so scores under random splits partly measure interpolation within known complexes. The follow-up study tests this directly (RQ1).
7. **The GO graph is later than both screens.** The release used (2026-08-05) postdates the Norman (2019) and Replogle (2021) screens, so it may contain knowledge learned from them. The follow-up study tests whether that matters (RQ2).

## References (DOIs, checked in `paper/literature/references.json`)

Resolved through `paper/literature/references.json` when applied: `wenkel2026txpert`, `ni2027kgbench`, `sclong2026`, `genegeoflow2026`, `fawkes2026kg`, `locked2026`, `vcbench2026`, `spurious2026`, `clones2026`.

# Stage 4. Registration, step 2: the addendum

**Status: step 2 of the registration (section 3.14), deposited as release v1.2.1 of the repository before any confirmatory outcome was opened.** Step 1 is release v1.2.0, archived by Zenodo on 2026-12-08 as 10.5281/zenodo.24967590: the plan of Stage 3, its amendments 1 to 10 and the hashed gate scripts. This addendum adds what step 2 was registered to add: the gene lists and their hashes, the gate report, the result of G1, the final hash of the code and the SHA-256 of every input. It changes nothing in the plan. On 8 December, after step 1, both authors confirmed that the updated plan is acceptable to them; they asked for no change, so no amendment was needed (section 3.14). Where the analysis code had to fix a detail that the plan leaves open, section 4.5 says which and how.

## 4.1 How the gates were run

The gates ran on the author's laptop from <<s4.run.start>> to <<s4.run.end>> (+06), after step 1 and in the order of section 3.11, from `analysis/gates/run_gates.sh`: the list scripts, then G9, G2, G10, G3 with G8, G4, the inputs of G7 and r₀ of RQ1. Each step ran only if the step before it had succeeded, and the console output of all <<s4.run.steps>> steps is kept in `analysis/gates/logs/` (G11). Before them the runner checked the hash list of step 1 (all <<s4.run.hashes_ok>> files unchanged) and the pinned checksums of the raw files (`deltaaudit verify` reported "<<s4.run.verify>>").

G3 stopped once, at 17:01 on 8 December, when it reached the largest size of the registered RQ2 restriction. One of PC8's plantings, one new term per gene, needed more planted genes there than the discovery screen has, and the code asked for a sample larger than its population. The planting of new terms is now capped at every gene, as the registered code already caps the copied terms (Amendment 8). This is deviation 1 after step 1 (`docs/DECISIONS.md`, 2026-12-08). Smaller sizes and every earlier result are unchanged, and a test checks both. The new hash of the file (`analysis/positive_controls.py`) was recorded in `analysis/gates/DEVIATIONS.sha256` and checked before G3 was run again from the start (`logs/39_deviation_hashes.log`; the stopped run's output is kept as `logs/40_G3.run1-crashed.txt`). Run with the same seeds, the second run reproduced all <<s4.rerun_lines>> lines that the first had written before it stopped. G4, G7 and r₀ then ran in their order.

Most steps read only metadata, graphs or the discovery screen. Three read confirmatory responses inside the code and write only what the plan allows. `nadig.py` makes the pseudobulks of HepG2 and Jurkat, which went to `data/processed/` and were not opened by hand, and the per-perturbation table that G9 reads. G4 writes standard errors of θ₁, and G7 writes cells and reliability. No confirmatory outcome file was opened by hand, and no contrast of a confirmatory screen left the code.

## 4.2 The genes of each screen (G9)

Each screen's genes follow the rule of section 3.2: its strong single-gene perturbations, one per gene, with at least 30 cells. For RPE1 and the genome-wide K562 screen the rule was read from the authors' tables, with more than 50 genes changed by their Anderson–Darling count. For HepG2 and Jurkat it was read from the table of `nadig.py`, with more than 65 genes changed by the z test. That table was computed from <<s4.hepg2.facts.cells|,>> and <<s4.jurkat.facts.cells|,>> cells, of them <<s4.hepg2.facts.control_cells|,>> and <<s4.jurkat.facts.control_cells|,>> control cells, in <<s4.hepg2.facts.gem_groups>> and <<s4.jurkat.facts.gem_groups>> gem groups; no gem group had fewer than two control cells. In the genome-wide screen, <<s4.k562_gw.g9.scored|,>> of its <<s4.k562_gw.g9.genes|,>> genes are scored: its strong genes outside the essential library. The others train like any other gene. The lists are `analysis/gates/G9_<screen>.tsv`.

<<s4.t_lists>>

## 4.3 The gate report

**G1 (reading of the closest papers).** Closed before step 1 (section 3.11): all eight texts were read, and none intervenes on the provenance of a prior with matched controls.

**G2 (coverage and dates) and G10 (balance of the controls).** For every screen, the last GO release before its public date has annotations for at least 90% of its genes, and that release is the one the code reads. Both controls stay within 5% of their restriction, in pairs at the neighbour threshold and, for the registered RQ2 test, in pairs removed.

<<s4.t_g2g10>>

**G3 (precision of the registered RQ2 test) and G8 (can the equivalence tests fail?).** On the discovery screen's z-normalized pseudobulk, with the block-matched control of Amendment 10 and its block placebos, the registered RQ2 contrast has a bootstrap standard error of <<s4.g3.RQ2.se_bootstrap|.4f>>. Its 20 block placebos have a standard deviation of <<s4.g3.RQ2.placebo_sd|.4f>> and a mean of <<s4.g3.RQ2.placebo_mean|.4f>>, against a margin of <<s4.g3.margin|.4f>>. The power of the t interval of section 3.8 to conclude equivalence at zero difference is <<s4.g3.RQ2.power|.2f>> (at least 0.90 required). The block placebos of RQ3 have a standard deviation of <<s4.g3.RQ3.placebo_sd|.4f>> and a mean of <<s4.g3.RQ3.placebo_mean|.4f>>. The power is far below 0.90, so the registered RQ2 test leaves the confirmatory family (section 3.11, G3): it is reported as an estimate with its intervals, and no claim is made from it. PC8 ran at the confirmatory sizes of both restrictions, expressed as the pairs removed per gene of the discovery screen, with the smallest and the largest size first and every size where those two disagreed (Amendment 8). For RQ2 every planting at both sizes moved the contrast beyond the margin and was never called equivalent, so G8 <<s4.g3.RQ2.g8>>, but RQ2 has already left the family by its power. For RQ3, at the smallest size no planting moved the contrast beyond the margin, and at the largest the copied terms did. So every size was run, and the plantings were pooled over the four screens' sizes. Pooled, the copied terms (three per gene) reach <<s4.rq3_pc8.share|.1%>> of the margin and are never called equivalent (<<s4.rq3_pc8.inside|.0%>> of the replicates), so G8 <<s4.g3.RQ3.g8>> for RQ3, narrowly, as on the discovery screen (<<pc8.RQ3.bound|.1%>>). RQ3 stays in the family.

<<s4.t_pc8>>

**G4 (precision of RQ1).** The pooled standard error of θ₁ over the four screens is <<s4.g4.se_pooled|.4f>>. With the discovery screen's benefit on the z scale (<<s4.g4.B_z|.3f>>, Amendment 9), the detectable distance of the retained share from one half is <<s4.g4.d|.3f>>, against a maximum of 0.15. r₀, the retained share in a world whose responses follow the prior exactly, is computed on each screen's genes, similarity and clusters (section 3.7).

<<s4.t_g4>>

**G7 (cells and reliability).** Reported, not a gate. For RPE1 and the genome-wide screen the reliability is estimated from the pseudobulk; for HepG2 and Jurkat both estimates are given.

<<s4.t_g7>>

**G5, G6, G9 and G11.** G5 was met before step 1. G6: step 1 is v1.2.0, and this document is step 2. G9: the lists above. G11 is in force: the logs are kept, and the analysis reads the outcomes only with the code that this addendum hashes (section 4.5).

## 4.4 The confirmatory family

The confirmatory family is therefore <<s4.in_family>>; out of it: <<s4.out_of_family>>.

- **RQ1** stays (G4: *d* = <<s4.g4.d|.3f>>). It is decided on the four screens pooled.
- **RQ2**, the registered test of time, is reported as an estimate: pooled θ₂ with its 95% and simultaneous intervals, the margin, the placebo spread and everything section 3.8 asks to report beside it, without a decision. Its power at G3 was <<s4.g3.RQ2.power|.2f>>: the spread between its block placebos (SD <<s4.g3.RQ2.placebo_sd|.4f>>) and the bootstrap (SE <<s4.g3.RQ2.se_bootstrap|.4f>>) together give the decision interval a half-width close to the margin (<<s4.g3.margin|.4f>>). Every screen passed G2 and G10, so all four enter that estimate.
- **RQ3** stays (G8 holds at the confirmatory sizes). It is decided on all four screens, with the matched removal as its control in every screen (G10).
- **RQ4** stays: it has no gate.

The family-wise level stays at 5%, shared by the three questions with the simultaneous intervals of section 3.8 (98.75%). The level is not raised now that RQ2 has left, because section 3.8 says that the questions that stay keep the level of the simultaneous intervals.

## 4.5 The analysis code

`analysis/confirmatory.py` computes the four estimands in each screen and pools them with equal weights, with one cluster bootstrap of the union of the screens' genes, as section 3.8 says. It reads the gene lists, the gates' results, the graphs and the responses. Run on the outcomes, it writes the estimates, their 95% and simultaneous intervals, the decisions and the items that section 3.8 asks to report beside them. It stops unless the release of this addendum exists and every file of its hash list is unchanged. Its tests are in `tests/test_confirmatory.py`. It was written after the gate scripts and before any outcome was opened. Where the plan leaves a detail open, the code fixes it as follows:

- *Folds.* RQ1 uses the folds and the ten null priors of gate G4: twenty repeats of shuffled cluster-disjoint folds, each against random folds of the same sizes. RQ2 to RQ4 use five repeats of random folds of equal sizes, the same for every graph compared within a screen.
- *Null priors.* Ten per screen, drawn within quintiles of the annotation counts of the registered graph, the same for every graph of the screen; the placebo contrasts use three.
- *Placebos.* Each RQ2 and RQ3 contrast gets 20 block placebos, with one fold repeat, three null draws and ten control draws, as in PC5. The plan allows 50 if the budget does, and the smoke run below shows that it would. The number is nevertheless 20, because PC8 at gate G3 decided with 20 placebos, and the analysis must decide with the same interval as its controls (section 3.8).
- *The same papers in every screen.* A placebo flags the same papers in every screen that shares a restriction. The blocks are therefore drawn once on the union of those screens' genes: per date group for RQ2, and over all four screens for RQ3. Each screen then loses its own pairs of those blocks. RQ3's placebo blocks are keyed by paper and GO aspect, and each is drawn among the unused candidates of the same aspect.
- *Pooling of the placebos.* The placebo contrasts are averaged over screens placebo by placebo, like the contrast itself; each screen's contrast is calibrated by its own placebos. The degrees of freedom of the bootstrap part are the number of union clusters among the pooled genes, minus one.
- *RQ4.* Ordinary least squares in each screen on its scored genes, with the effect size averaged over the five random-fold repeats. θ₄ of a screen is the coefficient of *x* times the distance between the 10th and 90th percentiles of *x* among those genes, and the pooled bootstrap applies the same draw of union clusters in every screen.
- *The genome-wide screen.* Only its scored genes enter any average or regression; all its genes train.
- *If G10 had failed for RQ3 in a screen,* its control would have been the mean benefit of the placebo restrictions at the contrast's own settings. G10 did not fail, so this branch is not used.
- *Computed in the same run, labelled secondary:* the total contrast *U*, θ₂ without the genes that lack early pairs, and the counts of genes without annotation or without a training neighbour.

**Smoke run (section 3.15).** On synthetic responses of each screen's real shape, with its real graphs and gene lists, one run of every part was timed (`analysis/results/smoke.json`). The primary analysis of the four screens is projected to take <<s4.smoke.total_projected_hours.20|.1f>> hours with 20 placebos (<<s4.smoke.total_projected_hours.50|.1f>> with 50), within the 24 hours of the budget, so no reduction of Amendment 6 is needed.

<<s4.t_smoke>>

**Twice on a synthetic example.** On a synthetic world of four screens with shared genes, papers, evidence codes, early and late pairs, the script ran twice and wrote identical output (SHA-256 of the result `<<s4.syn.runs.0.file_sha256>>`, `analysis/results/synthetic_runs.json`).

## 4.6 Hashes

**Code.** `analysis/gates/HASHES_step2.sha256` lists <<s4.step2.n>> files: the plans, every script of `analysis/` including `confirmatory.py` (SHA-256 beginning `<<s4.step2.confirmatory>>`), the gate runner and the three files of the package that the scripts use. The list's own SHA-256 begins `<<s4.step2.sha>>`. The build of this document stops if any listed file changes. One file of the step-1 list has changed since step 1, `analysis/positive_controls.py` (deviation 1); `analysis/gates/DEVIATIONS.sha256` holds its new hash, and the build accepts a changed file of the step-1 list only if it is listed there.

**Inputs.** `analysis/gates/INPUTS_step2.sha256` lists the <<s4.n_inputs>> input files that the gates and the analysis read; <<s4.n_inputs_pinned>> of them are raw files whose checksums were pinned when they were downloaded (they match), and the others were made from them, by the released pipeline (the discovery screen's processed files) or by the gate scripts.

<<s4.t_inputs>>

## 4.7 What comes next

The outcomes are opened after this addendum is released, and only through `confirmatory.py primary`. The primary analysis runs first, then the secondary analyses in their declared order (section 3.17). From here on, any change is a deviation: it is logged in `docs/DECISIONS.md` with its date, its reason and the result before and after, and a change that a result motivated is exploratory.

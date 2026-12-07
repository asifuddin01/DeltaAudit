# Stage 2. Research gap, questions and objectives

**Status: accepted by the author on 2026-12-03 as the basis of Stage 3** (decision 1 of section 2.12; the other decisions there are open). It rests on Stage 1 and must not be frozen until the papers in section 2.11 have been read in full. Nothing here has been registered, and no new outcome data have been looked at. Numbers about our own graphs use no outcome data (`analysis/graph_premise.json`).

Working title: ***Is prior knowledge prior? A provenance audit of biological knowledge in genetic perturbation prediction***

## 2.1 The research problem

Knowledge about genes is the most effective known ingredient for predicting the response to perturbing a gene that was not perturbed in training [@foundation2026; @littman2025presage; @csendes2025], and simple predictors are enough to use it [@fawkes2026kg; @slim2026]. The usual reading is that knowledge graphs let models generalize to genes outside the training set. That reading needs the knowledge to be a *prior* in the literal sense. Four things can break it, and they are of two kinds.

| | Question | Kind | If the answer is bad |
|---|---|---|---|
| **Time** | Was the knowledge recorded before the screen it is tested on? | validity | part of the score is hindsight and cannot be had by someone who has not yet run the experiment |
| **Evidence** | Does the knowledge come from experiments like the outcome? | validity | part of the score measures agreement between two perturbation experiments |
| **Proximity** | Does it need a close relative of the gene in training? | scope | the score holds for interpolation inside known complexes, not for new ones |
| **Attention** | Does it need a gene that has been studied? | scope | the method works where it is needed least |

Validity threats ask whether a score could be obtained in practice. Scope limits ask for which genes it holds. They need different language: a gene whose complex partners are in training is a legitimate target, and knowing that its partners matter is good biology. The question is only how far the result carries.

Held-out genes in this literature are **unseen by the model and seen by the literature**. Whether the second matters has not been measured. One paper states the assumption openly: priors are "treated as external knowledge available before perturbation experiments" [@stableshift2026].

**Why it matters.** These models are used to choose the next genes to perturb, to rank methods, and as a component of virtual cells. All three uses are prospective. A benefit that exists only because the graph already contains the answer, or only for genes with a measured complex partner, would mislead each of them. If the benefit turns out to be robust, the field gains evidence for an assumption that it currently makes without any.

## 2.2 The gap

| Threat | Has it mattered elsewhere? | Closest work here | What is missing |
|---|---|---|---|
| **Time** | Cross-validation misjudges methods against a temporal evaluation [@kahanda2015]; function prediction adopted time-delayed evaluation [@jiang2016cafa2]; language models lose most on the newest phenotypic screens, with the effect explained by citations [@assaybench2026] | assumption stated [@stableshift2026]; warnings about language models [@mechpert2026; @elperturb2026] | no dated prior has been compared with an undated one |
| **Evidence** | Accuracy of 0.87 against 0.72 depending on evidence codes [@rogers2009] | one untested filter [@yu2025perturbnet]; the strongest priors are partly made from perturbation screens [@wenkel2026txpert; @littman2025presage; @morph2025] | nobody has removed evidence and measured the change |
| **Proximity** | Protein-interaction prediction falls to random when similarity is controlled [@bernett2024]; a chemical perturbation probe falls from 0.362 to 0.118 under joint hold-out against 0.336 for a size-matched control [@chemleak2026] | gene families held out with a random-embedding null: every gain falls, the order of embeddings holds [@foundation2026]; training sets chosen for prior similarity to fixed test genes [@park2026genelevel]; clusters of the responses held out [@elperturb2026]; gene families held out without a knowledge prior [@decoder2026]; sequence-family hold-outs [@ambimod2026] | no split keeps apart the genes that *the prior itself* relates while measuring the *benefit of the prior over a matched null* against a control of equal size, and no study estimates the share of that benefit that survives |
| **Attention** | Annotation inequality is large and growing [@haynes2018; @phan2025longitudinal]; degree alone explains much network-based prediction [@zietz2024; @lazareva2021] | accuracy or gain by knowledge, with opposite signs (section 1.6); conjectured consequence [@critassess2026] | no estimate adjusted for effect size, and no experiment that changes how much is known about a gene |

**The reporting gap.** Of <<audit.eligible>> papers that feed curated or text-derived knowledge to a model, <<audit.no_date>> (<<audit.share_no_date|.0%>>) give no date for it, <<audit.later>> of the <<audit.any_date>> that do use knowledge later than their earliest screen, and <<audit.restricts_date>> restrict it by date (section 1.7). Readers cannot check the assumption from the papers. Our own release states its GO version (<<g.go_release>>), which is later than both screens it was evaluated on, and does not discuss that.

**Premise from our own graphs, without outcome data.**

| | Replogle K562 | Norman |
|---|---|---|
| Held-out genes | <<g.datasets.replogle_k562.n_targets|,>> | <<g.datasets.norman.n_targets>> |
| **Proximity.** Share a GO cluster with a training gene (random split) | <<g.datasets.replogle_k562.proximity.share_in_same_cluster_as_training_gene|.0%>> | <<g.datasets.norman.proximity.share_in_same_cluster_as_training_gene|.0%>> |
| Have a training gene at GO Jaccard of 0.5 or more | <<g.datasets.replogle_k562.proximity.share_with_training_gene_at_jaccard.0~5|.0%>> | <<g.datasets.norman.proximity.share_with_training_gene_at_jaccard.0~5|.0%>> |
| The same if whole GO clusters are held out | <<g.datasets.replogle_k562.proximity.cluster_disjoint.share_at_0~5|.1%>> | <<g.datasets.norman.proximity.cluster_disjoint.share_at_0~5|.1%>> |
| Median closest training gene, random split and clusters held out | <<g.datasets.replogle_k562.proximity.max_jaccard_to_training.q50|.2f>> and <<g.datasets.replogle_k562.proximity.cluster_disjoint.median_max_jaccard_to_training|.2f>> | <<g.datasets.norman.proximity.max_jaccard_to_training.q50|.2f>> and <<g.datasets.norman.proximity.cluster_disjoint.median_max_jaccard_to_training|.2f>> |
| Genes that still have a graph neighbour in training if clusters are held out | <<g.datasets.replogle_k562.proximity.cluster_disjoint.share_with_a_training_gene_at_min_jaccard|.0%>> | <<g.datasets.norman.proximity.cluster_disjoint.share_with_a_training_gene_at_min_jaccard|.0%>> |
| **Time.** Screen public; share of annotations with a PubMed id that cite a later paper | <<g.datasets.replogle_k562.post_screen.preprint_posted>>; <<g.datasets.replogle_k562.post_screen.share_of_pmid_rows_post_screen|.0%>> | <<g.datasets.norman.post_screen.preprint_posted>>; <<g.datasets.norman.post_screen.share_of_pmid_rows_post_screen|.0%>> |
| Targets with a GO term supported only by later papers | <<g.datasets.replogle_k562.post_screen.share_of_targets_with_a_post_screen_term|.0%>> | <<g.datasets.norman.post_screen.share_of_targets_with_a_post_screen_term|.0%>> |
| Current edges that remain without those terms | <<g.datasets.replogle_k562.post_screen.share_of_current_edges_kept|.0%>> | <<g.datasets.norman.post_screen.share_of_current_edges_kept|.0%>> |
| **Evidence.** Targets with a phenotype or genetic-interaction annotation | <<g.datasets.replogle_k562.share_with_phenotype_term|.0%>> | <<g.datasets.norman.share_with_phenotype_term|.0%>> |
| Current edges that remain without that evidence | <<g.datasets.replogle_k562.evidence_graphs.no_phenotype_or_genetic.share_of_edges_in_full_graph|.0%>> | <<g.datasets.norman.evidence_graphs.no_phenotype_or_genetic.share_of_edges_in_full_graph|.0%>> |
| **Attention.** GO terms per target: median, quartiles, maximum | <<g.datasets.replogle_k562.attention.terms_per_target.median|.0f>>, <<g.datasets.replogle_k562.attention.terms_per_target.q25|.0f>>–<<g.datasets.replogle_k562.attention.terms_per_target.q75|.0f>>, <<g.datasets.replogle_k562.attention.terms_per_target.max|.0f>> | <<g.datasets.norman.attention.terms_per_target.median|.0f>>, <<g.datasets.norman.attention.terms_per_target.q25|.0f>>–<<g.datasets.norman.attention.terms_per_target.q75|.0f>>, <<g.datasets.norman.attention.terms_per_target.max|.0f>> |
| Rank correlation of terms with the closest training gene's Jaccard | <<g.datasets.replogle_k562.attention.spearman_terms_vs_max_jaccard|+.2f>> | <<g.datasets.norman.attention.spearman_terms_vs_max_jaccard|+.2f>> |

Rows of annotation that carry a PubMed id are about <<g.datasets.replogle_k562.post_screen.share_of_rows_with_pmid|.0%>> of the total, so the time rows are lower bounds. None of the <<g.gaf.n_annotations|,>> annotations in that release cites either screen directly.

Three readings. Proximity is live: under the usual random splits most Replogle targets have a relative from their own cluster in training, and holding out whole clusters removes the close ones while leaving a graph neighbour for almost all genes, so it is a real intervention and not a removal of the prior. Time and evidence may well turn out small on GO, since most edges survive. Showing that they are harmless would still be new. Attention is measured on a scale that separates genes: the most annotated targets are *not* those with the closest relatives.

Illustration: for CINP, which the screen's authors name as having no earlier link to ribosome biogenesis, dropping later papers cuts its GO terms from <<g.datasets.replogle_k562.post_screen.example.n_terms>> to <<g.datasets.replogle_k562.post_screen.example.n_terms_dated>> and replaces its nearest neighbours. One gene proves nothing. It shows what the time question is about.

## 2.3 What has and has not been done

Reading level in brackets. A dash means not found in the text read.

| Study | Topology null | Time | Evidence | Proximity | Attention | Registered |
|---|---|---|---|---|---|---|
| @wenkel2026txpert | rewiring | – | – | – | knowledge level, degree; baseline shows the same pattern | – |
| @ni2027kgbench | degree-matched rewiring | – | – | – | – | no (stated) |
| @park2026genelevel | – | – | – | association; training sets chosen by prior similarity | gene classes (association) | – |
| @stableshift2026 | – | assumed | – | one graph-aware split (in the supplement, read 2026-12-06; construction not stated) | sparse neighbourhoods (stated) | – |
| @elperturb2026 | – | leakage into language models noted | – | clusters of responses held out, size-matched random split | ascertainment bias named | – |
| @foundation2026 | random embedding | – | – | HGNC gene families held out, random folds as control | – | – |
| @littman2025presage | – | – | sources ablated; screen-derived source strongest | neighbour density (association) | – | – |
| @decoder2026 | – | – | – | gene families held out, no knowledge prior | – | – |
| @ambimod2026 | – | – | – | families and sequence balls held out | – | – |
| @latentdyn2026 | – | – | – | distance in GO space (gradient) | – | – |
| @fawkes2026kg | – | – | – | – | neighbour count (association) | – |
| @aroma2026 | – | – | – | – | popularity and degree; gain unadjusted | – |
| @ember2026 | – | version given | – | joint hold-out | STRING degree; gain unadjusted | – |
| @genegeoflow2026 | shuffled coordinates | release given | – | – | – | – |
| @sclong2026 | random graph | – | – | – | – | – |
| @sccvae2026 | random graph | – | – | – | – | – |
| @ickg2026 | permuted graph | – | – | – | hubs (association) | – |
| @kernfeld2025 | dense, empty | – | – | – | – | – |
| @structure2026 | random structures; permuted data | – | – | – | – | – |
| @yu2025perturbnet | – | – | filter, untested | – | – | – |
| @assaybench2026 (phenotypic hits, language models) | – | split by year | – | – | citations of the screen | – |
| @locked2026 | – | – | – | – | – | yes |
| @vcbench2026 | – | – | – | – | – | baselines |
| DeltaAudit v1.1.0 | label permutation, rewiring | – (release stated, later than both screens) | – | – | neighbour count (exploratory) | yes |
| **This proposal** | degree-matched, stratified | **intervention** | **intervention** | **intervention with a control of equal size** | **adjusted estimate and within-gene intervention** | **yes** |

**Novelty claim, in its defensible form.** To our knowledge, as of 2026-12-03 and within the searches logged, no study measures how much of the *benefit of a knowledge prior over a matched null* survives (a) dated releases, (b) restriction by evidence, or (c) splits that keep apart the genes that the prior itself relates, with a random control of equal size; and none estimates how that benefit varies with how much a gene has been studied after adjusting for effect size, or by changing the knowledge about a gene.

Not claimed: the first graph null, the first neighbour-average baseline, the first pre-registration, the first split by relatedness (whole gene families have been held out with knowledge-derived embeddings and a null [@foundation2026]), the first analysis by popularity, or the first time split of perturbation data.

## 2.4 Definitions

- **Skill** of a predictor on a held-out gene: perturbation-specific agreement between predicted and observed mean response (metric to be fixed in Stage 3; it must not be exposed to a shared control, and must not reward the shared response).
- **Benefit** of a prior: skill with the prior minus skill of the *same predictor with a matched null prior* (same number of nodes and edges, same degrees, gene labels or edges permuted), averaged over held-out genes.
- **Restriction**: a change to the prior (time, evidence) or to the split (proximity).
- **Matched control**: the unrestricted case thinned or resized at random until it has the same density, coverage and training size as the restricted case. Without it, a restriction is confounded with having less data.
- **Retention**: benefit under the restriction as a share of benefit under its matched control. It is a description. Tests use differences or linear contrasts, which stay defined when the denominator is small.
- **Unit**: the held-out gene, clustered by complex.

## 2.5 Research questions and competing hypotheses

**Main question.** How much of the benefit of biological prior knowledge, when predicting responses to unseen genetic perturbations, remains when the knowledge is restricted to what was available beforehand, to evidence independent of the outcome, and to genes without a close relative in training, and for genes that have been little studied?

| | Question | Primary estimand (one each) | Hypothesis | Rival | If the hypothesis holds | If the rival holds |
|---|---|---|---|---|---|---|
| **RQ1 Proximity** (scope) | Does the benefit survive when no member of the gene's cluster is in training? | *benefit under cluster-disjoint folds minus half the benefit under random folds of equal size* | **H1:** negative (more than half is lost) | positive (more than half remains) | current scores mainly measure interpolation within known complexes; splits must change | knowledge graphs support extrapolation between gene groups |
| **RQ2 Time** (validity) | Does the benefit change when the graph is frozen before the screen was public? | *benefit of the current graph thinned to match, minus benefit of the last release before the screen* | **H2:** equivalent within a margin set in advance | larger than the margin | later knowledge is not a problem in practice | current scores are partly retrospective; graphs must be dated |
| **RQ3 Evidence** (validity) | Does the benefit depend on evidence from experiments like the outcome? | *benefit with phenotype and genetic-interaction evidence removed, against a matched random removal* | **H3:** equivalent within the margin | the benefit falls by more than the margin | the benefit is knowledge of co-membership, obtained independently | the prior partly restates similar experiments |
| **RQ4 Attention** (scope) | Does the benefit depend on how much a gene has been studied? | *slope of the gene-level benefit on the log number of annotations, adjusted for effect size, expression, cell number and proximity* | two-sided: published evidence conflicts | | the benefit rises: weakest where it is needed most | it falls or is flat: priors reach understudied genes |
| **RQ5 Consequences** (secondary) | Do rankings of methods change under provenance-controlled evaluation? | rank agreement between standard and restricted evaluations | no direction registered | | benchmarks must report both | rankings are robust |

RQ1 to RQ4 are the confirmatory family, with Holm adjustment over four tests. H2 and H3 predict *no effect* and use equivalence tests [@lakens2017], not failures to reject. Margins and the minimum effect worth detecting are set in Stage 3 from the discovery data, before any confirmatory data are opened. Stage 3 also fixes how each estimand is pooled over screens, priors and predictors, so that each question is answered by one number.

**What makes each estimand identifiable.**

- **RQ1.** The same genes are predicted in both designs, from training sets of equal size. What differs is which genes are in training: relatives of the test gene can be there in one design and cannot in the other. Relatedness is never defined from outcomes. It is defined in two ways, by clusters of the knowledge itself and by CORUM complexes, because clusters made from a prior remove by construction what that prior can use. Both are reported, and the null prior is evaluated in the same split, so the change in difficulty caused by the split itself cancels.
- **RQ2.** The registered test is the matched comparison in the table. Four things around it:
  - *Rewinding.* Each screen has its own public date: Norman <<dates.screens.norman.first_public>>, Replogle <<dates.screens.replogle.first_public>>, Nadig <<pub.nadig.public>> (the release of its data on GEO, before its preprint; checked in Stage 3, section 3.3). GO has <<go.n_releases>> archived releases, and the first release of every year from <<go.first_yearly>> to <<go.last_yearly>> has a human file (<<go.n_yearly>> files). More knowledge gives a gradual rise. A change in how GO is compiled gives a jump at the same calendar date for every screen, and such changes happen: the human file shrinks from <<go.mb_by_year.2012>> MB in the first release of 2012 to <<go.mb_by_year.2013>> MB a year later. Hindsight gives a jump at *that screen's own date*, which neither of these imitates. The three dates are few, and only two belong to screens that have not been examined (Replogle for RPE1 and genome-wide K562, Nadig for HepG2 and Jurkat), so the curve is estimated and shown, not tested.
  - *Same layout.* The human file was renamed in 2026 and its size fell (<<go.layout.last_old_mb>> MB in release <<go.layout.last_old>>, <<go.layout.first_new_mb>> MB in <<go.layout.first_new>>). The current graph in the matched comparison is therefore the last release under the old name. Our registered release, which is under the new one, is shown beside it.
  - *A second way to date the graph.* The current release without the annotations whose papers are all later than the screen is compared with the removal of the same number of other annotations that have a PubMed id. This keeps the ontology and the pipeline fixed, but it can only date the rows with a PubMed id (<<g.datasets.replogle_k562.post_screen.share_of_rows_with_pmid|.0%>>).
  - *Nadig.* What was known before the Nadig screens includes what was learned from the Replogle screens. That is real prior knowledge, and it is what RQ3 asks about.
- **RQ3.** The restriction removes one kind of evidence; its control removes the same number of annotations per gene at random. The contrast therefore separates the kind of evidence from its amount. Secondary analyses keep one class at a time (physical interaction, phylogenetic, electronic; process, function, component) and, for STRING, one channel at a time.
- **RQ4, intervention.** Between genes, study intensity is confounded with effect size, which the published associations cannot separate. Within a gene it is not: random subsets of 1, 2, 4, 8, … annotations of the *test* gene are kept, and the dose-response of the benefit is read off. Between-gene and within-gene results must agree before a causal reading is made.
- **Secondary, out-of-library check.** Predict genes outside the essential library in the genome-wide K562 screen from a model trained on the essential library. This is the situation in which the methods would be used, and it is limited to genes with a detectable response.

## 2.6 Objectives

1. Establish the state of evidence by a documented review and a reporting audit (Stage 1).
2. Build dated, evidence-resolved knowledge graphs and a degree- and density-matched null for each.
3. Define proximity-controlled splits with random controls of equal size, and a *provenance card* that states, for any prior and split: release, evidence used, closeness of each held-out gene to training, and annotation of each gene.
4. Estimate, under a second pre-registration, the benefit under each restriction in screens whose outcomes have not been examined.
5. Test whether conclusions hold across cell lines, kinds of prior and predictors.
6. Release graphs, splits, cards and code, with a reporting checklist.

## 2.7 Expected contributions (conditional on the results)

- **Conceptual.** A decomposition of knowledge-driven generalization into two validity threats and two scope limits, with an estimand for each.
- **Empirical.** To our knowledge the first registered interventions on the provenance of prior knowledge in this task, and a measurement of how often releases are reported.
- **Methodological.** Rewinding and within-gene thinning as ways to separate hindsight and attention from amount; splits with controls of equal size; matched nulls.
- **Practical.** Which priors, and which genes, can be trusted for prospective experiment selection, and a card that others can attach to their own model.

Main figure: retention with 95% intervals for every screen, prior and restriction, one row each. The study informs whichever way RQ1 to RQ4 turn out. No hypothesis needs to be confirmed for there to be a result.

## 2.8 Feasibility (checked without outcome data)

| Need | Status |
|---|---|
| Dated GO | <<go.n_releases>> archived releases; the <<go.n_yearly>> yearly ones total <<go.yearly_mb>> MB. The last releases before the screens are <<go.last_before.norman.release>> (Norman), <<go.last_before.replogle.release>> (Replogle) and <<go.last_before.nadig.release>> (Nadig). The annotation date column cannot be used instead: <<g.gaf.share_dated_in_release_year|.0%>> of rows carry the year of the release |
| Dated STRING with evidence channels | versions <<dates.string.last_before_norman>>, <<dates.string.last_before_replogle>> and <<dates.string.last_before_nadig>> are the last before the Norman, Replogle and Nadig screens (<<dates.string.v11~0>>, <<dates.string.v11~5>>, <<dates.string.v12~0>>); human detailed links are downloadable (<<dates.string.mb_v11~0>>, <<dates.string.mb_v11~5>>, <<dates.string.mb_v12~0>> MB). Versions 9.1, 10.0, 10.5 and 11.0b were not at the address tried |
| Evidence-resolved GO graphs | feasible: every evidence subset tested except phenotype-only keeps at least <<g.datasets.replogle_k562.evidence_graphs.process_only.n_with_edge|,>> of <<g.datasets.replogle_k562.n_targets|,>> Replogle targets connected. Phenotype and genetic interaction alone connect only <<g.datasets.replogle_k562.evidence_graphs.phenotype_or_genetic_only.n_with_edge>>, so the informative test is removing them |
| Cluster-disjoint splits | feasible: <<g.datasets.replogle_k562.proximity.clusters.n>> GO clusters on Replogle, largest <<g.datasets.replogle_k562.proximity.clusters.largest>>; fold sizes equal (<<g.datasets.replogle_k562.proximity.cluster_disjoint.smallest_fold>> each); CORUM as a curated alternative [@tsitsiridis2023corum] |
| Screens not yet examined | RPE1 essential pseudobulk (<<dates.sizes_mb.rpe1_pseudobulk>> MB) and genome-wide K562 pseudobulk (<<dates.sizes_mb.k562_gwps_pseudobulk>> MB), from the authors' repository [@replogle2022]; HepG2 and Jurkat single cells (<<dates.sizes_mb.hepg2_h5ad>> and <<dates.sizes_mb.jurkat_h5ad|,>> MB) [@nadig2025; @peidli2024scperturb]. About <<dates.sizes_mb.four_unexamined_gb>> GB in total |
| Weak effects | in the genome-wide screen the average perturbation has 3.25 differentially expressed genes [@miller2026natbt], so the out-of-library check is limited to genes with a detectable response and reliability is handled explicitly [@reliable2026] |
| Compute | a fold takes <<fit.B3.s_per_fit>> s for the neighbour average, <<fit.B2-GO.s_per_fit>> s for ridge on a graph embedding and about <<fit.M2.s_per_fit|.0f>> s for a small network on the author's laptop (released pipeline) |

Using the authors' pseudobulk also removes a limitation of DeltaAudit: the 5,000-gene panel chosen with test cells included.

## 2.9 Principles fixed now for the later stages

1. **Discovery and confirmation are separate.** K562 essential and Norman scores have been seen; they set margins and power only. Confirmation uses RPE1, HepG2, Jurkat and the genome-wide K562 screen outside the essential library. RPE1, HepG2 and Jurkat are essential-gene screens [@replogle2022; @nadig2025], so there the outcomes are new and most genes are not. The genome-wide screen supplies new genes.
2. **Every restriction has a matched control**, and effects are differences in differences on the benefit over a matched null, so that changes in task difficulty cancel.
3. **Equivalence where no effect is predicted; null and negative results reported.**
4. **More than one kind of prior and predictor.** GO and STRING as datable priors; a sequence-only protein embedding [@lin2023esm2] as a literature-free reference; text embeddings only as an undatable comparison. Neighbour average, ridge, random forest and one published network.
5. **Primary metric free of shared-control noise**, with calibrated and retrieval metrics as secondary [@miller2026natbt; @vinas2025systema], and reliability weighting declared in advance.
6. **Positive controls.** A planted hindsight (a graph that contains the test screen's own correlations) and a planted duplicate (a copy of a test gene in training) must be detected by the same tests before any real result is read.
7. **Openness.** Analysis plan, code, graphs and splits are released before the confirmatory data are opened, with the date recorded by a third party.

## 2.10 What a sceptical reviewer will say

| Objection | Answer |
|---|---|
| "It is obvious that complexes drive this." | The size is not known, published work reads the benefit as generalization, and for genome-wide targets outside the essential set the answer is open. |
| "The cluster split is built from the prior, so losing the benefit is built in." | Partly. This is why CORUM complexes give a second definition, why the null prior is run in the same split, and why the claim is about how far the benefit carries. |
| "Proximity is legitimate biology, not leakage." | Agreed, and said so in section 2.1. The claim concerns scope. |
| "GO changes slowly, so time cannot matter." | Then the equivalence test will show it. Most papers cannot rule it out, because they do not say which release they used. |
| "No GO annotation comes from Perturb-seq." | Checked: none cites either screen. The concern is indirect, so it is measured, not asserted. |
| "Language-model embeddings are what people use now." | They cannot be dated, so nothing can be said about hindsight in them. That is an argument for testing the resources that can be dated first. |
| "Only simple predictors." | They are what the literature shows to be competitive, the question concerns the prior and not the model, and one published network is included. |
| "Three screen dates cannot support an event study." | Agreed. The curve is descriptive; the test for time is one matched comparison per screen, pooled. |
| "The ratio is unstable." | It is descriptive. Tests use differences and contrasts. |
| "One group, one review, no second reader." | Stated in Stage 1. Coding files are public and the gap searches are rerun before submission. |

## 2.11 Risks, and what would stop the project

| Risk | Response |
|---|---|
| A paper read only as an abstract when this stage was written already did this: @park2026genelevel, @elperturb2026, @foundation2026, @littman2025presage, @structure2026, @slim2026, @ni2027kgbench and the supplement of @stableshift2026 | **Read in full before freezing. If one already intervenes on provenance with matched controls, narrow the question or stop.** Done on 2026-12-03 for seven (gate G1, `literature/g1_reading.md`): none intervenes on time, evidence or attention; three hold out or select related genes [@foundation2026; @park2026genelevel; @elperturb2026], so the claim of RQ1 is narrowed (sections 2.2 and 2.3). The supplement of @stableshift2026 was obtained and read on 2026-12-06: it adds a graph-aware split on the prior's own graph, without a null prior or a size-matched random split, and no intervention on time, evidence or attention. The full text of @ni2027kgbench, supplied by the author, was read on 2026-12-06: its controls are on topology (dense, self-edge-only and degree-preserving rewired supports), its held-out perturbations are not chosen by relatedness, and it makes no intervention on time, evidence or attention. All eight are read |
| Being overtaken; the field publishes weekly | Rerun the gap searches monthly; register early |
| Too few reliable held-out genes under cluster-disjoint splits | Power analysis in Stage 3; **stop if a benefit of half the discovery size cannot be detected with 80% power** |
| Old releases cover too few targets | Coverage-matched controls; **drop RQ2 if coverage falls below 90%** |
| The benefit is too small in the unexamined screens for any restriction to be visible | Registered in advance as the outcome "cannot be decided", and reported as such |
| Positive controls are not detected | **Fix the tests before opening confirmatory data, or stop** |

## 2.12 Decisions needed before Stage 3

1. **Question.** Accept the gap, the four questions and the hypotheses, or change them. Recommended: accept. *Accepted on 2026-12-03.*
2. **Scope of priors.** Recommended: GO and STRING, with a sequence embedding as reference. GO alone is faster and weaker; text embeddings can be added later but cannot be dated.
3. **Data.** Recommended: all four unexamined screens (about <<dates.sizes_mb.four_unexamined_gb>> GB).
4. **Full texts** of the papers in section 2.11, saved in `paper/literature/pdfs/` (ignored by git).
5. **Authorship and disclosure.** Authors and affiliations; whether a supervisor or a biologist joins; and the statement on the use of AI tools that most journals now require.
6. **Format.** A pre-registered study that can be sent as a preprint, or a Registered Report. Nature Methods takes Registered Reports for comparisons of established methods (its guidelines at nature.com/nmeth/submission-guidelines/registered-reports, read on 2026-12-03); other journals have their own rules, which must be read first.
7. **Earlier public statements.** Whether to correct the README, write-up and site post now, or with the paper (section 1.10 lists what changes).

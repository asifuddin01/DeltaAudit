# Stage 1. Literature review

Draft 2, searched on 2026-12-03. Protocol and its amendment: `00_review_protocol.md`. Each citation carries its reading level (F, P, A or R; explained at the end). Numbers about the search, the reporting audit and our own graphs are filled in from data files by `build.py`. Numbers quoted from other papers come from the text at the stated reading level (`literature/evidence_table.csv`).

## 1.1 How the review was done

| Step | Records |
|---|---|
| Database searches (Europe PMC, arXiv, OpenAlex; <<flow.n_db_searches>> searches, at most 100 records kept per search) | <<flow.database|,>> unique |
| Citation searches (works citing <<flow.n_citation_searches>> key papers, OpenAlex) | <<flow.snowball|,>> further unique |
| Papers a specialist reviewer would expect, found by title | <<flow.targeted>> further unique |
| **Screened** | **<<flow.screened|,>>** |
| Excluded | <<flow.excluded|,>> |
| Background (reviews, perspectives, news) | <<flow.background>> |
| **Included** | **<<flow.included>>** |
| of which: predict or evaluate unseen genetic perturbations | <<flow.i1>> |
| of which: benchmarks, metrics, evaluation | <<flow.i2>> |
| of which: bias, circularity, evidence or time in annotation and network prediction | <<flow.i3>> |
| of which: targeted additions | <<flow.t1>> |

IEEE Xplore was searched through the author's browser (<<flow.n_ieee>> searches, <<flow.ieee_hits>> hits with overlaps); three relevant papers were found, of which two were read in full. <<flow.n_fulltext_searches>> full-text searches in Europe PMC looked for the controls that matter for question LR4 (section 1.6), and <<flow.n_web>> web searches looked for near neighbours. A reporting audit (LR6, section 1.7) coded how <<audit.eligible>> papers describe the knowledge they feed to a model. The content of <<flow.n_evidence>> papers is used below: <<flow.level.F>> read in full, <<flow.level.P>> in the relevant parts, <<flow.level.A>> as abstracts.

**Screening quality.** Screening was rule-assisted: <<flow.by_reading>> decisions were made by reading, the rest by written rules (`literature/screen.py`). A first hand check of <<flow.check.first_n>> excluded records found about <<flow.check.first_errors>> wrong exclusions, so the rules were changed to send every title that suggests perturbation prediction to manual reading. A second hand check of <<flow.check.n>> of the <<flow.rule_excluded>> remaining rule-based exclusions found one clear error. The exact 95% interval for that error rate is <<flow.check.lo|.2%>> to <<flow.check.hi|.1%>>, so up to about <<flow.check.max_missing>> method papers may be missing. Papers that test the provenance of prior knowledge are less likely to be missed, because they were also sought by full-text and web search.

## 1.2 The task

Perturb-seq measures transcriptomes after pooled CRISPR perturbations [@dixit2016; @adamson2016]. Screens now reach genome scale in a single cell line [@replogle2022], exist for several lines [@nadig2025], and have been done in primary T cells [@cd4atlas2026]. The task considered here is to predict the mean transcriptional response to perturbing a gene that was **not** perturbed in training, in the same cell context. Combinations of perturbations [@norman2019] and transfer to new cell contexts are related tasks with different difficulty.

A gene absent from training has no measured response, so every method must place it relative to genes that were perturbed. This is where prior knowledge enters. As Scouter's authors put it, any feasible algorithm must represent an unseen gene in the same space as seen genes [@zhu2025scouter], and large models that learn one symbol per perturbation cannot extrapolate to unseen symbols without suitable embeddings [@miladinovic2025lpm].

## 1.3 LR1: Which methods, and what knowledge do they use?

Methods can be ordered by where the representation of an unseen gene comes from.

1. **Curated functional annotation.** GEARS propagates perturbation embeddings over a Gene Ontology (GO) graph; its authors call the graphs instrumental for unseen genes and note that they limit predictions for genes that are poorly connected [@roohani2023gears]. AttentionPert [@bai2024attentionpert] is described as a GEARS variant that also uses GO [@li2024kg_ieee]. Later work changes the graph: a GO graph augmented with disease and drug relations [@li2024kg_ieee], degree-dependent truncation of the GO graph [@hou2026gat_ieee], or regulatory databases added to GEARS [@grngears2026]. PerturbNet encodes genes by GO terms after removing three evidence codes [@yu2025perturbnet].
2. **Interaction networks.** TxPert combines STRING, GO and two graphs derived from imaging and transcriptomic perturbation screens [@wenkel2025txpert_arxiv; @wenkel2026txpert]. SLIM puts STRING embeddings into a small ridge model [@slim2026]. Stable-Shift and PerturbGraph combine STRING, topology and GO [@stableshift2026; @perturbgraph2026]. COMPASS predicts how far a response departs from the shared response from STRING embeddings [@compass2026].
3. **Text.** GenePert, scGenePT, scLAMBDA and Scouter use language-model embeddings of gene descriptions [@chen2024genepert; @istrate2024scgenept; @wang2024sclambda; @zhu2025scouter]. MechPert, SynthPert, PertMind and AROMA let language models reason over text or retrieved knowledge [@mechpert2026; @synthpert2025; @pertmind2026; @aroma2026].
4. **Other perturbation data.** In the benchmark of @ahlmann2025 the most useful perturbation embedding was learned from another perturbation screen. PRESAGE reports that the choice of knowledge source matters more than architecture and that perturbation data from other systems is the strongest source [@littman2025presage]. In MORPH, embeddings from DepMap viability screens were consistently best, and the authors note that they are the only prior built directly from perturbation experiments [@morph2025]. In a community challenge in T cells, performance was determined mainly by the data behind the gene features, and features from perturbation data did best [@tcellchallenge2026]. pertTF takes its representation of unseen genes from a graph network fitted to GO and to a published K562 screen [@perttf2026].
5. **Simple predictors.** @fawkes2026kg average the training responses of a gene's neighbours in a knowledge graph and report that this beats every method tested except TxPert. RELAY, a kernel ridge model over five knowledge sources, is the best method in its own comparison, and every language-model and expression-based baseline there falls below a simple per-gene prior on its differential-expression score [@relay2026]. Standard regressors on GO features, or general tabular models, are competitive [@csendes2025; @panagopoulos2026pitfall; @tabular2026].

Across these studies, what separates methods on unseen genes is the source of the gene representation more than the capacity of the model. The broadest comparison (over 600 embedding and task pairs) concludes that the strongest pretrained embeddings are those derived from prior knowledge [@foundation2026].

## 1.4 LR2: How are they evaluated, and what is wrong with it?

**Simple baselines.** Predicting the mean training response matches or beats deep and foundation models in independent benchmarks [@ahlmann2025; @csendes2025; @wong2025], and zero-shot foundation-model embeddings give no consistent improvement over baselines [@wenteler2024]. Methods trained in the expression space can report Pearson correlations above 0.98 that leave no room to separate models [@grngears2026]; one study contrasts a global Pearson of 0.977 with a Pearson of 0.076 on the change [@gao2026deltagap]. Two IEEE papers in this review compare with GEARS and a no-change baseline but not with the train mean [@li2024kg_ieee; @grngears2026].

**Systematic variation.** Much of a response is shared across perturbations. @vinas2025systema quantify this in ten datasets, propose measuring change from the centroid of perturbed cells, and find skill mainly for functionally coherent groups such as ribosomal genes. @ambimod2026 pair every score with a train-mean reference and find a gain in RPE1 and none in K562.

**The reference.** Deltas from a shared control pool share its noise, which inflates correlations even for uninformative predictions; the inflation shrinks as the number of control cells grows [@spurious2026; @mejia2025diversity]. Reallocating control cells can reverse rankings [@refcell2026].

**A live dispute.** @miller2026natbt show that common metrics are frequently miscalibrated and that deep models can beat uninformative baselines on calibrated ones; @sbb2026 find that complex models often still fail to surpass linear ones. Large comparisons agree that performance depends on effect size and on the metric, and that different metrics measure different signals [@sciadv2026; @natmeth2026bench].

**Data quality and ceilings.** In one audit, 65% of 7,170 perturbations were unreliable [@reliable2026]. In the genome-wide K562 screen the average perturbation has 3.25 differentially expressed genes, against 102.09 in the Norman screen [@miller2026natbt]. Split-half ceilings assume independent halves, but cells in pooled screens share clones; the resulting excess was large in a primary T-cell screen and small relative to real effects in cell-line CRISPRi screens [@clones2026].

**Splits.** Most studies whose splits could be checked hold out genes at random. Several look beyond that, each in a different way:

| Study | Split | What it lacks for our question |
|---|---|---|
| @elperturb2026 | clusters of the measured responses held out whole, against a random split of the same sizes; scores on unseen genes fall by about 10% to more than 40% | distance is defined from outcomes, not by the knowledge the model uses; every model has the same prior, so its benefit is not separated from the difficulty of the split |
| @foundation2026 | whole HGNC gene families held out (supplement); the gain of every embedding over the training mean falls, and the order of embedding families, prior knowledge first, holds | families come from HGNC, not from the prior tested; the null is an unstructured random embedding; the share of the benefit that survives is not estimated |
| @park2026genelevel | training sets of high or low prior similarity to fixed test genes, matched in prior agreement; high similarity predicts better | accuracy, not the benefit over a null prior; one screen |
| @decoder2026 | eight gene families (ribosome, splicing, cell cycle and others) removed from training, decoder retrained | no knowledge prior; no control of equal training size |
| @ambimod2026 | transcription-factor families and balls in a sequence-embedding space, 490 targets in K562 | sequence features only; no control of equal training size found |
| @stableshift2026 | one graph-aware split; the order of methods is kept (cosine 0.558, 0.535, 0.528) | no reference without a prior and no control of equal training size; the supplement, which reports the split, was obtained after this review and read on 2026-12-06: the split's construction is not stated, and accuracy falling with the distance in the STRING graph is given in words only |
| @latentdyn2026 | distance from training measured in a GO embedding | reported as a gradient, not as a split; association only |
| @morph2025 | outlier split | different purpose |

**Target leakage and statistics.** The targeted gene itself must be excluded, or a model scores by predicting the knockdown [@kernfeld2025; @cee2026]. Among the studies read, two use target-gene cluster bootstraps for uncertainty [@ambimod2026; @locked2026]. One study ran a locked, pre-registered protocol and found that in-distribution success did not transfer [@locked2026], and another compares foundation models with pre-registered linear and nearest-neighbour baselines [@vcbench2026]. Pre-registration is therefore rare in this field but not new.

## 1.5 LR3: Does prior knowledge help, and what do the controls show?

| Study | Control on the knowledge | Finding |
|---|---|---|
| @roohani2023gears | remove the GO graph or all graphs | graphs are instrumental for unseen genes |
| @wenkel2026txpert | random rewiring of STRING edges from 0% to 100%; edge removal | steady decline with rewiring; robust until more than 60% of edges are removed |
| @ni2027kgbench | ten exact-degree rewired graphs, dense and self-edge graphs | STRING and GO add +0.011 Pearson r over degree-matched rewires; the authors call the improvement modest, and the primary comparison was formulated during peer review |
| @sclong2026 | no GO graph; random GO graph | full model generally better than both |
| @genegeoflow2026 | shuffled graph coordinates; learned gene identity; no graph | mean Pearson delta 0.8153 aligned, 0.4387 shuffled, 0.3981 learned identity, 0.1450 without graphs |
| @sccvae2026 | randomly generated causal graph | learned or inferred graph better on a distribution-level metric |
| @ickg2026 | PageRank on permuted graphs | literature-derived graph better than permuted graphs |
| @kernfeld2025 | dense and empty regulatory networks | on most metrics the mean, median or empty network is among the best |
| @structure2026 | random-structure null for structures from seven sources; the same search on permuted data; gene names replaced by aliases for a language-model proposer | no source beats a regularized linear map |
| @gao2026deltagap | three ways to add GO to GEARS | ineffective or harmful |
| @interactions2026 | remove the GO graph, the co-expression graph, or both, from GEARS | removing GO is slightly worse; removing co-expression is clearly better |
| @drift2026 | sequence embedding alone, without STRING and Reactome | STRING and Reactome matter most for unseen genes |
| @park2026genelevel | agreement between prior and response similarity | accuracy tracks prior agreement and prior-derived train–test similarity |
| @littman2025presage | ablation of knowledge sources | source matters more than architecture; embeddings of other Perturb-seq screens are the strongest source |

Three points follow. First, the benefit of a gene-similarity prior over no prior is well supported. Second, controls on its *topology* are common: rewired, permuted or random graphs appear in at least six of the studies above, one of them degree-matched. A shuffled-graph control alone is no longer a contribution. Third, the results conflict when knowledge enters as a regulatory structure [@kernfeld2025; @structure2026] or is added to a model that already uses GO [@gao2026deltagap]. What the prior contributes seems to be similarity between perturbed genes, not mechanism.

The perspective by @mechops2026 states the open problem in general form: no identified study isolates biologically specified structure against late fusion, capacity-matched and rewired controls under one locked evaluation. It also asks that leakage controls cover the corpora used for pretraining, not only the labelled data.

## 1.6 LR4: Has the provenance of the knowledge been tested?

Full-text searches in Europe PMC, combining perturbation-response prediction with each control:

| Control sought | Hits | What the relevant hits do |
|---|---|---|
| Evidence codes | <<flow.hits.G1_evidence_codes>> | PerturbNet removes IEA, ND and NAS annotations as preprocessing and does not test the effect [@yu2025perturbnet] |
| Dated releases, temporal or information leakage | <<flow.hits.G2_dated_release>> | one uses the phrase for differentially expressed gene lists [@pertadapt2026]; none dates the prior |
| Annotation, study or literature bias | <<flow.hits.G3_annotation_bias>> | closest: well predicted perturbations are hubs of a literature-derived graph [@ickg2026] |
| Protein-complex hold-out | <<flow.hits.G4_complex_holdout>> | none uses it for perturbation prediction with a knowledge prior |
| Rewired, permuted or random graphs | <<flow.hits.G5_graph_null>> | @ni2027kgbench; @sclong2026; @sccvae2026; @mechops2026 (proposal) |
| Circularity of prior knowledge | <<flow.hits.G6_circularity>> | none |
| Pre-registration | <<flow.hits.G7_prereg>> | proposals; @vcbench2026; @locked2026 was found through citations |

Titles and abstracts of all <<flow.n_gap_hits>> distinct hits were read; the full text could be retrieved for <<flow.n_gap_fulltext>>, and the matching passages were read (`literature/gap_hits.csv`). Europe PMC's full-text index does not cover most arXiv papers and many bioRxiv preprints, so these counts are not exhaustive. The web searches and the reporting audit were added for that reason.

Nearest evidence, by type:

- **Time.** No study found dates a knowledge prior and measures the effect. Stable-Shift states the working assumption of the field: prior information "is treated as external knowledge available before perturbation experiments" [@stableshift2026]. MechPert's authors warn that the screen it is evaluated on is probably in the language model's training data and ask for evaluation on later screens [@mechpert2026], and @elperturb2026 say the same of a language-model method in their benchmark. The nearest measurement is in another task. AssayBench ranks hits of 1,920 phenotypic CRISPR screens with language models under a split by publication year; language models lose more than trained rankers on the newest screens, and the apparent time effect is largely explained by how often a screen was cited, which the authors read as consistent with memorization [@assaybench2026]. A language model cannot be rewound to an earlier state of knowledge. An archived graph can.
- **Evidence.** Only the untested filter in PerturbNet. The strongest reported priors are partly *made from perturbation screens* [@wenkel2026txpert; @littman2025presage; @morph2025; @tcellchallenge2026], which is the closest kind of evidence to the outcome. In PRESAGE, the screen-derived sources for the K562 genome-wide screen include the K562 essential screen, which the same paper uses as a biological replicate of it [@littman2025presage]. EMBER's authors note that STRING and GO draw partly on the same literature [@ember2026].
- **Proximity.** The profiles of genes in the same CORUM complex correlate at a median of 0.61, against 0.10 for all gene pairs [@replogle2022]: complex members are near-duplicates in response space. @park2026genelevel show by association that accuracy tracks prior-derived train–test similarity, and by intervention that training sets chosen to be similar to fixed test genes predict them better than dissimilar sets of matched prior agreement. @foundation2026 hold out whole HGNC gene families: the gain of every embedding over the training mean falls, and the order of embedding families holds, with a random embedding as the null. @elperturb2026 hold out clusters of the measured responses, and @decoder2026 hold out gene families without a knowledge prior (section 1.4). A software project released in November 2026 fits responses from CORUM membership alone and reports no gene-specific generalization when all complexes of a test gene are withheld (github.com/santur90/Perturbseq-effect-atlas; its README notes that the model uses only complex membership, so withheld complexes cannot be predicted by construction). None of these defines relatives by the prior being tested, compares the benefit of the prior with a matched null prior in the same split, or estimates how much of that benefit survives.
- **Attention.** The evidence points both ways. Accuracy falls for genes with fewer connections or less literature in GEARS, Fawkes et al., TxPert and EMBER [@roohani2023gears; @fawkes2026kg; @wenkel2026txpert; @ember2026], but in TxPert the general baseline shows the same pattern, which its authors attribute partly to effect size. The *gain* from knowledge can run the other way. In AROMA the gain from its retrieval, graph and sequence modules together is larger for genes with little literature in all four lines (RPE1: +0.08 for the most mentioned genes, +0.15 for the least), but the text does not say whether the stratified genes are the perturbed or the measured ones [@aroma2026]. EMBER gains more over its strongest baseline for genes with few STRING edges, although its authors say that this does not show independence from bias in the prior [@ember2026]. MechPert can do worse than random sampling in less studied lineages [@mechpert2026]. @park2026genelevel note that requiring coverage by all of their eight priors may favour well-characterised genes. No study found estimates how the benefit varies with study intensity after adjusting for effect size, and none removes knowledge about particular genes to see what happens to their predictions.

## 1.7 LR6: Do papers say which release of the knowledge they used?

The protocol was extended before any paper was coded (Amendment 1); four clarifications made during coding are recorded there. The frame holds <<audit.frame>> included method, benchmark and targeted records. Full text was openly readable for <<audit.open>> (<<audit.open_pmc>> in PubMed Central, <<audit.open_arxiv>> on arXiv). Of these, <<audit.eligible>> feed curated annotation, a network database or text about genes to a model they propose, or study that input.

| Reporting of the release | Papers |
|---|---|
| dated (release, version or download date) | <<audit.dated>> |
| partly dated | <<audit.partial>> |
| inherited from another paper's package or files, without its release | <<audit.inherited>> |
| named or cited, no release | <<audit.undated>> |

- <<audit.no_date>> of <<audit.eligible>> papers (<<audit.share_no_date|.0%>>) give no date from which the state of the knowledge could be found.
- <<audit.inherited>> take the knowledge from another paper. Of these, <<audit.from_gears>> rely on GEARS, whose GO file was deposited on <<dates.gears_go_file.deposited>>, and <<audit.from_genept>> take text embeddings from GenePT (record dated <<dates.genept.deposited>>) [@roohani2023gears; @chen2023genept]. These dates are upper bounds for what the files contain.
- Of the <<audit.any_date>> papers that give a date, <<audit.later>> use knowledge later than the earliest screen they are evaluated on [@ember2026; @genegeoflow2026; @perturbdiff2026] and one uses earlier knowledge [@adapert2026].
- Papers that restrict the knowledge because of its origin: <<audit.restricts_evidence>> by evidence [@yu2025perturbnet], <<audit.restricts_date>> by date. Papers that name bias, age or lack of independence of the knowledge they use: <<audit.discusses>>. Papers that report accuracy by how much is known about the perturbed gene: <<audit.stratifies>>.

The audit describes what papers report, not errors: repositories and supplements were not searched, and a later release is not necessarily harmful. That is what has to be measured.

## 1.8 LR5: What do neighbouring fields teach?

| Threat | Evidence in a neighbouring field | Remedy used there |
|---|---|---|
| Time | Genes change "functional identity": 20% no longer match themselves after two years of GO releases [@gillis2013]; enrichment results are inconsistent between early and recent releases [@tomczak2018]; cross-validation is not adequate for estimating performance or ranking methods [@kahanda2015]; language models lose most on the newest screens [@assaybench2026] | Time-delayed evaluation, with separate no-knowledge and limited-knowledge sets [@jiang2016cafa2] |
| Evidence | Accuracy of function prediction rises from 0.72 to 0.87 when computational evidence is allowed, at equal numbers of annotations [@rogers2009]; 0.14% of articles supply annotations for 25% of proteins [@schnoes2013]; 66% of assessed GO groups share publications with interaction databases [@gillis2013] | Evidence-code restriction; removal of high-throughput bias [@joshi2023gothresher] |
| Proximity | Protein-interaction prediction becomes random once similarity between training and test is minimized [@bernett2024]; performance differs sharply by class of test pair [@park2012flaws]; a regulatory-edge signal survives holding out either partner and vanishes when both are held out [@residual2026]; a chemical perturbation benchmark falls from 0.362 to 0.118 under joint hold-out while a size-matched random control stays at 0.336 [@chemleak2026] | Similarity-controlled splits with size-matched controls |
| Attention and degree | 58% of GO annotations describe 16% of human genes [@tomczak2018]; annotation inequality rose from a Gini coefficient of 0.25 in 2001 to 0.47 in 2017 [@haynes2018] and remains high [@phan2025longitudinal]; much apparent success assigns functions to well-annotated genes [@pavlidis2012f1000]; most active-module methods do no better than on degree-matched random networks [@lazareva2021]; models learn from degree and annotation imbalance [@chatterjee2023aibind; @bonner2022]; annotation depth can inflate target prioritization [@ignite2026] | Degree-matched nulls [@zietz2024]; stratification by knowledge |
| Concentration | Functional information in gene networks is concentrated in very few interactions that do not generalize [@gillis2012]; degree and multifunctionality alone drive much of guilt-by-association [@gillis2011] | Edge-level analysis |

Research attention itself is predictable from generic gene properties [@stoeger2018], and study bias alone can produce the degree distributions of interaction networks [@blumenthal2024]. Leakage of these kinds is common: one survey counts 17 fields and 294 papers [@kapoor2023].

## 1.9 Synthesis

**Established.** (1) Predicting unseen genetic perturbations is hard, and simple baselines are strong. (2) Standard metrics reward shared responses and shared references. (3) Gene-similarity priors are the most effective ingredient for unseen genes, and simple predictors are enough to use them. (4) Topological nulls reduce but do not remove the benefit. (5) Papers rarely say which state of knowledge they used.

**Contested.** (1) Whether deep models beat uninformative baselines once metrics are calibrated. (2) Whether GO helps beyond what a model already encodes. (3) How close current methods are to experimental reproducibility, given that split-half ceilings can be inflated. (4) Whether knowledge helps least or most for genes that have received little study.

**Unknown, as far as this search can tell.** How much of the benefit of prior knowledge remains when that knowledge is restricted to what was recorded before the experiment, to particular kinds of evidence, or to genes without a near-duplicate in training; and how the benefit depends on the amount of study a gene has received, separately from how strong its effect is. Each of these has changed conclusions in at least one neighbouring field.

## 1.10 What this review changes about our own earlier work

The DeltaAudit releases made statements that must be read in this light.

1. **The shuffled-graph test is not new in kind.** Rewired, permuted or random graphs were used by TxPert, Ni et al. (degree-matched), scLong and GeneGeoFlow, among others. Our label-permutation and double-edge-swap nulls are a pre-registered replication on a perturbation-specific metric.
2. **The neighbour average matching the network is not new.** @fawkes2026kg reported it first, on four cell lines.
3. **Pre-registration is not a first** [@locked2026; @vcbench2026].
4. **raw_r is exposed to shared-control inflation** [@spurious2026]; pspec_r is not exposed to control noise, because the control cancels in both the prediction and the truth for predictions that are weighted means of training responses. It does share the train mean between prediction and truth, which is why no-change scores above zero on it.
5. **Our split-half ceiling was called conservative.** That holds for cell number but ignores shared clones, which push the other way. The published excess for cell-line CRISPRi screens is small [@clones2026], so the direction of the net bias is unknown here.
6. **Our random splits leave near-duplicates in training.** On Replogle, <<g.datasets.replogle_k562.proximity.share_in_same_cluster_as_training_gene|.0%>> of held-out genes share a GO cluster with a training gene and <<g.datasets.replogle_k562.proximity.share_with_training_gene_at_jaccard.0~5|.0%>> have a training gene at GO Jaccard of at least 0.5. On Norman, where the gains were small, these figures are <<g.datasets.norman.proximity.share_in_same_cluster_as_training_gene|.0%>> and <<g.datasets.norman.proximity.share_with_training_gene_at_jaccard.0~5|.0%>> (`analysis/graph_premise.json`; no outcome data used).
7. **Our GO graph is later than both screens.** It uses release <<g.go_release>>; the screens became public on <<dates.screens.norman.first_public>> and <<dates.screens.replogle.first_public>>. The release is stated in the write-up, but its relation to the screens is not discussed there.

## 1.11 Limits of this review

- One reviewer and no independent second screener; many included methods were read only as abstracts. The audit in section 1.7 was coded by the same reviewer; one of its codes was first assigned with a search pattern that was too narrow and had to be redone (protocol, clarification 4).
- Relevance-ranked caps of 100 records per search; English only; no Semantic Scholar (rate-limited) and no bioRxiv full text (its site blocks automated reading, and that block was respected).
- **Papers that had to be read in full before the analysis plan is frozen** (gate G1 of Stage 3), because they are closest to the gap and had been read only as abstracts when this review was written: @park2026genelevel, @ni2027kgbench, @elperturb2026, @foundation2026, @littman2025presage, @structure2026, @slim2026, and the supplement of @stableshift2026. (TxPert, the shared-control paper and the calibration paper have since been read in full. So, on 2026-12-03, have six of the eight and the main text of Stable-Shift, for gate G1 of Stage 3, and on 2026-12-06 the supplement of Stable-Shift and the full text of @ni2027kgbench, which the author supplied; all eight are read. Record: `literature/g1_reading.md`.)
- The field moves quickly: many of the works cited appeared in the six months before this search. The gap searches must be rerun before submission.

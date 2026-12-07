# Gate G1: reading of the eight closest papers

Decided on 2026-12-03 (day 0) for seven of the eight papers, and on 2026-12-06 for the supplement of Stable-Shift and for Ni et al., whose full text the author supplied that evening. All eight are read, and the gate is closed. The gate is defined in Stage 2, section 2.11, and Stage 3, section 3.11.

## 1. The question of the gate

Has any of these papers already intervened on the provenance of a knowledge prior, with matched controls? Provenance means when the knowledge was recorded (time), what kind of evidence supports it (evidence), how much attention its genes have received (attention), and how close the test genes are to the training genes in the knowledge (proximity). If one has, the rule of Stage 2 is to narrow the question or stop.

## 2. What was read, and how

The author supplied the PDFs on 2026-12-03. They are kept, not committed, in `paper/literature/pdfs/`; the bioRxiv files were downloaded by hand, because bioRxiv blocks automated reading and that block is respected. For each paper the text was extracted and these parts were read: every results section; the methods that say how splits, controls, baselines and knowledge sources were built; the discussion and the stated limitations. The whole text, including any supplement inside the PDF, was also searched for words of time (release, version, date, temporal, prospective), evidence (evidence code, IEA, electronic annotation, text mining, channel), attention (study bias, well-studied, understudied, citation, publication, PubMed, Pharos, ascertainment) and proximity (hold-out, family, cluster, split, similarity, null, random, permuted, rewired). Every DOI below was resolved against Crossref on 2026-12-03; none carries a retraction, correction or expression of concern.

| Paper | DOI or identifier | Text read | Level | SHA-256 of the PDF (first 16) |
|---|---|---|---|---|
| Park, Sim and Hwang 2026 | 10.64898/2026.11.08.765139 | bioRxiv preprint: main text, methods, figure legends; supplementary figures are not in the PDF | F | de142ff10d9af3c9 |
| Tiwari et al. 2026 (EL-PERTURB) | 10.64898/2026.10.16.759604 | bioRxiv preprint: main text and the supporting methods in the same PDF | F | 2a1d3f50e3e75203 |
| Cole et al. 2026 | 10.64898/2026.02.18.706454 | bioRxiv preprint, version 2: main text, methods, and the supplement in the same PDF | F | 5728776851f66fda |
| Littman et al. 2025 (PRESAGE) | 10.1101/2025.06.03.657653 | bioRxiv preprint: main text, methods, extended data legends | F | 54093607dba6161b |
| Mahaboob Ali, Delhibabu and Nelson 2026 | 10.64898/2026.11.28.769847 | bioRxiv preprint: main text and methods | F | 2abca15add3daa36 |
| Hu et al. 2026 (SLIM) | 10.64898/2026.08.07.743481 | bioRxiv preprint: main text and methods | F | 296866525f6d451c |
| Dip and Zhang 2026 (Stable-Shift) | arXiv:2606.24940; published version 10.1145/3807503.3820871 | arXiv version 1 (six pages), and the supplement of the published version (BCB 2026, paper 164; five pages), supplied by the author on 2026-12-06 and read in full | F | 548cf99e40c8262c; supplement 99505272c3773571 |
| Ni et al. 2027 | 10.1016/j.compbiolchem.2026.109480 | the published article (ten pages: main text, methods, references), supplied by the author on 2026-12-06 and read in full; its supplementary material (tables S6, S8 and S11, the list of conditions) was not obtained | F | ae3a6ffaa81b7048 |

Levels as in Stage 1: F full text, P full text obtained and relevant parts read, A abstract only.

## 3. Verdict

| Paper | Time | Evidence | Attention | Proximity |
|---|---|---|---|---|
| Park et al. | none | none | gene classes as covariates; coverage by all priors may favour well-characterised genes (stated) | **intervention:** training sets of high or low prior similarity to fixed test genes, matched in prior agreement; also an association |
| Tiwari et al. | leakage of the literature into a language model noted | none | ascertainment bias of the literature named; not measured | **intervention:** clusters of the measured responses held out against a size-matched random split |
| Cole et al. | none | none | one sentence on small molecules | **intervention:** whole HGNC gene families held out against random folds, with a random-embedding null |
| Littman et al. | none | sources ablated; screen-derived sources strongest | not measured | association with neighbour density |
| Mahaboob Ali et al. | none | none | cites an observational result in another task | none (gene names replaced by aliases for a language-model proposer) |
| Hu et al. | none | none | none | none |
| Dip and Zhang | assumed absent: the supplement treats curated annotations as available before the test perturbation is measured | none | annotation bias named as a limitation; stratification by annotation coverage recommended, not reported | one graph-aware split in the supplement, whose construction is not stated; accuracy said to fall with the distance to training genes in the STRING graph (in words, without counts or intervals); no null prior in the split and no size-matched random split |
| Ni et al. | none (the GO release is given only in the supplement) | none | none | none: a fixed panel of 50 held-out guide conditions per dataset, not chosen by relatedness; the controls are on topology (dense, self-edge-only and exact-degree rewired supports) |

**G1 is met for all eight papers and for the supplement of Stable-Shift.** None intervenes on the time, the evidence or the attention of a knowledge prior, with or without matched controls. The study is not stopped.

**The claim of RQ1 is narrowed; its design is not changed.** Three papers hold out or select related genes, and the supplement of Stable-Shift adds a fourth hold-out, a graph-aware split. Stable-Shift's distance diagnostic uses the relations of its own prior (the STRING graph), so defining relatives by the prior being tested is not new; how its split was built is not stated. None of the four measures the benefit of the prior over a null prior run in the same split, or estimates the share of that benefit that survives with an interval and a rule fixed in advance. Those two things are what RQ1 adds, and the paper must say so and cite the four. Cole et al. is the nearest: a knowledge-defined hold-out (HGNC families) with a null, in which the gains of every embedding fall and their order is kept. Its direction is the reference against which the result of RQ1 is to be read.

**RQ2, RQ3 and RQ4 are unaffected.** No paper dates a prior, removes a class of evidence, or changes how much is known about a gene.

## 4. Notes per paper

### 4.1 Park, Sim and Hwang (2026)

- **What it does.** Builds gene-similarity profiles for eight knowledge sources (GenePT, scGPT, MSigDB, STRING, the regulatory network of Marbach et al., UnTANGLeD, PERISCOPE, DepMap) and for co-function and co-regulation in six Perturb-seq datasets. Asks whether prior agreement and prior-derived train–test similarity, computed without the test response, track the accuracy of GEARS, scLAMBDA and PRESAGE per held-out gene (five-fold perturbation-level hold-out in the framework of Miller et al.).
- **Intervention.** One, on the training set. In the K562 genome-wide screen, five randomly chosen test sets of 100 genes were held fixed; training sets of high or low prior similarity to the test genes were chosen, matched in the distribution of prior agreement; high-similarity sets gave better predictions at every training-set size. The result itself is in Supplementary Figure 6, which is not in the PDF; the design is in the methods and the result is stated in the main text.
- **Provenance.** No dates and no evidence classes. The covariates are gene classes (common essential, signalling, transcription factor) and expression, not study intensity. The authors note that requiring coverage by all eight priors may favour well-characterised genes, and that reuse of the same resources limits the independence of their agreement measures.
- **Consequence.** Closest to RQ1 on the training side: it shows that proximity matters for accuracy. It scores accuracy, not the benefit of the prior over a null prior, and its matched quantity is prior agreement.

### 4.2 Tiwari et al. (2026), EL-PERTURB

- **What it does.** Benchmarks 20 model configurations in six architecture classes, all given the same 40-source PRESAGE embedding, on the essential screens of K562, HepG2, RPE1 and Jurkat (1,060 shared targets) and on four genome-wide screens; one cell line is the target and the others are references; 10%, 30% or 50% of the target screen is used for training.
- **Intervention.** K-means clusters (K = 10) of the measured pseudobulk responses are assigned whole to training or test, against a random split of the same sizes, with three seeds each. On unseen genes of the K562 essential screen, scores fall by about 10% to more than 40%. The clustered folds are also further apart in the prior's embedding space (supplementary table, not in the PDF). The authors chose response-space clusters over gene function or family on purpose, arguing that molecular function is a poor proxy for the phenotype of a knockdown.
- **Provenance.** No dated prior. They note that a language model used by one method may have seen the literature, so leakage cannot be ruled out, and they call for mechanism priors that reduce the ascertainment bias of the literature. Neither is measured.
- **Consequence.** A proximity intervention with a control of equal size. Every model has the same prior and no model is run without it, so the benefit of the prior is not separated from the difficulty of the split. Relatedness is defined from outcomes, which RQ1 avoids by design.

### 4.3 Cole et al. (2026)

- **What it does.** Compares more than 600 embedding and task pairs with lasso and k-nearest-neighbour heads on frozen gene embeddings, on the four essential screens and others, and on chemical screens. Negative controls: the training mean, no change, random embeddings drawn uniformly, PCA of control cells. Positive controls: a noise oracle and an embedding oracle.
- **Intervention.** In the supplement (section A.3.3 and Figure A12), each gene is assigned to its most specific HGNC gene family (84% of the genes of the essential screens fall into families with more than one gene), five folds are filled greedily by family size, and the test results are pooled over folds, so that both splits score the same perturbations. In Essential K562 and in iPSC, with a lasso head, the gains over the training mean fall under the family split, and the order of embedding families is kept: prior knowledge, expression, protein, DNA. A random-embedding null is shown beside them.
- **Provenance.** No dates, no evidence classes, no measure of study intensity; one sentence notes that better-studied small molecules probably receive better target suggestions from a language model.
- **Consequence.** The nearest work to RQ1: a hold-out defined by curated knowledge, with a comparison of equal size and a null. It differs from RQ1 in three ways: the families come from HGNC, not from the prior being tested; the null is an unstructured random embedding, not the prior relabelled within annotation strata; and the share of the benefit that survives is not estimated, has no interval, and is not decided by a rule.

### 4.4 Littman et al. (2025), PRESAGE

- **What it does.** An attention-based model over embeddings of 40 knowledge sources (GO, Reactome, STRING, ESM, BioGPT, GenePT, imaging and viability screens, other Perturb-seq screens). Five screens (four essential, K562 genome-wide); random five-fold splits; baselines: the training mean, GEARS, scGPT, scLAMBDA.
- **Interventions on the knowledge.** Ablations only: linear and nearest-neighbour heads; variants given only GO, only GenePT or only scGPT embeddings; a variant given only other Perturb-seq screens, and one given them in addition. Embeddings from other Perturb-seq screens are the strongest source. For the K562 genome-wide screen these sources are all four essential screens, including the K562 essential screen, which the same paper uses as a biological replicate of the genome-wide screen's essential genes.
- **Provenance.** No null embedding, no dated or typed control. Accuracy correlates with the density of training genes around a test gene in the embedding space (Pearson r = −0.51), an association. Lower accuracy on non-essential genes is attributed partly to their absence from the screen-derived sources.
- **Consequence.** No provenance intervention. It strengthens the motivation of RQ3: the strongest prior is made from perturbation screens, and in one case from a replicate of the test data.

### 4.5 Mahaboob Ali, Delhibabu and Nelson (2026)

- **What it does.** Compiles regulatory structures from seven sources into one executable grammar and scores them leave-one-perturbation-out on a genome-scale CD4+ T-cell atlas. Three nulls: random structures of the same number of edges, the maximum of independent draws, and the same search run on data with the perturbation–response pairing permuted. A language-model proposer is run in five arms: unchanged; gene symbols replaced by random aliases; pairing permuted; both; and with a description of training responses.
- **Finding.** No structure source beats a regularised linear map, and searched structures mostly reflect the selection done by the search.
- **Provenance.** The alias arm withholds named knowledge from a language model. It is the nearest thing to a provenance intervention among the eight, but it concerns a proposer of structures, not a knowledge-graph prior, and has no dated or evidence-typed version. The paper cites a benchmark of language models (SciHorizon-GENE) in which accuracy tracks the research attention a gene has received; that result is observational and in another task.
- **Consequence.** None for the design.

### 4.6 Hu et al. (2026), SLIM

- **What it does.** A bilinear ridge model: 64-dimensional node2vec embeddings of STRING 12.0 for the perturbed gene, ten principal components of the expression readout. K562, RPE1, HepG2, Jurkat and Norman, with the GEARS simulation split; baselines scLAMBDA, GEARS, scGPT, CPA and the linear model of Ahlmann-Eltze et al.
- **Controls on the knowledge.** STRING replaced by DepMap or GenePT embeddings; no null embedding.
- **Provenance.** None. The authors note that much of STRING's evidence comes from curated databases and text mining and is absent from expression data.
- **Consequence.** None.

### 4.7 Dip and Zhang (2026), Stable-Shift

- **What it does.** Fits a low-rank response basis on training genes and predicts a held-out gene's coordinates with graph convolution over STRING, node2vec, control-cell statistics and GO; K562 essential and Norman; five random unseen-gene splits. Stress tests, reported in the supplement: a graph-aware split (cosine 0.558 against 0.535 and 0.528 for the next methods), residualised responses, removal of frequently responding genes, distance-stratified analyses and ablations of feature groups.
- **Provenance.** The priors are described as external knowledge available before the experiments; annotation bias of STRING and GO is named as a limitation. No intervention in the main text, and by the main text's own account none of the supplement's analyses is a time, evidence or attention intervention.
- **Supplement.** Not on arXiv (one version, no ancillary files) and not in the authors' repository (github.com/Sajib-006/PerturbGraph, release v1.0.1, commit 694030d: code and README only; the public code splits genes at random only; still so on 2026-12-06, although the paper says the supplementary materials are there). The ACM Digital Library page refused automated reading. The published version carries another title (*Stable-Shift: Predicting Transcriptional Responses of Unseen Gene Perturbations Using Graph Neural Networks with Biological Priors*). The same authors' bioRxiv preprint (PerturbGraph, 10.64898/2026.03.23.713780) shares the repository. **The supplement itself** (the file of BCB 2026 paper 164, five pages) was supplied by the author on 2026-12-06 and read in full. It defines the evaluation (random unseen-gene partitions of about 70/15/15, five of them for the robustness table), leakage controls that let graph structure, control expression and curated annotations include test genes because they are taken to exist before the test perturbation is measured, feature and encoder ablations (adding GO raises cosine from 0.577 to 0.587 in one controlled run), and stress tests: a graph-aware partition (cosine 0.558 for Stable-Shift, 0.535 for GraphSAGE, 0.528 for CPA, all lower than under the random split), residualised responses, removal of frequently responding genes and GO overlap. The graph-aware split's construction is not stated (it mentions connected components or pathway groups), and the decline of accuracy with the shortest-path distance to the training genes in the STRING graph is given in words only, without bin counts or intervals. The supplement also says that several settings (latent rank, embedding sizes, STRING threshold, hidden width, learning rate, patience) were not in its source and are not reported. It recommends stratifying by annotation coverage and pre-registering a prospective test, and does neither.
- **Consequence.** A proximity stress test on the prior's own graph, without a reference run without the prior or a size-matched random split. No intervention on time, evidence or attention. This narrows the claim of RQ1 (section 3), not its design.

### 4.8 Ni et al. (2027)

- **Text.** Closed access. Routes tried on 2026-12-03: the BRAC University library (no access, reported by the author); the publisher's page (no open full text; the page could not be read automatically); OpenAlex (closed, no repository copy; PubMed 42860076); a web search for the exact title (no copy). The corresponding authors were asked by e-mail on 2026-12-03. The author supplied the published article on 2026-12-06 (20:58 +06), and it was read in full: main text, methods and references. Its supplementary material was not obtained; G1 does not depend on it.
- **What it does.** One three-layer graph-attention network whose attention is masked by the support graph; only the mask differs between arms. Biological support is STRING v12.0 (combined score above 400) plus GO co-annotation (genes sharing a biological-process term of depth 3 or more; the GO release is in supplementary table S6). Controls: dense support, self-edge-only support and ten exact-degree, component-preserving rewires; a mixed arm adds control co-expression. Four scPerturb datasets (Adamson, Norman, Replogle K562 essential with all 2,057 single-gene perturbations of at least 20 cells, Replogle RPE1); a fixed panel of 50 held-out guide conditions per dataset, three optimisation seeds averaged within a condition; 200, 500 and 1,000 HVGs chosen from training and control cells. Metric: Pearson r of log fold-changes over the HVG panel. Inference: bootstrap over conditions within dataset (20,000 resamples) and Student-t intervals per dataset.
- **Results.** At 200 HVGs STRING-GO beats dense support by +0.016 Pearson r (95% interval +0.010 to +0.022), with the same sign in all four datasets and in 122 of 200 conditions; it beats self-edge-only support by +0.024 and the mean of the ten rewires by +0.011 (+0.005 to +0.017), all ten rewire contrasts positive. The effect shrinks with the panel (+0.009 at 1,000 HVGs; interaction with 200 HVGs -0.006, -0.011 to -0.002). GEARS, scGPT and Geneformer on the same conditions lie within a descriptive band of 0.030 of STRING-GO in 32 of 36 cells; the four outside favour the external model. The authors call the effect modest and state that the primary comparison was formulated and run during peer review, not planned as a confirmatory study.
- **Provenance.** No date, no evidence class, no measure of attention and no relatedness-aware split: the held-out conditions are a fixed panel defined in the supplement. The controls change the topology of the graph, not when, how or about which genes the knowledge was recorded.
- **Consequence.** No claim of RQ1 to RQ4 is narrowed. It is a further example that a degree-preserving graph null is established (Stage 1, section 1.9, finding 1), and its own account of a post hoc primary comparison is a case for registering such tests in advance. Its benefit is small because its metric, Pearson r over all HVGs, is dominated by the response shared by all perturbations; the benefit of this study is measured with the perturbation-specific metric of section 3.6 and is not comparable in size.

## 5. Texts that were missing, and how they were obtained

- **Ni et al., full text.** Requested by e-mail from the author's BRAC University account on 2026-12-03 at 23:30 +06, to both corresponding authors at the addresses in the PubMed record (PMID 42860076). Obtained on 2026-12-06 from the author and read in full (section 4.8).
- **Stable-Shift, supplement.** Requested by e-mail on 2026-12-04 at 09:52 +06 (to its authors). Obtained on 2026-12-06 from the author, who supplied the file of BCB 2026 paper 164, and read in full (section 4.7).
- **Rule (decided on 2026-12-03, `docs/DECISIONS.md`).** Whatever arrives by the end of day 4 (Mon 7 Dec, the day the code is frozen) is read before the deposit. Whatever has not arrived is cited at the level read, and the paper says so. Both missing texts arrived on day 3, before the rule was needed. If a text found later shows a provenance intervention with matched controls, the related work and the claims are narrowed in the paper and the reason is logged; the registered analysis is not changed.

## 6. Leads found during G1 (not part of the gate)

These are for the rerun of the gap searches before submission (days 9 to 12). None has been read.

- Huang et al., *SciHorizon-GENE: benchmarking LLM for life sciences inference from gene knowledge to functional understanding* (KDD 2026), cited by Mahaboob Ali et al.: language-model accuracy tracks research attention per gene. Record not verified.
- Yuan et al., *Plausibility is not prediction: contrastive evidence for LLM-based cellular perturbation reasoning* (arXiv:2606.01042): screened and included in Stage 1, not used as evidence.
- A NeurIPS 2026 spotlight, *Knowledge graphs beat foundation models for gene perturbation prediction, but only the non-causal ones*, seen only as a search snippet while looking for Ni et al.: compares knowledge-graph embeddings across methods; no provenance intervention in the snippet.

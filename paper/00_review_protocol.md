# Literature review protocol

Written on 2026-12-03, before any database search was run. Seven web searches (W01 to W07 in `literature/search_log.csv`; an earlier version of this file said two) and partial readings of a few papers had already been made while deciding whether to write a paper, so this is a structured review, not a blinded or registered systematic review. One reviewer (an AI assistant, checked by the author) screens and extracts; there is no second independent reviewer.

## Review questions

- **LR1.** Which methods predict the transcriptional response to perturbing a gene that was not perturbed in training, and what prior knowledge do they use?
- **LR2.** How are these methods evaluated (data, splits, metrics, baselines, statistics), and what problems with that evaluation are known?
- **LR3.** What evidence is there that gene-level prior knowledge (Gene Ontology, interaction networks, text or sequence embeddings) helps, and which controls separate its biological content from other effects?
- **LR4.** Has anyone tested whether the benefit of such prior knowledge depends on *when* the knowledge was recorded, *how* it was obtained (evidence type), *how much* a gene has been studied, or on near-duplicate genes (the same protein complex) shared between training and test?
- **LR5.** What is known outside this field about bias, circularity and temporal leakage in Gene Ontology and network-based prediction?

## Sources

Europe PMC (PubMed and preprints, including bioRxiv), arXiv, OpenAlex, Crossref (for verification), IEEE Xplore (through the author's browser), and reference lists of included papers (backward search). Search strings and hit counts are in `literature/search_log.csv`.

## Inclusion

1. Predicts, or evaluates the prediction of, transcriptome-wide response to a genetic perturbation **not seen in training**; or
2. introduces a dataset, metric or benchmark used for that task; or
3. studies bias, circularity, evidence quality or temporal leakage in Gene Ontology or gene networks used as predictors (for LR5, any prediction task).

English; peer-reviewed or preprint; 2016 (first Perturb-seq) to the search date for items 1 and 2; any year for item 3.

## Exclusion

Drug or chemical perturbation only; prediction only for perturbations seen in training (new cell type only); no quantitative evaluation; wet-lab screens with no role as a benchmark; duplicates (the peer-reviewed version is kept over the preprint).

## Screening and extraction

Titles and abstracts are screened by the rules above, with a reason recorded for every exclusion among records that match the topic terms (`literature/screening.csv`). Included core papers are read in full text where it is openly available. The level of reading is recorded for each paper: `full`, `partial`, `abstract`. Extracted fields: data, split, prior knowledge, baselines, metric, statistics, controls on the prior, main finding, relevance to LR4.

## Rules for claims

- A statement about a paper is made only if it was found in the text that was read; the reading level is shown.
- "Not found" means not found in the text read, not that the authors did not do it.
- Absence claims ("no study has…") are limited to the searches in the log and carry their date.
- Every reference is checked against Crossref or arXiv, and its record is stored (`literature/references.json`). Nothing is cited from memory.
- Preprints are marked as such.

## Amendment 1 (2026-12-03, written after the main review and before any paper was coded for it)

Reading for LR4 found that the date of the prior is rarely stated. "Rarely" is a claim that can be measured, so the following was added.

- **LR6.** Do papers that use curated annotation, interaction networks or text-derived gene embeddings as model input report which release of that knowledge was used, and is the stated release later than the screens it is evaluated on?

**Frame.** Every included record under items 1 and 2 and the targeted additions (`I1`, `I2`, `T1` in `screening.csv`) whose full text is openly readable as XML in PubMed Central or HTML on arXiv. Passages are found by a fixed pattern search and read; papers are coded from the passages and, where these are unclear, from the methods section.

**Eligible paper.** At least one model fitted or evaluated in the paper takes as input gene-level knowledge of one of these kinds: curated annotation (Gene Ontology, pathways, complexes), a gene or protein network database (for example STRING), a regulatory database, or embeddings of text about genes. Papers that use such a resource only to interpret results, to choose genes or to score predictions are not eligible. Sequence-only embeddings and embeddings learned from expression data are not "knowledge" here.

**Codes** (one per paper; the resource that feeds the model for unseen genes counts, and the best-documented one counts if there are several):

| Code | Meaning |
|---|---|
| `dated` | gives a release date, version number or download date from which the state of the knowledge can be found |
| `partial` | dates some but not all of the knowledge resources that are model inputs |
| `inherited` | takes the resource from another paper's package or files without giving its release |
| `undated` | names the resource and gives no release, version or date |

For `dated` and `partial`: the stated release; the screens it is evaluated on; and whether the release is later than the first public version of the earliest such screen (`later`, `earlier`, `unclear`). Also: whether the paper restricts knowledge by date, evidence or otherwise because of its origin (`restricts`), and whether it discusses the issue at all (`discusses`).

**Clarifications made during coding (2026-12-03).**

1. *Eligibility.* Read literally, the definition above admits every paper that runs GEARS as one of its baselines. Such a run says nothing about how authors report knowledge that they supply themselves, so a paper counts as eligible only if it supplies the knowledge to a model it proposes, or studies the knowledge input of a model (ablates, replaces or compares it). Adding the baseline-only papers would raise the share without a date, because they take the resource from another paper's package.
2. *`discusses`* means that the paper names bias, age or lack of independence of the knowledge it uses. Saying that a resource is incomplete, sparse or not context-specific does not count.
3. *`stratifies`* was added: the paper reports accuracy or gain as a function of how much is known about the perturbed gene (annotation, literature, degree or neighbours).
4. The first coding of `discusses` missed papers because its search pattern was too narrow. All eligible texts were searched again with a broader pattern, which raised the count from three to six, and the same pass assigned `stratifies`. One paper that ablates the GEARS graphs was added to the eligible set.

**What this cannot show.** A missing date in a main text does not mean that the authors do not know it, and code repositories and supplements were not searched. The audit describes reporting, not error.

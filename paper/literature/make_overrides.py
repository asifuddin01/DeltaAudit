"""Decisions made by reading titles/abstracts (U1, U2 and I3 pools) -> overrides.csv. Run after a screen.py run without overrides.csv, then rerun screen.py."""

import csv
import re
from pathlib import Path

HERE = Path(__file__).parent
R = list(csv.DictReader(open(HERE / "screening.csv")))
if not any(r["reason"][:2] in ("U1", "U2") for r in R):
    raise SystemExit(
        "screening.csv already uses overrides.csv: delete overrides.csv and rerun screen.py first"
    )
I1 = """Improving Genetic Perturbation Response Prediction with an Enhanced|SLIM: A small|EMBER: Context|COMPASS: Component|Adaptive Data-Knowledge Alignment|Tabular Foundation Models Are Comp|Learning Adaptive Perturbation-Cond|PerturbAgent|MRFlow|Scouter predicts|scGenePT|GRN-GEARS|A Topology-Aware Graph Attention|GRAPE: Het|scRGP|PIE: Gen|DAPT: Ind|RELAY: Rel|AROMA: Aug|SynthPert|Incorporating valuable prior knowledge|A graph-based learning approach to predict the effects of gene pert|Latent causal diffusions|SPECTRA: pred|GPO-VAE|Dynamic graph prior-guided|DRIFT: Dis|scDFM|PopPert|StateXDiff|Transferring Dense Response|URFPert|PerturbDiff|OCOO-T|D2R2|Fluctuation structure predicts|Co-fluctuations of genes|The manatee|Efficient Data Selection for Training Genomic|Synergy-Aware Residual|CellRFT|VCLMU|Lingshu-Cell|PertMind|Predicting cellular responses to perturbation across diverse contexts with State|Causal models and prediction in cell line|Multimodal physical evidence|Perturbation Curve models|A community machine learning challenge"""
I2 = """PerturBench|Benchmarking Transcriptomics Foundation Models for Perturbation|scArchon|Tracking biological hallucinations|Foundation Models Improve Perturbation|Deep learning perturbation models can outperform|Evaluating Single-Cell Perturbation Response Models Is Far|Reliable single-cell perturbations|Can We Trust In-Distribution|Effects of Distance Metrics|Structure search inflates|An Audit of Perturbation Data|Shared clones make random|A low-rank decoder bottleneck|The projection basis determines|The recoverable resolution|PertDiffBench|VCBench: Benchmarking virtual|Toward subtask-decomposition|Plausibility Is Not Prediction|Right Look, Wrong Destination|Information contracts|Toward immune virtual cells|Learning reproducible cellular perturbation"""
BG = """Predicting the effects of multigene perturbations|Machine learning predicts cellular response to genetic|A Survey of AI Virtual Cells|Virtual Cells Need Context|Explicit Mechanistic Operators|Machine learning for perturbational single-cell|Learning how single cells respond|Machine learning to dissect perturb|AI-driven virtual cell models in preclinical|Toward a foundation model of causal cell"""
I3 = """evidence codes in preventing|impact of multifunctional genes|role of indirect connections|Guilt by Association. Is the Exception|Progress and challenges in the computational prediction of gene function|Assessing identity, redundancy|Biases in the Experimental Annotations|Compensating for literature annotation bias|Bias tradeoffs in the creation|Heterogeneous Network Edge Prediction|Genome-Wide Detection and Analysis of Multifunctional|Positive and negative forms of replicability|A close look at protein function prediction|Dynamics of the discovery process of protein|impact of Gene Ontology evolution|Interpretation of biological experiments changes|Gene Ontology: Pitfalls|Evaluating Computational Gene Ontology|effect of annotation size|Gene annotation bias impedes|CommWalker|GO functional similarity clustering depends|Annotation of gene product function from high|Automatic Gene Function Prediction in the 2020|Benchmarking gene ontology function predictions|Statistical normalisation of network propagation|data leakage in protein-protein interaction|GOThresher|Functional unknomics|Emergence of power law|Cracking the black box|probability of edge existence|GhostBuster|A longitudinal analysis of function|Exploring the Evolution of the Gene Ontology|LAFA: a framework|On the Use of Gene Ontology Annotations to Assess|ortholog conjecture is untestable|Information-theoretic evaluation|NoGOA|Identifying noisy functional annotations|Unbiased Functional Clustering"""


def pick(lst, t):
    return any(re.search(p, t) for p in lst.split("|"))


rows = []
for r in R:
    t, why = r["title"], r["reason"]
    if why.startswith("I3"):
        d = (
            (
                "include",
                "I3 (title read) bias, circularity, evidence or time in annotation/network prediction",
            )
            if pick(I3, t)
            else (
                "exclude",
                "X8 (title read) not about bias in annotation or network prediction",
            )
        )
    elif why[:2] in ("U1", "U2"):
        if pick(I2, t):
            d = (
                "include",
                "I2 (title/abstract read) benchmark, metric or evaluation study",
            )
        elif pick(I1, t):
            d = (
                "include",
                "I1 (title/abstract read) predicts unseen genetic perturbations",
            )
        elif pick(BG, t):
            d = ("background", "B1 review, perspective or news item")
        else:
            d = (
                "exclude",
                "X7 (title/abstract read) other task, modality, or seen/chemical perturbations only",
            )
    else:
        continue
    rows.append([t, *d])
with open(HERE / "overrides.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["title", "decision", "reason"])
    w.writerows(rows)
print(len(rows), "manual decisions")

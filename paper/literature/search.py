"""Run the literature searches in paper/00_review_protocol.md and write search_log.csv + records.

Usage: python search.py <work dir for raw records>. Standard library only.
Abstracts stay in the work dir (not redistributed); search_log.csv holds strings and counts.
"""

import csv
import datetime as dt
import json
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

HERE, OUT = Path(__file__).parent, Path(sys.argv[1])
CAP = 100  # records kept per query and source, by relevance
PERT = '("Perturb-seq" OR "single-cell perturbation" OR "genetic perturbation" OR "gene perturbation" OR "transcriptional perturbation")'
EPMC = {
    "Q1_methods": f'{PERT} AND (TITLE_ABS:predict*) AND (TITLE_ABS:unseen OR TITLE_ABS:"held-out" OR TITLE_ABS:generaliz*)',
    "Q2_benchmarks": 'TITLE_ABS:perturbation AND TITLE_ABS:(benchmark* OR baseline*) AND TITLE_ABS:predict* AND TITLE_ABS:("single-cell" OR "Perturb-seq" OR transcriptom*)',
    "Q3_prior": f'{PERT} AND TITLE_ABS:predict* AND TITLE_ABS:("Gene Ontology" OR "knowledge graph" OR "prior knowledge" OR "gene embeddings" OR "language model")',
    "Q4_metrics": 'TITLE_ABS:perturbation AND TITLE_ABS:(metric* OR "systematic variation" OR "mode collapse") AND TITLE_ABS:("Perturb-seq" OR "single-cell") AND TITLE_ABS:(predict* OR evaluat*)',
    "Q5_go_bias": 'TITLE:("Gene Ontology" OR annotation* OR "gene function") AND TITLE_ABS:(bias* OR circular* OR confound*) AND TITLE_ABS:("gene function prediction" OR "Gene Ontology" OR "study bias" OR "annotation bias")',
    "Q6_network_bias": 'TITLE_ABS:("degree bias" OR "study bias" OR "literature bias" OR "multifunctionality" OR "node degree") AND TITLE_ABS:("protein interaction" OR "gene network" OR "gene networks" OR "disease gene" OR "gene function")',
    "Q7_temporal": 'TITLE_ABS:("temporal holdout" OR "time-split" OR "temporal split" OR "time-delayed" OR "time-stamped" OR "time-lapse evaluation") AND TITLE_ABS:(gene* OR protein*) AND TITLE_ABS:predict*',
}
ARXIV = {
    "Q1_methods": 'abs:perturbation AND abs:gene AND abs:unseen AND (abs:transcriptional OR abs:transcriptomic OR abs:"single-cell" OR abs:"Perturb-seq")',
    "Q2_benchmarks": 'abs:perturbation AND (abs:benchmark OR abs:benchmarking OR abs:baseline OR abs:baselines) AND (abs:"single-cell" OR abs:"Perturb-seq") AND abs:gene',
    "Q3_prior": 'abs:perturbation AND (abs:"Gene Ontology" OR abs:"knowledge graph" OR abs:"prior knowledge" OR abs:"gene embeddings") AND (abs:"single-cell" OR abs:"Perturb-seq" OR abs:transcriptomic)',
    "Q4_metrics": 'abs:perturbation AND (abs:metric OR abs:metrics OR abs:"systematic variation" OR abs:"mode collapse") AND (abs:"single-cell" OR abs:"Perturb-seq") AND abs:evaluation',
    "Q5_go_bias": 'abs:"Gene Ontology" AND (abs:bias OR abs:circularity OR abs:leakage)',
    "Q7_temporal": '(abs:"temporal holdout" OR abs:"time-split" OR abs:"temporal split") AND (abs:gene OR abs:protein)',
}
OPENALEX = {
    "Q1_methods": "predicting transcriptional response to unseen genetic perturbation Perturb-seq",
    "Q2_benchmarks": "benchmark perturbation effect prediction simple baselines single-cell foundation models",
    "Q3_prior": "Gene Ontology knowledge graph prior perturbation prediction unseen genes",
    "Q4_metrics": "evaluation metrics single-cell perturbation response prediction systematic variation",
    "Q5_go_bias": "Gene Ontology annotation bias circularity gene function prediction",
    "Q6_network_bias": "node degree study bias protein interaction network gene prediction multifunctionality",
    "Q7_temporal": "temporal holdout evaluation Gene Ontology function prediction information leakage",
}


def get(url: str) -> bytes:
    for attempt in range(4):
        try:
            req = urllib.request.Request(
                url, headers={"User-Agent": "literature-review-script/1.0"}
            )
            return urllib.request.urlopen(req, timeout=60).read()
        except Exception:
            if attempt == 3:
                raise
            time.sleep(6 * (attempt + 1))
    raise AssertionError


def epmc(q: str) -> tuple[int, list[dict]]:
    u = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode(
        {"query": f"{q} AND (FIRST_PDATE:[2003-01-01 TO 2026-12-03])", "format": "json", "resultType": "core", "pageSize": CAP})  # fmt: skip
    d = json.loads(get(u))
    return d["hitCount"], [
        {"title": r.get("title", ""), "doi": r.get("doi", ""), "year": r.get("pubYear", ""), "authors": r.get("authorString", ""),
         "venue": (r.get("journalInfo") or {}).get("journal", {}).get("title", "") or (r.get("bookOrReportDetails") or {}).get("publisher", ""),
         "abstract": r.get("abstractText", ""), "id": r.get("pmcid") or r.get("id", "")}
        for r in d["resultList"]["result"]
    ]  # fmt: skip


def arxiv(q: str) -> tuple[int, list[dict]]:
    u = "https://export.arxiv.org/api/query?" + urllib.parse.urlencode(
        {"search_query": q, "max_results": CAP, "sortBy": "relevance"}
    )
    x = ET.fromstring(get(u))
    ns = {
        "a": "http://www.w3.org/2005/Atom",
        "o": "http://a9.com/-/spec/opensearch/1.1/",
    }
    time.sleep(3)
    return int(x.findtext("o:totalResults", "0", ns)), [
        {"title": " ".join(e.findtext("a:title", "", ns).split()), "doi": "", "year": e.findtext("a:published", "", ns)[:4],
         "authors": ", ".join(a.findtext("a:name", "", ns) for a in e.findall("a:author", ns)), "venue": "arXiv",
         "abstract": " ".join(e.findtext("a:summary", "", ns).split()), "id": e.findtext("a:id", "", ns).rsplit("/", 1)[-1]}
        for e in x.findall("a:entry", ns)
    ]  # fmt: skip


def openalex(q: str) -> tuple[int, list[dict]]:
    u = "https://api.openalex.org/works?" + urllib.parse.urlencode(
        {"search": q, "per-page": CAP}
    )
    d = json.loads(get(u))

    def text(inv: dict | None) -> str:
        pos = sorted((p, w) for w, ps in (inv or {}).items() for p in ps)
        return " ".join(w for _, w in pos)

    return d["meta"]["count"], [
        {"title": r.get("title") or "", "doi": (r.get("doi") or "").replace("https://doi.org/", ""), "year": str(r.get("publication_year", "")),
         "authors": ", ".join(a["author"]["display_name"] or "" for a in r.get("authorships", [])),
         "venue": ((r.get("primary_location") or {}).get("source") or {}).get("display_name", "") or "",
         "abstract": text(r.get("abstract_inverted_index")), "id": r["id"].rsplit("/", 1)[-1]}
        for r in d["results"]
    ]  # fmt: skip


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    log, seen = [], {}
    for source, fn, queries in (
        ("EuropePMC", epmc, EPMC),
        ("arXiv", arxiv, ARXIV),
        ("OpenAlex", openalex, OPENALEX),
    ):
        for name, q in queries.items():
            try:
                hits, recs = fn(q)
            except Exception as e:
                log.append([source, name, q, "ERROR", 0, str(e)[:80]])
                print(source, name, "ERROR", e)
                continue
            log.append([source, name, q, hits, len(recs), ""])
            print(source, name, hits, len(recs))
            for r in recs:
                key = re.sub(r"[^a-z0-9]", "", r["title"].lower())[:90]
                if not key:
                    continue
                s = seen.setdefault(key, {**r, "found_by": []})
                s["found_by"].append(f"{source}:{name}")
                for k in ("doi", "abstract", "venue"):
                    s[k] = s[k] or r[k]
    with open(HERE / "search_log.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            ["source", "query", "string", "hits", "records_kept", "error", "date"]
        )
        w.writerows([*row, dt.date.today().isoformat()] for row in log)
    (OUT / "records.json").write_text(json.dumps(list(seen.values()), indent=1))
    print("unique records", len(seen))


main()

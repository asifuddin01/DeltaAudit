"""Reruns the gap searches of Stage 1 (G1 to G7, Europe PMC full text; strings in search_log.csv) before
submission, as the review and Stage 2 require, over the whole period up to the day of the rerun, and
lists the records that the searches of 2026-12-03 did not return (gap_hits.csv).

  python3 paper/literature/gap_rerun.py YYYY-MM-DD <work dir>
Writes gap_rerun_<date>.csv (strings, counts then and now) and gap_rerun_<date>_new.csv (the new records:
id, source, DOI, first publication date, title, queries). Abstracts stay in the work dir. Standard
library only.
"""

import csv
import json
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

HERE = Path(__file__).parent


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


def search(q: str, until: str) -> tuple[int, list[dict]]:
    """Every record of a query (cursor paging), first published from 2003 to `until`."""
    out, cursor, hits = [], "*", 0
    while True:
        u = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?" + urllib.parse.urlencode(
            {"query": f"{q} AND (FIRST_PDATE:[2003-01-01 TO {until}])", "format": "json",
             "resultType": "core", "pageSize": 100, "cursorMark": cursor})  # fmt: skip
        d = json.loads(get(u))
        hits = d["hitCount"]
        out += d["resultList"]["result"]
        nxt = d.get("nextCursorMark")
        if not d["resultList"]["result"] or nxt in (None, cursor) or len(out) >= hits:
            return hits, out
        cursor = nxt
        time.sleep(1)


def main() -> None:
    until, work = sys.argv[1], Path(sys.argv[2])
    work.mkdir(parents=True, exist_ok=True)
    log = [
        r
        for r in csv.DictReader(open(HERE / "search_log.csv"))
        if r["query"].startswith("G")
    ]
    then = list(csv.DictReader(open(HERE / "gap_hits.csv")))
    known = {r["id"] for r in then} | {r["pmcid"] for r in then if r["pmcid"]}
    dois = {r["doi"].lower() for r in then if r["doi"]}
    counts, new = [], {}
    for r in log:
        hits, recs = search(r["string"], until)
        (work / f"{r['query']}.json").write_text(json.dumps(recs))
        fresh = [x for x in recs if not ({x.get("id"), x.get("pmid"), x.get("pmcid")} & known)
                 and (x.get("doi") or "").lower() not in dois]  # fmt: skip
        counts.append({"query": r["query"], "date_then": r["date"], "hits_then": r["hits"], "date_now": until,
                       "hits_now": hits, "records_not_returned_then": len(fresh), "string": r["string"]})  # fmt: skip
        for x in fresh:
            e = new.setdefault(x["id"], {"id": x["id"], "source": x.get("source", ""), "doi": x.get("doi", ""),
                                         "first_publication_date": x.get("firstPublicationDate", ""),
                                         "title": x.get("title", ""), "queries": []})  # fmt: skip
            e["queries"].append(r["query"])
        time.sleep(1)
    with open(HERE / f"gap_rerun_{until}.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(counts[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(counts)
    with open(HERE / f"gap_rerun_{until}_new.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["id", "source", "doi", "first_publication_date", "title", "queries"],
                           lineterminator="\n")  # fmt: skip
        w.writeheader()
        for e in sorted(new.values(), key=lambda e: e["first_publication_date"]):
            w.writerow(e | {"queries": " ".join(e["queries"])})
    print(
        json.dumps(
            {
                c["query"]: [
                    c["hits_then"],
                    c["hits_now"],
                    c["records_not_returned_then"],
                ]
                for c in counts
            }
        )
    )
    print("new records:", len(new))


if __name__ == "__main__":
    main()

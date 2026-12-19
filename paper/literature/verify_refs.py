"""Resolve every reference key against Crossref (DOI) or arXiv; write references.json and ../references.bib.

Three things the resolved record does not give correctly, handled below: works with no DOI
(MANUAL), fields a publisher deposited wrongly (CORRECTIONS, YEAR_FROM_PRINT_ISSUE), and the
U+2010 hyphens some publishers put in titles and surnames (fix). The manuscript's own
bibliography is built by paper/build.py from references.json; ../references.bib is a copy for
reading. Re-running the script keeps entries it has already resolved, so every correction is
applied to each entry on the way out and not only when it is first fetched.
"""

import json
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

HERE = Path(__file__).parent
# fmt: off
REFS = {
 # data
 "dixit2016": "10.1016/j.cell.2016.11.038", "adamson2016": "10.1016/j.cell.2016.11.048", "norman2019": "10.1126/science.aax4438",
 "replogle2022": "10.1016/j.cell.2022.05.013", "nadig2025": "10.1038/s41588-025-02169-3",
 # methods and priors
 "roohani2023gears": "10.1038/s41587-023-01905-6", "bai2024attentionpert": "10.1093/bioinformatics/btae244",
 "wang2024sclambda": "10.1101/2024.12.04.626878", "chen2024genepert": "10.1101/2024.10.27.620513", "istrate2024scgenept": "10.1101/2024.10.23.619972",
 "zhu2025scouter": "10.1038/s43588-025-00912-8", "yu2025perturbnet": "10.1038/s44320-025-00131-3", "miladinovic2025lpm": "10.1038/s43588-025-00870-1",
 "littman2025presage": "10.1101/2025.06.03.657653", "wenkel2026txpert": "10.1038/s41587-026-03113-4", "wenkel2025txpert_arxiv": "arXiv:2505.14919",
 "fawkes2026kg": "arXiv:2606.08816", "stableshift2026": "arXiv:2606.24940", "perturbgraph2026": "10.64898/2026.03.23.713780",
 "slim2026": "10.64898/2026.08.07.743481", "li2024kg_ieee": "10.1109/BIBM62325.2024.10822049", "grngears2026": "10.1109/ICDH72779.2026.00041",
 "pertadapt2026": "10.1093/bioinformatics/btag307", "cui2024scgpt": "10.1038/s41592-024-02201-0",
 # evaluation
 "ahlmann2025": "10.1038/s41592-025-02772-6", "vinas2025systema": "10.1038/s41587-025-02777-8", "csendes2025": "10.1186/s12864-025-11600-2",
 "miller2025": "10.1101/2025.10.20.683304", "sbb2026": "10.64898/2026.04.20.719650", "spurious2026": "10.64898/2026.05.07.723486",
 "refcell2026": "10.21203/rs.3.rs-11119348/v1", "sciadv2026": "10.1126/sciadv.aed3414", "natmeth2026bench": "10.1038/s41592-025-02980-0",
 "elperturb2026": "10.64898/2026.10.16.759604", "ambimod2026": "arXiv:2609.32527", "mejia2025diversity": "arXiv:2506.22641",
 "panagopoulos2026pitfall": "arXiv:2610.26267", "gao2026deltagap": "arXiv:2611.10658", "wu2024perturbench": "arXiv:2408.10609",
 "reliable2026": "10.64898/2026.08.11.744177", "debench2026": "10.64898/2026.07.20.739620",
 # controls on prior knowledge
 "ni2027kgbench": "10.1016/j.compbiolchem.2026.109480", "park2026genelevel": "10.64898/2026.11.08.765139", "mechops2026": "10.3390/cells15181711",
 # annotation and network bias
 "ashburner2000": "10.1038/75556", "go2023": "10.1093/genetics/iyad031", "rogers2009": "10.1093/bioinformatics/btp122", "gillis2011": "10.1371/journal.pone.0017258",
 "gillis2012": "10.1371/journal.pcbi.1002444", "gillis2013": "10.1093/bioinformatics/bts727", "schnoes2013": "10.1371/journal.pcbi.1003063",
 "gaudet2017": "10.1007/978-1-4939-3743-1_14", "tomczak2018": "10.1038/s41598-018-23395-2", "zietz2024": "10.1093/gigascience/giae001",
 "blumenthal2024": "10.7554/elife.99951", "joshi2023gothresher": "10.1093/bioinformatics/btad048", "radivojac2013cafa": "10.1038/nmeth.2340",
 "kapoor2023": "10.1016/j.patter.2023.100804",
 # added after snowballing and title searches
 "locked2026": "arXiv:2608.00152", "clones2026": "arXiv:2610.32962", "decoder2026": "arXiv:2611.05849", "foundation2026": "10.64898/2026.02.18.706454",
 "miller2026natbt": "10.1038/s41587-026-03307-w", "structure2026": "10.64898/2026.11.28.769847", "kernfeld2025": "10.1186/s13059-025-03840-y",
 "wong2025": "10.1093/bioinformatics/btaf317", "wenteler2024": "10.1101/2024.10.02.616248", "roohani2025vcc": "10.1016/j.cell.2025.06.008",
 "adduri2025state": "10.1101/2025.06.26.661135", "cee2026": "10.64898/2026.10.03.752923", "chemleak2026": "10.21203/rs.3.rs-10446347/v1",
 "compass2026": "10.64898/2026.08.03.742643", "tabular2026": "10.64898/2026.06.28.735106", "mechpert2026": "arXiv:2602.13791", "hou2026gat_ieee": "10.1109/CYBER71431.2026.11695529",
 "pdsmetric2025": "arXiv:2511.16954", "chen2023genept": "10.1101/2023.10.16.562533", "lin2023esm2": "10.1126/science.ade2574",
 "bernett2024": "10.1093/bib/bbae076", "park2012flaws": "10.1038/nmeth.2259", "chatterjee2023aibind": "10.1038/s41467-023-37572-z", "bonner2022": "10.1093/bib/bbac279",
 "geirhos2020": "10.1038/s42256-020-00257-z", "stoeger2018": "10.1371/journal.pbio.2006643", "haynes2018": "10.1038/s41598-018-19333-x", "lazareva2021": "10.1093/bib/bbab066",
 "phan2025longitudinal": "10.1093/database/baaf036", "kahanda2015": "10.1186/s13742-015-0082-5", "pavlidis2012f1000": "10.12688/f1000research.1-14.v1",
 "jiang2016cafa2": "10.1186/s13059-016-1037-6", "szklarczyk2023string": "10.1093/nar/gkac1000", "tsitsiridis2023corum": "10.1093/nar/gkac1015", "giurgiu2019corum": "10.1093/nar/gky973",
 # added after the full-text searches for LR4 and the reporting audit (LR6)
 "sclong2026": "10.1038/s41467-026-69102-y", "ickg2026": "10.1038/s44387-025-00060-4", "sccvae2026": "10.1371/journal.pcbi.1013194",
 "vcbench2026": "10.64898/2026.06.18.733146", "cd4atlas2026": "10.1016/j.cell.2026.08.002", "residual2026": "10.1186/s12859-026-06538-5",
 "relay2026": "arXiv:2611.37414", "genegeoflow2026": "arXiv:2608.06824", "latentdyn2026": "arXiv:2605.25581", "tcellchallenge2026": "10.64898/2026.05.21.726863",
 "morph2025": "10.1101/2025.06.27.661992", "perttf2026": "10.64898/2026.03.12.711379", "aligned2026": "arXiv:2510.00512", "ember2026": "10.64898/2026.10.28.762655",
 "adapert2026": "arXiv:2602.18885", "perturbdiff2026": "arXiv:2602.19685", "drift2026": "arXiv:2609.35106", "interactions2026": "arXiv:2610.18880",
 "ignite2026": "10.64898/2026.09.12.748195",
 "aroma2026": "arXiv:2604.20263", "pertmind2026": "arXiv:2608.16419", "synthpert2025": "arXiv:2509.25346", "assaybench2026": "arXiv:2605.10876",
 "peidli2024scperturb": "10.1038/s41592-023-02144-y", "wu2019sgc": "arXiv:1902.07153", "nosek2018prereg": "10.1073/pnas.1708274114", "critassess2026": "10.1093/bioadv/vbag290", "lakens2017": "10.1177/1948550617697177",
 # added for the methodology (Stage 3)
 "schuirmann1987": "10.1007/BF01068419", "cameron2008": "10.1162/rest.90.3.414", "field2007": "10.1111/j.1467-9868.2007.00593.x",
 "maccoun2015": "10.1038/526187a", "kramer2010": "10.1021/ci100264e", "roberts2017": "10.1111/ecog.02881", "sheridan2013": "10.1021/ci400084k",
 "friede2006": "10.1002/bimj.200510238", "bouchard2013": "10.1016/j.ijar.2013.01.006", "aickin1996": "10.2105/ajph.86.5.726", "goeman2010": "10.1002/sim.4002", "kapoor2024reforms": "10.1126/sciadv.adk3452", }
# fmt: on

# Works with no DOI, or none that Crossref or arXiv holds. Written out as they stand.
MANUAL = {
    # Cited beside aickin1996 for the Holm adjustment the plan reports. Scandinavian Journal of
    # Statistics has no DOI for it and Crossref holds no record (10.2307/4615733 returns 404),
    # so the entry carries no DOI. JSTOR 4615733.
    "holm1979": {
        "id": "",
        "status": "manual",
        "type": "journal-article",
        "title": "A simple sequentially rejective multiple test procedure",
        "year": "1979",
        "authors": ["Sture Holm"],
        "families": ["Holm"],
        "venue": "Scandinavian Journal of Statistics",
        "volume": "6",
        "pages": "65-70",
    },
    # The release of this predictor that the manuscript refers to when it says that our own
    # earlier release used a GO release later than both screens. Verified 19 December 2026 at
    # https://doi.org/10.5281/zenodo.24759526: v1.1.0, 2 December 2026, resource type Software.
    "deltaaudit2026": {
        "id": "10.5281/zenodo.24759526",
        "status": "Zenodo",
        "type": "software",
        "title": "DeltaAudit: What the metric hides: predicting unseen gene knockdowns",
        "year": "2026",
        "authors": ["Md. Asif Uddin"],
        "families": ["Uddin"],
        "venue": "Zenodo",
        "volume": "",
        "pages": "",
        "note": "Software, version v1.1.0",
    },
}

# Fields that the resolved record gets wrong, with the evidence for each. Applied to every
# entry, cached ones included, so a correction is not lost when the script runs again.
#
# Year: Crossref's "issued" is the earliest date it holds, which for an article published
# online first is the year before the volume it is bound into. Volume and pages come from the
# printed issue, so the year has to come from there too or the three disagree in the reference
# list. Checked on 19 December 2026 against the record of every reference: seven entries move,
# and five of them then agree with the year in their own key. The script now prefers
# published-print over issued, so these are the entries resolved before that change.
YEAR_FROM_PRINT_ISSUE = {
    "gaudet2017": "2017",
    "giurgiu2019corum": "2019",
    "natmeth2026bench": "2026",
    "roohani2023gears": "2024",
    "szklarczyk2023string": "2023",
    "tsitsiridis2023corum": "2023",
    "vinas2025systema": "2026",
}
CORRECTIONS = {
    # Crossref holds no page range for this article and deposits the DOI suffix in its place.
    # Europe PMC gives the article number as 41 (pageInfo), and the journal writes its own
    # name with a capital S.
    "kahanda2015": {"pages": "41", "venue": "GigaScience"},
    # the publisher deposits the journal's name in capitals; every other venue in the list is in
    # title case, so it is set the same way here (the co-author's review, 20 December)
    "go2023": {"venue": "Genetics"},
    # Published since the draft was written, under a different title: Proceedings of the 17th
    # ACM International Conference on Bioinformatics, Computational Biology and Health
    # Informatics (BCB '26), 1-6, doi 10.1145/3807503.3820871. The manuscript quotes a sentence
    # from the reproducibility section of the preprint, which the six-page proceedings version
    # does not carry, so the preprint stays the cited version and the published one is noted.
    "stableshift2026": {
        "note": "Preprint; published as Proc. ACM-BCB '26, 1-6, doi:10.1145/3807503.3820871"
    },
}


def fix(key, r):
    """Apply the corrections above, and normalise the hyphens that publishers deposit."""
    r = dict(r)
    if key in YEAR_FROM_PRINT_ISSUE:
        r["year"] = YEAR_FROM_PRINT_ISSUE[key]
    r |= CORRECTIONS.get(key, {})
    # U+2010 HYPHEN, deposited by some publishers in titles and in hyphenated surnames, is not
    # the ASCII hyphen the rest of the file uses and BibTeX does not treat it as one.
    r["title"] = r["title"].replace("\u2010", "-")
    r["authors"] = [a.replace("\u2010", "-") for a in r["authors"]]
    if r.get("families"):  # arXiv entries carry none; don't add an empty one
        r["families"] = [a.replace("\u2010", "-") for a in r["families"]]
    return r


UA = {"User-Agent": "literature-review-script/1.0"}


def get(u):
    for _ in range(3):
        try:
            return urllib.request.urlopen(
                urllib.request.Request(u, headers=UA), timeout=40
            ).read()
        except Exception:
            time.sleep(3)
    return None


old = (
    json.loads((HERE / "references.json").read_text())
    if (HERE / "references.json").exists()
    else {}
)
out, bib = {}, []
for key, rid in REFS.items():
    if not rid:
        continue
    if (
        old.get(key, {}).get("id") == rid
        and old[key]["status"] != "FAILED"
        and (old[key].get("families") or rid.startswith("arXiv"))
    ):
        r = old[key]
    elif rid.startswith("arXiv:"):
        x = get(f"https://export.arxiv.org/api/query?id_list={rid[6:]}")
        time.sleep(3)
        e = ET.fromstring(x).find("{http://www.w3.org/2005/Atom}entry") if x else None
        if e is None or e.find("{http://www.w3.org/2005/Atom}title") is None:
            out[key] = {"id": rid, "status": "FAILED"}
            print(key, "FAILED")
            continue
        n = "{http://www.w3.org/2005/Atom}"
        r = {
            "id": rid,
            "status": "arXiv",
            "type": "preprint",
            "title": " ".join(e.findtext(n + "title").split()),
            "year": e.findtext(n + "published")[:4],
            "authors": [a.findtext(n + "name") for a in e.findall(n + "author")],
            "venue": "arXiv preprint " + rid,
            "volume": "",
            "pages": "",
        }
    else:
        x = get("https://api.crossref.org/works/" + urllib.parse.quote(rid))
        time.sleep(0.4)
        if not x:
            out[key] = {"id": rid, "status": "FAILED"}
            print(key, rid, "FAILED")
            continue
        m = json.loads(x)["message"]
        r = {
            "id": rid,
            "status": "Crossref",
            "type": m.get("type"),
            "title": re.sub(
                r"\s+", " ", re.sub(r"<[^>]+>", "", (m.get("title") or [""])[0])
            ),
            # the printed issue's year where there is one: it is the year the volume and
            # pages below belong to. "issued" is the earliest date Crossref holds, which for
            # an online-first article is usually the year before.
            "year": str((m.get("published-print") or m["issued"])["date-parts"][0][0]),
            "authors": [
                f"{a.get('given','')} {a.get('family', a.get('name',''))}".strip()
                for a in m.get("author", [])
            ],
            "families": [
                a.get("family", a.get("name", "")) for a in m.get("author", [])
            ],
            "venue": (
                m.get("container-title")
                or [
                    (m.get("institution") or [{}])[0].get(
                        "name", m.get("publisher", "")
                    )
                ]
            )[0],
            "volume": m.get("volume", ""),
            "pages": m.get("page", m.get("article-number", "")),
        }
    r = fix(key, r)
    out[key] = r
    if key not in old:
        print(
            key,
            "|",
            r["year"],
            "|",
            (r["authors"][:1] or [""])[0],
            "|",
            r["title"][:80],
            "|",
            r["venue"][:30],
        )
    kind = (
        "article"
        if r["type"] in ("journal-article",)
        else "inproceedings" if "proceedings" in (r["type"] or "") else "misc"
    )
    doi = (
        f"  doi = {{{rid}}},\n"
        if not rid.startswith("arXiv")
        else f"  eprint = {{{rid[6:]}}}, archivePrefix = {{arXiv}},\n"
    )
    ven = (
        "journal"
        if kind == "article"
        else "booktitle" if kind == "inproceedings" else "howpublished"
    )
    bib.append(
        f"@{kind}{{{key},\n  title = {{{{{r['title']}}}}},\n  author = {{{' and '.join(r['authors'])}}},\n  year = {{{r['year']}}},\n  {ven} = {{{r['venue']}}},\n  volume = {{{r['volume']}}}, pages = {{{r['pages']}}},\n{doi}}}\n"
    )
# the works with no record to resolve, written as they stand
for key, r in MANUAL.items():
    out[key] = fix(key, r)
    article = r["type"] == "journal-article"
    bib.append(
        f"@{'article' if article else 'misc'}{{{key},\n"
        f"  title = {{{{{r['title']}}}}},\n  author = {{{' and '.join(r['authors'])}}},\n"
        f"  year = {{{r['year']}}},\n  {'journal' if article else 'howpublished'} = {{{r['venue']}}},\n"
        f"  volume = {{{r['volume']}}}, pages = {{{r['pages']}}},\n"
        + (f"  doi = {{{r['id']}}},\n" if r["id"] else "")
        + "}\n"
    )

(HERE / "references.json").write_text(
    json.dumps(out, indent=1, ensure_ascii=False) + "\n"
)
(HERE.parent / "references.bib").write_text("\n".join(bib))
print(len(out), "refs;", sum(r["status"] == "FAILED" for r in out.values()), "failed")

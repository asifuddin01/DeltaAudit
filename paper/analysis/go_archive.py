"""Archived GO releases: file sizes, the last release before each screen, and the 2026 change of layout.

HEAD requests only, nothing is downloaded. Run: python3 -I paper/analysis/go_archive.py
Writes go_archive.json.
"""

import json
import re
import time
from datetime import date
from pathlib import Path
from urllib.error import HTTPError
from urllib.request import Request, urlopen

BASE = "https://release.geneontology.org/"
HERE = Path(__file__).parent
OLD, NEW = "goa_human.gaf.gz", "gaf/HUMAN-uniprot.gaf.gz"  # the name changed in 2026


def get(url: str, method: str = "GET"):
    agent = {"User-Agent": "literature-review/1.0"}
    return urlopen(Request(url, method=method, headers=agent), timeout=60)


def size(day: str, name: str = OLD) -> int | None:
    try:
        r = get(f"{BASE}{day}/annotations/{name}", "HEAD")
        return int(r.headers["Content-Length"])
    except HTTPError as e:
        if e.code == 404:
            return None
        raise
    finally:
        time.sleep(0.5)


def mb(n: int) -> float:
    return round(n / 1e6, 1)


days = sorted(set(re.findall(r"\b20\d\d-\d\d-\d\d\b", get(BASE).read().decode())))
first_of_year: dict[str, str] = {}
for d in days:
    first_of_year.setdefault(d[:4], d)
sizes = {d: size(d) for d in first_of_year.values()}
have = {d: b for d, b in sizes.items() if b}
screens = json.loads((HERE / "dates.json").read_text())["screens"]
last_before = {}
for k, s in screens.items():
    d = max(x for x in days if x < s["first_public"])
    last_before[k] = {"release": d, "mb": mb(size(d))}
recent = days[-12:]
old = {d: b for d in recent if (b := size(d))}
new = {d: b for d in recent if (b := size(d, NEW))}
out = {
    "checked": date.today().isoformat(),
    "source": BASE,
    "n_releases": len(days),
    "first": days[0],
    "last": days[-1],
    "n_yearly": len(have),
    "first_yearly": min(have),
    "last_yearly": max(have),
    "yearly_mb": round(sum(have.values()) / 1e6),
    "mb_by_year": {d[:4]: mb(b) for d, b in have.items()},
    "missing": [d for d, b in sizes.items() if not b],
    "last_before": last_before,
    "layout": {
        "last_old": max(old),
        "last_old_mb": mb(old[max(old)]),
        "first_new": min(new),
        "first_new_mb": mb(new[min(new)]),
    },
    "ontology": {
        "file": "go-basic.obo",
        "release": max(old),
        "mb": mb(int(get(f"{BASE}{max(old)}/ontology/go-basic.obo", "HEAD").headers["Content-Length"])),  # fmt: skip
    },
}
(HERE / "go_archive.json").write_text(json.dumps(out, indent=1) + "\n")
print(json.dumps(out, indent=1))

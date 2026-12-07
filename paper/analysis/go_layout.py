"""Why the human GO file shrank in 2026 (section 3.3): the last old-layout release against the registered
new-layout release, from the files alone (headers, rows by source, evidence and qualifier). No outcomes.

Run from the repo root: python3 paper/analysis/go_layout.py  (writes paper/analysis/go_layout.json)
"""

import gzip
import json
from collections import Counter
from pathlib import Path

OLD = Path("data/raw/go_archive/goa_human_2026-05-19/goa_human.gaf.gz")
NEW = Path("data/raw/go/go_human_gaf_2026-08-05/HUMAN-uniprot.gaf.gz")
FILES = {"old_layout_2026-05-19": OLD, "new_layout_2026-08-05": NEW}
TOP = 8


def summary(path: Path) -> dict:
    header, rows, db, src, code, qual, objects, pairs = [], 0, Counter(), Counter(), Counter(), Counter(), set(), set()  # fmt: skip
    with gzip.open(path, "rt", newline="") as f:
        for line in f:
            if line.startswith("!"):
                header.append(line.strip())
                continue
            c = line.rstrip("\n").split("\t")
            rows += 1
            db[c[0]] += 1
            src[c[14]] += 1
            code[c[6]] += 1
            qual["NOT" if "NOT" in c[3] else "positive"] += 1
            objects.add((c[0], c[1]))
            pairs.add((c[1], c[4]))
    return {
        "mb": round(path.stat().st_size / 1e6, 1), "header": header[:12], "rows": rows, "objects": len(objects),
        "protein_term_pairs": len(pairs), "db": dict(db.most_common()), "assigned_by": dict(src.most_common(TOP)),
        "evidence": dict(code.most_common()), "not_rows": qual["NOT"],
    }  # fmt: skip


def main() -> None:
    out = {k: summary(v) for k, v in FILES.items()}
    old, new = out.values()
    out["ratio_rows"] = round(new["rows"] / old["rows"], 3)
    out["ratio_mb"] = round(new["mb"] / old["mb"], 3)
    out["ratio_pairs"] = round(new["protein_term_pairs"] / old["protein_term_pairs"], 3)
    Path("paper/analysis/go_layout.json").write_text(json.dumps(out, indent=1) + "\n")
    for k in FILES:
        v = out[k]
        print(k, v["mb"], "MB", v["rows"], "rows", v["protein_term_pairs"], "pairs")
        print("  db", v["db"])
        print("  assigned_by", v["assigned_by"])
        print("  evidence", dict(list(v["evidence"].items())[:12]))
        print("  header", v["header"][:6])
    print({k: out[k] for k in ("ratio_rows", "ratio_mb", "ratio_pairs")})


if __name__ == "__main__":
    main()

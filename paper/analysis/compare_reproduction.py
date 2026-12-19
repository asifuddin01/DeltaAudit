"""Compares the outputs of a reproduction from a clean copy (paper/analysis/reproduce.sh) with the
project's own (methodology, section 3.15). Written 2026-12-18, before the reproduction finished.

Result files: JSON compared value by value, ignoring the run times ("seconds"); npz arrays compared
exactly, else by their largest absolute difference. Gate files that the clean copy rewrote: compared
with their committed versions in the same way. Also: the SHA-256 of primary.json, the exit codes of the
clean copy's steps and its test summary.

  PYTHONPATH=src:paper/analysis .venv/bin/python paper/analysis/compare_reproduction.py <clean copy>
Writes paper/analysis/results/reproduction.json.
"""

import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path

import numpy as np

IGNORE = {"seconds"}  # run times differ from run to run
TOL = 1e-9  # largest absolute difference in an array still counted as reproduced


def strip(x):
    if isinstance(x, dict):
        return {k: strip(v) for k, v in x.items() if k not in IGNORE}
    if isinstance(x, list):
        return [strip(v) for v in x]
    return x


def walk(a, b, path: str, out: list) -> None:
    """Paths at which two JSON values differ."""
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                out.append(f"{path}/{k}: only in one")
            else:
                walk(a[k], b[k], f"{path}/{k}", out)
    elif isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        for i, (x, y) in enumerate(zip(a, b, strict=True)):
            walk(x, y, f"{path}[{i}]", out)
    elif a != b:
        out.append(f"{path}: {a!r} vs {b!r}"[:200])


def compare_json(text_a: str, text_b: str) -> dict:
    a, b = strip(json.loads(text_a)), strip(json.loads(text_b))
    if a == b:
        return {"status": "identical"}
    diffs: list = []
    walk(a, b, "", diffs)
    return {"status": "differs", "differences": len(diffs), "first": diffs[:10]}


def compare_npz(p: Path, q: Path) -> dict:
    with np.load(p) as A, np.load(q) as B:
        if sorted(A.files) != sorted(B.files):
            return {"status": "differs", "keys": [sorted(A.files), sorted(B.files)]}
        worst, exact = 0.0, True
        for k in A.files:
            x, y = A[k], B[k]
            if x.shape != y.shape or x.dtype.kind != y.dtype.kind:
                return {"status": "differs", "array": k, "shapes": [x.shape, y.shape]}
            if x.dtype.kind in "fc":
                if np.array_equal(x, y, equal_nan=True):
                    continue
                if not np.array_equal(np.isnan(x), np.isnan(y)):
                    return {
                        "status": "differs",
                        "array": k,
                        "reason": "missing values differ",
                    }
                exact = False
                worst = max(worst, float(np.nanmax(np.abs(x - y))))
            elif not np.array_equal(x, y):
                return {"status": "differs", "array": k}
    if exact:
        return {"status": "identical"}
    return {
        "status": "within_tolerance" if worst <= TOL else "differs",
        "max_abs_difference": worst,
    }


def compare_file(p: Path, q: Path) -> dict:
    if p.suffix == ".json":
        return compare_json(p.read_text(), q.read_text())
    if p.suffix == ".npz":
        return compare_npz(p, q)
    return {"status": "identical" if p.read_bytes() == q.read_bytes() else "differs"}


def git(clone: Path, *args: str) -> str:
    return subprocess.run(["git", "-C", str(clone), *args], capture_output=True, text=True, check=True).stdout  # fmt: skip


def main() -> None:
    clone = Path(sys.argv[1]).resolve()
    mine, theirs = Path("paper/analysis/results"), clone / "paper/analysis/results"
    files = {}
    for q in sorted(theirs.rglob("*")):
        rel = q.relative_to(theirs)
        if q.is_file() and rel.parts[0] != "logs":
            p = mine / rel
            files[rel.as_posix()] = (
                compare_file(p, q)
                if p.exists()
                else {"status": "only in the clean copy"}
            )
    not_rerun = sorted(
        p.relative_to(mine).as_posix() for p in mine.rglob("*")
        if p.is_file() and p.relative_to(mine).parts[0] != "logs" and not (theirs / p.relative_to(mine)).exists()
    )  # fmt: skip
    gates = {}
    for name in git(clone, "diff", "--name-only").split():
        head, now = git(clone, "show", f"HEAD:{name}"), (clone / name).read_text()
        gates[name] = compare_json(head, now) if name.endswith(".json") else {"status": "identical" if head == now else "differs"}  # fmt: skip
    logs = theirs / "logs"
    exits = {p.stem: int(m.group(1)) for p in sorted(logs.glob("repro_*.log"))
             for m in re.finditer(r"^# exit (\d+)", p.read_text(), re.M)}  # fmt: skip
    tests = logs / "repro_tests.log"
    summary = (
        re.findall(r"^=*\s*(\d+ passed.*?)\s*=*$", tests.read_text(), re.M)
        if tests.exists()
        else []
    )
    sha = {k: hashlib.sha256((d / "primary.json").read_bytes()).hexdigest() if (d / "primary.json").exists() else None
           for k, d in (("project", mine), ("clean_copy", theirs))}  # fmt: skip
    ok = ("identical", "within_tolerance")
    out = {
        "clean_copy": str(clone), "commit": git(clone, "rev-parse", "HEAD").strip(),
        "primary_json_sha256": sha, "primary_json_identical": sha["project"] == sha["clean_copy"],
        "result_files": files, "result_files_not_rerun": not_rerun, "gate_files_rewritten": gates,
        "step_exit_codes": exits, "tests": summary[-1] if summary else None, "tolerance": TOL,
        "all_reproduced": sha["project"] == sha["clean_copy"]
        and all(v["status"] in ok for v in files.values()) and all(v["status"] in ok for v in gates.values())
        and bool(exits) and not any(exits.values()),
    }  # fmt: skip
    (mine / "reproduction.json").write_text(
        json.dumps(out, indent=1, sort_keys=True) + "\n"
    )
    print(
        json.dumps(
            {k: out[k] for k in ("primary_json_identical", "all_reproduced", "tests")}
        )
    )
    print(
        {
            s: sum(v["status"] == s for v in files.values())
            for s in {v["status"] for v in files.values()}
        }
    )


if __name__ == "__main__":
    main()

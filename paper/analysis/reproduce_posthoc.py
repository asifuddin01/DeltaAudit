"""Runs the post hoc check (paper/analysis/posthoc_least_reliable.py) again, for a reproduction from a
clean copy (paper/analysis/reproduce.sh), against that copy's own primary output; the guard is the one
described in reproduce_secondary.py. Written 2026-12-18; not registered. No computation is changed.

  PYTHONPATH=src:paper/analysis .venv/bin/python paper/analysis/reproduce_posthoc.py
"""

import hashlib
import runpy

import confirmatory as cf
import secondary as s2

sha = hashlib.sha256((cf.OUT / "primary.json").read_bytes()).hexdigest()
print(
    f"primary.json sha256 {sha}; logged {s2.PRIMARY_SHA}; identical: {sha == s2.PRIMARY_SHA}",
    flush=True,
)
s2.PRIMARY_SHA = sha
runpy.run_path("paper/analysis/posthoc_least_reliable.py", run_name="__main__")

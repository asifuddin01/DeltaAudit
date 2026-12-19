"""Runs the registered secondary items (paper/analysis/secondary.py) again, for a reproduction from a clean
copy (paper/analysis/reproduce.sh). Written 2026-12-18, after the registered runs; not registered.

Two guards of secondary.py are adjusted and no computation:
(1) the plan's calendar deadline (22:00 +06, 12 December 2026), which decided which items would be cut
    and is written to no output, is switched off (no item was cut in the registered run);
(2) secondary.py reads only the primary output whose SHA-256 the registered run printed. The hash of
    this copy's primary.json is printed beside it, and the guard then accepts this copy's own file, so
    that the items run even if the primary output differs; the outputs are compared afterwards.

  PYTHONPATH=src:paper/analysis .venv/bin/python paper/analysis/reproduce_secondary.py item [item ...]
"""

import hashlib
import sys

import confirmatory as cf
import secondary as s2

sha = hashlib.sha256((cf.OUT / "primary.json").read_bytes()).hexdigest()
print(
    f"primary.json sha256 {sha}; logged {s2.PRIMARY_SHA}; identical: {sha == s2.PRIMARY_SHA}",
    flush=True,
)
s2.PRIMARY_SHA = sha
s2.CFG["deadline"] = None
chosen = sys.argv[1:]
unknown = set(chosen) - set(s2.ITEMS)
if unknown:
    sys.exit(f"unknown items {sorted(unknown)}")
s2.run(s2.real_context(), [i for i in s2.ITEMS if i in chosen])

"""Seconds per fit recorded by the released pipeline (manifests, no outcome values). Writes feasibility.json."""

import json
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).parents[2]
out = {}
for model, pattern in {
    "B3": "B3/fold_*",
    "B2-GO": "B2-GO/fold_*",
    "M2": "M2/**",
}.items():
    w = [
        json.loads(f.read_text())["wall_time_s"]
        for f in (ROOT / "results/replogle_k562").glob(pattern + "/MANIFEST.json")
    ]
    out[model] = {"n_fits": len(w), "s_per_fit": round(mean(w), 1)}
(Path(__file__).parent / "feasibility.json").write_text(
    json.dumps(out, indent=1) + "\n"
)
print(out)

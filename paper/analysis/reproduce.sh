#!/bin/bash
# Regenerates every result of the provenance study from the raw files, in the registered order: the
# pseudobulks of HepG2 and Jurkat, the primary analysis, the eleven secondary items (two streams), the
# post hoc check, the gates (G3, about 8 h, only with WITH_G3=1) and the tests. Written 2026-12-18 for
# the reproduction from a clean copy (methodology, section 3.15); see paper/README.md.
#
# Run it in a fresh git clone (the analysis checks the release tag v1.2.1), after `make env` and the
# downloads, from the repository root:
#   nohup caffeinate -i bash paper/analysis/reproduce.sh > reproduce.out 2>&1 &    (macOS)
#   nohup bash paper/analysis/reproduce.sh > reproduce.out 2>&1 &                  (elsewhere)
# About 8 h on an Apple M1 with 8 GB. It refuses to run where results exist, so that it cannot
# overwrite the registered outputs. The gates rewrite their files in paper/analysis/gates/ in place;
# `git diff` then shows any difference from the registered ones.
set -u -o pipefail
cd "$(git rev-parse --show-toplevel)" || exit 1
if [ -e paper/analysis/results/primary.json ]; then
  echo "paper/analysis/results/primary.json exists: run this in a fresh clone"; exit 1
fi
export PYTHONPATH=src:paper/analysis
PY=${PY:-.venv/bin/python}
LOG=paper/analysis/results/logs
mkdir -p "$LOG"

run() {  # name, command...
  local name=$1; shift
  { echo "# $name | $(date '+%Y-%m-%d %H:%M:%S %z') | git $(git rev-parse --short HEAD) | $*"; "$@"; } 2>&1 | tee "$LOG/repro_$name.log"
  local rc=${PIPESTATUS[0]}
  echo "# exit $rc | $(date '+%Y-%m-%d %H:%M:%S %z')" | tee -a "$LOG/repro_$name.log"
  return "$rc"
}

echo "# reproduction started $(date '+%Y-%m-%d %H:%M:%S %z'), git $(git rev-parse HEAD)"
run modules "$PY" -c "import sys, deltaaudit, provenance; print(sys.version); print(deltaaudit.__file__); print(provenance.__file__)" || exit 1
run code_hashes shasum -a 256 -c paper/analysis/gates/HASHES_step2.sha256 || exit 1
grep " data/raw/" paper/analysis/gates/INPUTS_step2.sha256 > "$LOG/inputs_raw.sha256"
run raw_inputs shasum -a 256 -c "$LOG/inputs_raw.sha256" || exit 1
run nadig_hepg2 "$PY" paper/analysis/nadig.py hepg2 || exit 1
run nadig_jurkat "$PY" paper/analysis/nadig.py jurkat || exit 1
run primary "$PY" paper/analysis/confirmatory.py primary || exit 1
run secondary_a "$PY" paper/analysis/reproduce_secondary.py from_primary corum rq3_controls rq2_versions cluster_disjoint &
A=$!
sleep 15
run secondary_b "$PY" paper/analysis/reproduce_secondary.py thinning settings metrics predictors pc8_screens rq5 &
B=$!
wait $A; RA=$?
wait $B; RB=$?
echo "# secondary streams exit $RA $RB"
run posthoc "$PY" paper/analysis/reproduce_posthoc.py || true
for s in rpe1 k562_gw hepg2 jurkat; do run "G9_$s" "$PY" paper/analysis/gates.py G9 "$s" || true; done
for s in rpe1 k562_gw hepg2 jurkat; do run "G2_$s" "$PY" paper/analysis/gates.py G2 "$s" || true; done
for s in rpe1 k562_gw hepg2 jurkat; do run "G10_$s" "$PY" paper/analysis/gates.py G10 "$s" || true; done
if [ "${WITH_G3:-0}" = 1 ]; then  # G3 reads the design screen as the pilot did (data/processed/replogle_k562)
  run preprocess_design .venv/bin/deltaaudit preprocess replogle_k562 || true
  run G3 "$PY" paper/analysis/gates.py G3 || true
fi
run G4 "$PY" paper/analysis/gates.py G4 || true
run G7 "$PY" paper/analysis/gates.py G7 || true
for s in rpe1 k562_gw hepg2 jurkat; do run "r0_$s" "$PY" paper/analysis/gates.py r0 "$s" || true; done
run tests "$PY" -m pytest -q -p no:cacheprovider || true
git status --short > "$LOG/repro_git_status.txt"
echo "# reproduction finished $(date '+%Y-%m-%d %H:%M:%S %z')"

#!/bin/bash
# Runs the blinded gates of section 3.11 in their registered order, after step 1 of the registration
# (v1.2.0, 10.5281/zenodo.24967590). Console output of every step is kept in paper/analysis/gates/logs/
# (G11). Each step runs only if the one before it succeeded; a finished step is skipped on a rerun.
# Run on the Mac from anywhere:  nohup caffeinate -i bash paper/analysis/gates/run_gates.sh &
set -u -o pipefail
cd /Volumes/Storage/AI_project/DeltaAudit || exit 1
LOG=paper/analysis/gates/logs
DONE=/tmp/deltaaudit_gates_done
mkdir -p "$LOG" "$DONE"
export PYTHONPATH=src:paper/analysis
PY=.venv/bin/python

run() {  # name, command...
  local name=$1; shift
  if [ -f "$DONE/$name" ]; then echo "skip $name (done)"; return 0; fi
  { echo "# $name | $(date '+%Y-%m-%d %H:%M:%S %z') | git $(git rev-parse --short HEAD) | $*"; "$@"; } 2>&1 | tee "$LOG/$name.log"
  local rc=${PIPESTATUS[0]}
  echo "# exit $rc | $(date '+%Y-%m-%d %H:%M:%S %z')" | tee -a "$LOG/$name.log"
  [ "$rc" -eq 0 ] && touch "$DONE/$name"
  return "$rc"
}

echo "# run_gates.sh sha256 $(shasum -a 256 "$0" | cut -c1-64)" | tee "$LOG/00_runner.log"
run 00_hashes shasum -a 256 -c paper/analysis/gates/HASHES.sha256 || exit 1
run 01_verify .venv/bin/deltaaudit verify || exit 1
run 02_nadig_hepg2 $PY paper/analysis/nadig.py hepg2 || exit 1
run 03_nadig_jurkat $PY paper/analysis/nadig.py jurkat || exit 1
for s in rpe1 k562_gw hepg2 jurkat; do run "10_G9_$s" $PY paper/analysis/gates.py G9 "$s" || exit 1; done
for s in rpe1 k562_gw hepg2 jurkat; do run "20_G2_$s" $PY paper/analysis/gates.py G2 "$s" || exit 1; done
for s in rpe1 k562_gw hepg2 jurkat; do run "30_G10_$s" $PY paper/analysis/gates.py G10 "$s" || exit 1; done
run 40_G3 $PY paper/analysis/gates.py G3 || exit 1
run 50_G4 $PY paper/analysis/gates.py G4 || exit 1
run 60_G7 $PY paper/analysis/gates.py G7 || exit 1
for s in rpe1 k562_gw hepg2 jurkat; do run "70_r0_$s" $PY paper/analysis/gates.py r0 "$s" || exit 1; done
echo "# all gates done $(date '+%Y-%m-%d %H:%M:%S %z')" | tee -a "$LOG/00_runner.log"

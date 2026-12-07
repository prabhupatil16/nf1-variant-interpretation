#!/bin/bash
# Double-click on a Mac, or run:  bash run_all.command
# Runs the tests, looks up every variant not looked up before (needs internet), then every analysis.
# A repeat run is quick: answers already fetched are stored in data/cache/.
# Everything printed here is also saved in data/scored/run_all_console.txt, so it can be read afterwards.
cd "$(dirname "$0")"
mkdir -p data/scored data/panel
exec > >(tee data/scored/run_all_console.txt) 2>&1
echo "run_all started: $(date)"

[ -d .venv ] || python3 -m venv .venv || { echo "STOPPED: could not set up Python in this folder."; exit 1; }
.venv/bin/pip install -q -r requirements.txt || echo "NOTE: the Python packages could not be checked (no internet?). Going on with what is installed."
export PYTHONPATH=src
PY=.venv/bin/python
FAILED=""

step() {            # step "title" command...   A step that fails is reported; the steps after it still run.
  title="$1"; shift
  echo; echo "== $title =="
  "$@"; rc=$?
  if [ $rc -ne 0 ]; then echo "THIS STEP FAILED (code $rc)."; FAILED="$FAILED | $title"; fi
  return $rc
}

step "1. Tests" $PY -m pytest -q
step "2. Lookups and scoring (needs internet)" $PY -m nf1study.score_variants \
  || echo "Scoring did not finish. The analyses below use the table from the previous run."
step "3. First cohort: splicing holdout and spinal comparison" sh -c "$PY -m nf1study.analyze_stage2 > data/scored/stage2_console.txt"
step "4. Splicing answer keys: Padova, Madrid, Seoul, Rotterdam" $PY -m nf1study.analyze_splicing_sets
step "5. Protein check against lab-measured function; RAS and SPRED1 contacts" $PY -m nf1study.analyze_function
step "6. Patient cohorts" $PY -m nf1study.analyze_cohorts
step "7. Lipid-module counts" $PY -m nf1study.regions_check
step "8. Benign-control write-up (from the run already stored)" $PY -m nf1study.results_benign_controls
step "9. SPRED1 panel (needs internet for anything new)" bash -c "set -o pipefail; $PY -m nf1study.spred1_panel 2>&1 | tee data/panel/spred1_console.txt"
step "10. SPRED1: lookups for the four proposed additions" $PY -m nf1study.spred1_additions --lookup
step "11. Neurofibromin structure (one file from the Protein Data Bank, about 5 MB, only if missing)" $PY -m nf1study.fetch_structure 7PGR
step "12. One page with every headline number: RESULTS_AT_A_GLANCE.md" $PY -m nf1study.results_at_a_glance
step "13. Tests again, on the new tables" $PY -m pytest -q

echo
echo "run_all finished: $(date)"
if [ -z "$FAILED" ]; then echo "ALL STEPS FINISHED."; else echo "STEPS THAT FAILED:$FAILED"; fi
echo "Results are in data/scored/ and in the RESULTS_*.md files. This text is saved in data/scored/run_all_console.txt"

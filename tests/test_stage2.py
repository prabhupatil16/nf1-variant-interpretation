"""Stage 2 checks. They run only once the bulk scoring has produced data/scored/."""
import json
import subprocess
import sys

import pytest
from conftest import ROOT

SCORED = ROOT / "data" / "scored" / "variants_scored.csv"
SUMMARY = ROOT / "data" / "scored" / "stage2_summary.json"
pytestmark = pytest.mark.skipif(not SCORED.exists(), reason="bulk scoring has not been run yet")


@pytest.fixture(scope="module")
def summary():
    before = json.loads(SUMMARY.read_text()) if SUMMARY.exists() else None
    subprocess.run([sys.executable, "-m", "nf1study.analyze_stage2"], cwd=ROOT, check=True,
                   env={"PYTHONPATH": str(ROOT / "src"), "PYTHONDONTWRITEBYTECODE": "1"}, capture_output=True)
    after = json.loads(SUMMARY.read_text())
    return before, after


def test_rerun_gives_identical_numbers(summary):
    before, after = summary
    assert before is None or before == after


def test_holdout_is_the_73_variants_with_patient_rna(summary):
    h = summary[1]["splicing_holdout"]
    assert h["variants_with_rna_result"] == 73
    assert (h["truth_positive"], h["truth_negative"]) == (34, 39)
    assert h["not_scored"] == []


def test_holdout_result_at_the_frozen_threshold(summary):
    c = summary[1]["splicing_holdout"]["all"]
    assert (c["tp"], c["fn"], c["tn"], c["fp"]) == (30, 4, 39, 0)


def test_spinal_groups_keep_their_sizes(summary):
    assert summary[1]["spinal_arm"]["n"] == {"spinal_nf": 70, "classical": 105}

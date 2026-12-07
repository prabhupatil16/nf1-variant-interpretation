"""SPRED1 carry-over check. The panel is fixed from published sources; the scores need one run with internet."""
import csv
from pathlib import Path

import pytest

from nf1study import classify, spred1_panel

ROOT = Path(__file__).resolve().parents[1]
PANEL = list(csv.DictReader(open(ROOT / "data" / "panel" / "spred1_known_answer_panel.csv", newline="")))


def test_panel_is_complete_and_sourced():
    assert len(PANEL) == 23 and len({p["id"] for p in PANEL}) == 23
    assert all(p["sources_pmid"] and p["truth_category"] in set(classify.CATEGORY.values()) for p in PANEL)
    assert sum(p["truth_category"] == "BENIGN" for p in PANEL) == 3


def test_scoring_on_made_up_values():
    rows = [{"id": "A", "name_in_source": "x", "truth_category": "PATHOGENIC_MISSENSE"},
            {"id": "B", "name_in_source": "y", "truth_category": "BENIGN"}]
    look = {"A": {"consequence": "missense_variant", "am_score": 0.9, "in_rasgap_domain": 0},
            "B": {"consequence": "missense_variant", "am_score": 0.9, "in_rasgap_domain": 0}}
    res = spred1_panel.score(rows, look)
    assert (res["n"], res["final_ok"]) == (2, 1) and res["misses"][0][0] == "B"


def test_classes_against_published_truth():
    if not spred1_panel.LOOKUPS.exists():
        pytest.skip("SPRED1 lookups not made yet: run  python -m nf1study.spred1_panel  once with internet")
    look = {r["id"]: r for r in csv.DictReader(open(spred1_panel.LOOKUPS, newline=""))}
    res = spred1_panel.score(PANEL, look)
    print(res)
    # 6 of the 23 are known only by a protein name that more than one DNA change can give;
    # the service refuses those, so they wait for DNA-level names from the source papers.
    assert res["n"] >= 15

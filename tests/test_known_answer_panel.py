"""Known-answer test: 22 variants whose behaviour is established, scored with live tool values."""
from conftest import read_csv
from nf1study import classify as c

LOOKUPS = {r["id"]: r for r in read_csv("data/panel/vep_lookups_2026-12-05.csv")}
PANEL = read_csv("data/panel/known_answer_panel.csv")


def test_panel_and_lookups_cover_the_same_variants():
    assert {p["id"] for p in PANEL} == set(LOOKUPS) and len(PANEL) == 22


def test_each_variant_gets_its_expected_class():
    wrong = []
    for p in PANEL:
        got = c.classify(LOOKUPS[p["id"]])
        if (got["class_tools_only"], got["class_final"]) != (p["expected_class_tools_only"], p["expected_class_final"]):
            wrong.append((p["id"], got))
    assert not wrong, wrong


def _score(which):
    ok, assessed = 0, 0
    for p in PANEL:
        cat = c.CATEGORY[c.classify(LOOKUPS[p["id"]])[which]]
        if p["truth_category"] == "NOT_ASSESSED":
            continue
        assessed += 1
        ok += cat == p["truth_category"]
    return ok, assessed


def test_tools_alone_make_exactly_one_error_and_the_frequency_gate_removes_it():
    assert _score("class_tools_only") == (20, 21)   # AlphaMissense calls benign p.Asp176Glu damaging
    assert _score("class_final") == (21, 21)


def test_hidden_splicing_variants_are_caught():
    for pid in ("P09", "P13"):                      # written as missense, act through splicing
        r = LOOKUPS[pid]
        assert float(r["am_score"]) < c.AM_BENIGN and c.max_splice_delta(r) >= 0.9
    for pid in ("P10", "P11", "P12"):               # deep intronic
        assert c.max_splice_delta(LOOKUPS[pid]) >= c.SPLICEAI_HIGH


def test_known_limitation_stays_visible():
    # p.Tyr2264Ter skips exon 37 in patient RNA; SpliceAI gives 0.13. If a later tool version
    # starts to detect it, this test fails on purpose so that the limitation note gets updated.
    assert c.max_splice_delta(LOOKUPS["P14"]) < c.SPLICEAI_LOW


def test_alphamissense_does_not_separate_mild_from_severe():
    # mild p.Arg1809Cys and severe p.Leu847Pro are both "likely pathogenic":
    # severity needs the mechanism layer, a pathogenicity score cannot give it.
    assert float(LOOKUPS["P01"]["am_score"]) > c.AM_PATHOGENIC
    assert float(LOOKUPS["P05"]["am_score"]) > c.AM_PATHOGENIC

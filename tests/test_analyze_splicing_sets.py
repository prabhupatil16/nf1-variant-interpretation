"""Splicing answer keys after the first holdout (Padova, Madrid, Seoul, Rotterdam).

What is pinned here:
  - which variants are in each test set, against the numbers and lists the four plans state
    (REPORT_COHORT2.md, REPORT_COHORT3.md, REPORT_SPLICEAI2021.md, REPORT_DOUBEN2023FULL.md);
  - the definitions of the three rules, on small made-up examples;
  - that the analysis gives the same files when run twice.
What is NOT pinned: any result that depends on a lookup. The bulk table is rebuilt whenever new
lookups arrive, and the results move with it.
"""
import collections
import csv
import io
import json
import math
import shutil

import pytest
from conftest import ROOT

from nf1study import analyze_splicing_sets as a
from nf1study import classify
from nf1study.analyze_stage2 import exact_ci, norm

MEMBERS = a.load_members()


def of(sid, status=None):
    return [m for m in MEMBERS if m["set"] == sid and (status is None or m["status"] == status)]


def names(rows):
    return {norm(m["dna_change"]) for m in rows}


# ---------------------------------------------------------------------------------------------
# 1. The test sets are the ones the plans fixed
# ---------------------------------------------------------------------------------------------

def test_padova_test_set_is_the_27_of_the_plan():
    assert len(of("padova")) == 29
    assert names(of("padova", "seen_before")) == {"c.1466A>G", "c.3496+1G>A"}
    fresh = of("padova", "fresh")
    assert len(fresh) == 27
    assert collections.Counter(m["truth"] for m in fresh) == {"yes": 14, "no": 13}


def test_madrid_test_set_is_the_33_substitutions_listed_in_the_plan():
    changed = {"c.204+1G>A", "c.654+1G>T", "c.730+1G>C", "c.1063-13G>A", "c.1260+1604A>G", "c.1748A>G", "c.5205+5G>A",
               "c.5224C>T", "c.5546+2T>C", "c.1721+3A>G", "c.3113+1G>A", "c.6365-2A>T", "c.6756+1G>T", "c.6801A>G"}
    unchanged = {"c.55G>T", "c.147C>G", "c.2288T>C", "c.2407C>T", "c.3089C>G", "c.3662T>G", "c.3703C>T", "c.4306A>G",
                 "c.6513T>A", "c.6907C>T", "c.7237C>T", "c.2339C>A", "c.2752A>T", "c.3053T>G", "c.3911T>G", "c.4217T>G",
                 "c.4495C>T", "c.5613A>C", "c.6520G>T"}
    seen = {"c.1318C>T", "c.1381C>T", "c.1466A>G", "c.2041C>T", "c.2446C>T", "c.2540T>C", "c.3826C>T", "c.4537C>T",
            "c.5242C>T", "c.5839C>T"}
    fresh = of("madrid", "fresh")
    assert len(of("madrid")) == 79                       # distinct DNA names in the paper's two tables
    assert names([m for m in fresh if m["truth"] == "yes"]) == changed
    assert names([m for m in fresh if m["truth"] == "no"]) == unchanged
    assert names(of("madrid", "seen_before")) == seen
    assert names(of("madrid", "no_truth")) == {"c.59A>C"}            # r.0? in the paper
    assert all(m["kind"] == "substitution" for m in fresh)


def test_seoul_test_set_is_the_231_of_the_plan():
    assert len(of("seoul")) == 285
    assert len(of("seoul", "seen_before")) == 54
    fresh = of("seoul", "fresh")
    assert len(fresh) == 231
    assert collections.Counter(m["truth"] for m in fresh) == {"yes": 58, "no": 173}
    single = [m for m in fresh if m["kind"] == "substitution"]
    assert (len(single), sum(m["truth"] == "yes" for m in single)) == (160, 55)
    assert sum(m["truth"] == "yes" and bool(a.CANONICAL_BY_NAME.search(norm(m["dna_change"]))) for m in fresh) == 38
    # the overlaps the plan counts, each by the earlier set it was seen in
    seen = collections.Counter()
    for m in of("seoul", "seen_before"):
        for where in m["seen_in"].split(";"):
            seen[where] += 1
    assert seen == {"first_cohorts": 42, "madrid": 19, "padova": 1, "panel": 10}


def test_rotterdam_test_set_is_the_26_substitutions_of_the_plan():
    assert len(of("douben")) == 38
    assert names(of("douben", "seen_before")) == {"c.1260+1604A>G", "c.2252G>T", "c.6085G>T"}
    assert names(of("douben", "no_truth")) == {"c.4986C>G"}          # exon trap and patient RNA disagree
    fresh = of("douben", "fresh")
    assert len(fresh) == 26 and all(m["kind"] == "substitution" for m in fresh)
    assert collections.Counter(m["truth"] for m in fresh) == {"yes": 19, "no": 7}


def test_a_variant_in_two_fresh_sets_is_counted_once_in_the_earlier_one():
    twice = [m for m in MEMBERS if m["status"] == "fresh" and m["pooled"] != "yes"]
    assert {(m["set"], norm(m["dna_change"]), m["pooled"]) for m in twice} == {
        ("douben", "c.288+3A>T", "no, counted in seoul"), ("douben", "c.6365-3C>G", "no, counted in seoul")}
    once = [m for m in MEMBERS if m["pooled"] == "yes"]
    tidy = [n for m in once for n in m["tidy_names"].split(";")]
    assert len(tidy) == len(set(tidy)) == 315


def test_membership_file_covers_the_extracted_tables_exactly():
    for sid, spec in a.SETS.items():
        table = {norm(r["dna_change"]) for r in a.read(f"data/extracted/{spec['file']}")}
        assert names(of(sid)) == table, sid
        assert len(of(sid)) == len(table), sid            # one line per distinct name


def test_todays_name_reader_still_gives_the_frozen_test_sets():
    d = a.drift(MEMBERS)
    if not d["checked"]:
        pytest.skip("membership could not be recomputed: " + d["reason"])
    assert d["differences"] == [], (
        "The name reader now tidies a name differently, so a variant would move between test sets. "
        "The analysis keeps using the frozen file data/panel/splicing_answer_key_sets.csv. "
        "Look at each difference by hand; do not re-freeze without writing it in the change log.")


# ---------------------------------------------------------------------------------------------
# 2. Definitions, on made-up rows
# ---------------------------------------------------------------------------------------------

def row(consequence, ds=None, call=None):
    r = {"consequence": consequence, "ds_ag": "" if ds is None else ds, "ds_al": "0.00", "ds_dg": "", "ds_dl": "", "flags": ""}
    if ds is None:
        r["ds_al"] = ""
    r["splice_call"] = classify.splice_call(r) if call is None else call
    return r


def test_position_words():
    assert a.position_type(row("splice_donor_variant&intron_variant", 0.9)) == "canonical"
    assert a.position_type(row("splice_donor_5th_base_variant&intron_variant", 0.3)) == "exon_edge"
    assert a.position_type(row("missense_variant&splice_region_variant", 0.3)) == "exon_edge"
    assert a.position_type(row("splice_polypyrimidine_tract_variant&intron_variant", 0.1)) == "exon_edge"
    assert a.position_type(row("splice_donor_region_variant&intron_variant", 0.1)) == "exon_edge"
    assert a.position_type(row("intron_variant", 0.9)) == "deep_intron"
    assert a.position_type(row("stop_gained", 0.3)) == "mid_exon"
    assert a.position_type(row("synonymous_variant", 0.0)) == "mid_exon"
    # a deletion that removes a canonical site and more is canonical
    assert a.position_type(row("splice_donor_variant&splice_donor_region_variant&coding_sequence_variant", None)) == "canonical"


def test_the_three_rules_and_the_seoul_cut():
    calls = lambda *args: a.calls(row(*args))          # noqa: E731
    yes, no = True, False
    # canonical site: positive under every rule, whatever the score, even with no score
    assert calls("splice_acceptor_variant", 0.05) == dict.fromkeys(a.RULES, yes)
    assert calls("splice_donor_variant", None) == dict.fromkeys(a.RULES, yes)
    # no score away from a canonical site: no call at all
    assert calls("inframe_deletion", None) == dict.fromkeys(a.RULES, None)
    # 0.5 or above: positive everywhere
    assert calls("stop_gained", 0.50) == dict.fromkeys(a.RULES, yes)
    # middle range at an exon edge: the exon-edge rule calls it, 0.5 does not
    assert calls("splice_donor_5th_base_variant&intron_variant", 0.25) == {
        "rule_0.5": no, "rule_exon_edge": yes, "rule_0.2": yes, "rule_seoul_0.22": yes}
    # middle range inside an exon: only the flat low cut-offs call it
    assert calls("stop_gained", 0.25) == {"rule_0.5": no, "rule_exon_edge": no, "rule_0.2": yes, "rule_seoul_0.22": yes}
    # middle range deep in an intron: same as inside an exon
    assert calls("intron_variant", 0.49)["rule_exon_edge"] is no
    # the edges of the cut-offs: 0.2 counts, 0.22 is not "above 0.22", 0.23 is
    assert calls("splice_region_variant&synonymous_variant", 0.20)["rule_exon_edge"] is yes
    assert calls("splice_region_variant&synonymous_variant", 0.19) == dict.fromkeys(a.RULES, no)
    assert calls("missense_variant", 0.20)["rule_0.2"] is yes
    assert calls("missense_variant", 0.22)["rule_seoul_0.22"] is no
    assert calls("missense_variant", 0.23)["rule_seoul_0.22"] is yes
    # the thresholds are the tool's own; nothing is typed again here
    assert (classify.SPLICEAI_HIGH, classify.SPLICEAI_LOW, a.SEOUL_CUT) == (0.5, 0.2, 0.22)
    assert classify.SPLICE_REGION_TERMS == {"splice_region_variant", "splice_donor_5th_base_variant",
                                            "splice_donor_region_variant", "splice_polypyrimidine_tract_variant"}


def test_calls_read_the_tools_own_splice_call_column():
    r = row("missense_variant", 0.6, call="")           # an empty column falls back to the tool's function
    assert a.calls(r)["rule_0.5"] is True
    r = row("missense_variant&splice_region_variant", 0.3, call="possible")
    assert a.calls(r) == {"rule_0.5": False, "rule_exon_edge": True, "rule_0.2": True, "rule_seoul_0.22": True}


def test_counts_and_exact_intervals_on_a_made_up_set():
    def v(name, truth, call, score=0.3):
        return {"variant": name, "set": "x", "truth": truth, "calls": dict.fromkeys(a.RULES, call), "score": score,
                "position": "mid_exon", "consequence": "missense_variant", "kind": "substitution", "truth_source": ""}
    made_up = ([v(f"hit{i}", "yes", True) for i in range(7)] + [v("miss1", "yes", False), v("miss2", "yes", False)]
               + [v(f"quiet{i}", "no", False) for i in range(11)] + [v("alarm", "no", True)]
               + [v("noscore", "yes", None, None), v("uncertain", "", True)])
    c = a.confusion(made_up, "rule_0.5")
    assert (c["n"], c["tp"], c["fn"], c["tn"], c["fp"]) == (21, 7, 2, 11, 1)     # no score and no truth are left out
    assert [e["variant"] for e in c["misses"]] == ["miss1", "miss2"]
    assert [e["variant"] for e in c["false_alarms"]] == ["alarm"]
    assert c["sensitivity"] == {"k": 7, "n": 9, "value": 0.778, "ci95": list(exact_ci(7, 9))}
    assert c["specificity"] == {"k": 11, "n": 12, "value": 0.917, "ci95": list(exact_ci(11, 12))}
    # Clopper-Pearson, checked without the bisection: closed forms at the ends, tail probabilities in between
    assert exact_ci(0, 12) == (0.0, round(1 - 0.025 ** (1 / 12), 3))
    assert exact_ci(12, 12) == (round(0.025 ** (1 / 12), 3), 1.0)
    lo, hi = exact_ci(12, 14)
    tail = lambda p, ks: sum(math.comb(14, k) * p ** k * (1 - p) ** (14 - k) for k in ks)     # noqa: E731
    assert abs(tail(lo, range(12, 15)) - 0.025) < 0.002 and abs(tail(hi, range(0, 13)) - 0.025) < 0.002
    assert a.rate(0, 0) == {"k": 0, "n": 0, "value": None, "ci95": [None, None]}


def test_truth_coding_of_the_madrid_rna_names():
    t = lambda rna, dna="c.1A>G", typ="NS": a.truth_madrid({"rna_change_reported": rna, "dna_change": dna, "type_reported": typ})[0]   # noqa: E731
    assert t("r.100_204del") == "yes" and t("r.1062_1063ins1063-11_1063-1") == "yes"
    assert t("r.[5224c>u, 5206_5546del]") == "yes"       # a stop change that also loses an exon
    assert t("r.55g>u") == "no"
    assert t("r.0?") == "" and t("") == ""
    ti = lambda rna, dna, typ: a.truth_madrid_indel({"rna_change_reported": rna, "dna_change": dna, "type_reported": typ})[0]   # noqa: E731
    assert ti("r.6085_6364del", "c.6364+1delG", "SP") == "yes"
    assert ti("r.1541_1542delag", "c.1541_1542delAG", "DEL/IN") == "no"
    assert ti("r.3871_3974del", "c.3900delA", "DEL/IN") == ""          # not a copy, not typed as splicing: no truth


# ---------------------------------------------------------------------------------------------
# 3. The whole analysis on a small made-up bulk table (real variant names, made-up scores)
# ---------------------------------------------------------------------------------------------

MADE_UP = [
    # name as reported, consequence, score, splice_call ('' = let the tool's function decide)
    ("c.2251G>A", "missense_variant&splice_region_variant", "0.41", "possible"),          # Rotterdam, changed
    ("c.1062+3A>G", "splice_donor_region_variant&intron_variant", "0.90", "predicted"),   # Rotterdam, changed
    ("c.3254T>G", "missense_variant", "0.30", "possible"),                                # Rotterdam, unchanged
    ("c.8300C>T", "missense_variant", "0.05", "not_predicted"),                           # Rotterdam, unchanged
    ("c.3315-3C>T", "splice_region_variant&splice_polypyrimidine_tract_variant&intron_variant", "0.25", "possible"),  # unchanged
    ("c.1527+2T>C", "splice_donor_variant", "0.37", "canonical"),                         # Seoul, changed, canonical
    ("c.3305T>G", "stop_gained", "0.22", "possible"),                                     # Seoul, unchanged; printed 0.20
    ("c.247C>T", "stop_gained", "0.32", "possible"),                                      # Seoul, unchanged; printed 0.22
    ("c.217G>T", "stop_gained", "0.49", ""),                                              # Seoul, unchanged; printed 0.49
    ("c.2990+5G>A", "splice_donor_5th_base_variant&intron_variant", "0.28", "possible"),  # Seoul, changed
    ("c.1477_1481del", "frameshift_variant", "", "no_score"),                             # Seoul, unchanged, no score
]


@pytest.fixture()
def made_up(tmp_path):
    scored, review = tmp_path / "variants_scored.csv", tmp_path / "needs_review.csv"
    cols = ["dna_change_reported", "notation_used", "consequence", "ds_ag", "ds_al", "ds_dg", "ds_dl", "splice_call",
            "class_final", "flags"]
    with open(scored, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for name, cons, ds, call in MADE_UP:
            w.writerow({"dna_change_reported": name, "notation_used": name, "consequence": cons, "ds_ag": ds,
                        "ds_al": "0.00" if ds else "", "ds_dg": "", "ds_dl": "", "splice_call": call, "class_final": "", "flags": ""})
        w.writerow({"dna_change_reported": "whole gene deletion", "notation_used": "", "consequence": "",
                    "class_final": "WHOLE_GENE_DELETION", "flags": "structural_by_rule"})
    with open(review, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["dna_change_reported", "reason"])
        w.writeheader()
        w.writerow({"dna_change_reported": "c.6251A>C", "reason": "not looked up yet (offline run): needs one run with internet"})
        w.writerow({"dna_change_reported": "c.7011A>G", "reason": "'c.7011A>G' is not a DNA change this tool can read."})
    return a.build(scored, review, with_stage2=False)


def counts(block, rule, which="all"):
    c = block["rules"][rule][which]
    return c["tp"], c["fn"], c["tn"], c["fp"]


def test_made_up_table_rotterdam(made_up):
    d = made_up["sets"]["douben"]
    assert d["counts"]["fresh"] == 26
    st = d["scoring_status"]
    assert st["with_a_call"] == 5
    assert st["not_yet_looked_up"] == ["c.6251A>C"] and st["needs_a_person"] == ["c.7011A>G"]
    assert len(st["not_in_table"]) == 26 - 7
    assert counts(d, "rule_0.5") == (1, 1, 3, 0)
    assert counts(d, "rule_exon_edge") == (2, 0, 2, 1)       # catches c.2251G>A, and adds the false alarm c.3315-3C>T
    assert counts(d, "rule_0.2") == (2, 0, 1, 2)
    assert [e["variant"] for e in d["rules"]["rule_0.5"]["all"]["misses"]] == ["c.2251G>A"]
    assert [e["variant"] for e in d["rules"]["rule_exon_edge"]["all"]["false_alarms"]] == ["c.3315-3C>T"]
    assert d["rules"]["rule_exon_edge"]["all"]["false_alarms"][0]["position"] == "exon_edge"
    e = d["exon_edge_check"]
    assert e["unchanged_at_exon_edge"] == 1 and e["unchanged_scoring_0.2_to_0.5"] == ["c.3315-3C>T (0.25)"]
    assert "rule_seoul_0.22" not in d["rules"]                # the authors' cut-off is reported for their set only


def test_made_up_table_seoul(made_up):
    s = made_up["sets"]["seoul"]
    st = s["scoring_status"]
    assert st["with_a_call"] == 5 and st["scored_but_no_spliceai_score"] == ["c.1477_1481del"]
    assert st["no_spliceai_score_of_which_splicing_changed"] == 0
    assert counts(s, "rule_0.5") == (1, 1, 3, 0)              # the canonical site is caught although it scores 0.37
    assert counts(s, "rule_0.5", "without_canonical_sites") == (0, 1, 3, 0)
    assert counts(s, "rule_exon_edge") == (2, 0, 3, 0)
    assert counts(s, "rule_0.2") == (2, 0, 0, 3)
    assert counts(s, "rule_seoul_0.22") == (2, 0, 1, 2)        # 0.22 itself is not "above 0.22"
    assert s["canonical_sites_apart"] == {"n": 1, "splicing_changed": 1, "unchanged": [],
                                          "score_below_0.5_or_missing": ["c.1527+2T>C (0.37)"]}
    agree = s["score_agreement_with_printed"]
    assert (agree["compared"], agree["within_0.05"]) == (5, 4)
    assert [(x["variant"], x["printed"], x["ours"]) for x in agree["larger_differences"]] == [("c.247C>T", 0.22, 0.32)]
    pair = s["paired_comparisons_without_canonical_sites"]["exon_edge_rule_vs_0.2_everywhere"]
    assert pair["called_by_rule_exon_edge_only"] == {"splicing_changed": [], "unchanged": []}
    assert len(pair["called_by_rule_0.2_only"]["unchanged"]) == 3 and pair["called_by_rule_0.2_only"]["splicing_changed"] == []
    mid = s["score_by_position"]["mid_exon"]["0.2_to_0.5"]
    assert (mid["splicing_changed"], mid["n"]) == (0, 3)


def test_made_up_table_pooled_and_report(made_up):
    p = made_up["pooled_fresh_sets"]
    assert p["standing"].startswith("POST HOC")
    assert p["variants_counted_once"] == 315
    c = p["rules"]["rule_exon_edge"]["all"]
    assert (c["tp"], c["fn"], c["tn"], c["fp"]) == (4, 0, 5, 1)
    assert [(t["variant"], t["counted_in"], t["also_in"], t["lab_results_agree"]) for t in p["counted_in_an_earlier_fresh_set"]] == [
        ("c.288+3A>T", "seoul", "douben", True), ("c.6365-3C>G", "seoul", "douben", True)]
    text = a.render_markdown(made_up)
    for must in ("Padova (Morbidoni 2021)", "Madrid (Valero 2011)", "Seoul (Ha, Kim, Jang 2021)", "Rotterdam (Douben 2023)",
                 "POST HOC", "Still waiting for a lookup", "What is pre-specified and what is not"):
        assert must in text
    assert "None" not in text and "nan" not in text


# ---------------------------------------------------------------------------------------------
# 4. The real bulk table: only what does not depend on which lookups have arrived
# ---------------------------------------------------------------------------------------------

@pytest.mark.skipif(not a.SCORED.exists(), reason="bulk scoring has not been run yet")
def test_running_twice_gives_the_same_files(tmp_path):
    # work on a copy: the bulk table may be rebuilt by another job while this test runs
    scored, review = tmp_path / "scored.csv", tmp_path / "review.csv"
    shutil.copy(a.SCORED, scored)
    shutil.copy(a.REVIEW, review)
    out = []
    for name in ("one", "two"):
        d = tmp_path / name
        a.main(["--out", str(d), "--scored", str(scored), "--review", str(review)])
        out.append({f: (d / f).read_text() for f in (a.SUMMARY_NAME, a.VARIANTS_NAME, a.RESULTS_NAME)})
    assert out[0] == out[1]
    summary = json.loads(out[0][a.SUMMARY_NAME])
    plan = {"padova": (27, 14, 13), "madrid": (33, 14, 19), "seoul": (231, 58, 173), "douben": (26, 19, 7)}
    for sid, block in summary["sets"].items():
        c, st = block["counts"], block["scoring_status"]
        assert (c["fresh"], c["fresh_splicing_changed"], c["fresh_unchanged"]) == plan[sid]
        # every fresh variant is accounted for, whatever has or has not been looked up
        assert st["with_a_call"] + sum(len(st[k]) for k in st if isinstance(st[k], list)) == c["fresh"], sid
        for rule, r in block["rules"].items():
            n = r["all"]
            assert n["tp"] + n["fn"] + n["tn"] + n["fp"] == n["n"] == st["with_a_call"], (sid, rule)
            assert len(n["misses"]) == n["fn"] and len(n["false_alarms"]) == n["fp"]
        # a stricter rule never calls a variant that a looser rule leaves alone
        assert block["rules"]["rule_0.5"]["all"]["tp"] <= block["rules"]["rule_exon_edge"]["all"]["tp"] <= block["rules"]["rule_0.2"]["all"]["tp"]
        assert block["rules"]["rule_0.5"]["all"]["fp"] <= block["rules"]["rule_exon_edge"]["all"]["fp"] <= block["rules"]["rule_0.2"]["all"]["fp"]
    rows = list(csv.DictReader(io.StringIO(out[0][a.VARIANTS_NAME], newline="")))
    assert len(rows) == len(MEMBERS) == 431
    assert sum(r["in_test_set"] == "fresh" for r in rows) == 27 + 33 + 231 + 26

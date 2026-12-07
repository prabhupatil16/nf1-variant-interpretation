"""Checks for the patient-cohort analyses (src/nf1study/analyze_cohorts.py).

Three kinds of check, and nothing else:
  1. definitions, pinned with small made-up examples;
  2. counts that depend only on the extracted tables (never on a lookup);
  3. the run itself: the same input gives the same output, and the tables add up.
Counts that depend on lookups (how many patients fall in which tool class) are NOT pinned here, because
the scored table is regenerated whenever new names are looked up.
"""
import json
import math

import pytest
from conftest import ROOT, read_csv

from nf1study import analyze_cohorts as ac

SCORED = ROOT / "data" / "scored" / "variants_scored.csv"
needs_scores = pytest.mark.skipif(not SCORED.exists(), reason="bulk scoring has not been run yet")
needs_s2 = pytest.mark.skipif(not ac.S2_FILE.exists(), reason="the Scala Table S2 extraction is not present")


# ------------------------------------------------------------------------------------ 1. definitions
def test_numbering_rule_moves_only_coding_positions_from_4111_on():
    assert ac.rule_to_mane("c.4448_4449del") == "c.4511_4512del"
    assert ac.rule_to_mane("c.4515-3T>G") == "c.4578-3T>G"          # the distance into the intron stays
    assert ac.rule_to_mane("c.4110+5G>A") == "c.4110+5G>A"          # last position before the extra exon
    assert ac.rule_to_mane("c.4111-5T>G") == "c.4174-5T>G"
    assert ac.rule_to_mane("c.5425C>T") == "c.5488C>T"              # p.Arg1809Cys, the pair printed in ClinVar
    assert ac.rule_to_mane("c.-22C>T") == "c.-22C>T" and ac.rule_to_mane("c.*10A>G") == "c.*10A>G"
    assert ac.rule_to_mane("c.100_4200del") == "c.100_4263del"


def test_age_bands_are_the_three_of_the_scala_paper():
    assert [ac.age_band(a) for a in ("0", "12", "13", "18", "19", "73")] == \
        ["0-12", "0-12", "13-18", "13-18", "19 and over", "19 and over"]


def test_two_variants_in_one_cell_the_more_severe_category_stands_for_the_patient():
    assert ac.representative(["MISSENSE_TOLERATED", "NULL_TRUNCATING"]) == "NULL_TRUNCATING"
    assert ac.representative(["MISSENSE_DAMAGING_GRD", "SPLICE_CANONICAL"]) == "SPLICE_CANONICAL"
    assert ac.representative(["MISSENSE_TOLERATED", "INFRAME_INDEL"]) == "INFRAME_INDEL"     # not assessed before benign
    assert ac.representative(["A_CLASS_ADDED_LATER", "MISSENSE_DAMAGING_NONGRD"]) == "MISSENSE_DAMAGING_NONGRD"
    assert ac.CATEGORY_ORDER[:3] == ["PATHOGENIC_NULL", "PATHOGENIC_SPLICE", "PATHOGENIC_MISSENSE"]


def test_class_groups_are_the_ones_the_plans_name():
    assert ac.TRUNCATING == {"NULL_TRUNCATING"}
    assert ac.DAMAGING_MISSENSE == {"MISSENSE_DAMAGING_GRD", "MISSENSE_DAMAGING_NONGRD"}
    assert ac.SPLICE == {"SPLICE_CANONICAL", "SPLICE_PREDICTED"}
    assert ac.STRUCTURAL == {"WHOLE_GENE_DELETION", "MULTI_EXON_CNV"}
    assert {"MISSENSE_AMBIGUOUS", "MISSENSE_TOLERATED"} <= ac.MISSENSE_ANY


@pytest.mark.parametrize("typ, protein, dna, kind", [
    ("FS", "", "", "frameshift"), ("Frameshift", "", "", "frameshift"),
    ("NS", "", "", "nonsense"), ("Stop gain", "", "", "nonsense"), ("Nonsense", "", "", "nonsense"),
    ("MS", "", "", "missense"), ("SS", "", "", "splice"), ("Splice-site", "", "", "splice"), ("Splicing affected", "", "", "splice"),
    ("Start loss", "", "", "start_loss"), ("Start lost", "", "", "start_loss"),
    ("Synonymous (exon skipping)", "", "", "synonymous"),
    ("NS/SS", "", "", "mixed"), ("Splicing affected Missense", "", "", "mixed"), ("Nonsense Missense", "", "", "mixed"),
    ("Nonsense variants (as titled by the authors)", "", "", "truncating"),
    ("LD", "", "", "deletion_or_duplication"), ("LD-Type 1", "", "/", "deletion_or_duplication"),
    ("Whole gene deletion", "", "", "deletion_or_duplication"), ("Intragenic deletion", "", "", "deletion_or_duplication"),
    ("Wild type", "", "", "none"),
    ("", "p.(Gln1086Leufs*12)", "c.3250_3254dup", "frameshift"), ("", "p.(Gln1218*)", "c.3652 C > T", "nonsense"),
    ("", "p.(Lys362Ter)", "c.1084A>T", "nonsense"), ("", "p.(Thr841Pro)", "c.2521 A > C", "missense"),
    ("", "", "c.2409 + 2T > A", "splice"), ("", "", "c.889-2A>G", "splice"),
    ("", "p.(?)", "c.(?_-383-1)_(479 + 1_480-1)dup /Exon1-4dup", "deletion_or_duplication"),
    ("", "", "c.341_364del", "unknown"),
])
def test_kind_of_change_the_paper_prints(typ, protein, dna, kind):
    assert ac.printed_kind(typ, protein, dna) == kind


def test_benjamini_hochberg_by_hand():
    # sorted 0.01, 0.03, 0.04 -> 0.01*3/1, 0.03*3/2, 0.04*3/3 = 0.03, 0.045, 0.04 -> made monotone: 0.03, 0.04, 0.04
    assert ac.bh_adjust([0.01, 0.04, 0.03]) == [0.03, 0.04, 0.04]
    assert ac.bh_adjust([0.5]) == [0.5]


def test_two_by_two_by_hand():
    t = ac.two_by_two(2, 0, 0, 2, rows=("x", "y"))
    # with margins 2/2 the tables a=0, 1, 2 have chances 1/6, 4/6, 1/6; as extreme as a=2: 1/6 + 1/6
    assert t["fisher_p_two_sided"] == round(1 / 3, 5)
    assert t["odds_ratio"] is None                      # a zero cell: not defined
    assert t["rate"]["x"]["k"] == 2 and t["rate"]["x"]["n"] == 2
    t = ac.two_by_two(3, 1, 1, 3)
    assert t["odds_ratio"] == 9.0 and t["fisher_p_two_sided"] == round(34 / 70, 5)


def _tails(a, b, c, d, psi):
    r1, r2, c1 = a + b, c + d, a + c
    xs = range(max(0, c1 - r2), min(r1, c1) + 1)
    w = [math.comb(r1, x) * math.comb(r2, c1 - x) * psi ** x for x in xs]
    return sum(v for v, x in zip(w, xs) if x >= a) / sum(w), sum(v for v, x in zip(w, xs) if x <= a) / sum(w)


@pytest.mark.parametrize("table", [(3, 1, 1, 3), (10, 5, 4, 12), (7, 20, 2, 30)])
def test_exact_odds_ratio_interval_meets_its_own_definition(table):
    low, high = ac.odds_ratio_exact_ci(*table)
    assert abs(_tails(*table, low)[0] - 0.025) < 2e-3      # chance of a table at least this high, at the lower limit
    assert abs(_tails(*table, high)[1] - 0.025) < 2e-3     # chance of a table at most this high, at the upper limit
    a, b, c, d = table
    assert low < (a * d) / (b * c) < high
    low2, high2 = ac.odds_ratio_exact_ci(c, d, a, b)       # the two groups swapped: the interval turns over
    assert abs(low2 * high - 1) < 0.02 and abs(high2 * low - 1) < 0.02


def test_exact_odds_ratio_interval_with_an_empty_cell():
    low, high = ac.odds_ratio_exact_ci(12, 1, 0, 2)
    assert high is None and low > 0
    low, high = ac.odds_ratio_exact_ci(0, 5, 3, 4)
    assert low == 0.0 and high is not None


def test_criteria_are_read_without_the_remarks_in_brackets():
    assert ac._criteria_tokens("PM2, PP2, PP3 (se aggiungo PP4 cambia)") == {"PM2", "PP2", "PP3"}
    assert ac._criteria_tokens("PS3 (exon skipping), PM2, BP7") == {"PS3", "PM2", "BP7"}
    assert ac._criteria_tokens("PM2, PP1, PP2,PP5") == {"PM2", "PP1", "PP2", "PP5"}
    assert ac._criteria_tokens("NA") == set() and ac._criteria_tokens("") == set()


def _row(raw, notation, cls, **more):
    r = {"dna_change_reported": raw, "notation_used": notation, "class_final": cls, "class_tools_only": cls, "flags": "",
         "hgvs_c_clin": notation, "hgvs_c_mane": ac.rule_to_mane(notation) if notation else "", "consequence": ""}
    r.update(more)
    return r


def _scored(rows, review=()):
    return ac.Scored(rows=list(rows), review=[{"dna_change_reported": a, "reason": b} for a, b in review], notes=[])


def test_join_one_printed_cell_to_the_scored_table():
    sc = _scored([
        _row("c.574C>T", "c.574C>T", "NULL_TRUNCATING"), _row("c.574C>T", "c.574C>T", "NULL_TRUNCATING"),      # printed by two papers
        _row("c.3916C>T c.1975C>T", "c.3916C>T", "NULL_TRUNCATING"), _row("c.3916C>T c.1975C>T", "c.1975C>T", "MISSENSE_TOLERATED"),
        _row("whole gene deletion", "", "WHOLE_GENE_DELETION"),
    ], review=[("c.6403insGA", "not a DNA change this tool can read")])
    one = sc.cell("c.574C>T", "Stop gain")
    assert one["status"] == "scored" and len(one["variants"]) == 1 and one["class"] == "NULL_TRUNCATING"
    two = sc.cell("c.3916C>T c.1975C>T", "Nonsense Missense")
    assert two["two_variants"] and len(two["variants"]) == 2 and two["class"] == "NULL_TRUNCATING"
    assert sc.cell("whole gene deletion", "Whole gene deletion")["class"] == "WHOLE_GENE_DELETION"
    assert sc.cell("", "")["status"] == "no_variant" and sc.cell("NEGATIVE", "/")["status"] == "no_variant"
    by_type = sc.cell("/", "LD-Type 1")                     # Paterra prints whole-gene deletions as a type with no name
    assert by_type["status"] == "scored" and by_type["class"] == "WHOLE_GENE_DELETION"
    missing = sc.cell("c.6403insGA", "Frameshift")
    assert missing["status"] == "not_scored" and "not a DNA change" in missing["reason"]
    assert sc.cell("c.100A>G", "")["status"] == "not_scored"


def test_type_and_class_that_do_not_fit_are_flagged_without_judging_who_is_right():
    sc = _scored([_row("c.7892-7893delAA", "c.7892-7893del", "NO_PREDICTED_EFFECT", consequence="intron_variant"),
                  _row("c.589-2 A > G", "c.589-2A>G", "MISSENSE_DAMAGING_NONGRD", consequence="missense_variant"),
                  _row("c.1466A>G", "c.1466A>G", "SPLICE_PREDICTED", consequence="missense_variant"),
                  _row("c.1A>G", "c.1A>G", "START_LOSS", consequence="start_lost"),
                  _row("c.499_502delTGTT", "c.499_502del", "NULL_TRUNCATING", consequence="frameshift_variant")])
    flag = lambda raw, typ: ac.type_conflict(ac.printed_kind(typ, "", raw), sc.cell(raw, typ), raw)   # noqa: E731
    assert "frameshift" in flag("c.7892-7893delAA", "Frameshift")
    assert "canonical splice site" in flag("c.589-2 A > G", "Splice-site")
    assert flag("c.1466A>G", "Missense") == ""              # a missense that the tool calls splicing is a finding, not a conflict
    assert "missense" in flag("c.1A>G", "Missense")
    assert flag("c.499_502delTGTT", "Frameshift") == ""


def test_numbering_check_on_made_up_pairs():
    sc = _scored([_row("c.4448_4449delTG", "c.4448_4449del", "NULL_TRUNCATING"),
                  _row("c.4276_4282delCAGAGTAinsAG", "c.4276_4282delinsAG", "NULL_TRUNCATING"),
                  # the lookup names this deletion one repeat further to the right, in both numberings
                  _row("c.7089_7094delTAACTT", "c.7089_7094del", "INFRAME_INDEL", hgvs_c_clin="c.7096_7101del", hgvs_c_mane="c.7159_7164del")])
    out = ac.numbering_check([("c.4448_4449delTG", "c.4511_4512delTG"),
                              ("c.4276_4282delCAGAGTAinsAG", "c.4276_4282delCAGAGTAinsAG"),      # second column not converted
                              ("c.7089_7094delTAACTT", "c.7152_7157delTAACTT")], sc)
    assert (out["by_rule"]["checked"], out["by_rule"]["agree"]) == (3, 2)
    assert out["by_rule"]["disagree"][0]["tool_rule_gives"] == "c.4339_4345delinsAG"
    look = out["by_lookup"]
    assert (look["agree_same_spelling"], look["agree_standard_spelling_differs"], len(look["disagree"])) == (1, 1, 1)


def test_authors_row_for_the_variant_itself_or_for_the_other_numbering():
    as_filed = {"variant": "c.574C>T", "hgvsc_classic_printed": "NM_000267.3:c.574C>T", "hgvsc_mane_printed": "NM_001042492.3:c.574C>T"}
    shifted = {"variant": "c.5425C>T", "hgvsc_classic_printed": "NM_000267.3:c.5362C>T", "hgvsc_mane_printed": "NM_001042492.3:c.5425C>T"}
    respelled = {"variant": "c.204+1_204+2insT", "hgvsc_classic_printed": "NM_000267.3:c.204+2dup", "hgvsc_mane_printed": "NM_001042492.3:c.204+2dup"}
    correct_high = {"variant": "c.4306A>G", "hgvsc_classic_printed": "NM_000267.3:c.4306A>G", "hgvsc_mane_printed": "NM_001042492.3:c.4369A>G"}
    assert ac.s2_row_status(as_filed) == "as_filed" and ac.s2_row_status(respelled) == "as_filed"
    assert ac.s2_row_status(correct_high) == "as_filed"
    assert ac.s2_row_status(shifted) == "read_in_the_longer_numbering"


def test_primary_scala_table_on_made_up_patients():
    cls = {"1": "NULL_TRUNCATING", "2": "NULL_TRUNCATING", "3": "MISSENSE_DAMAGING_GRD", "4": "MISSENSE_DAMAGING_NONGRD",
           "5": "SPLICE_CANONICAL", "6": None}
    pts = [{"patient_id": k, "plexiform_neurofibromas": p} for k, p in zip("123456", "100100")]
    t = ac.plexiform_truncating_vs_damaging_missense(pts, lambda r: cls[r["patient_id"]])
    assert t["table"] == {"truncating": {"with": 1, "without": 1}, "damaging_missense": {"with": 1, "without": 1}}
    assert t["patients_in_this_group"] == 6 and t["patients_in_neither_class"] == 2
    assert t["odds_ratio"] == 1.0


# ------------------------------------------------------------------- 2. counts from the extracted tables
def test_scala_table_counts_and_the_counts_disclosed_in_the_plan():
    rows = read_csv("data/extracted/cohort_scala2021.csv")
    pos = [r for r in rows if r["dna_change"].strip()]
    assert (len(rows), len(pos), len({r["dna_change"] for r in pos})) == (583, 351, 268)
    assert sum(r["plexiform_neurofibromas"] == "1" for r in rows) == 76
    assert sum(r["plexiform_neurofibromas"] == "1" for r in pos) == 68
    bands = [ac.age_band(r["age"]) for r in pos]
    assert [bands.count(b) for b in ac.AGE_BANDS] == [145, 87, 119]
    seen = {}
    for r in pos:
        k = seen.setdefault(r["type_reported"], [0, 0])
        k[0] += r["plexiform_neurofibromas"] == "1"; k[1] += 1
    # the numbers REPORT_COHORT_SCALA.md says had been seen before the plan was fixed
    assert seen["Stop gain"] == [29, 100] and seen["Frameshift"] == [15, 77] and seen["Missense"] == [6, 85]
    assert seen["Splicing"] == [10, 49] and seen["Whole gene deletion"] == [4, 12]
    for phrase in ("stop gain 29/100", "frameshift 15/77", "missense 6/85", "splicing 10/49", "whole-gene deletion 4/12"):
        assert phrase in ac.SCALA_SEEN_BEFORE


@needs_s2
def test_scala_authors_table_counts():
    s2 = ac.read(ac.S2_FILE)
    assert len(s2) == 265 and len({r["variant"] for r in s2}) == 265
    classes = [r["acmg_class_printed"] for r in s2]
    assert (classes.count("Pathogenic (V)"), classes.count("Likely Pathogenic (IV)"), classes.count("Uncertain Significance (III)")) == (177, 45, 43)
    assert sum(1 for r in s2 if r["remark_printed"]) == 2
    assert all(ac._criteria_tokens(r["criteria_printed"]) for r in s2)
    names = {r["dna_change"] for r in read_csv("data/extracted/cohort_scala2021.csv") if r["dna_change"].startswith("c.")}
    assert len(names) == 258 and len(names & {r["variant"] for r in s2}) == 256
    status = [ac.s2_row_status(r) for r in s2]
    assert (status.count("as_filed"), status.count("read_in_the_longer_numbering"), status.count("other")) == (204, 61, 0)


@needs_s2
def test_scala_authors_table_matches_the_spreadsheet_when_it_can_be_opened():
    openpyxl = pytest.importorskip("openpyxl")
    from nf1study import extract_cohort_scala2021_s2 as ex
    if not ex.SOURCE.exists():
        pytest.skip("the downloaded spreadsheet is not on this machine")
    sheet = openpyxl.load_workbook(ex.SOURCE, read_only=True, data_only=True).worksheets[0]
    rows = [r for r in sheet.iter_rows(values_only=True)][1:]
    printed = [str(r[0]).strip() for r in rows if any(c is not None for c in r)]
    assert len(printed) == 530 and len(set(printed)) == 265
    assert [r["variant_printed"] for r in ac.read(ac.S2_FILE)] == list(dict.fromkeys(printed))
    assert ex.split_name("NF1:c.496_497delGT (sbagliata c.495_496delTG)") == ("c.496_497delGT", "sbagliata c.495_496delTG")


def test_small_cohort_table_counts():
    fei = read_csv("data/extracted/cohort_fei2025.csv")
    assert (len(fei), len({r["family"] for r in fei}), sum(int(r["Age (year)"]) >= 18 for r in fei)) == (28, 22, 15)
    alk = read_csv("data/extracted/cohort_alkindy2012.csv")
    assert (len(alk), sum(1 for r in alk if r["dna_change"].strip())) == (18, 8)
    gj = read_csv("data/extracted/cohort_gjorgjievska2023.csv")
    assert (len(gj), sum(1 for r in gj if r["dna_change"].strip())) == (30, 28)
    idr = read_csv("data/extracted/cohort_idrissova2025_variants.csv")
    assert (len(idr), len({r["dna_change"] for r in idr})) == (36, 35)
    bet = read_csv("data/extracted/bettinaglio2023_patients.csv")
    assert [sum(r["clinical_group"] == g for r in bet) for g in ("SNF", "Classic NF1")] == [23, 16]
    assert len(read_csv("data/extracted/bettinaglio2023_modifier_variants.csv")) == 10


# ------------------------------------------------------------------------------------------ 3. the run
@pytest.fixture(scope="module")
def summary():
    return ac._plain(ac.build())


@needs_scores
def test_running_twice_gives_the_same_json_and_the_same_text(summary):
    again = ac._plain(ac.build())
    assert json.dumps(summary, ensure_ascii=False) == json.dumps(again, ensure_ascii=False)
    assert ac.render_markdown(summary) == ac.render_markdown(again)
    json.loads(json.dumps(summary))                         # nothing in it that a JSON file cannot hold


@needs_scores
def test_main_writes_the_two_files(tmp_path, monkeypatch):
    monkeypatch.setattr(ac, "OUT_JSON", tmp_path / "cohorts_summary.json")
    monkeypatch.setattr(ac, "OUT_MD", tmp_path / "RESULTS_COHORTS.md")
    out = ac.main()
    assert json.loads((tmp_path / "cohorts_summary.json").read_text())["scala"]["patients"] == out["scala"]["patients"] == 583
    text = (tmp_path / "RESULTS_COHORTS.md").read_text()
    assert "POST HOC" in text and "Seen before the plan was fixed" in text and "No replication claim" in text


@needs_scores
def test_patient_totals_from_the_files(summary):
    t = summary["totals"]
    assert t["earlier_counting_rule"]["per_cohort"] == {"Paterra 2022 (three tables)": 181, "Napolitano 2022": 85, "Scala 2021": 351,
                                                        "Fei 2025": 28, "Gjorgjievska 2023": 28, "Alkindy 2012": 8}
    assert t["earlier_counting_rule"]["total"] == 681
    assert {k: v["individuals_in_file"] for k, v in t["per_cohort"].items()} == {
        "Paterra 2022 (three tables)": 207, "Napolitano 2022": 85, "Scala 2021": 583, "Fei 2025": 28, "Gjorgjievska 2023": 30, "Alkindy 2012": 18}
    assert {k: v["with_a_variant_entry"] for k, v in t["per_cohort"].items()} == {
        "Paterra 2022 (three tables)": 182, "Napolitano 2022": 85, "Scala 2021": 351, "Fei 2025": 28, "Gjorgjievska 2023": 28, "Alkindy 2012": 8}
    assert t["total_with_a_variant_entry"] == 682 and t["total_individuals_in_files"] == 951
    for v in t["per_cohort"].values():                      # nobody is counted twice or lost
        assert v["with_a_tool_class_now"] + len(v["without_a_class_yet"]) == v["with_a_variant_entry"]
    assert t["per_cohort"]["Paterra 2022 (three tables)"]["relatives_listed_under_the_family_variant"] == 21


@needs_scores
def test_scala_tables_add_up(summary):
    s = summary["scala"]
    prim = s["primary_plexiform_truncating_vs_damaging_missense"]
    whole = prim["all_patients_with_a_variant"]
    cells = lambda t: [t["table"][g][k] for g in ("truncating", "damaging_missense") for k in ("with", "without")]   # noqa: E731
    assert sum(cells(whole)) + whole["patients_in_neither_class"] == 351
    bands = [prim["by_age_band"][b] for b in ac.AGE_BANDS]
    assert [sum(x) for x in zip(*(cells(b) for b in bands))] == cells(whole)        # the three age bands make up the whole
    assert [b["patients_in_this_group"] for b in bands] == [145, 87, 119]
    per_class = s["plexiform_by_tool_class"]
    assert sum(v["n"] for v in per_class.values()) == 351 and sum(v["k"] for v in per_class.values()) == 68
    assert sum(s["class_counts_patients"].values()) == 351
    assert len(s["not_scored"]) == s["class_counts_patients"].get("NOT_SCORED", 0)
    post = s["POST_HOC_primary_one_patient_per_variant"]
    assert post["patients_in_this_group"] == 268 and "POST HOC" in post["note"]
    n = s["numbering_check"]
    assert n["variants_with_a_c_name"] == 258 and n["by_rule"]["checked"] == 258
    assert n["by_rule"]["agree"] + len(n["by_rule"]["disagree"]) == 258
    assert n["by_lookup"]["checked"] + len(n["by_lookup"]["not_scored"]) == 258


@needs_scores
@needs_s2
def test_scala_evidence_tables_add_up(summary):
    ev = summary["scala"]["evidence_codes_vs_authors"]
    assert ev["variants_in_patient_table"] == 258 and ev["variants_in_authors_table"] == 265
    assert ev["variants_compared"] + len(ev["not_scored"]) == 256
    for code in ("PVS1", "PM2", "PP3"):
        c = ev["codes"][code]
        assert c["both"] + c["tool_only"] + c["authors_only"] + c["neither"] == ev["variants_compared"]
        assert c["agree"]["k"] == c["both"] + c["neither"]
    pp3 = ev["codes"]["PP3"]
    assert pp3["authors_only_because_tool_has_PVS1"] + len(pp3["authors_only_other_listed"]) == pp3["authors_only"]
    rows = summary["scala"]["POST_HOC_authors_annotation_rows"]
    assert rows["rows"] == {"as_filed": 204, "read_in_the_longer_numbering": 61} and rows["not_as_filed_all_from_c4111_on"]
    assert "POST HOC" in rows["note"]


@needs_scores
def test_small_cohorts_and_bettinaglio_keep_to_their_plans(summary):
    fei = summary["fei"]
    assert fei["exploratory_neurofibromas_in_adults"]["all_patients"]["adults"] == 15
    assert len(fei["arg1809cys_family"]["patients"]) == 2
    assert sum(fei["class_counts_patients"].values()) == 28
    alk = summary["alkindy"]
    assert alk["protein_name_only"] == 10 and alk["with_a_dna_name"] == 8 and alk["scored"] + alk["no_class_yet"] == 8
    assert "descriptive only" in alk["status"]
    gj = summary["gjorgjievska"]
    assert gj["with_a_usable_name"] == 28 and len(gj["withheld_as_doubtful"]) == 2
    table = gj["merged_neurofibroma_column_by_tool_class"].values()
    assert sum(t["with_neurofibromas"] + t["without"] + t["not_recorded"] for t in table) == 28
    assert summary["idrissova"]["distinct_names"] == 35 and "no phenotype" in summary["idrissova"]["status"]
    bet = summary["bettinaglio"]
    assert bet["rows_in_3prime_third"] == 39 and bet["group_sizes"] == {"SNF": 23, "Classic NF1": 16}
    assert bet["rows_matching_a_paterra_row_same_change_same_group"] == 39
    assert "No replication claim" in bet["rule_a"]
    assert all("p_benjamini_hochberg" in c and c["p_benjamini_hochberg"] >= c["fisher_p_raw"] for c in bet["exploratory_comparisons"])
    assert sum(sum(v.values()) for v in bet["class_with_rna_by_group"].values()) == 39
    matched = [m for m in bet["other_gene_patients"] if not m["nf1_change"].startswith("label not matched")]
    assert len(bet["other_gene_patients"]) == 10 and {m["patient"] for m in matched} == {"1214", "1165", "1085", "876"}


@needs_scores
def test_everything_outside_the_plans_is_labelled(summary):
    planned = {"source", "seen_before_the_plan", "patients", "patients_with_a_variant", "distinct_variant_names",
               "plexiform_all_patients", "plexiform_patients_with_a_variant", "plexiform_by_authors_type_seen_before",
               "not_scored", "partly_scored", "scored_but_flagged_for_a_person", "two_variants_in_one_cell", "numbering_check",
               "primary_plexiform_truncating_vs_damaging_missense", "plexiform_by_tool_class", "plexiform_by_tool_class_and_age_band",
               "authors_label_vs_tool_splicing", "whole_gene_deletions", "patients_sharing_a_variant", "evidence_codes_vs_authors",
               "class_counts_patients"}
    extra = set(summary["scala"]) - planned
    assert extra and all(k.startswith("POST_HOC") for k in extra)

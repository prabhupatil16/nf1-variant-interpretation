"""Protein check against lab-measured function, and the contact-layer test.

The definitions are pinned on made-up values. Counts that depend on the lookups are not pinned here,
because the scored table is rebuilt whenever new names are looked up; counts that the plans wrote
down before any score was seen are pinned, because they depend on the extracted tables only.
"""
import collections
import json

import pytest

from nf1study import analyze_function as af, classify, evidence


def row(dna, call, protein="p.Ala1250Val", source="A", kind="Missense", gap=None, spred1=""):
    return dict(dna_change=dna, type_reported=kind, function_lost=call, source=source, source_pmid=source,
                protein_change=protein, gap_call=call if gap is None else gap, spred1_call=spred1,
                expression_grade="", transcript_reported="NM_000267.3", notes="")


def score(am, ds="0", consequence="missense_variant", **more):
    return dict(consequence=consequence, am_score=str(am), ds_ag=str(ds), ds_al="0", ds_dg="0", ds_dl="0", **more)


# --- labels and pooling -------------------------------------------------------------------------

def test_douben_label_follows_the_written_definition():
    assert af.douben_label("lost_strong", "kept") == "yes"              # strong loss in either assay
    assert af.douben_label("kept", "lost_strong") == "yes"
    assert af.douben_label("lost_partial", "lost_strong") == "yes"
    assert af.douben_label("lost_strong", "not_tested") == "yes"
    assert af.douben_label("lost_partial", "kept") == "intermediate"    # partial only
    assert af.douben_label("kept", "lost_partial") == "intermediate"
    assert af.douben_label("kept", "kept") == "no"                      # neither reduced
    assert af.douben_label("kept", "not_tested") == "no"
    assert af.douben_label("not_tested", "not_tested") == ""            # no assay, no call


def test_a_variant_counts_once_and_a_disagreement_sets_it_aside():
    rows = [row("c.1A>C", "yes", source="A"), row("c.1A>C", "yes", source="B"),          # agree
            row("c.2A>C", "yes", source="A"), row("c.2A>C", "no", source="B"),           # disagree
            row("c.3A>C", "yes", source="A"), row("c.3A>C", "intermediate", source="B"),  # clear call beside intermediate
            row("c.4del AAT", "yes", kind="In-frame deletion"),                           # not a single missense variant
            row("c.5A>C", "", source="A")]                                                # assay not done
    calls = af.pooled(rows)
    assert {k: c["call"] for k, c in calls.items()} == {"c.1A>C": "yes", "c.2A>C": "conflict", "c.3A>C": "yes"}
    assert calls["c.1A>C"]["sources"] == ["A", "B"]
    strict = af.pooled(rows, strict=True)
    assert strict["c.3A>C"]["call"] == "conflict" and strict["c.1A>C"]["call"] == "yes"


def test_spaces_and_printed_bases_do_not_split_one_variant_in_two():
    assert af.norm("c.1466A > G") == "c.1466A>G"
    assert af.norm("c.2970_2972delAAT") == af.norm("c.2970_2972del")


# --- what is read ---------------------------------------------------------------------------------

def test_the_full_douben_supplement_replaces_the_main_text_subset():
    names = [n for _, n in af.SOURCES]
    assert "douben2023full_nf1.csv" in names and af.NOT_READ == "function_douben2023.csv" and af.NOT_READ not in names
    rows = af.common_rows()
    assert collections.Counter(r["source"] for r in rows) == {"Thomas 2012": 17, "Long 2022": 29, "Douben 2023": 73}
    assert {r["transcript_reported"].split(".")[0] for r in rows} == {"NM_000267"}       # classic numbering throughout
    douben = [r for r in rows if r["source"] == "Douben 2023" and r["type_reported"] == "Missense"]
    # REPORT_DOUBEN2023FULL.md: "All 66 | 39 | 13 | 14"
    assert collections.Counter(r["function_lost"] for r in douben) == {"yes": 39, "intermediate": 13, "no": 14}


def test_counts_written_in_the_plans_before_any_score():
    rows = af.common_rows()
    calls = af.pooled(rows)
    panel = {af.norm(r["hgvs_c_clin"]) for r in af.read(af.PANEL)}
    assert len(calls) == 94 and sum(k in panel for k in calls) == 8
    # GAP-domain rows per assay, REPORT_COMPLEX_CONTACTS.md and REPORT_DOUBEN2023FULL.md (b)
    assert af.rows_available(rows, "gap_call") == {
        "Thomas 2012": {"lost": 12, "kept": 5, "intermediate": 0, "not_tested": 0},
        "Long 2022": {"lost": 3, "kept": 2, "intermediate": 0, "not_tested": 0},
        "Douben 2023": {"lost": 19, "kept": 8, "intermediate": 2, "not_tested": 0}}
    assert af.rows_available(rows, "spred1_call") == {"Douben 2023": {"lost": 9, "kept": 12, "intermediate": 2, "not_tested": 6}}


# --- protein check --------------------------------------------------------------------------------

def test_two_by_two_uses_the_tools_own_cut():
    assert classify.AM_PATHOGENIC == 0.564
    items = [dict(lost=True, am=0.564), dict(lost=True, am=0.5639), dict(lost=False, am=0.9), dict(lost=False, am=0.1)]
    t = af.two_by_two(items)
    assert (t["tp"], t["fn"], t["fp"], t["tn"]) == (1, 1, 1, 1)
    assert t["sensitivity"][:2] == [1, 2] and t["specificity"][:2] == [1, 2]


def test_a_splicing_change_at_dna_level_is_listed_not_pooled():
    rows = [row("c.1A>C", "yes"), row("c.2A>C", "yes"), row("c.3A>C", "no"), row("c.4A>C", "no"),
            row("c.5A>C", "yes"), row("c.6A>C", "intermediate"), row("c.7A>C", "yes"), row("c.8A>C", "yes")]
    scored = {"c.1A>C": score(0.9, ds="0.6"),                                             # SpliceAI 0.5 or above
              "c.2A>C": score(0.9, ds="0.3"),                                             # 0.2 to 0.5: stays in, flagged
              "c.3A>C": score(0.9, consequence="missense_variant&splice_donor_variant"),  # canonical site
              "c.4A>C": score(0.1),
              "c.5A>C": score(0.1, consequence="synonymous_variant"),                     # not missense at DNA level
              "c.6A>C": score(0.9),
              "c.7A>C": score(0.9)}                                                       # c.8 has no lookup; c.7 is in the panel
    res = af.analyse(rows, scored, panel={"c.7A>C"})
    assert res["splicing_at_dna_level"] == ["c.1A>C", "c.3A>C"]
    assert res["intermediate"] == ["c.6A>C"] and res["excluded_in_known_answer_panel"] == ["c.7A>C"]
    assert res["not_looked_up"] == ["c.8A>C"] and res["not_missense_at_dna_level"] == ["c.5A>C"]
    assert [x["variant"] for x in res["used"]] == ["c.2A>C", "c.4A>C"]
    p = res["primary_alphamissense_0.564"]
    assert (p["tp"], p["fn"], p["fp"], p["tn"]) == (1, 0, 0, 1)
    ro = res["readouts_for_open_choices"]
    assert (ro["splicing_variants_kept_in"]["tp"], ro["splicing_variants_kept_in"]["fp"]) == (2, 1)
    assert ro["possible_splicing_0.2_to_0.5_also_set_aside"]["set_aside"] == ["c.2A>C"]
    assert ro["possible_splicing_0.2_to_0.5_also_set_aside"]["tp"] == 0
    # every variant lands in exactly one place
    assert res["unique_missense_with_dna_name"] == len(res["used"]) + sum(len(res[k]) for k in (
        "excluded_in_known_answer_panel", "conflict", "intermediate", "not_looked_up", "not_missense_at_dna_level", "splicing_at_dna_level"))


def test_disagreements_and_bands():
    rows = [row("c.1A>C", "yes"), row("c.2A>C", "no"), row("c.3A>C", "yes"), row("c.4A>C", "no")]
    scored = {"c.1A>C": score(0.2), "c.2A>C": score(0.995), "c.3A>C": score(0.95), "c.4A>C": score(0.05)}
    res = af.analyse(rows, scored, panel=set())
    d = res["disagreements"]
    assert [x["variant"] for x in d["lab_lost_score_below_cut"]] == ["c.1A>C"]
    assert [x["variant"] for x in d["lab_kept_score_at_or_above_cut"]] == ["c.2A>C"]
    assert res["secondary_clingen_bands"] == {"lost": {"none": 1, "PP3_moderate": 1}, "kept": {"PP3_strong": 1, "BP4_moderate": 1}}


def test_clinvar_reading_is_exact():
    assert af.clinvar_says_pathogenic("likely_pathogenic|uncertain_significance")
    assert af.clinvar_says_pathogenic("pathogenic")
    assert not af.clinvar_says_pathogenic("conflicting_classifications_of_pathogenicity|uncertain_significance")
    assert not af.clinvar_says_pathogenic("")


# --- contact layer --------------------------------------------------------------------------------

def crystal(residue="ALA", ras=(0, 0, 20.0), spred1=(0, 0, 30.0)):
    return {"residue": residue, "ras_contact": str(ras[0]), "ras_near": str(ras[1]), "ras_min_dist": str(ras[2]),
            "spred1_contact": str(spred1[0]), "spred1_near": str(spred1[1]), "spred1_min_dist": str(spred1[2])}


CONTACTS = {1250: crystal(ras=(1, 1, 3.0), spred1=(0, 1, 6.0)),      # touches RAS
            1260: crystal(ras=(0, 1, 6.5)),                           # near RAS only
            1421: crystal(ras=(1, 1, 2.9)),                           # MANE 1421 is classic 1400
            1280: crystal(residue="GLY")}                             # far from both; residue differs from the paper's name


def contact_rows():
    return [row("c.10A>C", "yes", "p.Ala1250Val"),                     # at a RAS contact, lost
            row("c.11A>C", "no", "p.Ala1260Val"),                      # near only, kept
            row("c.12A>C", "yes", "p.Ala1400Val"),                     # classic 1400 -> MANE 1421, contact, lost
            row("c.13A>C", "no", "p.Ala1300Val"),                      # residue not in the table
            row("c.14A>C", "intermediate", "p.Ala1250Gly"),            # listed
            row("c.15A>C", "yes", "p.Ala1250Ser"),                     # in the panel: listed
            row("c.16A>C", "yes", "p.Ala100Val"),                      # outside the GAP domain
            row("c.17A>C", "yes", "p.Ala1260Gly", source="A"), row("c.17A>C", "no", "p.Ala1260Gly", source="B"),   # conflict
            row("c.18A>C", "yes", "p.Ala1260Ser", gap=""),             # GAP assay not done
            row("c.19A>C", "no", "p.Ala1280Val"),                      # far, kept
            row("c.20A>C", "yes", "p.Ala1197Val"), row("c.21A>C", "yes", "p.Ala1531Val")]   # just outside 1198-1530


def test_contact_test_cells_listing_and_numbering():
    scored = {"c.10A>C": score(0.995), "c.11A>C": score(0.3), "c.12A>C": score(0.7), "c.19A>C": score(0.99)}
    used, listed, checks = af.contact_items(contact_rows(), scored, {"c.15A>C"}, CONTACTS, "ras")
    assert [x["variant"] for x in used] == ["c.10A>C", "c.11A>C", "c.12A>C", "c.13A>C", "c.19A>C"]
    assert [x["variant"] for x in listed["known_answer_panel"]] == ["c.15A>C"]
    assert [x["variant"] for x in listed["intermediate"]] == ["c.14A>C"]
    assert [x["variant"] for x in listed["conflict"]] == ["c.17A>C"]
    by = {x["variant"]: x for x in used}
    assert by["c.12A>C"]["mane_residue"] == 1421 and by["c.12A>C"]["contact"] is True     # the 21-residue shift
    assert by["c.13A>C"]["contact"] is None and by["c.13A>C"]["distance"] is None
    assert checks["reference_residue_differs"] == ["c.19A>C"]
    t = af.contact_tables(used, "contact")
    assert t["main"]["lost_in_group"] == 2 and t["main"]["kept_in_group"] == 0
    assert t["main"]["lost_outside"] == 0 and t["main"]["kept_outside"] == 2              # c.13 is left out here
    assert t["residue_not_seen_in_any_crystal"] == ["c.13A>C"]
    assert t["unseen_counted_as_not_in_contact"]["kept_outside"] == 3
    assert t["main"]["odds_ratio"] is None                                                # a zero cell
    assert t["main"]["fisher_p"] == pytest.approx(1 / 3, abs=1e-4)                        # two-sided: 1/6 for each extreme table
    bands = t["within_alphamissense_bands"]
    assert bands["0.99 and above"] == {"lost_in_group": 1, "kept_in_group": 0, "lost_outside": 0, "kept_outside": 1}
    assert bands["0.564 to 0.99"]["lost_in_group"] == 1 and bands["below 0.564"]["kept_outside"] == 1
    near = af.contact_tables(used, "near")["main"]
    assert (near["lost_in_group"], near["kept_in_group"], near["lost_outside"], near["kept_outside"]) == (2, 1, 0, 1)


def test_spred1_test_uses_only_the_binding_assay():
    rows = [row("c.10A>C", "yes", "p.Ala1250Val", gap="no", spred1="yes"),
            row("c.11A>C", "yes", "p.Ala1260Val", gap="yes", spred1="no"),
            row("c.12A>C", "yes", "p.Ala1400Val", gap="yes", spred1="")]                  # binding not tested
    used, _, _ = af.contact_items(rows, {}, set(), CONTACTS, "spred1")
    assert [(x["variant"], x["lost"], x["near"]) for x in used] == [("c.10A>C", True, True), ("c.11A>C", False, False)]
    used, _, _ = af.contact_items(rows, {}, set(), CONTACTS, "ras")
    assert [(x["variant"], x["lost"]) for x in used] == [("c.10A>C", False), ("c.11A>C", True), ("c.12A>C", True)]


def test_band_edges():
    assert [b[0] for b in af.BANDS] == ["below 0.564", "0.564 to 0.99", "0.99 and above"]
    assert evidence.AM_PP3_STRONG == 0.99
    assert af.band_of(0.5639) == "below 0.564" and af.band_of(0.564) == "0.564 to 0.99"
    assert af.band_of(0.9899) == "0.564 to 0.99" and af.band_of(0.99) == "0.99 and above"
    assert af.band_of(None) == "no score"


def test_one_count_per_residue():
    used = [dict(classic_residue=1250, lost=True, contact=True), dict(classic_residue=1250, lost=True, contact=True),
            dict(classic_residue=1260, lost=True, contact=False), dict(classic_residue=1260, lost=False, contact=False),
            dict(classic_residue=1270, lost=False, contact=False), dict(classic_residue=1290, lost=False, contact=None)]
    t = af.per_residue(used, "contact")
    assert t["residues"] == 3 and t["residues_with_both_calls_set_aside"] == [1260]
    assert (t["lost_in_group"], t["kept_in_group"], t["lost_outside"], t["kept_outside"]) == (1, 0, 0, 1)


def test_association_refuses_an_empty_margin():
    assert af.association(0, 0, 3, 4)["fisher_p"] is None and af.association(3, 0, 4, 0)["fisher_p"] is None
    t = af.association(16, 1, 11, 11)
    assert t["odds_ratio"] == 16.0 and 0 < t["fisher_p"] < 0.05


# --- the real files -------------------------------------------------------------------------------

@pytest.mark.skipif(not af.SCORED.exists(), reason="no scored table on this machine")
def test_running_twice_gives_the_same_files(tmp_path, capsys):
    af.main(tmp_path / "a.json", tmp_path / "a.md")
    af.main(tmp_path / "b.json", tmp_path / "b.md")
    assert (tmp_path / "a.json").read_text() == (tmp_path / "b.json").read_text()
    assert (tmp_path / "a.md").read_text() == (tmp_path / "b.md").read_text()
    res = json.loads((tmp_path / "a.json").read_text())
    pc = res["protein_check"]
    p = pc["primary_alphamissense_0.564"]
    assert p["tp"] + p["fn"] + p["fp"] + p["tn"] == len(pc["used"])
    assert pc["unique_missense_with_dna_name"] == len(pc["used"]) + sum(len(pc[k]) for k in (
        "excluded_in_known_answer_panel", "conflict", "intermediate", "not_looked_up", "not_missense_at_dna_level", "splicing_at_dna_level"))
    assert res["inputs"]["file_not_read"] == "function_douben2023.csv"
    md = (tmp_path / "a.md").read_text()
    assert "pre-specified" in md and "POST HOC" in md
    assert f"| Lab: function lost | {p['tp']} | {p['fn']} |" in md and f"| Lab: function kept | {p['fp']} | {p['tn']} |" in md
    cl = res["contact_layer"]
    if cl.get("table_rows"):                       # the contact table needs one run with internet on the Mac
        for partner in ("ras", "spred1"):
            b = cl[partner]
            t = b["contact_4.5"]
            m = t["main"]
            assert b["lost"] + b["kept"] == b["distinct_variants_tested"] == len(b["variants"])
            assert m["lost_in_group"] + m["kept_in_group"] + m["lost_outside"] + m["kept_outside"] \
                == b["distinct_variants_tested"] - len(t["residue_not_seen_in_any_crystal"])
            assert b["numbering_checks"]["reference_residue_differs"] == []          # the paper's residue is the crystal's residue
            assert b["numbering_checks"]["position_differs_from_lookup"] == []

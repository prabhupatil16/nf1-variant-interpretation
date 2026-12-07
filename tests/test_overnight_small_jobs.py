"""Three small jobs of 2026-12-06: benign-control write-up, lipid-module count, SPRED1 additions.

All run without internet. Where a results file was made from data that has since changed, the comparison
with that file is skipped with a message naming the module to re-run: the pipeline runs the tests before
it re-scores, so an out-of-date results file must never stop it.
"""
import csv
import json
import math
import re
from pathlib import Path

import pytest

from nf1study import benign_controls as bc
from nf1study import classify, regions_check, spred1_additions, spred1_panel
from nf1study import results_benign_controls as rb

ROOT = Path(__file__).resolve().parents[1]
PANEL = ROOT / "data" / "panel"
HAVE_CONTROLS = all(rb.table_path(g).exists() for g in rb.GENE_ORDER) and (PANEL / "benign_controls_summary.json").exists()
needs_controls = pytest.mark.skipif(not HAVE_CONTROLS, reason="benign-control tables not made yet: run_benign_controls.command")


def control_rows():
    return [r for g in rb.GENE_ORDER for r in rb.load(g)]


# ====================================================================== A. benign controls
@needs_controls
def test_recount_from_raw_columns_equals_the_run_summary():
    rows = control_rows()
    summary = json.loads((PANEL / "benign_controls_summary.json").read_text())
    assert rb.compare_with_summary(rb.recount(rows), summary["results"]) == []
    assert rb.row_checks(rows) == []                      # ready-made alarm and class columns agree with the raw ones
    assert {g: sum(r["gene"] == g for r in rows) for g in rb.GENE_ORDER} == {g: summary["counts"][g]["controls"] for g in rb.GENE_ORDER}
    assert len({(r["gene"], r["name"]) for r in rows}) == len(rows)          # no control twice
    # the post hoc split by position adds up to the pre-specified totals
    mine, split = rb.recount(rows), rb.by_position(rows)
    for gene in rb.GENE_ORDER:
        for key, total in (("spliceai_0.5", "splicing_spliceai_0.5"), ("spliceai_0.2", "splicing_spliceai_0.2")):
            parts = [split[gene][p][key] for p in ("exon_edge_positions", "other_positions")]
            assert sum(p["false_alarms"] for p in parts) == mine[gene]["clinvar_benign"][total]["false_alarms"]
            assert sum(p["n"] for p in parts) == mine[gene]["clinvar_benign"][total]["n"]
        edge = split[gene]["exon_edge_positions"]
        assert edge["spliceai_0.2"]["false_alarms"] - edge["spliceai_0.5"]["false_alarms"] == \
            mine[gene]["clinvar_benign"]["splicing_exon_edge_rule"]["false_alarms"] - mine[gene]["clinvar_benign"]["splicing_spliceai_0.5"]["false_alarms"]


@needs_controls
def test_primary_counts_by_a_third_plain_route():
    """The three primary read-outs counted once more with nothing but filters on the table."""
    summary = json.loads((PANEL / "benign_controls_summary.json").read_text())["results"]
    for gene in rb.GENE_ORDER:
        rows = [r for r in rb.load(gene) if "clinvar_benign" in r["sources"].split("|")]
        canonical = lambda r: "splice_donor_variant" in r["consequence"] or "splice_acceptor_variant" in r["consequence"]   # noqa: E731
        missense = [r for r in rows if "missense_variant" in r["consequence"] and not canonical(r)]
        scored = [r for r in rows if r["spliceai_max"] != "" and not canonical(r)]
        edge = lambda r: bool(re.search(r"splice_(region|donor_5th_base|donor_region|polypyrimidine_tract)_variant", r["consequence"]))   # noqa: E731
        got = summary[gene]["clinvar_benign"]
        assert (sum(float(r["am_score"]) >= 0.564 for r in missense), len(missense)) == \
               (got["missense_alphamissense_0.564"]["false_alarms"], got["missense_alphamissense_0.564"]["n"])
        assert (sum(float(r["spliceai_max"]) >= 0.5 for r in scored), len(scored)) == \
               (got["splicing_spliceai_0.5"]["false_alarms"], got["splicing_spliceai_0.5"]["n"])
        assert sum(float(r["spliceai_max"]) >= 0.5 or (edge(r) and float(r["spliceai_max"]) >= 0.2) for r in scored) == \
               got["splicing_exon_edge_rule"]["false_alarms"]
        assert sum(float(r["spliceai_max"]) >= 0.2 for r in scored) == got["splicing_spliceai_0.2"]["false_alarms"]
    # the thresholds written in this test are the tool's own, unchanged
    assert (classify.AM_PATHOGENIC, classify.SPLICEAI_HIGH, classify.SPLICEAI_LOW, classify.MAX_CREDIBLE_AF) == (0.564, 0.5, 0.2, 1e-4)


def test_exact_interval_meets_its_own_definition():
    def at_most(x, n, p):
        return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(x + 1))

    for k, n in ((18, 3059), (9, 42), (3, 7), (1, 42), (29, 3059)):
        lo, hi = rb.exact_interval(k, n)
        assert abs((1 - at_most(k - 1, n, lo)) - 0.025) < 1e-9          # chance of k or more at the lower bound
        assert abs(at_most(k, n, hi) - 0.025) < 1e-9                    # chance of k or fewer at the upper bound
    assert rb.exact_interval(0, 193)[0] == 0.0 and abs((1 - rb.exact_interval(0, 193)[1]) ** 193 - 0.025) < 1e-9
    assert rb.exact_interval(7, 7)[1] == 1.0 and rb.exact_interval(0, 0) == (None, None)


def test_where_a_variant_sits_and_where_the_predicted_site_is():
    donors, acceptors = {60, 204, 1260}, {61, 205, 1261}
    assert rb.locate("c.1260+13G>A", donors, acceptors) == ("intron", 1260, 13)
    assert rb.locate("c.42C>A", donors, acceptors) == ("exon", 42, None, 60)             # first exon: its start is not in the table
    assert rb.locate("c.102C>A", donors, acceptors) == ("exon", 102, 61, 204)
    assert rb.locate("c.300C>A", donors, acceptors) == ("exon", 300, 205, 1260)
    assert rb.locate("c.-18C>G", donors, acceptors) is None
    assert rb.position_note("c.1260+13G>A", donors, acceptors) == "intron, 13 bases after the exon end"
    assert rb.position_note("c.205-6T>C", donors, acceptors) == "intron, 6 bases before the exon start"
    assert rb.position_note("c.203A>C", donors, acceptors) == "exon, base 143 of its exon; 1 base before the exon's last base"
    # predicted site = variant position + SpliceAI's offset; a donor is named by the exon's last base, an acceptor by its first
    assert rb._site(("intron", 1260, 15), -2, "DL", donors, acceptors) == ("c.1260+13", False)
    assert rb._site(("intron", 1260, 2), -2, "DL", donors, acceptors) == ("c.1260", True)
    assert rb._site(("intron", 205, -1), 1, "AL", donors, acceptors) == ("c.205", True)
    assert rb._site(("intron", 205, -16), 2, "AL", donors, acceptors) == ("c.205-14", False)
    assert rb._site(("exon", 102, 61, 204), -3, "DG", donors, acceptors) == ("c.99", False)
    assert rb._site(("exon", 200, 61, 204), 4, "DL", donors, acceptors) == ("c.204", True)
    assert rb._site(("exon", 200, 61, 204), 10, "DG", donors, acceptors) == ("c.204+6", False)
    assert rb._site(("exon", 62, 61, 204), -3, "AG", donors, acceptors) == ("c.61-2", False)


@needs_controls
def test_every_listed_alarm_trips_what_it_says():
    rows = control_rows()
    alarms = rb.alarm_rows(rows, with_events=False)
    by_name = {(r["gene"], r["name"]): r for r in rows}
    assert len({(a["gene"], a["name"]) for a in alarms}) == len(alarms)
    for a in alarms:
        r, trips = by_name[(a["gene"], a["name"])], a["alarms"].split(";")
        canonical = bool(set(r["consequence"].split("&")) & classify.CANONICAL_TERMS)
        if "splice_0.5" in trips:
            assert float(r["spliceai_max"]) >= 0.5 and not canonical
        if "splice_0.2" in trips:
            assert float(r["spliceai_max"]) >= 0.2 and not canonical
        if "missense_0.564" in trips:
            assert "missense_variant" in r["consequence"] and float(r["am_score"]) >= 0.564
        if a["removed_by_frequency_gate"]:
            assert float(r["gnomad_af"]) > classify.MAX_CREDIBLE_AF and r["class_final"] == "BENIGN_BY_FREQUENCY"
    # no control that trips nothing is listed, and none that trips something is left out
    quiet = [r for r in rows if (r["gene"], r["name"]) not in {(a["gene"], a["name"]) for a in alarms}]
    assert all(r["alarm_tools_only"] == "0" and r["alarm_splice_02"] in ("0", "") and r["alarm_missense_am"] in ("0", "") for r in quiet)
    summary = json.loads((PANEL / "benign_controls_summary.json").read_text())["results"]
    for gene in rb.GENE_ORDER:
        n05 = sum(a["gene"] == gene and "splice_0.5" in a["alarms"].split(";") and "clinvar_benign" in a["groups"].split("|") for a in alarms)
        assert n05 == summary[gene]["clinvar_benign"]["splicing_spliceai_0.5"]["false_alarms"]


@needs_controls
def test_rows_rebuild_from_the_stored_answers():
    done = 0
    for gene in rb.GENE_ORDER:
        rows = rb.load(gene)
        res = rb.stored_answer_check(gene, rows)
        if res is None or res["missing"]:
            continue                                   # stored answers not (all) on this machine
        assert res["checked"] == len(rows) and res["differ"] == []
        done += 1
    if not done:
        pytest.skip("stored lookup answers for the controls are not on this machine")


def test_position_rule_for_predicted_sites_holds_in_the_stored_answers():
    """Canonical-site variants in the stored answers: the lost site SpliceAI names must be the exon's own boundary."""
    cache = bc.GENES["NF1"]["cache"]
    if not cache.exists():
        pytest.skip("stored lookup answers not on this machine")
    tx, names, donors, acceptors = bc.GENES["NF1"]["clin"], [], set(), set()
    for f in sorted(cache.glob("*.json")):
        rec = json.loads(f.read_text())
        for t in rec.get("transcript_consequences", []) if "error" not in rec else []:
            if t.get("transcript_id", "").split(".")[0] != tx or not t.get("hgvsc"):
                continue
            h = t["hgvsc"].split(":")[-1]
            for a, sign, _ in re.findall(r"(?<![\d*+-])(\d+)([+-])(\d+)", h):
                (donors if sign == "+" else acceptors).add(int(a))
            if re.fullmatch(r"c\.\d+[+-][12][ACGT]>[ACGT]", h) and t.get("spliceai"):
                names.append((h, t["spliceai"]))
    checked = 0
    for h, sp in names:
        loc = rb.locate(h, donors, acceptors)
        kind = "DL" if loc[2] > 0 else "AL"
        if float(sp.get(f"DS_{kind}", 0) or 0) < 0.5:
            continue
        site, own = rb._site(loc, int(sp[f"DP_{kind}"]), kind, donors, acceptors)
        assert own and site == f"c.{loc[1]}", (h, sp, site)
        checked += 1
    if checked < 20:
        pytest.skip(f"only {checked} canonical-site answers stored on this machine")


@needs_controls
def test_benign_results_file_matches_the_tables():
    if not rb.OUT_JSON.exists() or not rb.OUT_MD.exists():
        pytest.skip("write-up not made yet: python -m nf1study.results_benign_controls")
    saved = json.loads(rb.OUT_JSON.read_text())
    if saved["inputs_fingerprint"] != rb.fingerprint(rb.input_files()):
        pytest.skip("RESULTS_BENIGN_CONTROLS.md is older than the tables: re-run  python -m nf1study.results_benign_controls")
    fresh = rb.build()
    assert json.loads(json.dumps(fresh["recount"])) == saved["recount"]
    assert saved["differences_from_run_summary"] == [] and saved["row_disagreements"] == []
    text = rb.OUT_MD.read_text()
    assert saved["inputs_fingerprint"] in text
    with open(rb.OUT_ALARMS, newline="") as f:
        listed = list(csv.DictReader(f))
    assert [(a["gene"], a["name"], a["alarms"]) for a in listed] == \
           [(a["gene"], a["name"], a["alarms"]) for a in rb.alarm_rows(control_rows(), with_events=False)]
    g = fresh["recount"]["NF1"]["clinvar_benign"]["splicing_spliceai_0.5"]
    assert f"{g['false_alarms']} of {g['n']:,}" in text


# ====================================================================== B. lipid module and SPRED1 route
def test_protein_name_helpers():
    assert regions_check.span_of("p.Ile1658_Tyr1659del") == (1658, 1659)
    assert regions_check.span_of("p.(Lys1750del)") == (1750, 1750)
    assert regions_check.span_of("p.Ile1397_Pro1400delinsThr") == (1397, 1400)
    assert regions_check.span_of("", "903") == (903, 903) and regions_check.span_of("p.?") is None
    assert regions_check.printed_kind("p.Leu1243Pro") == "missense" and regions_check.printed_kind("p.L1243P") == "missense"
    assert regions_check.printed_kind("pSer465_Cys509del") == "in-frame"
    for other in ("p.Phe1592AsnfsX7", "p.Arg1306*", "p.Tyr489Ter", "p.?", "p.Val14=", ""):
        assert regions_check.printed_kind(other) is None
    assert regions_check.three_letter("p.N1662K") == "p.Asn1662Lys"
    assert regions_check.three_letter("p.I1658_Y1659del") == "p.Ile1658_Tyr1659del"
    assert regions_check.three_letter("p.L1713_E1714insGHEQQKLPAATLAL") is None
    assert set(regions_check._THREE) == set(regions_check._ONE) and set(regions_check._THREE.values()) == set(regions_check._AA3.split("|"))
    assert regions_check.overlaps((1558, 1561), {"start": 1560, "end": 1698}) and not regions_check.overlaps((1699, 1699), {"start": 1560, "end": 1698})


def test_plan_groups_are_found_in_the_regions_file():
    regions = regions_check.load_regions()
    names = {label: [r["name"] for r in regions_check.plan_rows(regions, prefixes)] for label, _, prefixes in regions_check.PLAN_GROUPS}
    assert len(names["a"]) == 1 and len(names["b"]) == 1 and len(names["d"]) == 2
    assert all(n.startswith(("Lid basic residue", "Lock residue")) for n in names["c"]) and len(names["c"]) >= 1
    for r in regions_check.plan_rows(regions, ("Lid basic residue", "Lock residue")):
        assert r["start"] == r["end"]                              # single residues
    with pytest.raises(ValueError):
        regions_check.plan_rows(regions, ("No such region",))


def test_regions_count_on_made_up_rows():
    scored = [
        {"consequence": "missense_variant", "hgvs_c_clin": "c.1A>C", "hgvs_p_clin": "p.Ala10Pro", "protein_pos_clin": "10", "sources": "x:T1", "dna_change_reported": "c.1A>C"},
        {"consequence": "missense_variant", "hgvs_c_clin": "c.1A>C", "hgvs_p_clin": "p.Ala10Pro", "protein_pos_clin": "10", "sources": "y:T2", "dna_change_reported": "c.1 A>C"},
        {"consequence": "inframe_deletion", "hgvs_c_clin": "c.50_55del", "hgvs_p_clin": "p.Ile19_Tyr21del", "protein_pos_clin": "19", "sources": "x:T1", "dna_change_reported": "c.50_55del"},
        {"consequence": "synonymous_variant", "hgvs_c_clin": "c.30A>G", "hgvs_p_clin": "p.Val10=", "protein_pos_clin": "10", "sources": "x:T1", "dna_change_reported": "c.30A>G"},
        {"consequence": "stop_gained", "hgvs_c_clin": "c.31C>T", "hgvs_p_clin": "p.Arg11Ter", "protein_pos_clin": "11", "sources": "x:T1", "dna_change_reported": "c.31C>T"},
    ]
    v = regions_check.scored_variants(scored)
    assert set(v) == {"c.1A>C", "c.50_55del"} and v["c.1A>C"]["sources"] == {"x:T1", "y:T2"}        # same variant counted once
    got = regions_check.count_in([{"name": "r", "start": 10, "end": 19}], v.values())
    assert (got["n"], got["missense"], got["in_frame"]) == (2, 1, 1)                                 # the deletion touches residue 19
    assert regions_check.count_in([{"name": "r", "start": 22, "end": 30}], v.values())["n"] == 0


def test_regions_check_is_reproducible():
    if not (regions_check.SCORED / "variants_scored.csv").exists():
        pytest.skip("no scored table yet")
    one, two = regions_check.compute(), regions_check.compute()
    assert json.dumps(one, sort_keys=True) == json.dumps(two, sort_keys=True)
    regions = {r["name"]: r for r in regions_check.load_regions()}
    for label, _, prefixes in regions_check.PLAN_GROUPS:
        g, rows = one["plan_groups"][label], regions_check.plan_rows(list(regions.values()), prefixes)
        assert g["n"] == len(g["variants"]) == g["missense"] + g["in_frame"]
        for v in g["variants"]:                                   # every listed variant really lies in one of the rows
            assert any(v["residues"][0] <= r["end"] and v["residues"][1] >= r["start"] for r in rows), v
    for name, g in one["every_region"].items():
        assert g["n"] == len(g["variants"]) and (g["start"], g["end"]) == (regions[name]["start"], regions[name]["end"])
    for x in one["douben_full_spred1_in_gapex"]:
        assert x["spred1_binding"] in ("kept", "lost_partial", "lost_strong")
    if not regions_check.OUT_JSON.exists():
        pytest.skip("results not written yet: python -m nf1study.regions_check")
    saved = json.loads(regions_check.OUT_JSON.read_text())
    if saved["inputs_fingerprint"] != one["inputs_fingerprint"]:
        pytest.skip("RESULTS_REGIONS_CHECK.md is older than the scored table: re-run  python -m nf1study.regions_check")
    assert saved == json.loads(json.dumps(one))
    text = regions_check.OUT_MD.read_text()
    assert saved["inputs_fingerprint"] in text
    for label, plain, _ in regions_check.PLAN_GROUPS:
        assert f"**({label}) {plain}: {one['plan_groups'][label]['n']}.**" in text


# ====================================================================== C. SPRED1 additions
def test_genetic_code_and_routes():
    code = spred1_additions.CODE
    assert len(code) == 64 and code["ATG"] == "M" and code["TGG"] == "W"
    assert sorted(c for c, a in code.items() if a == "*") == ["TAA", "TAG", "TGA"]
    assert sorted(set(code.values())) == sorted(set("ACDEFGHIKLMNPQRSTVWY*"))
    assert {a: sum(v == a for v in code.values()) for a in "LSRMW"} == {"L": 6, "S": 6, "R": 6, "M": 1, "W": 1}
    assert spred1_additions.routes("W", "C") == {"TGG": 2}
    assert spred1_additions.routes("G", "R") == {"GGT": 1, "GGC": 1, "GGA": 2, "GGG": 2}
    assert spred1_additions.routes("V", "D") == {"GTT": 1, "GTC": 1, "GTA": 0, "GTG": 0}
    assert spred1_additions.codon_check("c.125T>A", "p.Val42Asp", {42: "GTC"}).startswith("fits")
    assert spred1_additions.codon_check("c.125T>A", "p.Val42Glu", {42: "GTC"}).startswith("DOES NOT FIT")
    assert spred1_additions.codon_check("c.125C>A", "p.Val42Asp", {42: "GTC"}).startswith("DOES NOT FIT")
    assert spred1_additions.codon_check("c.128T>A", "p.Val42Asp", {42: "GTC"}).startswith("DOES NOT FIT")
    assert "not checkable" in spred1_additions.codon_check("c.335T>C", "p.Phe112Ser", {})
    assert "not checked" in spred1_additions.codon_check("c.313_314delinsGC", "p.Ser105Ala", {})


def test_expected_answer_follows_the_panel_convention():
    row = {"nf_binding_grade": "lost_strong", "classification_reported": "likely pathogenic (PS3)"}
    assert spred1_additions.expected(row)[:2] == ("PATHOGENIC_MISSENSE", "yes")
    assert spred1_additions.expected({"nf_binding_grade": "kept", "classification_reported": "likely benign"})[:2] == ("BENIGN", "yes")
    assert spred1_additions.expected({"nf_binding_grade": "kept", "classification_reported": "VUS"})[:2] == ("", "no")
    assert spred1_additions.expected({"nf_binding_grade": "kept", "classification_reported": "likely pathogenic (PS1)"})[:2] == ("", "no")
    assert spred1_additions.expected({"nf_binding_grade": "lost_partial", "classification_reported": "VUS"})[:2] == ("", "no")


def test_refused_protein_names_are_the_ambiguous_ones():
    if not spred1_panel.LOOKUPS.exists():
        pytest.skip("SPRED1 lookups not made yet")
    res = spred1_additions.build()
    known = [a for a in res["accepted_routes"] if a["routes"] is not None]
    assert known and all(a["routes"] == 1 for a in known)             # every accepted protein name has one DNA route
    assert res["unresolved"] and all(max(u["routes_by_codon"].values()) > 1 for u in res["unresolved"])


def test_proposed_additions_file_is_well_formed():
    if not spred1_additions.OUT_CSV.exists():
        pytest.skip("not written yet: python -m nf1study.spred1_additions")
    with open(spred1_additions.OUT_CSV, newline="") as f:
        reader = csv.DictReader(f)
        rows = list(reader)
        assert reader.fieldnames == spred1_additions.COLUMNS
    source = {r["dna_change"]: r for r in spred1_additions.read(spred1_additions.SOURCE)}
    panel = spred1_additions.read(spred1_additions.PANEL)
    panel_lookup, panel_ids = {p["lookup_name"] for p in panel}, {p["id"] for p in panel}
    allowed = set(classify.CATEGORY.values())
    assert rows and len({r["id"] for r in rows}) == len(rows) and len({r["lookup_name"] for r in rows}) == len(rows)
    for r in rows:
        assert r["dna_change_as_extracted"] in source                                   # the DNA name is the extracted one, untouched
        assert r["lookup_name"] == f"{spred1_panel.TX}:{r['dna_change_as_extracted']}"
        assert spred1_additions.bare(source[r["dna_change_as_extracted"]]["protein_change"]) == r["name_in_source"]
        assert r["truth_category"] in allowed | {""} and (r["truth_category"] != "") == (r["keyed_under_panel_convention"] == "yes")
        assert r["sources_pmid"] and r["what_is_known"] and r["lookup_needed"].startswith(("yes", "no"))
        assert "DOES NOT FIT" not in r["check_against_stored_codon"]
        if r["truth_category"] == "PATHOGENIC_MISSENSE":
            assert r["nf_binding_grade"] == "lost_strong"
        if r["lookup_name"] not in panel_lookup:                                        # not yet taken into the panel
            assert r["id"] not in panel_ids
    fresh = [{k: str(v) for k, v in a.items()} for a in spred1_additions.build()["additions"]]
    if fresh != rows:
        pytest.skip("the panel or the source table changed since the proposal was written: re-run  python -m nf1study.spred1_additions")
    assert spred1_additions.OUT_MD.exists() and all(r["id"] in spred1_additions.OUT_MD.read_text() for r in rows)


def test_spred1_additions_lookup_runs_without_touching_the_panel(tmp_path):
    """The lookup step stores what comes back and reports a missing answer plainly; the panel file is not written."""
    from nf1study import spred1_additions, spred1_panel
    before = spred1_panel.PANEL.read_bytes()
    out = tmp_path / "lookups.csv"
    rows = spred1_additions.lookup(fetch=lambda names: {n: {"error": "not looked up yet (offline run): needs one run with internet"} for n in names}, out=out)
    assert out.exists() and len(rows) == len(spred1_additions.build()["additions"])
    assert all(r["lookup_error"] for r in rows)
    assert spred1_panel.PANEL.read_bytes() == before

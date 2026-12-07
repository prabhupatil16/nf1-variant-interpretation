"""Version 0.2: new variant types, evidence codes, structure context and the one-variant report."""
import csv
import glob
import json
from pathlib import Path

import pytest

from nf1study import classify, evidence, report, structure_features, vep_client

ROOT = Path(__file__).resolve().parents[1]
CACHE = ROOT / "data" / "cache" / "vep"


def row(**kw):
    base = {"consequence": "missense_variant", "alleles": "C/T", "am_score": "", "ds_ag": 0, "ds_al": 0, "ds_dg": 0, "ds_dl": 0,
            "gnomad_exome_af": "", "gnomad_genome_af": "", "in_rasgap_domain": 0, "hgvs_c_clin": "c.100C>T"}
    base.update(kw)
    return base


def codes(r):
    return {c["code"]: c["strength"] for c in evidence.evidence_codes(r)["codes"]}


def test_new_classes():
    assert classify.classify(row(consequence="start_lost"))["class_final"] == "START_LOSS"
    assert classify.classify(row(consequence="stop_lost"))["class_final"] == "STOP_LOSS"
    assert classify.classify(row(consequence="3_prime_UTR_variant"))["class_final"] == "REGULATORY_NOT_ASSESSED"
    out = classify.classify(row(consequence="stop_gained", exon_clin="57/57"))
    assert out["class_final"] == "NULL_TRUNCATING" and "last_exon_truncation" in out["flags"]
    assert classify.classify_structural("type 1 microdeletion") == "WHOLE_GENE_DELETION"
    assert classify.classify_structural("deletion of exons 2-3") == "MULTI_EXON_CNV"


@pytest.mark.parametrize("ds, call", [(0.75, "predicted"), (0.5, "predicted"), (0.32, "possible"), (0.2, "possible"),
                                      (0.18, "uninformative"), (0.1, "not_predicted"), (0.0, "not_predicted")])
def test_splice_call(ds, call):
    assert classify.splice_call(row(ds_dl=ds)) == call


def test_exon_edge_flag_does_not_change_the_class():
    out = classify.classify(row(consequence="missense_variant&splice_region_variant", am_score=0.988, ds_dl=0.32))
    assert out["class_final"] == "MISSENSE_DAMAGING_NONGRD"
    assert "possible_splice_effect" in out["flags"] and "exon_edge_position" in out["flags"] and out["splice_call"] == "possible"


@pytest.mark.parametrize("am, expected", [(0.990, ("PP3", "strong")), (0.989, ("PP3", "moderate")), (0.906, ("PP3", "moderate")),
                                          (0.905, ("PP3", "supporting")), (0.792, ("PP3", "supporting")), (0.791, (None, None)),
                                          (0.170, (None, None)), (0.169, ("BP4", "supporting")), (0.100, ("BP4", "supporting")),
                                          (0.099, ("BP4", "moderate")), (0.01, ("BP4", "moderate"))])
def test_alphamissense_thresholds_bergquist_2025(am, expected):
    assert evidence.alphamissense_strength(am) == expected


def test_evidence_codes():
    """Version 0.3: the codes follow the ClinGen NF1 panel (CSpec GN109); detailed checks in test_tool_v03.py."""
    assert codes(row(revel=0.9)) == {"PM2": "supporting", "PP3": "supporting"}
    assert codes(row(revel=0.1, ds_dl=0.05)) == {"PM2": "supporting", "BP4": "supporting"}
    assert "BP4" not in codes(row(revel=0.1, ds_dl=0.2))                 # splicing in between: no benign code
    assert codes(row(revel=0.1, ds_dl=0.7))["PP3"] == "supporting"       # splicing evidence alone
    assert codes(row(revel=0.9, gnomad_exome_af=0.0001)) == {"BS1": "strong", "PP3": "supporting"}
    assert "BA1" in codes(row(consequence="synonymous_variant", gnomad_genome_af=0.001))
    assert codes(row(consequence="stop_gained")) == {"PM2": "supporting", "PVS1": "very strong"}          # no PP3 with PVS1
    assert codes(row(consequence="stop_gained", hgvs_c_clin="c.8300C>T", ds_dl=0.9))["PVS1"] == "moderate"
    assert codes(row(consequence="synonymous_variant", ds_dl=0.02)) == {"PM2": "supporting", "BP4": "supporting", "BP7": "supporting"}
    assert "BP7" in codes(row(consequence="intron_variant", hgvs_c_clin="c.100+30A>G", ds_dl=0.0))
    assert "BP7" not in codes(row(consequence="intron_variant", hgvs_c_clin="c.100-12A>G", ds_dl=0.0))
    assert "PM4" not in codes(row(consequence="inframe_deletion"))       # the NF1 panel does not use PM4


def test_structure_table_and_flags():
    t = structure_features.load_table()
    assert len(t) == 2423 and t[2132]["residue"] == "SER" and t[1276]["residue"] == "ARG"
    assert "proline_breaks_helix" in structure_features.describe(2132, "S", "P", t)["flags"]
    assert "proline_breaks_helix" not in structure_features.describe(2132, "S", "A", t)["flags"]
    assert "arginine_finger" in structure_features.describe(1276, "R", "Q", t)["flags"]
    assert structure_features.describe(1, "M", "V", t)["flags"] == ["not_resolved"]
    assert structure_features.describe(2132, "S", "P", t)["reference_matches"] is True


def test_merge_of_two_spellings_keeps_the_higher_frequency():
    a = {"gnomad_exome_af": "", "gnomad_genome_af": 1e-5, "clinvar_sig": "", "clinvar_sig_this_allele": "", "rs_ids": "", "clinvar_ids": ""}
    b = dict(a, gnomad_exome_af=3e-4, clinvar_sig="benign")
    m = vep_client.merge_lookups(a, b)
    assert m["gnomad_exome_af"] == 3e-4 and m["clinvar_sig"] == "benign"


@pytest.mark.skipif(not CACHE.exists(), reason="stored Ensembl answers not present")
def test_every_stored_answer_gives_a_report():
    table = structure_features.load_table()
    for f in sorted(glob.glob(str(CACHE / "*.json"))):
        rec = json.loads(Path(f).read_text())
        if "error" in rec:               # a saved refusal by the service, not an answer
            continue
        rep = report.build_report(vep_client.flatten(rec), None, table)
        assert report.render_text(rep) and "<article" in report.render_html(rep, True)


@pytest.mark.skipif(not CACHE.exists(), reason="stored Ensembl answers not present")
def test_the_report_and_the_bulk_table_give_the_same_class():
    """One variant, one class, whichever door it comes in by (single report or cohort scoring)."""
    table = structure_features.load_table()
    with open(ROOT / "data" / "scored" / "variants_scored.csv", newline="") as f:
        rows = [r for r in csv.DictReader(f) if r.get("notation_used")]
    checked, differ = 0, []
    for r in rows:
        out = report.report_for_text(r["notation_used"], CACHE, table, offline=True)
        if len(out) != 1 or out[0][0] is None:
            continue                      # not in the stored answers on this machine
        checked += 1
        new = out[0][0]["data"]["classification"]["class_final"]
        if new != r["class_final"]:
            differ.append((r["notation_used"], r["class_final"], new))
    assert differ == []
    assert checked or not rows


def test_report_offline_and_error_messages(tmp_path):
    out = report.report_for_text("p.Arg1809Cys", tmp_path, offline=True)
    assert out[0][0] is None and "DNA name" in out[0][1]
    out = report.report_for_text("c.9999C>T", tmp_path, offline=True)
    assert out[0][0] is None and "could not be reached" in out[0][1]
    rep = report.report_for_text("whole gene deletion", tmp_path, offline=True)[0][0]
    assert rep["headline"]["class"] == "WHOLE_GENE_DELETION"

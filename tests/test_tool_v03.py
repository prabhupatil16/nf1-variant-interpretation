"""Version 0.3: evidence codes by the ClinGen NF1 panel (CSpec GN109 v1.0) and the Pangolin RNA flag.

Every cut-off below is copied from the CSpec GN109 v1.0 registry record; the boundaries are tested on
both sides so that a change of a threshold cannot pass unnoticed.
"""
import pytest

from nf1study import evidence, report, rna_flag


def row(**kw):
    base = {"consequence": "missense_variant", "alleles": "C/T", "chrom": "17", "start": 100, "end": 100,
            "am_score": "", "revel": "", "ds_ag": 0, "ds_al": 0, "ds_dg": 0, "ds_dl": 0,
            "gnomad_exome_af": "", "gnomad_genome_af": "", "in_rasgap_domain": 0, "hgvs_c_clin": "c.100C>T",
            "protein_pos_clin": "34"}
    base.update(kw)
    return base


def codes(r, table=None):
    return {c["code"]: c["strength"] for c in evidence.evidence_codes(r, pangolin_table=table or {})["codes"]}


@pytest.mark.parametrize("scores, code", [
    ({"ds_ag": 0.4, "ds_dl": 0.4}, "PP3"),          # gain and loss both 0.4
    ({"ds_dg": 0.4, "ds_al": 0.4}, "PP3"),          # donor gain with acceptor loss counts too
    ({"ds_ag": 0.4, "ds_dg": 0.39}, "no_code"),     # two gains, no loss
    ({"ds_ag": 0.39, "ds_dl": 0.59}, "no_code"),
    ({"ds_dl": 0.6}, "PP3"),                        # any one score 0.6
    ({"ds_dl": 0.18}, "no_code"),                   # 0.18 is not "below 0.18"
    ({"ds_dl": 0.17}, "BP4"),
    ({}, "BP4"),
])
def test_splice_code_cspec_gn109(scores, code):
    assert evidence.splice_code(row(**scores)) == code


def test_splice_code_without_scores():
    assert evidence.splice_code(row(ds_ag="", ds_al="", ds_dg="", ds_dl="")) is None


@pytest.mark.parametrize("revel, code", [(0.641, "PP3"), (0.640, "no_code"), (0.249, "no_code"), (0.248, "BP4"), ("", None)])
def test_revel_code_cspec_gn109(revel, code):
    assert evidence.revel_code(row(revel=revel)) == code


@pytest.mark.parametrize("af, code", [(0.00021, "BA1"), (0.0002, "BS1"), (0.000021, "BS1"), (0.00002, None), (0.00001, None), ("", "PM2")])
def test_frequency_codes(af, code):
    got = codes(row(gnomad_exome_af=af, revel=0.5))
    freq = {k for k in got if k in ("BA1", "BS1", "PM2")}
    assert freq == ({code} if code else set())


def test_pm1():
    assert codes(row(protein_pos_clin="1809", revel=0.5))["PM1"] == "strong"      # p.Arg1809
    assert codes(row(protein_pos_clin="846", revel=0.5))["PM1"] == "strong"       # p.844-848
    assert codes(row(protein_pos_clin="1300", revel=0.5))["PM1"] == "moderate"    # central GAP-related domain
    assert codes(row(protein_pos_clin="1520", revel=0.5))["PM1"] == "moderate"    # SPRED1-binding part
    assert "PM1" not in codes(row(protein_pos_clin="1460", revel=0.5))
    assert codes(row(consequence="inframe_deletion", protein_pos_clin="1300"))["PM1"] == "strong"
    assert codes(row(consequence="inframe_deletion", protein_pos_clin="500"))["PM1"] == "moderate"


def test_pvs1_cspec():
    assert codes(row(consequence="stop_gained", hgvs_c_clin="c.8264C>T"))["PVS1"] == "very strong"
    assert codes(row(consequence="stop_gained", hgvs_c_clin="c.8265C>T"))["PVS1"] == "moderate"
    # exon 17 is one of the three exons that get moderate; donor in intron 17 hits exon 17
    assert codes(row(consequence="splice_donor_variant", intron_clin="17/56", hgvs_c_clin="c.2001+1G>A"))["PVS1"] == "moderate"
    # acceptor in intron 16 hits exon 17 too
    assert codes(row(consequence="splice_acceptor_variant", intron_clin="16/56", hgvs_c_clin="c.1846-1G>A"))["PVS1"] == "moderate"


def test_pp3_once_and_not_with_pvs1():
    got = evidence.evidence_codes(row(revel=0.9, ds_dl=0.8), pangolin_table={})["codes"]
    assert [c["code"] for c in got].count("PP3") == 1
    assert "PP3" not in codes(row(consequence="stop_gained", ds_dl=0.9))


def test_missense_bp4_needs_both_tools():
    assert "BP4" not in codes(row(revel=0.1, ds_dl=0.3))
    assert "BP4" not in codes(row(revel=0.5, ds_dl=0.0))
    assert codes(row(revel=0.1, ds_dl=0.0))["BP4"] == "supporting"


def test_alphamissense_is_not_a_code():
    assert "PP3" not in codes(row(am_score=0.999, revel=0.5))


def test_bp7_offsets_cspec():
    assert "BP7" not in codes(row(consequence="intron_variant", hgvs_c_clin="c.100+7A>G"))
    assert "BP7" in codes(row(consequence="intron_variant", hgvs_c_clin="c.100+8A>G"))
    assert "BP7" not in codes(row(consequence="intron_variant", hgvs_c_clin="c.101-21A>G"))
    assert "BP7" in codes(row(consequence="intron_variant", hgvs_c_clin="c.101-22A>G"))


TABLE = {"17-100-C-T": 0.35, "17-101-C-T": 0.05}


def test_rna_flag():
    edge = dict(consequence="intron_variant&splice_region_variant", hgvs_c_clin="c.100+5C>T")
    fl = evidence.evidence_codes(row(**edge, ds_dl=0.2), pangolin_table=TABLE)["rna_flag"]
    assert fl["status"] == "flag" and fl["pangolin"] == 0.35
    # the flag never adds points
    a = evidence.evidence_codes(row(**edge, ds_dl=0.2), pangolin_table=TABLE)
    b = evidence.evidence_codes(row(**edge, ds_dl=0.2), pangolin_table={"17-100-C-T": 0.0})
    assert (a["points_min"], a["points_max"]) == (b["points_min"], b["points_max"])
    # with a splicing PP3 already applied there is nothing to flag
    assert evidence.evidence_codes(row(**edge, ds_dl=0.7), pangolin_table=TABLE)["rna_flag"]["status"] == "not_needed"
    # low Pangolin, not in the table, an indel, and PVS1 cases
    assert evidence.evidence_codes(row(**edge, start=101, end=101), pangolin_table=TABLE)["rna_flag"]["status"] == "no_flag"
    assert evidence.evidence_codes(row(**edge, start=5, end=5), pangolin_table=TABLE)["rna_flag"]["status"] == "not_exon_edge"
    assert rna_flag.key(row(alleles="CT/-", end=101)) is None
    assert evidence.evidence_codes(row(consequence="splice_donor_variant", intron_clin="5/56"),
                                   pangolin_table=TABLE)["rna_flag"]["status"] == "not_needed"
    assert evidence.evidence_codes(row(**edge), pangolin_table={})["rna_flag"]["status"] == "not_available"


def test_shipped_pangolin_table_if_present():
    t = rna_flag.load_table()
    if not t:
        pytest.skip("Pangolin exon-edge table not installed")
    assert len(t) == 4536
    assert all(0.0 <= v <= 1.0 for v in t.values())


def test_report_shows_panel_rule_and_flag(monkeypatch):
    monkeypatch.setattr(rna_flag, "_TABLE", TABLE)
    flat = row(consequence="intron_variant&splice_region_variant", hgvs_c_clin="c.100+5C>T", ds_dl=0.2)
    rep = report.build_report(flat)
    rna = next(s for s in rep["sections"] if s["title"] == "RNA splicing check")
    assert rna["lead"].startswith("RNA testing recommended.")
    assert ("Pangolin (exon edge)", "0.35") in rna["rows"]
    ev = next(s for s in rep["sections"] if s["title"] == "Evidence codes for a laboratory")
    assert any("CSpec GN109" in n for n in ev["notes"])

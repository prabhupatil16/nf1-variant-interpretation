"""The two NF1 numberings must map onto each other exactly as the live Ensembl lookups show."""
from conftest import read_csv
from nf1study import hgvs_tools as h

LOOKUPS = read_csv("data/panel/vep_lookups_2026-12-05.csv")


def test_every_lookup_agrees_with_the_offset_rule():
    for r in LOOKUPS:
        c_clin, c_mane = h.first_c_position(r["hgvs_c_clin"]), h.first_c_position(r["hgvs_c_mane"])
        assert h.clin_to_mane_c(c_clin) == c_mane, r["id"]
        assert h.mane_to_clin_c(c_mane) == c_clin, r["id"]
        if r["hgvs_p_clin"] and r["hgvs_p_mane"]:
            p_clin, p_mane = h.first_p_position(r["hgvs_p_clin"]), h.first_p_position(r["hgvs_p_mane"])
            assert h.clin_to_mane_p(p_clin) == p_mane, r["id"]


def test_the_classic_trap():
    # the same patient variant under its two names
    assert h.clin_to_mane_p(1809) == 1830      # p.Arg1809Cys == p.Arg1830Cys
    assert h.clin_to_mane_p(1423) == 1444      # p.Lys1423Glu == p.Lys1444Glu
    assert h.clin_to_mane_p(2264) == 2285      # p.Tyr2264Ter == p.Tyr2285Ter
    assert h.clin_to_mane_p(1276) == 1276      # upstream of the extra exon: unchanged
    assert h.mane_to_clin_c(6855) == 6792      # the form used in the 583-patient Genoa cohort


def test_notation_cleaning():
    assert h.normalize_hgvs_c("c.204 + 2T > G") == "c.204+2T>G"
    assert h.normalize_hgvs_c("c.2970_2972delAAT") == "c.2970_2972del"
    assert h.normalize_hgvs_c("c.945_946delGCinsAA") == "c.945_946delinsAA"
    assert h.normalize_hgvs_c("c.61-?_586+?del") is None           # structural: handled by rule
    assert h.is_structural("/", "LD-Type 1")

"""Gjorgjievska 2023: totals the paper states, and the numbering conversion against a known pair."""
from conftest import read_csv
from nf1study import hgvs_tools
from nf1study.extract_cohort_gjorgjievska2023 import to_classic


def test_totals():
    rows = read_csv("data/extracted/cohort_gjorgjievska2023.csv")
    assert len(rows) == 30                                   # 30 variant-positive cases in Table 2
    assert sum(r["type_reported"] == "LD" for r in rows) == 3   # one multi-exon and two 1.4 Mb deletions
    assert sum(r["dna_change_mane_reported"] == "c.3916C>T" for r in rows) == 2   # the one repeated point variant
    assert sum(1 for r in rows if r["doubtful"]) == 2        # two names are unreadable as printed, kept unrepaired
    assert all(r["dna_change"] == "" for r in rows if r["doubtful"])


def test_usable_names_are_read():
    rows = read_csv("data/extracted/cohort_gjorgjievska2023.csv")
    for r in rows:
        if r["dna_change"]:
            assert hgvs_tools.read_variant_name(r["dna_change"])["status"] in ("ok", "structural"), r["dna_change"]


def test_conversion_to_classic_numbering():
    assert to_classic("c.3916C>T") == "c.3916C>T"            # before the extra exon: unchanged
    assert to_classic("c.5609G>A") == "c.5546G>A"            # the known pair p.Arg1870Gln = p.Arg1849Gln
    assert to_classic("c.4578-3T>G") == "c.4515-3T>G"        # intron offsets are left alone
    assert to_classic("c.7605_7606delGAinsAT") == "c.7542_7543delGAinsAT"
    assert to_classic("c.4120A>G") == ""                     # inside the exon the classic transcript lacks

"""Bettinaglio 2023: the extracted tables must carry the totals printed in the paper and its tables."""
import collections

from conftest import read_csv


def test_three_prime_tertile_table():
    rows = read_csv("data/extracted/bettinaglio2023_patients.csv")
    groups = collections.Counter(r["clinical_group"] for r in rows)
    assert groups == {"SNF": 23, "Classic NF1": 16}     # the 3' totals of the paper's Table S4
    assert all(r["tertile"] == "3'" for r in rows)


def test_modifier_variants():
    rows = read_csv("data/extracted/bettinaglio2023_modifier_variants.csv")
    genes = collections.Counter(r["gene"] for r in rows)
    assert genes == {"SDC1": 2, "SDC2": 1, "SDC3": 2, "SDC4": 1, "APP": 3, "SPRED1": 1}   # six syndecan + four others
    synd = [r for r in rows if r["gene"].startswith("SDC")]
    assert sum(r["clinical_group"] == "SNF" for r in synd) == 5 and sum(r["clinical_group"] == "CLASSIC NF1" for r in synd) == 1


def test_tertile_class_counts_match_table_s4_totals():
    rows = read_csv("data/extracted/bettinaglio2023_tertile_classes.csv")
    tot = collections.defaultdict(lambda: [0, 0])
    for r in rows:
        tot[r["tertile"]][0] += int(r["classic_n"]); tot[r["tertile"]][1] += int(r["snf_n"])
    assert tot["5'"] == [42, 28] and tot["MIDDLE"] == [40, 18] and tot["3'"] == [16, 23]

"""Scala 2021: the extracted table must carry the totals of the authors' own spreadsheet and paper."""
import collections

from conftest import read_csv
from nf1study import hgvs_tools


def test_totals():
    rows = read_csv("data/extracted/cohort_scala2021.csv")
    assert len(rows) == 583                                          # clinical cohort, as the paper states
    with_variant = [r for r in rows if r["dna_change"]]
    assert len(with_variant) == 351                                  # the paper's genotype summary
    kinds = collections.Counter(r["type_reported"] for r in rows)
    assert kinds["Wild type"] == 232 and kinds["Stop gain"] == 100 and kinds["Missense"] == 85
    assert kinds["Frameshift"] == 77 and kinds["Splicing"] == 49 and kinds["Whole gene deletion"] == 12
    assert sum(r["plexiform_neurofibromas"] == "1" for r in rows) == 76


def test_every_name_is_read_or_structural():
    rows = read_csv("data/extracted/cohort_scala2021.csv")
    status = collections.Counter(hgvs_tools.read_variant_name(r["dna_change"])["status"] for r in rows if r["dna_change"])
    assert status["unreadable"] + status["protein_only"] <= 5, status
    assert status["structural"] >= 23                                # 12 whole-gene + 9 exon deletions + 2 duplications by MLPA

"""Douben 2023 supplement: row totals of the three tables and spot checks against printed values."""
import collections

from conftest import read_csv
from nf1study import hgvs_tools


def test_table_sizes():
    assert len(read_csv("data/extracted/douben2023full_nf1.csv")) == 73           # Table S2
    assert len(read_csv("data/extracted/douben2023full_nf1_splicing.csv")) == 38  # Table S1
    assert len(read_csv("data/extracted/douben2023full_spred1.csv")) == 5         # Table S3: "5 SPRED1 variants" in the main text


def test_printed_values_are_carried_over():
    rows = {r["dna_change"]: r for r in read_csv("data/extracted/douben2023full_nf1.csv")}
    r = rows["c.3826C>G"]                                   # the arginine finger, validation variant
    assert r["protein_change"] == "p.(Arg1276Gly)" and float(r["ras_gap_rel"]) == 0.079
    assert r["ras_gap_grade"] == "lost_strong" and r["spred1_binding_grade"] == "not_tested"
    r = rows["c.269T>C"]
    assert float(r["expression_p"]) == 2.82e-06 and r["expression_grade"] == "lost_strong"
    assert rows["c.173T>C"]["construct"] == "NF p.420ins10"
    assert rows["c.4267A>G"]["construct"].startswith("NF V5-p.1180_1504")
    s = {r["dna_change"]: r for r in read_csv("data/extracted/douben2023full_spred1.csv")}
    assert s["c.131T>A"]["nf_binding_grade"] == "lost_strong" and s["c.305C>T"]["nf_binding_grade"] == "kept"


def test_grades_follow_the_caption_and_match_the_authors_colours():
    rows = read_csv("data/extracted/douben2023full_nf1.csv")
    want = {"lost_strong": "red", "lost_partial": "orange", "kept": "black", "not_tested": "black"}
    differ = sum(want[r[g]] != r[c] for r in rows for g, c in (("ras_gap_grade", "authors_colour_gap"),
                 ("spred1_binding_grade", "authors_colour_coip"), ("expression_grade", "authors_colour_expression")))
    assert differ == 4                                      # four cells the authors coloured although P >= 0.05; listed in the report


def test_splicing_table():
    rows = read_csv("data/extracted/douben2023full_nf1_splicing.csv")
    truth = collections.Counter(r["splice_change"] for r in rows)
    assert truth["yes"] == 26 and truth["no"] == 11 and truth[""] == 1   # one variant where the two assays disagree
    assert sum(1 for r in rows if not r["dna_change"]) == 1              # the variant named on the longer transcript


def test_names_are_read():
    for f in ("douben2023full_nf1", "douben2023full_spred1"):
        status = collections.Counter(hgvs_tools.read_variant_name(r["dna_change"])["status"] for r in read_csv(f"data/extracted/{f}.csv"))
        # 'structural' since tool version 0.2.1: c.205_288del runs from the first to the last base of an exon
        assert status["ok"] + status["structural"] >= len(read_csv(f"data/extracted/{f}.csv")) - 1

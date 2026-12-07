"""Ha, Kim and Jang 2021: the extracted table must carry the paper's totals (Table 1 and Table 2)."""
import collections

from conftest import read_csv
from nf1study import hgvs_tools
from nf1study.extract_spliceai2021 import mane_name_to_classic


def test_totals_match_the_paper():
    rows = read_csv("data/extracted/spliceai2021_variants.csv")
    assert len(rows) == 285
    pos = [r for r in rows if r["splice_change"] == "yes"]
    neg = [r for r in rows if r["splice_change"] == "no"]
    assert (len(pos), len(neg)) == (73, 212)
    # Table 2: SpliceAI at the authors' cut-off (score above 0.22) gave 69/73 and 200/212
    assert sum(float(r["reported_spliceai_ds"]) > 0.22 for r in pos) == 69
    assert sum(float(r["reported_spliceai_ds"]) <= 0.22 for r in neg) == 200


def test_numbering_shift():
    assert mane_name_to_classic("c.5609G>A") == "c.5546G>A"          # p.Arg1870Gln = classic p.Arg1849Gln
    assert mane_name_to_classic("c.910C>T") == "c.910C>T"
    assert mane_name_to_classic("c.5268+2dup") == "c.5205+2dup"
    assert mane_name_to_classic("c.4424_4430del") == "c.4361_4367del"
    assert mane_name_to_classic("c.4120A>G") == ""                   # inside the exon the classic transcript lacks


def test_every_name_is_read():
    rows = read_csv("data/extracted/spliceai2021_variants.csv")
    assert all(hgvs_tools.read_variant_name(r["dna_change"])["status"] == "ok" for r in rows)

"""The Morbidoni 2021 minigene table must reproduce the totals the paper states."""
import collections

from conftest import read_csv
from nf1study import hgvs_tools

ROWS = read_csv("data/extracted/morbidoni2021_minigene.csv")


def test_totals_stated_in_the_paper():
    # "We investigated 29 intronic and exonic NF1 variants"; Table 1 lists 10 benign, 5 canonical, 14 non-canonical
    assert len(ROWS) == 29
    groups = collections.Counter(r["group_reported"] for r in ROWS)
    assert groups == {"Benign variant": 10, "Canonical variant": 5, "Non-canonical variant": 14}
    # "19 NF1 variants, including 14 intronic changes (5 affecting the canonical splice sites) and 5 exonic substitutions"
    tested = [r for r in ROWS if r["table"] == "Table 3"]
    exonic = [r for r in tested if r["location_reported"].startswith("exon")]
    assert len(tested) == 19 and len(exonic) == 5


def test_minigene_outcomes():
    by = collections.Counter((r["group_reported"], r["minigene_splice_change"]) for r in ROWS)
    assert by[("Benign variant", "no")] == 10 and by[("Canonical variant", "yes")] == 5   # as the paper reports
    assert by[("Non-canonical variant", "yes")] == 11 and by[("Non-canonical variant", "no")] == 3


def test_every_row_keeps_its_source_and_is_readable():
    assert all(r["source_pmid"] == "33673681" and r["source_pmcid"] == "PMC7957615" and r["row_order"] for r in ROWS)
    assert all(hgvs_tools.read_variant_name(r["dna_change"])["status"] == "ok" for r in ROWS)
    assert len({r["dna_change"] for r in ROWS}) == 29

"""Alkindy 2012, Table 2: counts stated in the paper's text for the 18 patients without neurofibromas."""
import collections

from nf1study import extract_cohort_alkindy2012 as x


def test_totals_match_the_paper():
    rows = x.rows()
    assert len(rows) == 18
    kinds = collections.Counter(r["type_reported"] for r in rows)
    # "missense (six patients), nonsense (four) and microdeletions/microinsertions (seven) ... a single ... splice-site"
    assert kinds == {"Missense": 6, "Nonsense": 4, "Frameshift": 7, "Splice-site": 1}
    assert sum(r["PNF"] == "Y" for r in rows) == 3            # "only three patients had identifiable plexiform neurofibromas"
    assert all(r["SpNF"] == "0" for r in rows)
    assert sum(bool(r["dna_change"]) for r in rows) == 8      # 7 frameshift + 1 splice-site carry a c. name

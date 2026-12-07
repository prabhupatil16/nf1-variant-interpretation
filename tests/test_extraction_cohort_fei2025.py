"""Fei 2025: the extraction must reproduce the totals printed in the paper's Table 2 summary row."""
from nf1study import extract_cohort_fei2025 as x


def test_totals_match_the_paper():
    rows = x.rows()
    assert len(rows) == 28 and len({r["family"] for r in rows}) == 22          # "28 patients from 22 families"
    n = lambda col: sum(r[col].strip() not in ("-", "") for r in rows)          # noqa: E731
    assert n("CALMs") == 27 and n("Neurofibromas") == 18 and n("Myopia") == 14  # 27/28, 18/28, 14/28
    assert n("Bone lesions") == 11 and n("ID") == 6                             # 11/28, 6/28
    assert n("Brain MR findings") == 5 and n("Malignancy") == 1                 # 5/28, 1/28


def test_join_on_family():
    by = {r["patient_id"]: r for r in x.rows()}
    assert by["F25-1"]["dna_change"] == "c.5425 C > T" and by["F25-2"]["protein_change"] == "p.(Arg1809Cys)"
    assert by["F26-1"]["dna_change"] == by["F16-1"]["dna_change"] == "c.6792 C > A"
    assert by["F21-1"]["dna_change"] == "c.1754_1757delTAAC"
    assert "Exon1-4dup" in by["F22-2"]["dna_change"]
    # families 9, 10 (no NF1 diagnosis), 13, 19 (lost to follow-up) and 27 (fetus) have no clinical row
    assert not {"9", "10", "13", "19", "27"} & {r["family"] for r in x.rows()}

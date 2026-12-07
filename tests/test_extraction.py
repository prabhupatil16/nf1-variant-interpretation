"""The patient-level rows pulled from the papers must reproduce the totals the papers themselves report."""
import collections

import pytest
from conftest import read_csv

T3 = read_csv("data/extracted/paterra2022_table3_families.csv")
T4 = read_csv("data/extracted/paterra2022_table4_snf.csv")
T5 = read_csv("data/extracted/paterra2022_table5_classical.csv")
NAP = read_csv("data/extracted/napolitano2022_table1.csv")

GROUP = {"LD": "large_deletion", "LD-Type 1": "large_deletion", "FS": "frameshift", "MS": "missense",
         "NS": "nonsense", "SS": "splicing", "NS/SS": "splicing", "DEL-INS": "delins", "DEL-IF": "delins"}


def primary(rows, person_key):
    """First listed variant of each person (second variants in the same person are not counted)."""
    first = {}
    for r in sorted(rows, key=lambda r: int(r["row_order"])):
        k = person_key(r)
        if k not in first and r["dna_change"]:
            first[k] = r
    return list(first.values())


def test_spinal_cohort_sizes_match_the_paper():
    assert len({r["patient_id"] for r in T4}) == 55                       # "55 SNF cases"
    assert len({r["family"] for r in T3}) == 19                           # "19 families"
    people = {(r["family"], r["patient_id"]): r["phenotype"] for r in T3}
    assert collections.Counter(people.values())["SNF"] == 26              # "26 belonging to 19 families"


def test_spinal_variant_types_reproduce_paper_table_6():
    sporadic = [r for r in primary(T4, lambda r: r["patient_id"]) if r["type_reported"] != "/"]
    probands = primary([r for r in T3 if r["subject"].startswith("Proband")], lambda r: r["family"])
    got = collections.Counter(GROUP[r["type_reported"]] for r in sporadic + probands)
    assert sum(got.values()) == 70                                        # paper: n = 70
    assert got == {"large_deletion": 7, "frameshift": 17, "missense": 15, "nonsense": 10, "splicing": 19, "delins": 2}


def test_classical_variant_types_reproduce_paper_table_6_except_one_row():
    got = collections.Counter(GROUP[r["type_reported"]] for r in T5)
    assert got["nonsense"] == 28 and got["splicing"] == 26 and got["missense"] == 8 and got["large_deletion"] == 6


@pytest.mark.xfail(reason="Main-text Table 5 yields 105 patient rows for the 106 classical patients the paper "
                          "states (37 frameshift rows against 38 reported). Unresolved; to settle against "
                          "the publisher's copy of the table.", strict=True)
def test_classical_frameshift_count():
    assert collections.Counter(r["type_reported"] for r in T5)["FS"] == 38


def test_single_centre_cohort_size():
    assert len(NAP) == 85 and len({r["patient_id"] for r in NAP}) == 85    # "85 NF1 patients"


def test_every_row_keeps_its_provenance():
    for r in T3 + T4 + T5 + NAP:
        assert r["source_pmid"] and r["source_pmcid"] and r["table"] and r["row_order"]

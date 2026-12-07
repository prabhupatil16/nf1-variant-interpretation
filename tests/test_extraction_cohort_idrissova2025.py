"""Idrissova 2025: a variant-level list read from wrapped PDF text; every row is marked for checking."""
from conftest import read_csv
from nf1study import hgvs_tools


def test_variant_list():
    rows = read_csv("data/extracted/cohort_idrissova2025_variants.csv")
    assert len(rows) == 36 and all(r["check_against_pdf"] == "1" and r["patient_id"] == "" for r in rows)
    assert {r["table"] for r in rows} == {"Table S1", "Table S2"}    # the Table S3 names wrap across lines and are not captured
    for r in rows:
        assert hgvs_tools.read_variant_name(r["dna_change"])["status"] == "ok", r["dna_change_mane_reported"]

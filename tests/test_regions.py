"""The lipid and membrane region map: file loads, numbering is consistent, lookup works."""
from nf1study import hgvs_tools, regions

LEVELS = {"structure_with_residues", "structure_domain", "biochemical_region", "indirect"}


def test_file_loads_and_every_row_has_a_source():
    rows = regions.load()
    assert len(rows) >= 10
    for r in rows:
        assert r["pmid"].isdigit() and r["doi"].startswith("10.") and r["method"] and r["evidence_level"] in LEVELS


def test_ranges_are_ordered_and_numbering_matches_the_project_rule():
    for r in regions.load():
        assert r["start_classic"] <= r["end_classic"] and r["start_mane"] <= r["end_mane"]
        assert hgvs_tools.clin_to_mane_p(r["start_classic"]) == r["start_mane"], r["region_name"]
        assert hgvs_tools.clin_to_mane_p(r["end_classic"]) == r["end_mane"], r["region_name"]


def test_lookup():
    names = {r["region_name"] for r in regions.regions_for(1771)}          # classic K1750
    assert "Lock residue K1750" in names and "PH-like domain" in names
    assert {r["region_name"] for r in regions.regions_for(1215)} >= {"SPRED1 route residue M1215", "GAPex N-terminal part (Nex)"}
    assert regions.regions_for(500) == []
    assert all("spine" not in r["function"].lower() for r in regions.load())

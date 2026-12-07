"""The variant-name reader: the 15 names that version 0.1 could not use, and names people type."""
import pytest

from nf1study import hgvs_tools as h


@pytest.mark.parametrize("typed, expected, repair", [
    ("c.5425C>T", ["c.5425C>T"], None),
    ("c. 6792C>A", ["c.6792C>A"], None),
    ("c.5546G > A", ["c.5546G>A"], None),
    ("4367+2T>C", ["c.4367+2T>C"], "added the missing 'c.'"),
    ("c.2851-2AT", ["c.2851-2A>T"], "added the missing '>'"),
    ("c.5154_5157(dupATCC)", ["c.5154_5157dup"], "removed brackets"),
    ("c.2409+1G> Ac.2375T>A", ["c.2409+1G>A", "c.2375T>A"], "2 variants were written together and are read one by one"),
    ("c.3916C>T c.1975C>T", ["c.3916C>T", "c.1975C>T"], "2 variants were written together and are read one by one"),
    ("c.932_933delG", ["c.933del"], "old-style name: read as del of 1 base(s) at the 3' end of 932_933"),
    ("c.2033_2034dupC", ["c.2034dup"], "old-style name: read as dup of 1 base(s) at the 3' end of 2033_2034"),
    ("c.2970_2972delAAT", ["c.2970_2972del"], None),
    ("c.945_946delGCinsAA", ["c.945_946delinsAA"], None),
    ("c.123delAG", ["c.123_124del"], "old-style name: read as del of 2 bases starting at 123"),
    ("C.1466a>g", ["c.1466A>G"], None),
    ("c.1466A->G", ["c.1466A>G"], None),
    ("c.5425C>T (p.Arg1809Cys)", ["c.5425C>T"], None),
    ("NF1: c.5425C>T", ["c.5425C>T"], None),
    ("c.-22C>T", ["c.-22C>T"], None),
    ("c.*31A>G", ["c.*31A>G"], None),
    ("c.61-7486G>T", ["c.61-7486G>T"], None),
])
def test_names_that_are_read(typed, expected, repair):
    out = h.read_variant_name(typed)
    assert out["status"] == "ok" and out["notations"] == expected and out["numbering"] == "clinical"
    if repair:
        assert repair in out["repairs"]
    else:
        assert out["repairs"] == []


@pytest.mark.parametrize("typed, numbering, expected", [
    ("NM_001042492.3(NF1):c.6394T>C", "mane", "c.6394T>C"),
    ("NM_000267.3:c.6331T>C", "clinical", "c.6331T>C"),
    ("ENST00000358273:c.5488C>T", "mane", "c.5488C>T"),
    ("17-31327718-C-T", "genomic", "17:g.31327718C>T"),
    ("chr17:g.31327718C>T", "genomic", "17:g.31327718C>T"),
])
def test_other_numberings(typed, numbering, expected):
    out = h.read_variant_name(typed)
    assert (out["status"], out["numbering"], out["notations"]) == ("ok", numbering, [expected])


def test_default_numbering_can_be_set():
    assert h.read_variant_name("c.5488C>T", "mane")["numbering"] == "mane"


@pytest.mark.parametrize("typed, status", [
    ("NEGATIVE", "no_variant"), ("/", "no_variant"), ("", "no_variant"), ("wild type", "no_variant"),
    ("p.Arg1809Cys", "protein_only"), ("Arg1809Cys", "protein_only"),
    ("c.(4661+1_4662-1)_(7258+1_7259-1)dup", "structural"), ("whole gene deletion", "structural"),
    ("deletion of exons 2-3", "structural"), ("type 1 microdeletion", "structural"),
    ("IVS27b-5T>G", "unreadable"), ("NM_000546.6:c.215C>G", "unreadable"), ("hello", "unreadable"),
    ("c.5425C>U", "unreadable"), ("c.10_11delAAAA", "unreadable"), ("17-31327718-CT-C", "unreadable"),
])
def test_names_that_are_not_looked_up(typed, status):
    out = h.read_variant_name(typed)
    assert out["status"] == status
    assert out["notations"] == [] or status == "structural"
    assert out["message"] or status == "structural"


def test_simple_names_are_read_exactly_as_version_01_read_them():
    """No published name that version 0.1 handled correctly may change (the stored answers are filed by name)."""
    for typed in ("c.204 + 2T > G", "c.2970_2972delAAT", "c.945_946delGCinsAA", "c.3737_3740delTGTT", "c.1A>G", "c.6791dupA"):
        assert h.read_variant_name(typed)["notations"] == [h.normalize_hgvs_c(typed)]


def test_candidate_repairs():
    tries = h.candidate_repairs("c.4538C>T")
    assert ("mane", "c.4538C>T", "the same name in the other numbering") in tries
    assert ("clinical", "c.4537C>T", "position moved by -1") in tries and len(tries) == 5
    intronic = [n for _, n, _ in h.candidate_repairs("c.2851-2A>T")]
    assert "c.2851-1A>T" in intronic and "c.2851-3A>T" in intronic and "c.2851+0A>T" not in intronic
    assert all(not n.startswith("c.2851+") for n in intronic[1:])
    assert h.candidate_repairs("c.2970_2972del") == []

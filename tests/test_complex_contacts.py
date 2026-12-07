"""Contacts with RAS and SPRED1, checked on small made-up structure files (no internet)."""
import pytest

from nf1study import complex_contacts as cc

REF = cc.load_reference()
HEAD = ("data_TEST\nloop_\n_atom_site.group_PDB\n_atom_site.type_symbol\n_atom_site.label_atom_id\n_atom_site.label_alt_id\n"
        "_atom_site.label_comp_id\n_atom_site.auth_asym_id\n_atom_site.auth_seq_id\n_atom_site.Cartn_x\n_atom_site.Cartn_y\n"
        "_atom_site.Cartn_z\n_atom_site.pdbx_PDB_model_num\n")


def atom(chain, number, name, x, y, z, element="C", atom_name="CA"):
    return f"ATOM {element} {atom_name} . {name} {chain} {number} {x:.3f} {y:.3f} {z:.3f} 1\n"


def nf_chain(numbering, chain="B", change=None):
    """Neurofibromin residues 1250-1290 and (classic) 1400-1430, 10 angstrom apart along x, at y = 0."""
    text = ""
    for classic in list(range(1250, 1291)) + list(range(1400, 1431)):
        mane = classic + 21 if classic >= 1371 else classic
        shown = mane if numbering == "mane" else classic
        name = (change or {}).get(classic, REF[mane])
        text += atom(chain, shown, name, 10.0 * classic, 0.0, 0.0)
    return text


def ras_chain(near_classic, chain="A", dy=3.0):
    """A RAS-like chain: its anchor residues, with Thr35 placed dy above one neurofibromin residue."""
    text = ""
    for n, name in cc.RAS_ANCHORS.items():
        x, y = (10.0 * near_classic, dy) if n == 35 else (10.0 * 1200 + n, 500.0)
        text += atom(chain, n, name, x, y, 0.0)
    return text + atom(chain, 35, "THR", 0.0, 900.0, 0.0, element="H", atom_name="HA")   # hydrogens are ignored


def spred_chain(near_classic, chain="C", dy=4.0):
    text = ""
    for n, name in cc.SPRED1_ANCHORS.items():
        x, y = (10.0 * near_classic, dy) if n == 31 else (10.0 * 1100 + n, -500.0)
        text += atom(chain, n, name, x, y, 0.0)
    return text


def table(text):
    return {r["mane_residue"]: r for r in cc.combine(cc.contacts_for_entry(text, REF, "TEST"))}


def test_classic_numbering_is_recognised_and_shifted():
    t = table(HEAD + nf_chain("classic") + ras_chain(1423) + spred_chain(1276))
    assert max(t) == 1430 + 21 and 1400 not in t                 # classic 1400-1430 are stored as MANE 1421-1451
    row = t[1444]
    assert row["residue"] == "LYS" and row["ras_min_dist"] == 3.0 and row["ras_contact"] == 1 and row["ras_near"] == 1
    assert row["numbering_in_files"] == "classic" and row["ras_source"] == "TEST:B>A"
    finger = t[1276]                                             # below 1371 the number does not move
    assert finger["spred1_min_dist"] == 4.0 and finger["spred1_contact"] == 1 and finger["spred1_source"] == "TEST:B>C"
    assert t[1260]["ras_contact"] == 0 and t[1260]["ras_near"] == 0


def test_mane_numbering_is_recognised_without_a_shift():
    t = table(HEAD + nf_chain("mane") + ras_chain(1423))
    assert t[1444]["ras_contact"] == 1 and t[1444]["numbering_in_files"] == "mane"
    assert t[1444]["spred1_min_dist"] == "" and t[1444]["spred1_contact"] == ""      # no SPRED1 in this file


def test_thresholds():
    assert table(HEAD + nf_chain("classic") + ras_chain(1276, dy=4.5))[1276]["ras_contact"] == 1
    # a second RAS atom 6 angstrom above residue 1260: near, but not a contact
    near = table(HEAD + nf_chain("classic") + ras_chain(1276, dy=4.5) + atom("A", 20, "THR", 12600.0, 6.0, 0.0))
    assert near[1260]["ras_contact"] == 0 and near[1260]["ras_near"] == 1 and near[1260]["ras_min_dist"] == 6.0
    # two copies of RAS in one crystal: only the copy that really touches counts as the partner
    two = table(HEAD + nf_chain("classic") + ras_chain(1276, dy=4.6) + ras_chain(1255, chain="D", dy=2.0))
    assert two[1255]["ras_source"] == "TEST:B>D" and two[1255]["ras_contact"] == 1 and two[1276]["ras_contact"] == 0


def test_smallest_distance_over_structures_is_kept():
    a = cc.contacts_for_entry(HEAD + nf_chain("classic") + ras_chain(1276, dy=4.0), REF, "ONE")
    b = cc.contacts_for_entry(HEAD + nf_chain("classic") + ras_chain(1276, dy=3.2), REF, "TWO")
    row = {r["mane_residue"]: r for r in cc.combine(a + b)}[1276]
    assert row["ras_min_dist"] == 3.2 and row["ras_source"] == "TWO:B>A"


def test_stops_when_the_anchor_is_not_an_arginine():
    with pytest.raises(cc.ContactError, match="1276 is not an arginine"):
        cc.contacts_for_entry(HEAD + nf_chain("classic", change={1276: "GLY"}) + ras_chain(1423), REF, "TEST")


def test_stops_when_nothing_matches_neurofibromin_or_ras():
    scrambled = {n: "TRP" for n in range(1250, 1431)}
    with pytest.raises(cc.ContactError, match="no chain matches the neurofibromin sequence"):
        cc.contacts_for_entry(HEAD + nf_chain("classic", change=scrambled) + ras_chain(1423), REF, "TEST")
    with pytest.raises(cc.ContactError, match="no chain was recognised as RAS"):
        cc.contacts_for_entry(HEAD + nf_chain("classic"), REF, "TEST")


def test_numbering_that_cannot_be_told_apart_is_refused():
    text = HEAD + "".join(atom("B", n, REF[n], 10.0 * n, 0, 0) for n in range(1250, 1340)) + ras_chain(1276)
    with pytest.raises(cc.ContactError, match="cannot be told apart"):
        cc.contacts_for_entry(text, REF, "TEST")


def test_missing_table_gives_an_empty_lookup(tmp_path):
    assert cc.load_table(tmp_path / "absent.csv") == {}

"""The structure reader, checked on a small text in the Protein Data Bank's own layout."""
from nf1study import fetch_structure as fs

CIF = """data_TEST
_struct.title 'Example neurofibromin entry'
#
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.pdbx_formal_charge
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N N . LEU A 1 847 ? 10.0 11.0 12.0 1.00 50.0 ? 847 LEU A N 1
ATOM 2 C CA . LEU A 1 847 ? 10.5 11.5 12.5 1.00 50.0 ? 847 LEU A CA 1
ATOM 3 C CA . ARG A 1 1276 ? 20.5 21.5 22.5 1.00 50.0 ? 1276 ARG A CA 1
HETATM 4 ZN ZN . ZN B 2 . ? 1.0 1.0 1.0 1.00 50.0 ? 3001 ZN A ZN 1
ATOM 5 C CA . SER B 1 2132 ? 30.5 31.5 32.5 1.00 50.0 ? 2132 SER B CA 1
#
"""


def test_reads_alpha_carbons_only():
    title, rows = fs.parse_ca(CIF)
    assert title == "Example neurofibromin entry"
    assert rows == [("A", 847, "LEU", 10.5, 11.5, 12.5), ("A", 1276, "ARG", 20.5, 21.5, 22.5),
                    ("B", 2132, "SER", 30.5, 31.5, 32.5)]


def test_check_report_flags_matches_and_gaps():
    title, rows = fs.parse_ca(CIF)
    rep = fs.check_report("TEST", title, rows)
    assert "847 (p.Leu847): expected LEU, found LEU -> OK" in rep
    assert "1830 (p.Arg1809 classic): expected ARG, found not modelled -> CHECK" in rep

"""The piece of protein cut out for a simulation, checked on a made-up straight chain."""
import pytest

pytest.importorskip("numpy")
from nf1study import md_local as md  # noqa: E402


def atoms_for(chain, numbers, y=0.0):
    out = []
    for n in numbers:                       # residues 3.8 angstrom apart along x
        for name, el, dx in (("N", "N", -1.2), ("CA", "C", 0.0), ("C", "C", 1.2), ("O", "O", 1.6)):
            out.append((chain, n, "ALA", name, el, 3.8 * n + dx, y, 0.0))
    return out


def test_sphere_is_cut_into_unbroken_stretches(tmp_path):
    atoms = atoms_for("F", range(1, 41)) + atoms_for("N", list(range(10, 19)) + list(range(22, 31)), y=4.0)
    target, n_res, n_seg = md.cut_fragment(atoms, 20, tmp_path / "frag.pdb", chain="F")
    text = (tmp_path / "frag.pdb").read_text().splitlines()
    # 20 angstrom at 3.8 per residue reaches five residues each way on the target chain
    kept_f = sorted({int(l[22:26]) for l in text if l.startswith("ATOM") and l[21] == target})
    assert kept_f == list(range(15, 26))
    assert n_seg == 3 and text.count("TER") == 3          # the partner chain has a real gap: two pieces
    assert n_res == 11 + sum(1 for l in text if l.startswith("ATOM") and l[21] != target and l[12:16].strip() == "CA")


def test_three_sites_are_defined_in_mane_numbering():
    assert {k: v[:3] for k, v in md.SITES.items()} == {
        "Ser2132Pro": (2132, "SER", "PRO"), "Arg1276Gln": (1276, "ARG", "GLN"), "Leu847Pro": (847, "LEU", "PRO")}

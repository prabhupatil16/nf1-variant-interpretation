"""Fast structure context for an amino acid change, read from the experimental structure 7PGR.

Descriptive only. These flags do not enter the mechanism class and have not been validated against
outcomes; their definitions are plain geometric conventions, written down here so they can be tested:

  buried               more neighbours within 10 angstrom than 75% of residues
  exposed              fewer neighbours than 75% of residues
  proline_breaks_helix new residue is proline, the old one donates the helix hydrogen bond
                       (backbone N to the O four residues earlier, 3.5 angstrom or less) and at least
                       4 of the 7 residues around it are helical. Proline has no hydrogen to give.
  glycine_backbone     old residue is a glycine with a positive phi angle, a shape other residues avoid
  buried_charge        a charged residue (Asp, Glu, Lys, Arg) replaces an uncharged one in a buried position
  buried_size_change   side-chain volume changes by 40 cubic angstrom or more in a buried position
  dimer_interface      within 8 angstrom of the partner copy of neurofibromin
  arginine_finger      the catalytic arginine of the GAP domain (Arg1276) itself
  near_arginine_finger within 10 angstrom of it
  not_resolved         the position is not visible in the structure (usually a flexible stretch)

Positions are in MANE numbering (NM_001042492, 2839 amino acids), the numbering of the structure.
"""
import csv
import io
from pathlib import Path

RESOURCE = Path(__file__).resolve().parent / "resources" / "7PGR_residue_features.csv"
THREE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H",
         "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
         "TYR": "Y", "VAL": "V"}
# Side-chain-inclusive residue volumes in cubic angstrom (Zamyatnin 1972)
VOLUME = {"G": 60.1, "A": 88.6, "S": 89.0, "C": 108.5, "D": 111.1, "P": 112.7, "N": 114.1, "T": 116.1, "E": 138.4,
          "V": 140.0, "Q": 143.8, "H": 153.2, "M": 162.9, "I": 166.7, "L": 166.7, "K": 168.6, "R": 173.4, "F": 189.9,
          "Y": 193.6, "W": 227.8}
CHARGED = set("DEKR")
SENTENCE = {
    "not_resolved": "This position is not visible in the experimental structure, usually a sign of a flexible stretch.",
    "buried": "The position is buried inside the protein.",
    "exposed": "The position lies on the surface of the protein.",
    "proline_breaks_helix": "The position sits in a helix and donates one of its hydrogen bonds. Proline cannot make that bond.",
    "glycine_backbone": "The glycine here has a backbone shape that other amino acids avoid.",
    "buried_charge": "A charged amino acid would be placed in a buried position.",
    "buried_size_change": "The side chain changes size markedly in a buried position.",
    "dimer_interface": "The position is at the contact between the two copies of neurofibromin.",
    "arginine_finger": "This is the catalytic arginine of the GAP domain, the residue that reaches into RAS.",
    "near_arginine_finger": "The position is close to the catalytic arginine of the GAP domain.",
}


def load_table(source=None):
    """{MANE residue number: row}. source may be a path or the CSV text itself (used in the browser)."""
    if source is None:
        source = RESOURCE
    text = source if isinstance(source, str) and "\n" in source else Path(source).read_text()
    out = {}
    for r in csv.DictReader(io.StringIO(text)):
        out[int(r["mane_residue"])] = r
    return out


def _num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def describe(mane_pos, ref_aa, alt_aa, table):
    """Context for one substitution. ref_aa and alt_aa are one-letter codes (alt may be '' for other changes)."""
    out = {"mane_residue": mane_pos, "resolved": False, "reference_matches": None, "flags": [], "values": {}}
    row = table.get(mane_pos) if mane_pos else None
    if not row:
        out["flags"].append("not_resolved")
        return out
    out["resolved"] = True
    in_structure = THREE.get(row["residue"], "?")
    out["reference_matches"] = (in_structure == ref_aa) if ref_aa else None
    burial, hb, to_partner, to_finger = _num(row["burial_pct"]), _num(row["hbond_N_O"]), _num(row["to_partner"]), _num(row["to_finger"])
    out["values"] = {"residue_in_structure": row["residue"], "burial_pct": burial, "in_helix": row["helix"] == "1",
                     "helical_neighbours_of_7": int(row["helix_run"]), "helix_bond_angstrom": hb,
                     "to_partner_angstrom": to_partner, "to_arginine_finger_angstrom": to_finger}
    f = out["flags"]
    buried = burial is not None and burial >= 75
    if buried:
        f.append("buried")
    elif burial is not None and burial <= 25:
        f.append("exposed")
    if alt_aa == "P" and ref_aa != "P" and hb is not None and hb <= 3.5 and int(row["helix_run"]) >= 4:
        f.append("proline_breaks_helix")
    phi = _num(row["phi"])
    if ref_aa == "G" and alt_aa and alt_aa != "G" and phi is not None and phi > 0:
        f.append("glycine_backbone")
    if buried and alt_aa in CHARGED and ref_aa not in CHARGED:
        f.append("buried_charge")
    if buried and ref_aa in VOLUME and alt_aa in VOLUME and abs(VOLUME[alt_aa] - VOLUME[ref_aa]) >= 40:
        f.append("buried_size_change")
    if to_partner is not None and to_partner <= 8.0:
        f.append("dimer_interface")
    if mane_pos == 1276:
        f.append("arginine_finger")
    elif to_finger is not None and to_finger <= 10.0:
        f.append("near_arginine_finger")
    return out

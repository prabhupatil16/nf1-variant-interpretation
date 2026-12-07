"""Structure layer, step 1: where each residue sits in the experimental neurofibromin structure.

Pure geometry on the deposited coordinates, no fitted model:
  helix        backbone angles phi and psi in the alpha-helical range
  hbond_N_O    distance from this residue's backbone N to the backbone O four residues earlier
               (the hydrogen bond a helix needs; proline has no hydrogen on N and cannot make it)
  neighbours   alpha carbons within 10 angstrom, both chains (burial)
  burial_pct   percentile of that count among all modelled residues
  to_partner   distance to the nearest alpha carbon of the other chain (dimer interface)

Run from the project folder:  python -m nf1study.structure_context [cif_path]
Positions are in MANE numbering (2839 amino acids); the classic name is given alongside.

Since version 0.2 the same geometry is written for every modelled residue to
src/nf1study/resources/7PGR_residue_features.csv, which the report and the web page read.
"""
import bisect
import csv
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
POSITIONS = [  # (MANE residue, classic name, what is known)
    (2132, "p.Ser2111Pro (MANE p.Ser2132Pro)", "about 90% less protein in edited cells"),
    (847, "p.Leu847Pro", "severe cluster 844-848"),
    (1276, "p.Arg1276Gln", "GAP domain hotspot"),
    (1444, "p.Lys1423Glu", "GAP domain hotspot"),
    (1204, "p.Arg1204Trp", "no neurofibromas reported"),
    (1149, "p.Met1149Val", "milder phenotype"),
    (1830, "p.Arg1809Cys", "mild, no neurofibromas"),
    (992, "p.Met992del", "mild, in-frame deletion"),
    (176, "p.Asp176Glu", "benign"),
    (659, "p.Arg659Gln", "benign"),
    (730, "p.Asn730Tyr", "benign"),
    (1969, "p.Gln1948Leu", "benign"),
]


def read_backbone(path):
    """{chain: {number: {'res': name, 'N': xyz, 'CA': xyz, 'C': xyz, 'O': xyz}}}"""
    lines = Path(path).read_text(errors="replace").splitlines()
    out, i = {}, 0
    while i < len(lines):
        if lines[i].strip() == "loop_" and i + 1 < len(lines) and lines[i + 1].startswith("_atom_site."):
            j, cols = i + 1, []
            while j < len(lines) and lines[j].startswith("_atom_site."):
                cols.append(lines[j].strip().split(".", 1)[1]); j += 1
            ix = {c: n for n, c in enumerate(cols)}
            cc, sc = ix.get("auth_asym_id", ix.get("label_asym_id")), ix.get("auth_seq_id", ix.get("label_seq_id"))
            while j < len(lines) and not lines[j].startswith(("#", "loop_", "_")):
                f = lines[j].split(); j += 1
                if len(f) < len(cols) or f[ix["group_PDB"]] != "ATOM" or f[ix["label_atom_id"]] not in ("N", "CA", "C", "O"):
                    continue
                if "label_alt_id" in ix and f[ix["label_alt_id"]] not in (".", "?", "A"):
                    continue
                r = out.setdefault(f[cc], {}).setdefault(int(f[sc]), {"res": f[ix["label_comp_id"]]})
                r[f[ix["label_atom_id"]]] = (float(f[ix["Cartn_x"]]), float(f[ix["Cartn_y"]]), float(f[ix["Cartn_z"]]))
            i = j
            continue
        i += 1
    return out


def dist(a, b):
    return math.dist(a, b)


def dihedral(p0, p1, p2, p3):
    def sub(a, b): return (a[0] - b[0], a[1] - b[1], a[2] - b[2])
    def cross(a, b): return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
    def dot(a, b): return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
    b0, b1, b2 = sub(p0, p1), sub(p2, p1), sub(p3, p2)
    n = math.sqrt(dot(b1, b1)); b1 = (b1[0] / n, b1[1] / n, b1[2] / n)
    v = tuple(b0[k] - dot(b0, b1) * b1[k] for k in range(3))
    w = tuple(b2[k] - dot(b2, b1) * b1[k] for k in range(3))
    return math.degrees(math.atan2(dot(cross(b1, v), w), dot(v, w)))


def phi_psi(ch, n):
    a, b, c = ch.get(n - 1), ch.get(n), ch.get(n + 1)
    phi = dihedral(a["C"], b["N"], b["CA"], b["C"]) if a and b and all(k in a for k in ("C",)) and all(k in b for k in ("N", "CA", "C")) else None
    psi = dihedral(b["N"], b["CA"], b["C"], c["N"]) if b and c and "N" in c and all(k in b for k in ("N", "CA", "C")) else None
    return phi, psi


def helical(phi, psi):
    return phi is not None and psi is not None and -100 <= phi <= -30 and -80 <= psi <= -10


TABLE_COLUMNS = ["mane_residue", "residue", "phi", "psi", "helix", "helix_run", "hbond_N_O", "neighbours",
                 "burial_pct", "to_partner", "to_finger"]
RESOURCE = Path(__file__).resolve().parent / "resources" / "7PGR_residue_features.csv"
FINGER = 1276   # the arginine finger of the GAP domain (same number in both numberings)


def residue_table(path=None, chain_id=None):
    """Geometry for every modelled residue of one chain. Returns (rows, chain, partner chain)."""
    path = path or ROOT / "data" / "structures" / "7PGR.cif"
    bb = read_backbone(path)
    ids = sorted(bb)
    a = chain_id or ids[0]
    partner = [x for x in ids if x != a][0]
    ch, other = bb[a], bb[partner]
    all_ca = [r["CA"] for c in bb.values() for r in c.values() if "CA" in r]
    other_ca = [q["CA"] for q in other.values() if "CA" in q]
    counts = {n: sum(1 for q in all_ca if dist(r["CA"], q) <= 10.0) - 1 for n, r in ch.items() if "CA" in r}
    ranked = sorted(counts.values())
    finger = ch.get(FINGER, {}).get("CA")
    rows = []
    for pos in sorted(counts):
        r = ch[pos]
        phi, psi = phi_psi(ch, pos)
        window = [helical(*phi_psi(ch, k)) for k in range(pos - 3, pos + 4) if k in ch]
        o4 = ch.get(pos - 4, {}).get("O")
        rows.append({
            "mane_residue": pos, "residue": r["res"],
            "phi": "" if phi is None else round(phi), "psi": "" if psi is None else round(psi),
            "helix": int(helical(phi, psi)), "helix_run": sum(window),
            "hbond_N_O": round(dist(r["N"], o4), 2) if o4 and "N" in r else "",
            "neighbours": counts[pos],
            "burial_pct": round(100 * bisect.bisect_right(ranked, counts[pos]) / len(ranked)),
            "to_partner": round(min(dist(r["CA"], q) for q in other_ca), 1),
            "to_finger": round(dist(r["CA"], finger), 1) if finger else "",
        })
    return rows, a, partner


def write_resource(rows, out=RESOURCE):
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=TABLE_COLUMNS, lineterminator="\n")
        w.writeheader(); w.writerows(rows)
    return out


def main(path=None, chain_id=None):
    rows_all, a, partner = residue_table(path, chain_id)
    by_pos = {r["mane_residue"]: r for r in rows_all}
    rows = []
    for pos, name, known in POSITIONS:
        r = by_pos.get(pos)
        if not r:
            rows.append({"mane_residue": pos, "variant": name, "known": known, "residue_in_structure": "not modelled"})
            continue
        rows.append({
            "mane_residue": pos, "variant": name, "known": known, "residue_in_structure": r["residue"],
            "phi": r["phi"] if r["phi"] != "" else None, "psi": r["psi"] if r["psi"] != "" else None,
            "helix": bool(r["helix"]), "helical_neighbours_of_7": r["helix_run"],
            "hbond_N_O_angstrom": r["hbond_N_O"] if r["hbond_N_O"] != "" else None,
            "neighbours_10A": r["neighbours"], "burial_pct": r["burial_pct"], "to_partner_angstrom": r["to_partner"],
        })
    cols = ["mane_residue", "variant", "known", "residue_in_structure", "phi", "psi", "helix", "helical_neighbours_of_7",
            "hbond_N_O_angstrom", "neighbours_10A", "burial_pct", "to_partner_angstrom"]
    out = ROOT / "data" / "structures" / "7PGR_context.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(rows)
    res = write_resource(rows_all)
    print(f"chain {a} (partner {partner}); {len(rows_all)} residues with an alpha carbon; whole-protein table: {res}")
    for r in rows:
        print(" | ".join(str(r.get(c, "")) for c in cols if c != "known"))


if __name__ == "__main__":
    main(*sys.argv[1:3])

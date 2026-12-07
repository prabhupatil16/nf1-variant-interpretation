"""Which neurofibromin residues touch RAS and SPRED1, read from experimental complex structures.

Pure geometry on deposited coordinates. No mutant is modelled and no stability score is computed.

Structures (each ID and citation checked on its Protein Data Bank page on 2026-12-06):
  6OB2  wild-type KRAS (GMPPNP) with the GAP-related domain of neurofibromin, 2.85 angstrom
  6OB3  G13D KRAS (GMPPNP) with the GAP-related domain, 2.10 angstrom
        Rabara et al. 2019, Proc Natl Acad Sci U S A 116:22122. PMID 31611389. doi 10.1073/pnas.1908353116
  6V65  KRAS (GMPPNP) + GAP-related domain + SPRED1 EVH1 domain, 2.76 angstrom
  6V6F  Q61L KRAS (GMPPNP) + GAP-related domain + SPRED1 EVH1 domain, 2.54 angstrom
        Yan et al. 2020, Cell Rep 32:107909. PMID 32697994. doi 10.1016/j.celrep.2020.107909

Numbering is never assumed. Every neurofibromin chain is compared, residue by residue, with the
project's own table for structure 7PGR (MANE numbering, 2839 amino acids) under two readings:
  'mane'     the file already uses MANE numbering
  'classic'  the file uses the 2818-amino-acid numbering, so positions from 1371 on are 21 lower
The reading that fits is used; if neither fits at 95% or Arg1276 is not an arginine, the run stops.
Which chain is RAS and which is SPRED1 is likewise decided from known residues, not from chain letters.

    python -m nf1study.complex_contacts            downloads the four files (needs internet) and writes
                                                   src/nf1study/resources/complex_contacts.csv
"""
import csv
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
STRUCT = ROOT / "data" / "structures"
REFERENCE = Path(__file__).resolve().parent / "resources" / "7PGR_residue_features.csv"
OUT = Path(__file__).resolve().parent / "resources" / "complex_contacts.csv"
URL = "https://files.rcsb.org/download/{}.cif"
ENTRIES = ["6OB2", "6OB3", "6V65", "6V6F"]
CONTACT, NEAR = 4.5, 8.0
SHIFT_START, SHIFT = 1371, 21             # classic -> MANE, as in hgvs_tools
FINGER = 1276                             # same number in both numberings
# KRAS residues that are not changed in any of the four entries (G13D and Q61L are avoided)
RAS_ANCHORS = {16: "LYS", 35: "THR", 57: "ASP", 64: "TYR"}
# SPRED1 residues taken from the project's SPRED1 known-answer panel (wild-type side of each variant)
SPRED1_ANCHORS = {31: "TRP", 44: "VAL", 92: "TRP", 100: "GLY", 102: "THR"}
PROTEIN = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE", "LEU", "LYS", "MET", "PHE",
           "PRO", "SER", "THR", "TRP", "TYR", "VAL"}
COLUMNS = ["mane_residue", "residue", "ras_min_dist", "ras_contact", "ras_near", "ras_source",
           "spred1_min_dist", "spred1_contact", "spred1_near", "spred1_source", "numbering_in_files"]


class ContactError(Exception):
    """A plain-language stop: something in a structure file is not what the code expects."""


def read_heavy_atoms(text):
    """{chain: {residue number: (residue name, [xyz, ...])}} for protein heavy atoms, first model."""
    lines = text.splitlines()
    out, i = {}, 0
    while i < len(lines):
        if lines[i].strip() == "loop_" and i + 1 < len(lines) and lines[i + 1].startswith("_atom_site."):
            j, cols = i + 1, []
            while j < len(lines) and lines[j].startswith("_atom_site."):
                cols.append(lines[j].strip().split(".", 1)[1]); j += 1
            ix = {c: n for n, c in enumerate(cols)}
            need = ("group_PDB", "label_comp_id", "Cartn_x", "Cartn_y", "Cartn_z", "type_symbol")
            if any(k not in ix for k in need):
                raise ContactError("The structure file lacks an expected atom column: " + ", ".join(k for k in need if k not in ix))
            cc, sc = ix.get("auth_asym_id", ix.get("label_asym_id")), ix.get("auth_seq_id", ix.get("label_seq_id"))
            while j < len(lines) and not lines[j].startswith(("#", "loop_", "_")):
                f = lines[j].split(); j += 1
                if len(f) < len(cols) or f[ix["group_PDB"]] != "ATOM" or f[ix["type_symbol"]] in ("H", "D"):
                    continue
                if "pdbx_PDB_model_num" in ix and f[ix["pdbx_PDB_model_num"]] != "1":
                    continue
                if "label_alt_id" in ix and f[ix["label_alt_id"]] not in (".", "?", "A"):
                    continue
                name = f[ix["label_comp_id"]]
                if name not in PROTEIN or not f[sc].lstrip("-").isdigit():
                    continue
                res = out.setdefault(f[cc], {}).setdefault(int(f[sc]), (name, []))
                res[1].append((float(f[ix["Cartn_x"]]), float(f[ix["Cartn_y"]]), float(f[ix["Cartn_z"]])))
            i = j
            continue
        i += 1
    return out


def load_reference(path=REFERENCE):
    with open(path, newline="") as f:
        return {int(r["mane_residue"]): r["residue"] for r in csv.DictReader(f)}


def to_mane(number, numbering):
    return number + SHIFT if numbering == "classic" and number >= SHIFT_START else number


def fit(chain, reference, numbering):
    """(matching, compared) between a chain and the 7PGR sequence under one numbering."""
    same = seen = 0
    for n, (name, _) in chain.items():
        ref = reference.get(to_mane(n, numbering))
        if ref:
            seen += 1
            same += ref == name
    return same, seen


def anchors_fit(chain, anchors):
    return sum(chain.get(n, ("", []))[0] == name for n, name in anchors.items())


def sort_chains(chains, reference, entry=""):
    """Decide which chains are neurofibromin (with their numbering), RAS and SPRED1."""
    nf, ras, spred = {}, [], []
    for cid, chain in chains.items():
        best = None
        for numbering in ("mane", "classic"):
            same, seen = fit(chain, reference, numbering)
            if seen >= 50 and same / seen >= 0.95 and (best is None or same > best[1]):
                best = (numbering, same)
        if best:
            if best[0] == "mane" and max(chain) < SHIFT_START:
                raise ContactError(f"{entry} chain {cid}: no residue beyond 1370, so the numbering cannot be told apart.")
            nf[cid] = best[0]
        elif anchors_fit(chain, RAS_ANCHORS) >= 3:
            ras.append(cid)
        elif anchors_fit(chain, SPRED1_ANCHORS) >= 4:
            spred.append(cid)
    if not nf:
        raise ContactError(f"{entry}: no chain matches the neurofibromin sequence of 7PGR at 95%. Nothing was written.")
    for cid in nf:
        if chains[cid].get(FINGER, ("", []))[0] != "ARG":
            raise ContactError(f"{entry} chain {cid}: residue {FINGER} is not an arginine, so the numbering is not what was expected. Nothing was written.")
    if not ras:
        raise ContactError(f"{entry}: no chain was recognised as RAS. Nothing was written.")
    return nf, ras, spred


def min_distance(atoms, partner):
    """Smallest heavy-atom distance from one residue to any atom of a partner chain."""
    best = math.inf
    for _, (_, patoms) in partner.items():
        for a in atoms:
            for b in patoms:
                d = math.dist(a, b)
                if d < best:
                    best = d
    return best


def chain_distances(nf_chain, partner):
    return {n: min_distance(atoms, partner) for n, (_, atoms) in nf_chain.items()}


def nearest_partner(nf_chain, candidates, chains):
    """The partner chain that makes the most contacts with this neurofibromin chain (crystal packing aside)."""
    best = None
    for cid in candidates:
        d = chain_distances(nf_chain, chains[cid])
        score = sum(v <= CONTACT for v in d.values())
        if best is None or score > best[0]:
            best = (score, cid, d)
    return (best[1], best[2]) if best and best[0] > 0 else (None, {})


def contacts_for_entry(text, reference, entry=""):
    """Rows for one structure: [(mane number, residue, partner kind, distance, 'ENTRY:chain>partner', numbering)]."""
    chains = read_heavy_atoms(text)
    nf, ras, spred = sort_chains(chains, reference, entry)
    rows = []
    for cid, numbering in nf.items():
        for kind, candidates in (("ras", ras), ("spred1", spred)):
            partner, dist = nearest_partner(chains[cid], candidates, chains)
            for n, d in dist.items():
                rows.append((to_mane(n, numbering), chains[cid][n][0], kind, d, f"{entry}:{cid}>{partner}", numbering))
    return rows


def combine(all_rows):
    """One line per MANE residue: the smallest distance to each partner over all structures and copies."""
    out = {}
    for mane, name, kind, d, source, numbering in all_rows:
        r = out.setdefault(mane, {"mane_residue": mane, "residue": name, "numbering_in_files": set()})
        r["numbering_in_files"].add(numbering)
        if f"{kind}_min_dist" not in r or d < r[f"{kind}_min_dist"]:
            r[f"{kind}_min_dist"], r[f"{kind}_source"] = d, source
    rows = []
    for mane in sorted(out):
        r = out[mane]
        for kind in ("ras", "spred1"):
            d = r.get(f"{kind}_min_dist")
            r[f"{kind}_contact"] = "" if d is None else int(d <= CONTACT)
            r[f"{kind}_near"] = "" if d is None else int(d <= NEAR)
            r[f"{kind}_min_dist"] = "" if d is None else round(d, 2)
            r.setdefault(f"{kind}_source", "")
        r["numbering_in_files"] = "|".join(sorted(r["numbering_in_files"]))
        rows.append(r)
    return rows


def write(rows, out=OUT):
    out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS, lineterminator="\n")
        w.writeheader(); w.writerows(rows)
    return out


def load_table(source=OUT):
    """{MANE residue: row} for the report code; an absent file gives an empty table."""
    p = Path(source)
    if not p.exists():
        return {}
    with open(p, newline="") as f:
        return {int(r["mane_residue"]): r for r in csv.DictReader(f)}


def main(entries=None):
    import requests
    reference = load_reference()
    STRUCT.mkdir(parents=True, exist_ok=True)
    all_rows = []
    try:
        for entry in entries or ENTRIES:
            path = STRUCT / f"{entry}.cif"
            if not path.exists():
                r = requests.get(URL.format(entry), timeout=120)
                if r.status_code != 200:
                    raise ContactError(f"{entry}: the Protein Data Bank answered {r.status_code}. Nothing was written.")
                path.write_text(r.text)
            rows = contacts_for_entry(path.read_text(errors="replace"), reference, entry)
            used = sorted({(src, num) for *_, src, num in rows})
            print(f"{entry}: " + "; ".join(f"{src} ({num} numbering)" for src, num in used))
            all_rows += rows
    except ContactError as e:
        print("STOPPED:", e)
        return 1
    rows = combine(all_rows)
    out = write(rows)
    ras = [r for r in rows if r["ras_contact"] == 1]
    spr = [r for r in rows if r["spred1_contact"] == 1]
    print(f"wrote {out}: {len(rows)} residues; {len(ras)} touch RAS, {len(spr)} touch SPRED1 (4.5 angstrom or less)")
    print("RAS contacts (MANE numbers):", " ".join(f"{r['residue']}{r['mane_residue']}" for r in ras))
    print("SPRED1 contacts (MANE numbers):", " ".join(f"{r['residue']}{r['mane_residue']}" for r in spr))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or None))

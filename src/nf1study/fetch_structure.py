"""Download one experimental neurofibromin structure and extract its backbone trace.

Needs open internet. Writes, under data/structures/:
  <ID>.cif        the file exactly as the Protein Data Bank serves it
  <ID>_ca.csv     one row per residue: chain, number, residue, x, y, z (alpha-carbon positions)
  <ID>_check.txt  the entry title, the chains found, and a check of five known residues

Run from the project folder:  python -m nf1study.fetch_structure [PDB_ID]
"""
import csv
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "structures"
URL = "https://files.rcsb.org/download/{}.cif"
# Residues to verify, in MANE numbering (2839 amino acids), with the classic name alongside.
CHECK = {847: ("LEU", "p.Leu847"), 1276: ("ARG", "p.Arg1276"), 1444: ("LYS", "p.Lys1423 classic"),
         1830: ("ARG", "p.Arg1809 classic"), 2132: ("SER", "p.Ser2111 classic")}


def parse_ca(text):
    """Return (title, rows) where rows are (chain, number, residue, x, y, z) for alpha carbons."""
    lines = text.splitlines()
    title, rows, i = "", [], 0
    while i < len(lines):
        ln = lines[i]
        if ln.startswith("_struct.title"):
            rest = ln[len("_struct.title"):].strip()
            if not rest and i + 1 < len(lines):
                rest = lines[i + 1].lstrip(";").strip()
            title = rest.strip("'\"")
        if ln.strip() == "loop_" and i + 1 < len(lines) and lines[i + 1].startswith("_atom_site."):
            j, cols = i + 1, []
            while j < len(lines) and lines[j].startswith("_atom_site."):
                cols.append(lines[j].strip().split(".", 1)[1])
                j += 1
            ix = {c: n for n, c in enumerate(cols)}
            chain_col = ix.get("auth_asym_id", ix.get("label_asym_id"))
            seq_col = ix.get("auth_seq_id", ix.get("label_seq_id"))
            while j < len(lines) and not lines[j].startswith(("#", "loop_", "_")):
                f = lines[j].split()
                j += 1
                if len(f) < len(cols) or f[ix["group_PDB"]] != "ATOM" or f[ix["label_atom_id"]] != "CA":
                    continue
                if "label_alt_id" in ix and f[ix["label_alt_id"]] not in (".", "?", "A"):
                    continue
                if "pdbx_PDB_model_num" in ix and f[ix["pdbx_PDB_model_num"]] != "1":
                    continue
                rows.append((f[chain_col], int(f[seq_col]), f[ix["label_comp_id"]],
                             float(f[ix["Cartn_x"]]), float(f[ix["Cartn_y"]]), float(f[ix["Cartn_z"]])))
            i = j
            continue
        i += 1
    return title, rows


def check_report(pdb_id, title, rows):
    out = [f"entry: {pdb_id}", f"title: {title}", f"alpha carbons: {len(rows)}"]
    chains = {}
    for c, n, res, *_ in rows:
        chains.setdefault(c, {})[n] = res
    for c, m in sorted(chains.items()):
        out.append(f"chain {c}: {len(m)} residues, numbered {min(m)} to {max(m)}")
        for pos, (want, label) in CHECK.items():
            got = m.get(pos, "not modelled")
            out.append(f"   {pos} ({label}): expected {want}, found {got} -> {'OK' if got == want else 'CHECK'}")
    return "\n".join(out)


def main(pdb_id="7PGR"):
    import requests
    OUT.mkdir(parents=True, exist_ok=True)
    cif = OUT / f"{pdb_id}.cif"
    if not cif.exists():
        r = requests.get(URL.format(pdb_id), timeout=180)
        r.raise_for_status()
        cif.write_bytes(r.content)
    title, rows = parse_ca(cif.read_text(errors="replace"))
    with open(OUT / f"{pdb_id}_ca.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["chain", "number", "residue", "x", "y", "z"])
        w.writerows(rows)
    report = check_report(pdb_id, title, rows)
    (OUT / f"{pdb_id}_check.txt").write_text(report + "\n")
    print(report)


if __name__ == "__main__":
    main(*(sys.argv[1:2] or ["7PGR"]))

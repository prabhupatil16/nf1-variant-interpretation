"""Gjorgjievska et al. 2023 (Balkan Med J 40:252, PMID 37073110, PMC10339848): North Macedonia.

Table 2 gives one row per case with the NF1 change (33 cases, named on NM_001042492.3).
Table 1 gives clinical findings per case as plus signs under rotated column headings; those are read
by character position from the text rendering of the PDF and are therefore marked as doubtful.

The paper's names use the longer transcript. The classic name is derived by the project's tested
numbering rule (hgvs_tools.mane_to_clin_c), never by hand; the lookup service confirms it later.

    python -m nf1study.extract_cohort_gjorgjievska2023
"""
import csv
import re
from pathlib import Path

from . import hgvs_tools

ROOT = Path(__file__).resolve().parents[2]
TEXT = ROOT / "data" / "sources" / "cohort_gjorgjievska2023_text.txt"
OUT = ROOT / "data" / "extracted" / "cohort_gjorgjievska2023.csv"
# character bands of the plus signs in Table 1 (first page of the table)
BANDS = {"cafe_au_lait": (38, 52), "freckling": (56, 72), "neurofibromas_gt2_or_plexiform": (84, 98),
         "optic_glioma": (114, 128), "lisch_nodules": (130, 144), "bone_lesion": (146, 160),
         "first_degree_relative": (166, 180)}


def to_classic(name):
    """'c.5609G>A' on NM_001042492 -> 'c.5546G>A' on NM_000267, by the project's rule. '' if not convertible."""
    def shift(m):
        pos = hgvs_tools.mane_to_clin_c(int(m.group(0)))
        if pos is None:
            raise ValueError
        return str(pos)
    if not name.startswith("c."):
        return ""
    try:
        # anchor positions are the numbers not preceded by + or - (those are intron offsets)
        return "c." + re.sub(r"(?<![+\-\d])\d+", shift, name[2:])
    except ValueError:
        return ""


def main():
    lines = TEXT.read_text().splitlines()
    t1 = next(i for i, l in enumerate(lines) if l.strip().startswith("TABLE 1."))
    t2 = next(i for i, l in enumerate(lines) if l.strip().startswith("TABLE 2."))
    end = next(i for i, l in enumerate(lines) if i > t2 and "Detected by cDNA sequencing" in l)
    pheno = {}
    block1 = lines[t1:t2]
    for i, l in enumerate(block1):
        m = re.match(r"^\s*#(\d+)\s*[ab]?\s+(\S+)\s+([+\-/])", l)
        if not m:
            # a footnote letter can push the case number onto its own line; the findings follow on the next
            lone = re.match(r"^\s*#(\d+)\s+[ab]\s*$", l)
            if lone and i + 1 < len(block1) and re.match(r"^\s+\S+\s+[+\-/]", block1[i + 1]):
                m, l = lone, block1[i + 1]
        if m and int(m.group(1)) <= 33 and m.group(1) not in pheno:
            pheno[m.group(1)] = {k: ("1" if "+" in l[a:b] else "NA" if "/" in l[a:b] else "0") for k, (a, b) in BANDS.items()}
    rows = []
    block = lines[t2:end]
    for i, l in enumerate(block):
        m = re.match(r"^\s*#(\d+)\s*(\*?)\s+(\S+)\s+(\S+)\s+(.*)$", l)
        if not m:
            continue
        case, cdna, age, rest = m.group(1), m.group(2), m.group(3), m.group(5)
        nxt = block[i + 1] if i + 1 < len(block) else ""
        joined = rest + " " + (nxt.strip() if not re.match(r"^\s*#\d+", nxt) else "")
        d = re.search(r"(c\.[^;,\s]+|g\.\(\d+_\d+\)_)", rest)
        printed = d.group(1) if d else ""
        structural = printed.startswith("g.")
        p = re.search(r"p\.\(\s*[A-Za-z0-9_]+\s*[A-Za-z0-9_]*\)", joined.replace("_ ", "_"))
        size = re.search(r"Deletion ~\s*([\d,\.]+)\s*Mb", l)
        if structural:
            dna = "whole gene deletion (~1.4 Mb)" if size and size.group(1).startswith("1") else "exon-level deletion (exons 9-51)"
        else:
            dna = to_classic(printed)
        doubt = []
        if not structural and hgvs_tools.read_variant_name(dna)["status"] != "ok":
            doubt.append("name as printed is not readable")
        rec = {"source_pmcid": "PMC10339848", "source_pmid": "37073110", "table": "Table 2", "row_order": len(rows) + 1,
               "patient_id": "#" + case, "age": age, "dna_change": dna if not doubt else "",
               "dna_change_mane_reported": printed, "protein_change": p.group(0).replace(" ", "") if p else "",
               "type_reported": "LD" if structural else "", "detected_by_cdna": "1" if cdna else "0",
               "doubtful": "; ".join(doubt)}
        rec.update(pheno.get(case, {k: "" for k in BANDS}))
        rec["phenotype_read_by_position"] = "1"
        rows.append(rec)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader(); w.writerows(rows)
    print(f"wrote {OUT}: {len(rows)} cases, {sum(1 for r in rows if r['dna_change'])} with a usable name")


if __name__ == "__main__":
    main()

"""Alkindy et al. 2012 (Hum Genomics; PMC3528442, PMID 23244495): the 18 patients of Table 2.

These are the patients of a 149-patient UK series who had no cutaneous or subcutaneous neurofibromas.
The paper gives patient rows only for this selected subgroup, so it is not a cohort sample.
Missense and nonsense changes are given by protein name only (for example K1423E); those rows get
no dna_change, because a protein name does not fix the DNA change. Nothing is added from outside the paper.

Run from the project folder:  python -m nf1study.extract_cohort_alkindy2012
"""
import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "data" / "sources" / "alkindy2012_PMC3528442_table2.txt"
OUT = ROOT / "data" / "extracted" / "cohort_alkindy2012.csv"
COLUMNS = ["source_pmcid", "source_pmid", "table", "row_order", "patient_id", "dna_change", "protein_change",
           "type_reported", "mutation_as_printed", "Sex/age (years)", "NIH", "CNF/ SCNF", "PNF", "SpNF", "6-99 CALs",
           "Skin freckling", "Other NF1 features/ complications"]


def rows():
    lines = [l.split("\t") for l in SOURCE.read_text().splitlines() if l.strip() and not l.startswith("#")]
    out = []
    for i, r in enumerate(lines[1:], start=1):
        kind, _, name = r[2].partition(" ")
        dna = name.strip() if name.strip().startswith("c.") else ""
        prot = "" if dna else name.strip()
        out.append({"source_pmcid": "PMC3528442", "source_pmid": "23244495", "table": "Table 2", "row_order": i,
                    "patient_id": r[0], "dna_change": dna, "protein_change": prot, "type_reported": kind,
                    "mutation_as_printed": r[2], "Sex/age (years)": r[1], "NIH": r[3], "CNF/ SCNF": r[4], "PNF": r[5],
                    "SpNF": r[6], "6-99 CALs": r[7], "Skin freckling": r[8], "Other NF1 features/ complications": r[9]})
    return out


def main():
    data = rows()
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS); w.writeheader(); w.writerows(data)
    print(f"wrote {OUT}: {len(data)} patients")


if __name__ == "__main__":
    main()

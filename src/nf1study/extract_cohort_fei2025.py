"""Fei et al. 2025 (Orphanet J Rare Dis; PMC12102882, PMID 40410838): 28 Chinese NF1 patients.

Table 2 gives one row per patient (clinical features, by family); Table 1 gives the variant of each
family. The two are joined on the family number. Nothing is added from outside the paper.

Run from the project folder:  python -m nf1study.extract_cohort_fei2025
"""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "data" / "sources" / "fei2025_PMC12102882_tables.txt"
OUT = ROOT / "data" / "extracted" / "cohort_fei2025.csv"
COLUMNS = ["source_pmcid", "source_pmid", "table", "row_order", "patient_id", "family", "dna_change", "protein_change",
           "type_reported", "exon_reported", "de_novo_reported", "acmg_class_reported",
           "Gender", "Age (year)", "Height (cm)", "CALMs", "Neurofibromas", "Myopia", "Bone lesions", "ID",
           "Brain MR findings", "Malignancy"]


def read_tables(path=SOURCE):
    tables, name = {}, None
    for line in Path(path).read_text().splitlines():
        if line.startswith("## TABLE"):
            name = line.split()[-1]; tables[name] = []
        elif name and not line.startswith("#") and line.strip():
            tables[name].append(line.split("\t"))
    return tables


def rows():
    t = read_tables()
    variant = {}
    for r in t["1"][1:]:
        for fam in r[0].split(","):
            variant[fam.strip()] = r
    out, family, n_in_family = [], None, 0
    for i, r in enumerate(t["2"][1:], start=1):
        if r[0].strip():
            family, n_in_family = r[0].strip(), 0
        n_in_family += 1
        v = variant[family]
        out.append({
            "source_pmcid": "PMC12102882", "source_pmid": "40410838", "table": "Table 2 (variant from Table 1)",
            "row_order": i, "patient_id": f"F{family}-{n_in_family}", "family": family,
            "dna_change": v[1].replace("^#^", "").strip(), "protein_change": "" if v[3] == "/" else v[3],
            "type_reported": "", "exon_reported": v[2], "de_novo_reported": v[7], "acmg_class_reported": v[9],
            "Gender": r[1], "Age (year)": r[2], "Height (cm)": r[3], "CALMs": r[4], "Neurofibromas": r[5],
            "Myopia": r[6], "Bone lesions": r[7], "ID": r[8], "Brain MR findings": r[9], "Malignancy": r[10],
        })
    return out


def main():
    data = rows()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS); w.writeheader(); w.writerows(data)
    print(f"wrote {OUT}: {len(data)} patients from {len({r['family'] for r in data})} families")


if __name__ == "__main__":
    main()

"""Scala et al. 2021 (Cancers 13:1879, PMID 33919865, PMC8070780): 583 patients, one row each.

Reads the authors' Supplementary Table S1 (an Excel file the user downloaded from the journal page)
and writes data/extracted/cohort_scala2021.csv. Nothing is typed by hand: every value is copied from
the spreadsheet. Needs the openpyxl package only when the extraction is re-run.

    python -m nf1study.extract_cohort_scala2021
"""
import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "data" / "sources" / "scala2021_Supplementary_Table_S1.xlsx"
OUT = ROOT / "data" / "extracted" / "cohort_scala2021.csv"
# column number in the spreadsheet -> short name
PHENOTYPE = {19: "nih_criteria", 21: "family_history", 22: "calms", 23: "freckling", 24: "neurofibromas_cutaneous_subcutaneous",
             25: "plexiform_neurofibromas", 26: "lisch_nodules", 27: "optic_glioma", 28: "other_glioma", 30: "spinal_tumor_astrocytoma",
             35: "scoliosis", 37: "tibial_dysplasia", 40: "common_neurological_features", 45: "severe_dd_id",
             47: "noonan_like_features", 52: "pulmonic_stenosis"}


def dna_name(c_name, mlpa, kind):
    """The c. name as printed; for changes found only by MLPA, a plain description the reader classes as structural."""
    c_name = (c_name or "").strip()
    if c_name and c_name != "wt":
        return c_name
    exons = re.search(r"\((.*?)\)", mlpa or "")
    where = f" ({exons.group(1)})" if exons else ""
    return {"Whole gene deletion": "whole gene deletion", "Partial deletion": f"exon-level deletion{where}",
            "Duplication": f"exon-level duplication{where}"}.get(kind, "")


def main():
    import openpyxl
    rows = list(openpyxl.load_workbook(SOURCE, read_only=True, data_only=True).worksheets[0].iter_rows(values_only=True))
    out = []
    for n, r in enumerate(rows[1:], 1):
        s = ["" if c is None else str(c).strip() for c in r]
        rec = {"source_pmcid": "PMC8070780", "source_pmid": "33919865", "table": "Supplementary Table S1", "row_order": n,
               "patient_id": s[0], "sex_male": s[1], "age": s[2], "testing_method": s[4], "mlpa": s[5],
               "dna_change": dna_name(s[6], s[5], s[11]), "protein_change": "" if s[7] == "wt" else s[7],
               "dna_change_mane_reported": "" if s[8] == "wt" else s[8], "inheritance_status": s[10], "type_reported": s[11]}
        rec.update({name: s[i] for i, name in PHENOTYPE.items()})
        out.append(rec)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]), lineterminator="\n")
        w.writeheader(); w.writerows(out)
    print(f"wrote {OUT}: {len(out)} patients, {sum(1 for r in out if r['dna_change'])} with a variant")


if __name__ == "__main__":
    main()

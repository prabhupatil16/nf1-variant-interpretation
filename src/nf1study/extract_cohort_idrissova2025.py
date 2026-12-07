"""Idrissova et al. 2025 (Genes 16:1390, PMID 41300842, PMC12652172): Kazakhstan, 60 patients studied.

The supplement lists VARIANTS, not patients: Tables S1 to S3 give each NF1 change with a count of
carriers and a free-text cell of clinical features shared by those carriers. There is no row per
patient, so this file is variant-level only and carries no phenotype columns. Names are read from a
text rendering in which table cells wrap across lines, so every row is marked for checking against
the PDF. Names are printed on NM_001042492.3; the classic name comes from the project's tested rule.

    python -m nf1study.extract_cohort_idrissova2025
"""
import csv
import re
from pathlib import Path

from .extract_cohort_gjorgjievska2023 import to_classic

ROOT = Path(__file__).resolve().parents[2]
TEXT = ROOT / "data" / "sources" / "cohort_idrissova2025_supplement_text.txt"
OUT = ROOT / "data" / "extracted" / "cohort_idrissova2025_variants.csv"
TABLES = [("Table S1", "Nonsense variants (as titled by the authors)"), ("Table S2", "Missense"), ("Table S3", "Splicing site")]


def main():
    text = TEXT.read_text()
    starts = [text.index(t + ".") for t, _ in TABLES] + [len(text)]
    rows = []
    for (table, kind), a, b in zip(TABLES, starts, starts[1:]):
        for m in re.finditer(r"c\.[0-9*\-][0-9_+\-*]*(?:[ACGT]>[ACGT]|del[ACGT]*|dup[ACGT]*|ins[ACGT]+|delins[ACGT]+)", text[a:b]):
            printed = m.group(0)
            rows.append({"source_pmcid": "PMC12652172", "source_pmid": "41300842", "table": table, "row_order": len(rows) + 1,
                         "patient_id": "", "dna_change": to_classic(printed), "dna_change_mane_reported": printed,
                         "protein_change": "", "type_reported": kind, "check_against_pdf": "1"})
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader(); w.writerows(rows)
    print(f"wrote {OUT}: {len(rows)} variant names")


if __name__ == "__main__":
    main()

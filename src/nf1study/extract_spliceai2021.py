"""Ha, Kim and Jang 2021 (Genes 12:1308, doi 10.3390/genes12091308): 285 NF1 variants with RNA truth.

Reads the authors' Supplementary Table S1 (Excel, downloaded by the user) and writes
data/extracted/spliceai2021_variants.csv. The paper names variants on NM_001042492.2 (the longer
transcript). The project scores on the classic transcript, so 'dna_change' holds the classic name,
derived by the tested shift in hgvs_tools, and 'dna_change_mane_reported' keeps the name as printed.
The authors' own SpliceAI score and calls are kept in columns starting 'reported_'.

    python -m nf1study.extract_spliceai2021      (needs openpyxl only for this re-extraction)
"""
import csv
import re
from pathlib import Path

from . import hgvs_tools

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "data" / "sources" / "spliceai2021_Table_S1.xlsx"
OUT = ROOT / "data" / "extracted" / "spliceai2021_variants.csv"


def mane_name_to_classic(name):
    """'c.5609G>A' -> 'c.5546G>A'. Every coding position in the name is shifted; intron offsets are kept.
    Returns '' when a position lies in the 63-letter exon that the classic transcript lacks."""
    bad = []

    def shift(m):
        new = hgvs_tools.mane_to_clin_c(int(m.group(2)))
        if new is None:
            bad.append(m.group(2))
            return m.group(0)
        return f"{m.group(1)}{new}"

    out = re.sub(r"(c\.|_)(\d+)", shift, name)
    return "" if bad else out


def main():
    import openpyxl
    rows = list(openpyxl.load_workbook(SOURCE, read_only=True, data_only=True).worksheets[0].iter_rows(values_only=True))
    head = [str(c).strip() for c in rows[1]]
    assert head[:7] == ["Exon", "Type", "gDNA", "mRNA", "Splice effect", "Protein Change", "SpliceAI_DS"], head
    out = []
    for r in rows[2:]:
        s = ["" if c is None else str(c).strip() for c in r]
        if not s[2].startswith("c."):
            continue
        out.append({"source_pmcid": "PMC8472818", "source_pmid": "", "source_doi": "10.3390/genes12091308",
                    "table": "Supplementary Table S1", "row_order": len(out) + 1, "patient_id": "",
                    "exon_reported": s[0], "type_reported": s[1], "dna_change": mane_name_to_classic(s[2]),
                    "dna_change_mane_reported": s[2], "rna_change_reported": s[3],
                    "splice_change": {"Y": "yes", "N": "no"}[s[4]], "protein_change": s[5],
                    "reported_spliceai_ds": s[6], "reported_mes_ssf_call": s[7], "reported_spliceai_call": s[8],
                    "acmg_class_reported": s[10], "database_id_reported": s[11]})
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]), lineterminator="\n")
        w.writeheader(); w.writerows(out)
    print(f"wrote {OUT}: {len(out)} variants, {sum(r['splice_change'] == 'yes' for r in out)} with a splicing change")


if __name__ == "__main__":
    main()

"""Bettinaglio et al. 2023, "New insights into the molecular basis of spinal neurofibromatosis type 1",
Eur J Hum Genet (PMID 37217626, PMC10400572). 75 spinal NF and 106 classic NF1 patients, 286-gene panel.

Reads the authors' supplementary spreadsheets in data/sources/bettinaglio2023/ (downloaded by the user)
and writes three tables. Every value is copied from the spreadsheets; nothing is typed by hand.

  bettinaglio2023_patients.csv           Table S3: one row per patient whose NF1 change lies in the 3' third
                                         of the gene (no patient identifiers are given in that table)
  bettinaglio2023_modifier_variants.csv  Tables S6 and S7: the ten rare variants in other genes, per patient
  bettinaglio2023_tertile_classes.csv    Table S4: variant type by gene third and group, with the authors' tests

The paper gives no table listing all 181 patients. Needs openpyxl only when the extraction is re-run.
"""
import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "data" / "sources" / "bettinaglio2023"
OUT = ROOT / "data" / "extracted"
META = {"source_pmcid": "PMC10400572", "source_pmid": "37217626"}


def sheet(n):
    import openpyxl
    ws = openpyxl.load_workbook(SRC / f"41431_2023_1377_MOESM{n}_ESM.xlsx", read_only=True, data_only=True).worksheets[0]
    return [["" if c is None else str(c).strip() for c in r] for r in ws.iter_rows(values_only=True)
            if any(c is not None and str(c).strip() for c in r)]


def write(name, rows):
    with open(OUT / name, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader(); w.writerows(rows)
    print(f"wrote {name}: {len(rows)} rows")


def main():
    # ---- Table S3
    out = []
    for n, r in enumerate([r for r in sheet(3) if r[0] in ("SNF", "Classic NF1")], 1):
        out.append(dict(META, table="Supplementary Table S3", row_order=n, patient_id="",
                        clinical_group=r[0], dna_change=r[1], rna_change_reported=r[2], protein_change=r[3],
                        type_reported=r[4], truncating_reported=r[5], exon_intron=r[6], tertile=r[7], domain_reported=r[8]))
    write("bettinaglio2023_patients.csv", out)
    # ---- Tables S6 and S7 (S7 has one empty leading column)
    out = []
    for table, n, shift, domain_col in (("Supplementary Table S6", 6, 0, 17), ("Supplementary Table S7", 7, 1, 16)):
        rows = sheet(n)
        head = next(i for i, r in enumerate(rows) if "Patient" in r)
        for k, r in enumerate(rows[head + 1:], 1):
            r = r[shift:]
            if not re.search(r"c\.", r[2]):
                continue
            gene = re.match(r"\s*([A-Z0-9]+)", r[2]).group(1)
            out.append(dict(META, table=table, row_order=k, patient_id=r[0], clinical_group=r[1], gene=gene,
                            variant_reported=r[2], position_grch37=r[5], ref=r[6], alt=r[7], protein_change=r[8],
                            dbsnp=r[9], gnomad_nfe_reported=r[10], in_functional_domain=r[domain_col],
                            damage_pred_count=r[domain_col + 1], authors_classification=r[domain_col + 2]))
    write("bettinaglio2023_modifier_variants.csv", out)
    # ---- Table S4
    out, tertile = [], ""
    for r in sheet(4):
        m = re.match(r"MUTATIONS OF THE (.+) TERTILE", r[0])
        if m:
            tertile = m.group(1)
        elif tertile and r[0] in ("splicing", "stopgain", "frameshift", "non frameshift", "missense", "LD"):
            out.append(dict(META, table="Supplementary Table S4", tertile=tertile, variant_type=r[0], classic_n=r[1],
                            snf_n=r[3], authors_p_as_printed=r[5], bh_critical_fdr_0_05=r[6]))
    write("bettinaglio2023_tertile_classes.csv", out)


if __name__ == "__main__":
    main()

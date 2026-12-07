"""Scala et al. 2021 (Cancers 13:1879, PMID 33919865, PMC8070780): Supplementary Table S2.

Table S2 is the authors' own annotation of every variant: two rows per variant (one for each
transcript), with their ACMG class and the criteria behind it. This script copies the columns the
project uses into data/annotations/scala2021_table_s2_criteria.csv, one row per variant. Nothing is
typed by hand: every value is copied from the spreadsheet the user downloaded from the journal page.

The output is kept OUT of data/extracted/ on purpose: the bulk scorer reads every table there, and
this one holds no new patients (its variants are the ones in Table S1).

The authors' criteria are taken from the NM_000267.3 row. The NM_001042492.3 row repeats them, but in
8 variants it differs in a way that looks like a spreadsheet fill-down slip (PP5 becoming PP6, PP3
becoming PP4); both are kept so that the difference can be reported.

Needs the openpyxl package only when the extraction is re-run:
    python -m nf1study.extract_cohort_scala2021_s2
"""
import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "data" / "sources" / "scala2021_Supplementary_Table_S2.xlsx"
OUT = ROOT / "data" / "annotations" / "scala2021_table_s2_criteria.csv"
CLASSIC, MANE = "NM_000267.3", "NM_001042492.3"

# spreadsheet heading -> short name (values come from the NM_000267.3 row)
KEEP = {
    "Location": "location_grch37_printed",
    "Allele": "allele_printed",
    "Consequence": "consequence_printed",
    "ACMG Classification (class)": "acmg_class_printed",
    "Pathogenic ACMG criteria": "criteria_printed",
    "Status of the variant": "status_printed",
    "De novo (patient ID) (PS2 citerion)": "de_novo_printed",
    "Cosegregating in affected family members (patient ID) (PP1 criterion)": "cosegregation_printed",
    "ACMG Classification (class) based on inheritance": "acmg_class_inheritance_printed",
    "ACMG criteria based on inheritance": "criteria_inheritance_printed",
    "HGVSc": "hgvsc_classic_printed",
    "HGVSp": "hgvsp_classic_printed",
    "gnomAD_AF": "gnomad_af_printed",
    "CLIN_SIG": "clin_sig_printed",
    "SpliceAI_pred_DS_AG": "spliceai_ds_ag_printed",
    "SpliceAI_pred_DS_AL": "spliceai_ds_al_printed",
    "SpliceAI_pred_DS_DG": "spliceai_ds_dg_printed",
    "SpliceAI_pred_DS_DL": "spliceai_ds_dl_printed",
}


def split_name(printed):
    """'NF1:c.496_497delGT (sbagliata c.495_496delTG)' -> ('c.496_497delGT', 'sbagliata c.495_496delTG')."""
    s = re.sub(r"^NF1\s*:\s*", "", printed.strip())
    m = re.match(r"^(\S+)\s*\((.*)\)\s*$", s)
    return (m.group(1), m.group(2).strip()) if m else (s, "")


def main():
    import openpyxl
    sheet = openpyxl.load_workbook(SOURCE, read_only=True, data_only=True).worksheets[0]
    rows = list(sheet.iter_rows(values_only=True))
    head = [str(h) for h in rows[0]]
    data = [dict(zip(head, ["" if c is None else str(c).strip() for c in r])) for r in rows[1:]
            if any(c is not None for c in r)]
    pairs = {}
    for d in data:
        pairs.setdefault(d["#Uploaded_variation"], {})[d["Feature"]] = d
    out = []
    for n, (printed, both) in enumerate(pairs.items(), 1):
        if set(both) != {CLASSIC, MANE}:
            raise SystemExit(f"{printed}: expected one row for each transcript, found {sorted(both)}")
        a, b = both[CLASSIC], both[MANE]
        name, remark = split_name(printed)
        rec = {"source_pmcid": "PMC8070780", "source_pmid": "33919865", "table": "Supplementary Table S2",
               "row_order": n, "variant_printed": printed, "variant": name, "remark_printed": remark}
        rec.update({short: a[long] for long, short in KEEP.items()})
        rec["hgvsc_mane_printed"] = b["HGVSc"]
        rec["hgvsp_mane_printed"] = b["HGVSp"]
        rec["acmg_class_printed_mane_row"] = b["ACMG Classification (class)"]
        rec["criteria_printed_mane_row"] = b["Pathogenic ACMG criteria"]
        out.append(rec)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]), lineterminator="\n")
        w.writeheader(); w.writerows(out)
    print(f"wrote {OUT}: {len(out)} variants")


if __name__ == "__main__":
    main()

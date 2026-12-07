"""Extract the minigene splicing table of Morbidoni et al. 2021 (Cancers 13:999, PMID 33673681, PMC7957615).

Usage: python -m nf1study.extract_minigene [pmc_fulltext.json] [out_dir]
Tables 2 and 3 of the paper: 29 NF1 variants, each tested in a hybrid minigene splicing assay.
The laboratory result is kept word for word; 'minigene_splice_change' is 'no' only where the
table says "No". Nothing is inferred and every row keeps its table and row order.
"""
import csv
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "data" / "sources" / "PMC7957615_fulltext.json"
OUT = ROOT / "data" / "extracted" / "morbidoni2021_minigene.csv"
COLUMNS = ["source_pmcid", "source_pmid", "table", "row_order", "patient_id", "group_reported", "genomic_reported",
           "dna_change", "rna_change_reported", "protein_change", "location_reported", "type_reported",
           "minigene_result", "minigene_splice_change", "acmg_class_reported"]


def clean(s):
    return re.sub(r"\s+", " ", re.sub(r"\^\d+\^", "", s or "")).strip()


def table_lines(text, label):
    i = text.find(label)
    nxt = re.search(r"\n[a-z]+-\d+-\d+-t\d{3}_Table \d+", text[i + len(label):])
    return text[i: i + len(label) + (nxt.start() if nxt else len(text))].split("\n")


def rows_from(text):
    out = []
    for no, start_group in ((2, "Benign variant"), (3, "")):
        group, order = start_group, 0
        for ln in table_lines(text, f"cancers-13-00999-t00{no}_Table {no}"):
            c = ln.split("\t")
            if len(c) != 14 or clean(c[0]) == "Genomic Coordinate":
                continue
            if not clean(c[1]):                       # a sub-heading row: 'Canonical variants', 'Non-canonical variants'
                group = clean(c[0]).rstrip("s")
                continue
            order += 1
            result = clean(c[12])
            out.append({
                "source_pmcid": "PMC7957615", "source_pmid": "33673681", "table": f"Table {no}", "row_order": order,
                "patient_id": "", "group_reported": group, "genomic_reported": clean(c[0]),
                "dna_change": clean(c[1]), "rna_change_reported": clean(c[2]), "protein_change": clean(c[3]),
                "location_reported": clean(c[4]), "type_reported": group,
                "minigene_result": result, "minigene_splice_change": "no" if result == "No" else "yes",
                "acmg_class_reported": clean(c[13]),
            })
    return out


def main(src=SOURCE, out=OUT):
    text = json.load(open(src))["articles"][0]["full_text"]
    rows = rows_from(text)
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS); w.writeheader(); w.writerows(rows)
    print(f"{Path(out).name}: {len(rows)} variants")
    return rows


if __name__ == "__main__":
    main(*sys.argv[1:3])

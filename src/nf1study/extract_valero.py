"""Patient-level rows from Valero et al. 2011 (J Mol Diagn 13:113-122, doi 10.1016/j.jmoldx.2010.09.002).

Two tables, 93 patients with a mutation in all, every one studied at RNA level:
  Table 2              53 of 56 patients of the validation set, read from the text of the article PDF
  Supplementary table  40 further patients, read from the supplementary PDF (columns kept by pdftotext -layout)

The article text was produced by a PDF reader, so Table 2 arrives as one run of text. Rows are cut at the
line number + case label, and the DNA, RNA and protein names are picked out by their prefixes
(c., r., p.). Nothing is corrected by hand: a row whose fields cannot be picked out cleanly is marked
in 'parse_flag' and left for a person to check against the PDF.

Numbering: the paper names NM_000267.2 and uses legacy exon labels (E10b, E23-1, ...). The c. names are
on the classic transcript, the one this project uses by default.

Run from the project folder:  python -m nf1study.extract_valero
"""
import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
MAIN = ROOT / "data" / "sources" / "valero2011_main_text.txt"
SUPP = ROOT / "data" / "sources" / "valero2011_supplementary_table.txt"
OUT = ROOT / "data" / "extracted" / "valero2011_tables.csv"
COLS = ["source_pmcid", "source_pmid", "source_doi", "table", "row_order", "patient_id", "mlpa", "location_reported",
        "dna_change", "rna_change_reported", "protein_change", "type_reported", "reference_reported", "parse_flag"]
PROV = {"source_pmcid": "PMC3128626", "source_pmid": "", "source_doi": "10.1016/j.jmoldx.2010.09.002"}
CLASSES = r"(?:NS/SP|MS/SP\??|DEL/IN|EDUP|ED|MD|MS|NS|SP|D)"


def tidy(s):
    # the PDF reader renders ">" as U+2B0E and "+" as U+2AF9; dashes come in three forms
    for code, plain in ((0x2B0E, ">"), (0x2AF9, "+"), (0x2AFA, "+"), (0x2013, "-"), (0x2014, "-")):
        s = s.replace(chr(code), plain)
    s = s.replace("\\", "")
    s = re.sub(r"\s*\+\s*", "+", s)
    return re.sub(r"\s+", " ", s).strip()


def table2(text):
    start = text.index("Table 2. Summary of Mutations Identified")
    end = text.index("DHPLC, denaturing high performance liquid chromatography", start)
    body = tidy(text[start:end])
    body = body[body.index("1 NF343.3"):]
    marks = list(re.finditer(r"(?:(?<= )|^)(\d{1,2}) (NF\d{3}\.[\d/]+) ", body))
    rows = []
    for i, m in enumerate(marks):
        chunk = body[m.end():marks[i + 1].start() if i + 1 < len(marks) else len(body)].strip()
        flag = []
        ref = re.search(r"\b(Novel|HGMD)\b", chunk)
        cls = re.search(rf"(?<= )({CLASSES})(?= )", " " + chunk + " ")
        r_m = re.search(r"r\.\[.*?\]|r\.\S+(?: \d+_\d+-\d+)?", chunk)
        p_m = re.search(r"(?<![A-Za-z])p\.\[.*?\]|(?<![A-Za-z])p\.?[A-Z][a-z]{2}\d\S*|(?<![A-Za-z])p\.0\??", chunk)
        if "Deletion" in chunk.split(" r.")[0] and "c." not in chunk:
            dna = "whole gene deletion"
        else:
            c_m = re.search(r"c\.\S+", chunk)
            dna = c_m.group(0) if c_m else "?"
            if not c_m:
                flag.append("no DNA name given in the paper")
        rna = r_m.group(0) if r_m else ""
        if rna.endswith("+") or re.search(r"ins\d+$", rna):
            flag.append("RNA name broken across lines in the PDF text")
        if not (r_m and p_m and cls and ref):
            flag.append("field not found")
        loc = re.search(r"\b([EI]\d+[a-c]?(?:-\d)?|I27b-E48)\b", chunk.split(" c.")[0] if " c." in chunk else chunk)
        mlpa = chunk.split(" ")[0]
        rows.append(dict(PROV, table="Table 2", row_order=int(m.group(1)), patient_id=m.group(2),
                         mlpa="" if mlpa == "-" else mlpa, location_reported=loc.group(1) if loc else "",
                         dna_change=dna, rna_change_reported=rna, protein_change=p_m.group(0) if p_m else "",
                         type_reported=cls.group(1) if cls else "", reference_reported=ref.group(1) if ref else "",
                         parse_flag="; ".join(flag)))
    return rows


def supplementary(text):
    lines = text.splitlines()
    head = next(l for l in lines if l.startswith("PATIENT"))
    names = ["PATIENT", "MLPA", "DHPLC", "POSITION", "MUTATION", "mRNA level", "Protein level", "CLASS", "COMMENT"]
    starts = [head.index(n) for n in names]
    rows, n = [], 0
    for l in lines:
        if not re.match(r"NF\d{3}\.", l):
            continue
        n += 1
        l = l.ljust(starts[-1] + 12)
        cells = []
        for i, s in enumerate(starts):       # a cell may start a little left of its header: cut at the last gap before it
            e = starts[i + 1] if i + 1 < len(starts) else len(l)
            cells.append(l[s:e])
        # realign on runs of two or more spaces, which is how pdftotext separates columns
        parts = re.split(r"\s{2,}", l.strip())
        pid = parts[0]
        dna = next((p for p in parts if p.startswith("c.") or "deletion" in p), "?")
        rna = next((p for p in parts if p.startswith("r.")), "")
        prot = next((p for p in parts if p.startswith("p.")), "")
        cls = next((p for p in parts if re.fullmatch(CLASSES, p)), "")
        ref = next((p for p in parts if p in ("new", "HGMD")), "")
        loc = next((p for p in parts if re.fullmatch(r"[EI]\d+[a-c]?(?:-\d)?", p)), "")
        mlpa = cells[1].strip()
        flag = []
        if dna == "deletion":
            dna = "whole gene deletion"
        if dna.startswith("?"):
            flag.append("DNA breakpoints not given in the paper")
        if not (rna and prot and cls):
            flag.append("field not found")
        rows.append(dict(PROV, table="Supplementary table", row_order=n, patient_id=pid, mlpa="" if mlpa == "-" else mlpa,
                         location_reported=loc, dna_change=tidy(dna), rna_change_reported=tidy(rna), protein_change=prot,
                         type_reported=cls, reference_reported=ref, parse_flag="; ".join(flag)))
    return rows


def extract():
    return table2(MAIN.read_text()) + supplementary(SUPP.read_text())


def main():
    rows = extract()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS); w.writeheader(); w.writerows(rows)
    print(f"wrote {OUT}: {len(rows)} rows; flagged: {sum(1 for r in rows if r['parse_flag'])}")


if __name__ == "__main__":
    main()

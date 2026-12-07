"""Douben et al. 2023 (Hum Mutat 2023:9628049, PMID 40225167, PMC11918873), supplementary tables S1-S3.

Reads the authors' supplement (a Word file the user downloaded from the journal) and writes
  data/extracted/douben2023full_nf1.csv           Table S2: 73 rows, NF1 functional assays
  data/extracted/douben2023full_nf1_splicing.csv  Table S1: 38 rows, NF1 splicing (exon trap and patient RNA)
  data/extracted/douben2023full_spred1.csv        Table S3: 5 rows, SPRED1 functional assays
Every value is copied from the tables. The yes/no labels are computed from the printed numbers with
the criterion the table captions state: a reduction with P < 0.05 is "significant"; more than 50%
is the strong grade, less than 50% the partial grade. The authors' own red/orange text colour is kept
beside each computed grade; the two agree in 215 of 219 cells of Table S2.

Needs python-docx only when the extraction is re-run:  python -m nf1study.extract_douben2023full
"""
import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "data" / "sources" / "douben2023full_supplement.docx"
OUT = ROOT / "data" / "extracted"
BASE = {"source_pmcid": "PMC11918873", "source_pmid": "40225167", "source_doi": "10.1155/2023/9628049"}
CONSTRUCT = {"§": "NF p.420ins10", "¶": "NF V5-p.1180_1504-V5 (GAP domain only)"}


def cells(row):
    out, prev = [], None
    for c in row.cells:
        if c._tc is prev:
            continue
        prev = c._tc
        out.append(re.sub(r"\s+", " ", c.text).strip())
    return out


def number_and_p(text):
    """'0.290 (2.82 x 10-6)' -> (0.29, 2.82e-06). The exponent sign is printed as a hyphen."""
    m = re.match(r"\s*([\d.]+)\s*/?\s*\(([^)]*)\)", text or "")
    if not m:
        return None, None
    p = m.group(2).replace(" ", "")
    e = re.match(r"([\d.]+)x10-?(\d+)", p)
    return float(m.group(1)), (float(f"{e.group(1)}e-{e.group(2)}") if e else float(p))


def grade(text):
    """Caption criterion: significant (P < 0.05) reduction; strong if more than 50%."""
    v, p = number_and_p(text)
    if v is None:
        return "not_tested" if "not tested" in (text or "") else ""
    if p < 0.05 and v < 1:
        return "lost_strong" if v < 0.5 else "lost_partial"
    return "kept"


def split_name(text):
    """'c.173T>C p.(Leu58Pro) §' -> ('c.173T>C', 'p.(Leu58Pro)', '§')."""
    mark = "".join(ch for ch in text if ch in CONSTRUCT)
    t = text.replace("§", "").replace("¶", "").strip()
    t = re.sub(r"\s*\((?:exon|intron)[^)]*\)\s*$", "", t)
    dna = " + ".join(re.findall(r"c\.\s*[^\s,]+(?:\s*[ACGT>]+)?", re.sub(r"p\.\s*\([^)]*\)|p\.\(=\)", "", t))).strip() or t
    prot = " + ".join(re.findall(r"p\.\s*\([^)]*\)", t))
    return re.sub(r"c\.\s+", "c.", dna), prot, mark


def kind(dna, prot):
    if "+" in dna and dna.count("c.") > 1:
        return "Two variants in cis"
    if "=" in prot:
        return "Synonymous"
    if re.search(r"del|ins|dup", dna):
        return "Insertion/deletion"
    if re.search(r"\d[+-]\d+[ACGT]>", dna):
        return "Intronic"
    return "Missense" if prot else "Other"


def colour(cell):
    """The authors mark significant reductions in red (more than 50%) or orange (less than 50%)."""
    cols = {str(run.font.color.rgb) for par in cell.paragraphs for run in par.runs
            if run.font.color is not None and run.font.color.rgb is not None} - {"000000"}
    if any(c in ("FF0000", "C00000") for c in cols):
        return "red"
    return "orange" if cols else "black"


def raw_cells(row):
    out, prev = [], None
    for c in row.cells:
        if c._tc is not prev:
            out.append(c)
        prev = c._tc
    return out


def write(name, rows):
    with open(OUT / name, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader(); w.writerows(rows)
    print(f"wrote {name}: {len(rows)} rows")


def main():
    import docx
    t1, t2, t3 = docx.Document(SOURCE).tables
    s1 = []
    for n, r in enumerate(t1.rows[1:], 1):
        c = cells(r)
        other_tx = c[0].startswith("[NM_001042492")
        dna, prot, _ = split_name(re.sub(r"^\[NM_[\d.]+\]\s*", "", c[0]))
        effect = lambda x: "" if x in ("not done", "") else ("no" if re.fullmatch(r"no(t)? effect", x) else "yes")  # noqa: E731
        vitro, patient = effect(c[2]), effect(c[3])
        s1.append(dict(BASE, table="Supplementary Table S1", row_order=n, patient_id="",
                       dna_change="" if other_tx else dna, dna_change_printed=c[0], transcript_reported="NM_001042492.2" if other_tx else "NM_000267.3",
                       protein_change=prot, type_reported=kind(dna, prot), in_silico_reported=c[1], exon_trap_result=c[2],
                       rna_change_reported=c[3], splice_defect_type=c[4], classification_reported=c[5],
                       exon_trap_splice_change=vitro, patient_rna_splice_change=patient,
                       splice_change=("" if {vitro, patient} == {"yes", "no"} else "yes" if "yes" in (vitro, patient) else "no" if "no" in (vitro, patient) else ""),
                       assays_disagree="yes" if {vitro, patient} == {"yes", "no"} else ""))
    s2 = []
    for n, r in enumerate(t2.rows[1:], 1):
        c = cells(r)
        dna, prot, mark = split_name(c[0])
        gap, coip, expr = number_and_p(c[2]), number_and_p(c[3]), number_and_p(c[4])
        s2.append(dict(BASE, table="Supplementary Table S2", row_order=n, patient_id="", dna_change=dna, dna_change_printed=c[0],
                       transcript_reported="NM_000267.3", protein_change=prot, type_reported=kind(dna, prot),
                       construct=CONSTRUCT.get(mark, "NF p.2069myc"), classification_before=c[1],
                       ras_gap_printed=c[2], ras_gap_rel=gap[0], ras_gap_p=gap[1], ras_gap_grade=grade(c[2]),
                       spred1_coip_printed=c[3], spred1_coip_rel=coip[0], spred1_coip_p=coip[1], spred1_binding_grade=grade(c[3]),
                       expression_printed=c[4], expression_rel=expr[0], expression_p=expr[1], expression_grade=grade(c[4]),
                       gnomad_clinvar_printed=c[5], classification_reported=c[6],
                       authors_colour_gap=colour(raw_cells(r)[2]), authors_colour_coip=colour(raw_cells(r)[3]),
                       authors_colour_expression=colour(raw_cells(r)[4])))
    s3 = []
    for n, r in enumerate(t3.rows[1:], 1):
        c = cells(r)
        dna, prot, _ = split_name(c[0])
        coip = number_and_p(c[2])
        s3.append(dict(BASE, table="Supplementary Table S3", row_order=n, gene="SPRED1", dna_change=dna, dna_change_printed=c[0],
                       transcript_reported="NM_152594.2", protein_change=prot, classification_before=c[1],
                       nf_coip_printed=c[2], nf_coip_rel=coip[0], nf_coip_p=coip[1], nf_binding_grade=grade(c[2]),
                       spred1_ip_printed=c[3], spred1_expression_printed=c[4], gnomad_clinvar_printed=c[5], classification_reported=c[6]))
    write("douben2023full_nf1_splicing.csv", s1)
    write("douben2023full_nf1.csv", s2)
    write("douben2023full_spred1.csv", s3)


if __name__ == "__main__":
    main()

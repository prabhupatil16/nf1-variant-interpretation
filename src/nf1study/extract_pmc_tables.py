"""Extract patient-level variant tables from PubMed Central full text (tab-separated tables).

Usage: python extract_pmc_tables.py <pmc_fulltext.json> <out_dir>
Every output row keeps its provenance: PMCID, PMID, table number and row order.
Nothing is inferred: empty cells stay empty; relatives inherit the family variant only
through the explicit 'inherits_family_variant' flag.
"""
import csv, json, re, sys
from pathlib import Path

HGVS_C = re.compile(r"^c\.")

def table_lines(text, label):
    """Lines of one table: from its label line to the next table label or end."""
    i = text.find(label)
    if i < 0:
        return []
    nxt = re.search(r"\n[a-z]+-\d+-\d+-t\d{3}_Table \d+", text[i + len(label):])
    block = text[i: i + len(label) + (nxt.start() if nxt else len(text))]
    return block.split("\n")

def clean(s):
    return re.sub(r"\s+", " ", s or "").strip()

def paterra(text, table_no, kind):
    """kind: 'family' (Table 3) or 'case' (Tables 4 and 5)."""
    rows, cur = [], None
    lines = table_lines(text, f"cancers-15-00059-t00{table_no}_Table {table_no}")
    order = 0
    for ln in lines:
        cells = ln.split("\t")
        if len(cells) < 9:
            continue
        if kind == "family":
            fam, pid, subj, pheno, dna, rna, prot, vtype, trunc, exon, tert, dom = (cells + [""] * 12)[:12]
        else:
            fam = ""
            n, pid, pheno, dna, rna, prot, vtype, trunc, exon, tert, dom = (cells + [""] * 11)[:11]
            subj = "Proband"
        if clean(pid) == "ID Code" or clean(dna) == "DNA Change" or clean(exon) == "Intron":
            continue  # header lines
        if not clean(pid) and not clean(dna):
            continue  # empty spacer line
        order += 1
        if kind == "family" and clean(fam):
            cur_family = clean(fam)
        if clean(pid):  # a new person
            person = dict(patient_id=clean(pid), family=(cur_family if kind == "family" else ""),
                          subject=clean(subj), phenotype=clean(pheno))
            cur = person
        elif cur is None:
            continue
        rows.append(dict(source_pmcid="PMC9817775", source_pmid="36612057", table=f"Table {table_no}",
                         row_order=order, patient_id=cur["patient_id"], family=cur["family"],
                         subject=cur["subject"], phenotype=cur["phenotype"],
                         dna_change=clean(dna), rna_change_reported=clean(rna), protein_change=clean(prot),
                         type_reported=clean(vtype), truncating_reported=clean(trunc),
                         exon_intron=clean(exon), tertile=clean(tert), domain_reported=clean(dom),
                         inherits_family_variant="yes" if (kind == "family" and not clean(dna)) else "no"))
    return rows

def napolitano(text):
    rows, order = [], 0
    for ln in table_lines(text, "genes-13-01130-t001_Table 1"):
        cells = ln.split("\t")
        if len(cells) < 6 or not re.match(r"^NF_\d+", cells[0].strip()):
            continue
        pid, grp, dna, prot, exon, mtype, cs, ref, fh, db, pd = (cells + [""] * 11)[:11]
        order += 1
        rows.append(dict(source_pmcid="PMC9316015", source_pmid="35885913", table="Table 1", row_order=order,
                         patient_id=clean(pid), clinical_group=clean(grp), dna_change=clean(dna),
                         protein_change=clean(prot), exon_intron=clean(exon), type_reported=clean(mtype),
                         classification_reported=clean(cs), family_history=clean(fh), domain_reported=clean(pd)))
    return rows

def write(rows, path):
    if not rows:
        return
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

def main(src, out):
    out = Path(out); out.mkdir(parents=True, exist_ok=True)
    arts = {a["identifiers"]["pmcid"]: a["full_text"] for a in json.load(open(src))["articles"]}
    res = {}
    if "PMC9817775" in arts:
        t = arts["PMC9817775"]
        res["paterra2022_table3_families.csv"] = paterra(t, 3, "family")
        res["paterra2022_table4_snf.csv"] = paterra(t, 4, "case")
        res["paterra2022_table5_classical.csv"] = paterra(t, 5, "case")
    if "PMC9316015" in arts:
        res["napolitano2022_table1.csv"] = napolitano(arts["PMC9316015"])
    for name, rows in res.items():
        write(rows, out / name)
        people = {(r.get("family", ""), r["patient_id"]) for r in rows}
        print(f"{name}: {len(rows)} rows, {len(people)} people")
    return res

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])

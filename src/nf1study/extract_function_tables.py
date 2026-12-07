"""Lab-measured protein function for NF1 variants, extracted from three published studies.

  Thomas 2012   Hum Mutat, PMID 22807134, doi 10.1002/humu.22162   Table 1: 15 GAP-domain missense variants + 2 controls,
                                                                   Ras ELISA on a GAP-domain construct (NM_000267)
  Long 2022     Hum Mutat, PMID 34694046, doi 10.1002/humu.24290   Table 1: 29 variants in a full-length MOUSE Nf1 cDNA
                                                                   (isoform 2), named on human NM_000267.3
  Douben 2023   Hum Mutat, PMID 40225167, doi 10.1155/2023/9628049 variants NAMED IN THE MAIN TEXT only; the full
                                                                   per-variant table is Supplementary Table S2, not retrieved

Sources on disk (data/sources/): the Thomas and Long tables as returned by the Wiley Scholar Gateway
full-text search, and for Douben a file of sentences copied word for word from the PMC full text.
Nothing is typed from memory. 'function_lost' is each paper's own call, with its criterion quoted:

  Thomas   'Pathogenic' / 'Nonpathogenic' in the column "Results of Ras ELISA assay"
  Long     yes when the paper marks the GTP-Ras level as significantly worse than wild type (a p value in Table 1);
           'intermediate' when GTP-Ras is not significantly worse but neurofibromin is below 50% of wild type
           (this second rule is ours, built on the paper's own columns, to keep low-protein variants apart)
  Douben   the label attached to the quoted sentence

A lost function in one assay is not the same as pathogenic, and a kept function is not the same as benign.

Run:  python -m nf1study.extract_function_tables
"""
import csv
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "data" / "sources"
OUT = ROOT / "data" / "extracted"
COLUMNS = ["source_pmcid", "source_pmid", "source_doi", "table", "row_order", "patient_id", "dna_change",
           "transcript_reported", "protein_change", "type_reported", "group_reported", "assay",
           "functional_result", "function_lost", "criterion", "notes"]
ONE = dict(zip("ARNDCQEGHILKMFPSTWYV", "Ala Arg Asn Asp Cys Gln Glu Gly His Ile Leu Lys Met Phe Pro Ser Thr Trp Tyr Val".split()))


def passages(name):
    d = json.loads(json.load(open(SRC / name))[0]["text"])
    return d["results"]


def first_table(results, doi, must_contain):
    """Rows of the first markdown table from this article that contains the given text."""
    for r in sorted(results, key=lambda r: r["chunk_index"]):
        if r["doi"] != doi:
            continue
        for block in re.findall(r"(?:^\|.*\n?)+", r["text"], flags=re.M):
            if must_contain in block:
                return [[c.strip() for c in ln.strip().strip("|").split("|")] for ln in block.strip().split("\n")]
    raise ValueError(f"table with {must_contain!r} not found for {doi}")


def three(p):
    """'R1204G' -> 'p.Arg1204Gly', 'R192X' -> 'p.Arg192Ter', 'DelM992' -> 'p.Met992del'."""
    p = p.replace("p.", "").strip()
    m = re.fullmatch(r"([A-Z])(\d+)([A-Z*])", p)
    if m:
        return f"p.{ONE[m.group(1)]}{m.group(2)}{'Ter' if m.group(3) in 'X*' else ONE[m.group(3)]}"
    m = re.fullmatch(r"Del([A-Z])(\d+)", p)
    return f"p.{ONE[m.group(1)]}{m.group(2)}del" if m else p


def thomas():
    rows = first_table(passages("function_thomas2012_passages.json"), "10.1002/humu.22162", "c.3610C>G")
    out = []
    for c in rows:
        if not c[0].startswith("c."):
            continue
        control = "CONTROL" in c[1]
        call = re.sub(r"\^\*\^", "", c[2]).split("(")[0].strip()
        out.append({
            "source_pmcid": "", "source_pmid": "22807134", "source_doi": "10.1002/humu.22162", "table": "Table 1",
            "row_order": len(out) + 1, "patient_id": "", "dna_change": c[0], "transcript_reported": "NM_000267",
            "protein_change": three(c[1].replace("(CONTROL)", "")), "type_reported": "Missense",
            "group_reported": "positive control" if control else "study variant",
            "assay": "Ras ELISA, GAP-related domain construct",
            "functional_result": c[2], "function_lost": {"Pathogenic": "yes", "Nonpathogenic": "no"}[call],
            "criterion": "paper's column 'Results of Ras ELISA assay': Pathogenic = activated Ras significantly above wild type",
            "notes": "p values lost their exponent signs in the retrieved text; the call word is intact",
        })
    return out


def long2022():
    rows = first_table(passages("function_long2022_wallis2018_passages.json"), "10.1002/humu.24290", "c.3980A>G")
    out, group = [], ""
    for c in rows:
        if len(c) < 5:
            continue
        if not c[0].replace(" ", "").startswith("c."):
            if c[0] and not c[1] and c[0] not in ("EV", "WT", "DNA", "---") and not set(c[0]) <= set("-"):
                group = c[0]
            continue
        nf1, ras, p = c[2], c[3], c[4]
        if p:
            lost = "yes"
        elif nf1.isdigit() and int(nf1) < 50:
            lost = "intermediate"
        else:
            lost = "no"
        dna = re.sub(r"\s+", "", c[0])
        prot = three(c[1])
        kind = "Nonsense" if prot.endswith("Ter") else "In-frame deletion" if prot.endswith("del") else "Missense"
        note = "mouse Nf1 cDNA (isoform 2) carrying the human variant"
        m, pm = re.match(r"c\.(\d+)", dna), re.search(r"(\d+)", prot)
        if m and pm and kind != "In-frame deletion" and (int(m.group(1)) + 2) // 3 != int(pm.group(1)):
            note += f"; DNA and protein names disagree in the source ({dna} is codon {(int(m.group(1)) + 2) // 3})"
        out.append({
            "source_pmcid": "", "source_pmid": "34694046", "source_doi": "10.1002/humu.24290", "table": "Table 1",
            "row_order": len(out) + 1, "patient_id": "", "dna_change": dna, "transcript_reported": "NM_000267.3",
            "protein_change": prot, "type_reported": kind, "group_reported": group,
            "assay": "GTP-Ras ELISA and neurofibromin level, full-length mouse Nf1 cDNA in NF1-null HEK293",
            "functional_result": f"neurofibromin {nf1}% of wild type; GTP-Ras {ras}% of empty vector (wild type 52%)"
                                 + (f"; p {p} vs wild type" if p else "; not significantly different from wild type"),
            "function_lost": lost,
            "criterion": "paper: 'statistically significant impaired ability to inhibit GTP-Ras levels' (p value in Table 1); "
                         "ours: 'intermediate' if not significant but neurofibromin below 50% of wild type",
            "notes": note,
        })
    return out


def douben():
    out, seen = [], {}
    with open(SRC / "function_douben2023_quoted_sentences.tsv", newline="") as f:
        for i, r in enumerate(csv.reader(f, delimiter="\t")):
            if i == 0:
                continue
            label, assay, sentence = r
            only = re.search(r"\[label applies to (p\.\w+) only\]|\[second half of the sentence above: (p\.\w+)\]", sentence)
            body = sentence.split("[label applies")[0].split("[second half")[0].split("[with:]")[0]
            names = [only.group(1) or only.group(2)] if only else \
                re.findall(r"(?<![A-Za-z])(?:p\.\s?\(?)?([A-Z][a-z]{2}\d+(?:[A-Z][a-z]{2}|del))", body)
            if label == "yes" and "lacked RAS GAP activity" in body and not only:
                names = ["Arg1276Gly", "Gly1277Arg"]
            for n in names:
                n = "p." + n.replace("p.", "")
                if "SPRED1 " + n in body or n == "p.Val44Asp":
                    continue
                dna = {"p.Gly1277Arg": "c.3829G>C", "p.Asp1217Glu": "c.3651T>A", "p.Arg1276Gly": "c.3826C>G"}.get(n, "")
                row = {
                    "source_pmcid": "PMC11918873", "source_pmid": "40225167", "source_doi": "10.1155/2023/9628049",
                    "table": "main text", "row_order": 0, "patient_id": "", "dna_change": dna,
                    "transcript_reported": "NM_000267.3", "protein_change": n,
                    "type_reported": "In-frame deletion" if n.endswith("del") else "Missense", "group_reported": "named in main text",
                    "assay": assay, "functional_result": body.strip(), "function_lost": label,
                    "criterion": "paper: more than 50% reduction (P < 0.05) in RAS GAP activity or in NF-SPRED1 co-immunoprecipitation",
                    "notes": "" if dna else "protein name only in the main text; the DNA name is in Supplementary Table S2",
                }
                if n in seen:                       # a 'yes' in any assay outranks a 'no' in another (paper's own logic)
                    old = seen[n]
                    if old["function_lost"] != "yes" and label == "yes":
                        row["row_order"] = old["row_order"]; out[out.index(old)] = row; seen[n] = row
                    continue
                row["row_order"] = len(out) + 1
                out.append(row); seen[n] = row
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    counts = {}
    for name, rows in (("function_thomas2012.csv", thomas()), ("function_long2022.csv", long2022()),
                       ("function_douben2023.csv", douben())):
        with open(OUT / name, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=COLUMNS, lineterminator="\n")
            w.writeheader(); w.writerows(rows)
        counts[name] = len(rows)
    print(counts)
    return counts


if __name__ == "__main__":
    main()

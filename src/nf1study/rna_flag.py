"""Flag for RNA testing at NF1 exon edges (version 0.3).

The study behind this tool found that at exon edges the ClinGen NF1 panel's splicing rule leaves many
RNA-proven splicing defects without a pathogenic code, and that Pangolin at 0.2 recovers most of them.
Pangolin also flags about one in ten exon-edge variants seen in two or more gnomAD people, which is too
often for an evidence code but suits a recommendation to test RNA. So the flag never adds points.

Exon edge, as in the study: the three exonic letters at each exon boundary, intron +3 to +8 and -3 to -17
(Ensembl's splice-region terms), on the classic 57-exon NF1 structure (NM_000267.3). Pangolin cannot run
in a browser, so every possible single-letter change at these positions (4,536) was scored once and is
shipped as resources/pangolin_exon_edge.csv. Insertions and deletions are not in the table.
"""
import csv
import io
from pathlib import Path

PANGOLIN_FLAG = 0.2
TABLE_FILE = Path(__file__).resolve().parent / "resources" / "pangolin_exon_edge.csv"
_TABLE = None


def load_table(text=None):
    """{'17-31095367-C-A': score}. Reads the shipped file when no text is given; {} if it is missing."""
    if text is None:
        if not TABLE_FILE.exists():
            return {}
        text = TABLE_FILE.read_text()
    out = {}
    for r in csv.DictReader(io.StringIO(text)):
        try:
            out[r["key"]] = float(r["pangolin"])
        except (KeyError, TypeError, ValueError):
            continue
    return out


def set_table(text):
    global _TABLE
    _TABLE = load_table(text)
    return len(_TABLE)


def default_table():
    global _TABLE
    if _TABLE is None:
        _TABLE = load_table()
    return _TABLE


def key(row):
    """'17-31095367-C-A' for a single-letter change on GRCh38, else None."""
    alleles = str(row.get("alleles") or "")
    parts = alleles.split("/")
    if len(parts) != 2 or len(parts[0]) != 1 or len(parts[1]) != 1 or "-" in parts:
        return None
    if str(row.get("start")) != str(row.get("end")) and row.get("end") not in (None, ""):
        return None
    return f"{row.get('chrom')}-{row.get('start')}-{parts[0]}-{parts[1]}"


def assess(row, splice_code, has_pvs1, table=None):
    """{'status', 'pangolin', 'text'}. status: flag, no_flag, not_needed, not_exon_edge, not_available."""
    table = default_table() if table is None else table
    if has_pvs1:
        return {"status": "not_needed", "pangolin": None, "text": ""}
    if not table:
        return {"status": "not_available", "pangolin": None,
                "text": "The Pangolin exon-edge table is not installed in this copy of the tool."}
    k = key(row)
    if k is None or k not in table:
        return {"status": "not_exon_edge", "pangolin": None, "text": ""}
    score = table[k]
    if splice_code == "PP3":
        return {"status": "not_needed", "pangolin": score,
                "text": f"Pangolin {score:.2f}. The splicing code PP3 already applies."}
    if score >= PANGOLIN_FLAG:
        return {"status": "flag", "pangolin": score,
                "text": (f"Pangolin {score:.2f} (0.2 or more) at an exon edge, without a splicing PP3. "
                         "An RNA study (patient RNA or a minigene) is recommended: in the study behind this tool, "
                         "such variants were often real splicing defects. This is a recommendation, not an evidence code.")}
    return {"status": "no_flag", "pangolin": score,
            "text": f"Pangolin {score:.2f} (below 0.2) at an exon edge: no RNA flag."}

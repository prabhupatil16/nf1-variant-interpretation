"""Source-verified neurofibromin regions for lipid and membrane binding (annotation only).

    regions_for(1771)  ->  the rows of data/annotations/neurofibromin_regions.csv that cover MANE residue 1771

Every row carries the paper it comes from. A variant lying in a binding region is NOT evidence that
binding is lost; the report text must say "lies in", never "disrupts".
Numbering: the source papers use the classic protein (2818 amino acids). The MANE position is the
classic one plus 21 from residue 1371 onwards (hgvs_tools.clin_to_mane_p).
"""
import csv
from pathlib import Path

FILE = Path(__file__).resolve().parents[2] / "data" / "annotations" / "neurofibromin_regions.csv"


def load(path=FILE):
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        for k in ("start_classic", "end_classic", "start_mane", "end_mane"):
            r[k] = int(r[k])
    return rows


def regions_for(mane_residue, rows=None):
    rows = load() if rows is None else rows
    return [r for r in rows if r["start_mane"] <= int(mane_residue) <= r["end_mane"]]

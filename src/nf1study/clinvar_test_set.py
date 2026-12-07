"""Unseen test, pathogenic arm (plan: PLAN_UNSEEN_TEST.md).

NF1 single-letter variants that ClinVar lists as pathogenic and/or likely pathogenic for exactly this allele,
with no other classification for it. Same windows (MANE coding exons +/- 20 bases), same screening and
same saved lookups as benign_controls.py; only the selection differs. Rows have the benign-control columns.

Needs open internet (run on the Mac):   python -m nf1study.clinvar_test_set
"""
import csv
import json
import sys
from pathlib import Path

from . import benign_controls as bc

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "unseen"
PATHOGENIC_TERMS = {"pathogenic", "likely_pathogenic"}


def pathogenic_sources(af, terms):
    """Mirror of benign_controls.control_sources for the pathogenic arm."""
    return ["clinvar_pathogenic"] if terms and terms <= PATHOGENIC_TERMS else []


def run(gene="NF1", get_json=None, post=None, fetch=None, log=print):
    """benign_controls.run_gene with the pathogenic selection swapped in (restored afterwards)."""
    old = bc.control_sources
    bc.control_sources = pathogenic_sources
    try:
        return bc.run_gene(gene, get_json or bc._get_json, post or bc._post_screen, fetch, log)
    finally:
        bc.control_sources = old


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    try:
        rows, counts = run("NF1")
    except bc.ShapeError as e:
        print(f"STOPPED: the Ensembl service answered in an unexpected form: {e}")
        return 1
    if not rows:
        print("STOPPED: no pathogenic variants came back; nothing written.")
        return 1
    with open(OUT / "clinvar_pathogenic_NF1.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    kinds = {}
    for r in rows:
        kinds[r["kind"]] = kinds.get(r["kind"], 0) + 1
    counts["by_kind"] = kinds
    (OUT / "clinvar_pathogenic_counts.json").write_text(json.dumps(counts, indent=1))
    print(json.dumps(counts, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())

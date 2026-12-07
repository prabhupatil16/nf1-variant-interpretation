"""SPRED1 carry-over check (post hoc, small): the same lookups and the same written rules on a second gene.

Needs open internet for the first run:   python -m nf1study.spred1_panel
It looks up the 23 variants of data/panel/spred1_known_answer_panel.csv, stores the values in
data/panel/spred1_vep_lookups.csv and prints how many classes agree with the published truth.

What is NF1-specific in the rules and therefore not carried over here:
  the GAP-domain split of damaging missense (set to 0: one MISSENSE_DAMAGING group);
  the frequency limit of 1e-4, derived for NF1 (Legius syndrome is rarer, so the limit is lenient here);
  the structure table (7PGR is neurofibromin) and the protein length used in the report.
Twenty variants are known only by their protein name. The lookup service picks one DNA change that
gives that protein change, so their SpliceAI and gnomAD values belong to that one DNA change.
"""
import csv
import json
from pathlib import Path

from . import classify, vep_client

ROOT = Path(__file__).resolve().parents[2]
PANEL = ROOT / "data" / "panel" / "spred1_known_answer_panel.csv"
LOOKUPS = ROOT / "data" / "panel" / "spred1_vep_lookups.csv"
CACHE = ROOT / "data" / "cache" / "vep_spred1"
TX = "ENST00000299084"      # MANE Select, NM_152594.3, 444 amino acids (Ensembl lookup, 2026-12-06)


def flatten(record):
    t = next((x for x in record.get("transcript_consequences", []) if x.get("transcript_id", "").split(".")[0] == TX), {})
    old = (vep_client.CLIN_TX, vep_client.MANE_TX)
    vep_client.CLIN_TX = vep_client.MANE_TX = TX       # reuse the tested parser on the SPRED1 transcript
    try:
        flat = vep_client.flatten(record)
    finally:
        vep_client.CLIN_TX, vep_client.MANE_TX = old
    flat["in_rasgap_domain"] = 0
    return flat if t else {}


def score(rows, lookups):
    out = {"n": 0, "tools_ok": 0, "final_ok": 0, "misses": []}
    for p in rows:
        r = lookups.get(p["id"])
        if not r:
            continue
        got = classify.classify(r)
        out["n"] += 1
        tools, final = classify.CATEGORY[got["class_tools_only"]], classify.CATEGORY[got["class_final"]]
        out["tools_ok"] += tools == p["truth_category"]
        out["final_ok"] += final == p["truth_category"]
        if final != p["truth_category"]:
            out["misses"].append((p["id"], p["name_in_source"], p["truth_category"], got["class_final"], r.get("am_score")))
    return out


def main():
    rows = list(csv.DictReader(open(PANEL, newline="")))
    live = vep_client.fetch([p["lookup_name"] for p in rows], CACHE)
    flat_rows, failed = [], []
    for p in rows:
        rec = live[p["lookup_name"]]
        flat = {} if "error" in rec else flatten(rec)
        if not flat:
            failed.append((p["id"], p["lookup_name"], rec.get("error", "transcript not in answer")))
            continue
        flat_rows.append(dict(id=p["id"], **flat))
    if flat_rows:
        with open(LOOKUPS, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(flat_rows[0])); w.writeheader(); w.writerows(flat_rows)
    res = score(rows, {r["id"]: r for r in flat_rows})
    res["not_looked_up"] = failed
    print(json.dumps(res, indent=1))
    return res


if __name__ == "__main__":
    main()

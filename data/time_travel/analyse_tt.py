"""Analysis for PLAN_TIME_TRAVEL.md. Writes tt_summary.json, tt_scored.csv; prints tables."""
import csv, json, re, sys
from scipy.stats import beta
csv.field_size_limit(10 ** 8)
U = "/mnt/user-data/uploads/NF reasearch with calude. /nf1-variant-study/"
THREE = dict(Ala="A", Arg="R", Asn="N", Asp="D", Cys="C", Gln="Q", Glu="E", Gly="G", His="H", Ile="I", Leu="L", Lys="K", Met="M",
             Phe="F", Pro="P", Ser="S", Thr="T", Trp="W", Tyr="Y", Val="V")


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def ci(k, n):
    return None if n == 0 else [round(0.0 if k == 0 else float(beta.ppf(.025, k, n - k + 1)), 3), round(1.0 if k == n else float(beta.ppf(.975, k + 1, n - k)), 3)]


REV = {}
for r in csv.DictReader(open(U + "data/sources/revel/revel_v1.3_NF1_region_grch38.tsv"), delimiter="\t"):
    REV.setdefault((int(r["grch38_pos"]), r["ref"], r["alt"]), []).append((r["aaref"], r["aaalt"], float(r["REVEL"])))
SAI = {r["variant"]: r["spliceai_detail"] for r in csv.DictReader(open("tt_sai.csv"))}
PANG = {r["variant"]: num(r["pangolin"]) for r in csv.DictReader(open("tt_pang.csv"))}
AM = {}
for r in csv.DictReader(open("/home/claude/nf1/unseen/unseen_variants.csv")):
    if r["am_score"]:
        AM[r["name"]] = float(r["am_score"])


def revel(r):
    m = re.search(r"\(p\.([A-Z][a-z]{2})\d+([A-Z][a-z]{2})\)", r["name"])
    pos, ref, alt = int(r["start"]), *r["alleles"].split("/")
    if not m:
        return None
    wt, mu = THREE.get(m.group(1)), THREE.get(m.group(2))
    hits = [s for a, b, s in REV.get((pos, ref, alt), []) if a == wt and b == mu]
    return max(hits) if hits else None


def splice_code(r):
    if r["position"] == "canonical":
        return "PVS1"
    d = SAI.get(r["genomic"])
    try:
        ag, al, dg, dl = [float(x) for x in d.split("|")[:4]]
    except (AttributeError, ValueError):
        return "no_score"
    mx = max(ag, al, dg, dl)
    if (max(ag, dg) >= .4 and max(al, dl) >= .4) or mx >= .6:
        return "PP3"
    return "BP4" if mx < .18 else "no_code"


def missense_code(s):
    return "n/a" if s is None else ("PP3" if s >= .641 else ("BP4" if s <= .248 else "no_code"))


def combined(r):
    """Panel direction: any PP3 (splicing or missense) -> PP3; else BP4 only if every applicable code is BP4."""
    sc, mc = r["splice_code"], r["missense_code"]
    if "PVS1" in (sc,):
        return "PVS1"
    if "PP3" in (sc, mc):
        return "PP3"
    if r["kind"] == "missense":
        return "BP4" if sc == "BP4" and mc == "BP4" else "no_code"
    return "BP4" if sc == "BP4" else "no_code"


def tab(rows, key):
    out = {}
    for o in ("pathogenic", "benign"):
        s = [r for r in rows if r["outcome"] == o]
        c = {}
        for r in s:
            c[r[key]] = c.get(r[key], 0) + 1
        out[o] = {"n": len(s), "codes": c, "PP3": [c.get("PP3", 0), len(s), ci(c.get("PP3", 0), len(s))],
                  "BP4": [c.get("BP4", 0), len(s), ci(c.get("BP4", 0), len(s))]}
    return out


def main():
    rows = [r for r in csv.DictReader(open("tt_set.csv")) if r["status"] == "eligible" and r["outcome"] != "unresolved"]
    for r in rows:
        r["revel"] = revel(r) if r["kind"] == "missense" else None
        r["missense_code"] = missense_code(r["revel"]) if r["kind"] == "missense" else "n/a"
        r["splice_code"] = splice_code(r)
        r["pang"] = PANG.get(r["genomic"])
        r["pang_flag"] = r["position"] == "exon_edge" and r["pang"] is not None and r["pang"] >= .2
        r["am"] = AM.get(r["genomic"])
        r["panel_direction"] = combined(r)
        r["strong_review"] = any(s in r["now_review"] for s in ("expert panel", "multiple submitters", "practice guideline"))
    res = {}
    for win in ("2022-01", "2024-01"):
        s = [r for r in rows if r["window"] == win]
        o = {"n": {"pathogenic": sum(r["outcome"] == "pathogenic" for r in s), "benign": sum(r["outcome"] == "benign" for r in s)},
             "panel_direction_all": tab(s, "panel_direction"),
             "panel_direction_strong_review_only": tab([r for r in s if r["strong_review"]], "panel_direction"),
             "missense_revel": tab([r for r in s if r["kind"] == "missense"], "missense_code"),
             "splicing_non_missense": tab([r for r in s if r["kind"] != "missense"], "splice_code"),
             "exon_edge_splicing": tab([r for r in s if r["position"] == "exon_edge"], "splice_code")}
        for out in ("pathogenic", "benign"):
            e = [r for r in s if r["position"] == "exon_edge" and r["outcome"] == out and r["splice_code"] != "PP3"]
            o.setdefault("pangolin_flag_exon_edge_without_splice_PP3", {})[out] = [sum(r["pang_flag"] for r in e), len(e)]
        o["wrong_direction_examples"] = [{k: r[k] for k in ("name", "kind", "position", "now", "now_review", "splice_code", "missense_code", "revel", "pang")}
                                         for r in s if (r["outcome"] == "pathogenic" and r["panel_direction"] == "BP4") or
                                         (r["outcome"] == "benign" and r["panel_direction"] == "PP3")]
        o["alphamissense_available"] = sum(r["am"] is not None for r in s if r["kind"] == "missense")
        res[win] = o
    json.dump(res, open("tt_summary.json", "w"), indent=1)
    cols = ["window", "variation_id", "name", "classic", "genomic", "kind", "position", "then", "now", "now_review", "outcome",
            "splice_code", "missense_code", "revel", "pang", "pang_flag", "am", "panel_direction"]
    with open("tt_scored.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(cols); [w.writerow([r.get(c) for c in cols]) for r in rows]
    for win, o in res.items():
        print("==", win, o["n"])
        for k in ("panel_direction_all", "panel_direction_strong_review_only", "missense_revel", "splicing_non_missense", "exon_edge_splicing"):
            print(f"  {k:36s} P: {o[k]['pathogenic']['codes']}  B: {o[k]['benign']['codes']}")
        print("  pangolin flag at exon edge w/o splice PP3:", o["pangolin_flag_exon_edge_without_splice_PP3"])
        print("  wrong direction:", len(o["wrong_direction_examples"]), [(x["name"][:60], x["now"]) for x in o["wrong_direction_examples"]])
        print("  AlphaMissense available for missense:", o["alphamissense_available"])


main()

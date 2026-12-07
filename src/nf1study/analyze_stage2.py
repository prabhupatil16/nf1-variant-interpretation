"""Stage 2 analysis: the locked splicing holdout and the spinal arm.

Reads data/extracted/*.csv and data/scored/variants_scored.csv, prints a short summary and
writes data/scored/stage2_summary.json. No thresholds are chosen here: SpliceAI 0.5 and the
classes come from classify.py as frozen in STUDY_PLAN.md.

Run from the project folder:  python -m nf1study.analyze_stage2
"""
import collections
import csv
import json
import math
import re
from pathlib import Path

from . import classify, hgvs_tools

ROOT = Path(__file__).resolve().parents[2]
SPLICE_CUT = 0.5


def read(rel):
    with open(ROOT / rel, newline="") as f:
        return list(csv.DictReader(f))


def norm(s):
    return re.sub(r"\s+", "", s or "")


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def max_ds(row):
    vals = [fnum(row.get(k)) for k in ("ds_ag", "ds_al", "ds_dg", "ds_dl")]
    vals = [v for v in vals if v is not None]
    return max(vals) if vals else None


def exact_ci(k, n, alpha=0.05):
    """Clopper-Pearson interval by bisection."""
    if n == 0:
        return (None, None)

    def cdf(x, p):
        return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(0, x + 1))

    # lower bound: P(X >= k | p) = alpha/2, increasing in p
    if k == 0:
        low = 0.0
    else:
        lo, hi = 0.0, 1.0
        for _ in range(60):
            mid = (lo + hi) / 2
            if 1 - cdf(k - 1, mid) < alpha / 2:
                lo = mid
            else:
                hi = mid
        low = (lo + hi) / 2
    # upper bound: P(X <= k | p) = alpha/2, decreasing in p
    if k == n:
        high = 1.0
    else:
        lo, hi = 0.0, 1.0
        for _ in range(60):
            mid = (lo + hi) / 2
            if cdf(k, mid) > alpha / 2:
                lo = mid
            else:
                hi = mid
        high = (lo + hi) / 2
    return (round(low, 3), round(high, 3))


def fisher(a, b, c, d):
    n, r1, c1 = a + b + c + d, a + b, a + c

    def p(x):
        return math.comb(c1, x) * math.comb(n - c1, r1 - x) / math.comb(n, r1)

    p0 = p(a)
    return sum(p(x) for x in range(max(0, r1 + c1 - n), min(r1, c1) + 1) if p(x) <= p0 * (1 + 1e-9))


def rate(k, n):
    return {"k": k, "n": n, "value": round(k / n, 3) if n else None, "ci95": exact_ci(k, n)}


def main():
    scored = {}
    for r in read("data/scored/variants_scored.csv"):
        key = norm(r["dna_change_reported"])
        if key not in scored or (r.get("consequence") and not scored[key].get("consequence")):
            scored[key] = r
    panel = {norm(r["hgvs_c_clin"]) for r in read("data/panel/vep_lookups_2026-12-05.csv")}
    t3 = read("data/extracted/paterra2022_table3_families.csv")
    t4 = read("data/extracted/paterra2022_table4_snf.csv")
    t5 = read("data/extracted/paterra2022_table5_classical.csv")
    out = {"scored_variants": len(scored),
           "class_counts": dict(collections.Counter(r["class_final"] for r in scored.values()))}

    # ---- 1. splicing holdout: substitutions with a patient RNA result
    rna = {}
    for r in t3 + t4 + t5:
        k = norm(r["dna_change"])
        if k and k != "/" and r["rna_change_reported"]:
            rna.setdefault(k, r["rna_change_reported"])
    rows = []
    for k, v in rna.items():
        if "?" in v or v == "/" or not re.search(r"[ACGT]>[ACGT]$", k):
            continue
        # "r.spl" is the standard notation for "splicing affected, product not characterised",
        # so it counts as a splicing change. (Corrected 2026-12-05: the first pass read it as
        # "unchanged", which mislabelled canonical-site variants. No threshold was changed.)
        truth = bool(re.search(r"del|ins|dup|spl", v))
        if re.search(r"\d[+-][12][ACGT]>[ACGT]$", k):
            where = "canonical_site"
        elif re.search(r"\d[+-]\d+[ACGT]>", k):
            where = "other_intronic"
        else:
            where = "exonic"
        s = scored.get(k)
        ds = max_ds(s) if s else None
        rows.append({"variant": k, "rna": v, "truth_splice_change": truth, "where": where,
                     "max_ds": ds, "in_panel": k in panel})

    def confusion(sel, cut=SPLICE_CUT):
        sel = [r for r in sel if r["max_ds"] is not None]
        tp = sum(r["truth_splice_change"] and r["max_ds"] >= cut for r in sel)
        fn = sum(r["truth_splice_change"] and r["max_ds"] < cut for r in sel)
        tn = sum((not r["truth_splice_change"]) and r["max_ds"] < cut for r in sel)
        fp = sum((not r["truth_splice_change"]) and r["max_ds"] >= cut for r in sel)
        return {"n": len(sel), "tp": tp, "fn": fn, "tn": tn, "fp": fp,
                "sensitivity": rate(tp, tp + fn), "specificity": rate(tn, tn + fp)}

    out["splicing_holdout"] = {
        "variants_with_rna_result": len(rows),
        "truth_positive": sum(r["truth_splice_change"] for r in rows),
        "truth_negative": sum(not r["truth_splice_change"] for r in rows),
        "truth_negative_not_a_plain_substitution": sorted({r["rna"] for r in rows if not r["truth_splice_change"]
                                                           and not re.fullmatch(r"r\.\d+[acgu]\s*>\s*[acgu]", r["rna"])}),
        "not_scored": [r["variant"] for r in rows if r["max_ds"] is None],
        "all": confusion(rows),
        "excluding_panel_variants": confusion([r for r in rows if not r["in_panel"]]),
        "by_location": {w: confusion([r for r in rows if r["where"] == w])
                        for w in ("canonical_site", "other_intronic", "exonic")},
        "missed_splice_changes": [(r["variant"], r["rna"], r["max_ds"]) for r in rows
                                  if r["max_ds"] is not None and r["truth_splice_change"] and r["max_ds"] < SPLICE_CUT],
        "false_alarms": [(r["variant"], r["rna"], r["max_ds"]) for r in rows
                         if r["max_ds"] is not None and (not r["truth_splice_change"]) and r["max_ds"] >= SPLICE_CUT],
    }

    # Secondary read-out, added 2026-12-06 with tool version 0.2 and therefore post hoc: the same
    # holdout at SpliceAI 0.2, the threshold ClinGen recommends for the PP3 code (Walker 2023).
    # The threshold comes from that publication, not from these data, but the decision to report it
    # was taken after the misses at 0.5 were seen. The primary result stays the one at 0.5.
    out["splicing_holdout"]["secondary_threshold_0.2_post_hoc"] = {
        "all": confusion(rows, classify.SPLICEAI_LOW),
        "excluding_panel_variants": confusion([r for r in rows if not r["in_panel"]], classify.SPLICEAI_LOW),
        "by_location": {w: confusion([r for r in rows if r["where"] == w], classify.SPLICEAI_LOW)
                        for w in ("canonical_site", "other_intronic", "exonic")},
        "still_missed": [(r["variant"], r["rna"], r["max_ds"]) for r in rows
                         if r["max_ds"] is not None and r["truth_splice_change"] and r["max_ds"] < classify.SPLICEAI_LOW],
        "false_alarms": [(r["variant"], r["rna"], r["max_ds"]) for r in rows
                         if r["max_ds"] is not None and (not r["truth_splice_change"]) and r["max_ds"] >= classify.SPLICEAI_LOW],
        "scores_between_0.2_and_0.5": sorted([(r["variant"], r["truth_splice_change"], r["max_ds"]) for r in rows
                                              if r["max_ds"] is not None and classify.SPLICEAI_LOW <= r["max_ds"] < SPLICE_CUT]),
    }

    # ---- 2. spinal arm: one primary variant per unrelated proband
    def primary(table, key):
        first = {}
        for r in sorted(table, key=lambda r: int(r["row_order"])):
            k = key(r)
            if k not in first and r["dna_change"]:
                first[k] = r
        return list(first.values())

    snf = [r for r in primary(t4, lambda r: r["patient_id"]) if r["type_reported"] != "/"]
    snf += primary([r for r in t3 if r["subject"].startswith("Proband")], lambda r: r["family"])
    cla = primary(t5, lambda r: r["patient_id"] if r["patient_id"] != "/" else "row" + r["row_order"])

    def cls(r):
        if hgvs_tools.is_structural(r["dna_change"], r.get("type_reported", "")):
            return classify.classify_structural(r["dna_change"], r.get("type_reported", ""))
        s = scored.get(norm(r["dna_change"]))
        return s["class_final"] if s else "NOT_SCORED"

    def cls_rna_informed(r):
        """Post hoc sensitivity analysis (added 2026-12-05 after the first stage 2 run; see the
        change log in STUDY_PLAN.md): where patient RNA shows a splicing change, the measured
        result replaces a missense or no-effect call from the tools."""
        c = cls(r)
        v = rna.get(norm(r["dna_change"]), "")
        if v and "?" not in v and re.search(r"del|ins|dup|spl", v) and (c.startswith("MISSENSE") or c == "NO_PREDICTED_EFFECT"):
            return "SPLICE_MEASURED"
        return c

    groups = {"spinal_nf": snf, "classical": cla}
    table = {g: dict(collections.Counter(cls(r) for r in rs)) for g, rs in groups.items()}
    out["spinal_arm"] = {"n": {g: len(rs) for g, rs in groups.items()}, "class_by_group": table}

    def test(label, classes):
        a = sum(cls(r) in classes for r in snf); c = sum(cls(r) in classes for r in cla)
        b, d = len(snf) - a, len(cla) - c
        orr = (a * d) / (b * c) if b and c else None
        out["spinal_arm"][label] = {"spinal_nf": f"{a}/{len(snf)}", "classical": f"{c}/{len(cla)}",
                                    "odds_ratio": round(orr, 2) if orr else None,
                                    "fisher_p": round(fisher(a, b, c, d), 4)}

    test("damaging_missense", {"MISSENSE_DAMAGING_GRD", "MISSENSE_DAMAGING_NONGRD"})
    test("truncating", {"NULL_TRUNCATING"})
    test("splicing", {"SPLICE_PREDICTED", "SPLICE_CANONICAL"})
    dm = {"MISSENSE_DAMAGING_GRD", "MISSENSE_DAMAGING_NONGRD"}
    a = sum(cls_rna_informed(r) in dm for r in snf); c = sum(cls_rna_informed(r) in dm for r in cla)
    b, d = len(snf) - a, len(cla) - c
    out["spinal_arm"]["damaging_missense_rna_informed"] = {
        "spinal_nf": f"{a}/{len(snf)}", "classical": f"{c}/{len(cla)}",
        "odds_ratio": round((a * d) / (b * c), 2) if b and c else None, "fisher_p": round(fisher(a, b, c, d), 4)}
    g = sum(cls_rna_informed(r) == "MISSENSE_DAMAGING_GRD" for r in snf)
    h = sum(cls_rna_informed(r) == "MISSENSE_DAMAGING_GRD" for r in cla)
    out["spinal_arm"]["gap_domain_share_of_damaging_missense"] = {"spinal_nf": f"{g}/{a}", "classical": f"{h}/{c}"}
    relabel = collections.Counter()
    am = {"spinal_nf": [], "classical": []}
    for g, rs in groups.items():
        for r in rs:
            s = scored.get(norm(r["dna_change"]))
            if r["type_reported"] == "MS":
                relabel[(g, cls(r))] += 1
                if s and fnum(s.get("am_score")) is not None and cls(r).startswith("MISSENSE"):
                    am[g].append(fnum(s["am_score"]))
    out["spinal_arm"]["reported_missense_reclassified"] = {f"{g}:{c}": n for (g, c), n in sorted(relabel.items())}
    out["spinal_arm"]["alphamissense_in_missense"] = {
        g: {"n": len(v), "median": round(sorted(v)[len(v) // 2], 3) if v else None,
            "min": min(v) if v else None, "max": max(v) if v else None} for g, v in am.items()}

    return out


def main_cli():
    out = main()
    (ROOT / "data" / "scored" / "stage2_summary.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main_cli()

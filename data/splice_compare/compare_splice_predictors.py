"""Compare splice predictors against the NF1 answer key (plan: PLAN_SPLICE_PREDICTORS.md).

Inputs : variants_for_predictors.csv, sai.csv (SpliceAI direct), pang.csv (Pangolin), mes.csv (MaxEntScan).
Outputs: splice_compare_summary.json, splice_compare_variants.csv. Prints a short table.
Cuts are fixed in the plan; nothing is tuned here except the plan's own region-by-region choice,
which is fitted on the training group(s) only.
"""
import csv, json, math, collections
from pathlib import Path

HERE = Path(__file__).parent
REGIONS = ["exon_edge", "deep_intron", "mid_exon"]          # canonical is always yes
PREDICTORS = ["spliceai_0.5", "spliceai_0.2", "pangolin_0.2", "maxentscan_15", "alphagenome_0.5", "alphagenome_0.2"]
THREE_TOOL = ["spliceai_0.5", "spliceai_0.2", "pangolin_0.2", "maxentscan_15"]  # region rule before AlphaGenome
FALLBACK = "spliceai_0.5"
GROUPS = ["first_set", "padova", "madrid", "seoul", "douben"]


def read(p):
    with open(p, newline="") as f:
        return list(csv.DictReader(f))


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def load():
    v = read(HERE / "variants_for_predictors.csv")
    s = {r["variant"]: r for r in read(HERE / "sai.csv")}
    p = {r["variant"]: r for r in read(HERE / "pang.csv")}
    m = {r["variant"]: r for r in read(HERE / "mes.csv")}
    a = {r["variant"]: r for r in read(HERE / "alphagenome.csv")} if (HERE / "alphagenome.csv").exists() else {}
    for r in v:
        k = r["variant"]
        r["sai"] = num(s.get(k, {}).get("spliceai"))
        r["pang"] = num(p.get(k, {}).get("pangolin"))
        r["mes"] = num(m.get(k, {}).get("maxentscan"))
        r["ag"] = num(a.get(k, {}).get("ag_splice_sites"))
        r["ag_usage"] = num(a.get(k, {}).get("ag_site_usage"))
        r["ag_junc"] = num(a.get(k, {}).get("ag_junctions"))
        r["sai_detail"] = s.get(k, {}).get("spliceai_detail", "")
        r["pang_detail"] = p.get(k, {}).get("pangolin_detail", "")
        r["mes_detail"] = m.get(k, {}).get("maxentscan_detail", "")
        r["y"] = r["truth"] == "yes"
    return v


def call(r, pred):
    """True/False, or None when the predictor gives no score. Canonical sites are yes for all."""
    if r["position"] == "canonical":
        return True
    x = {"spliceai_0.5": (r["sai"], 0.5), "spliceai_0.2": (r["sai"], 0.2),
         "pangolin_0.2": (r["pang"], 0.2), "maxentscan_15": (r["mes"], 15.0),
         "alphagenome_0.5": (r["ag"], 0.5), "alphagenome_0.2": (r["ag"], 0.2)}[pred]
    return None if x[0] is None else x[0] >= x[1]


def exact_ci(k, n):
    if n == 0:
        return [None, None]
    from scipy.stats import beta
    lo = 0.0 if k == 0 else beta.ppf(0.025, k, n - k + 1)
    hi = 1.0 if k == n else beta.ppf(0.975, k + 1, n - k)
    return [round(lo, 3), round(hi, 3)]


def table(rows, f):
    tp = fn = tn = fp = none = 0
    for r in rows:
        c = f(r)
        if c is None:
            none += 1
        elif r["y"]:
            tp += c; fn += not c
        else:
            fp += c; tn += not c
    return {"tp": tp, "fn": fn, "tn": tn, "fp": fp, "no_score": none,
            "sensitivity": [tp, tp + fn, round(tp / (tp + fn), 3) if tp + fn else None, exact_ci(tp, tp + fn)],
            "specificity": [tn, tn + fp, round(tn / (tn + fp), 3) if tn + fp else None, exact_ci(tn, tn + fp)]}


def youden(t):
    s, sp = t["sensitivity"][2], t["specificity"][2]
    return None if s is None or sp is None else s + sp - 1


def choose(train, candidates=None):
    """The plan's region-by-region choice, fitted on `train` only."""
    candidates = candidates or PREDICTORS
    out = {}
    for reg in REGIONS:
        sel = [r for r in train if r["position"] == reg]
        best, best_j = FALLBACK, youden(table(sel, lambda r: call(r, FALLBACK)))
        for pr in candidates:
            j = youden(table(sel, lambda r, pr=pr: call(r, pr)))
            if j is not None and (best_j is None or j > best_j + 1e-12):
                best, best_j = pr, j
        out[reg] = best
    return out


def region_rule(choice):
    def f(r):
        if r["position"] == "canonical":
            return True
        pr = choice.get(r["position"], FALLBACK)
        c = call(r, pr)
        return call(r, FALLBACK) if c is None else c
    return f


def any_two(r):
    if r["position"] == "canonical":
        return True
    cs = [call(r, p) for p in ("spliceai_0.5", "pangolin_0.2", "maxentscan_15")]
    cs = [c for c in cs if c is not None]
    if not cs:
        return None
    return sum(cs) >= 2 if len(cs) >= 2 else cs[0]


def mcnemar(rows, fa, fb):
    """Exact two-sided McNemar on variants where both give a call."""
    b = c = 0
    for r in rows:
        x, y = fa(r), fb(r)
        if x is None or y is None:
            continue
        ok_x, ok_y = x == r["y"], y == r["y"]
        b += ok_x and not ok_y
        c += ok_y and not ok_x
    n = b + c
    if n == 0:
        return {"a_right_b_wrong": 0, "b_right_a_wrong": 0, "p": 1.0}
    k = min(b, c)
    p = min(1.0, 2 * sum(math.comb(n, i) for i in range(k + 1)) / 2 ** n)
    return {"a_right_b_wrong": b, "b_right_a_wrong": c, "p": round(p, 4)}


def main():
    v = load()
    train = [r for r in v if r["split"] == "train"]
    test = [r for r in v if r["split"] == "test"]
    out = {"counts": {"train": [sum(r["y"] for r in train), sum(not r["y"] for r in train)],
                      "test": [sum(r["y"] for r in test), sum(not r["y"] for r in test)]},
           "scored": {k: sum(r[k] is not None for r in v) for k in ("sai", "pang", "mes", "ag")}}
    rules = {p: (lambda r, p=p: call(r, p)) for p in PREDICTORS}
    choice = choose(train)
    rules["region_rule"] = region_rule(choice)
    choice3 = choose(train, THREE_TOOL)
    rules["region_rule_without_alphagenome"] = region_rule(choice3)
    out["region_choice_without_alphagenome"] = choice3
    rules["any_two"] = any_two
    out["region_choice_from_first_set"] = choice
    out["test_overall"] = {k: table(test, f) for k, f in rules.items()}
    out["test_by_region"] = {reg: {k: table([r for r in test if r["position"] == reg], f) for k, f in rules.items()}
                             for reg in ["canonical"] + REGIONS}
    out["test_mcnemar_vs_spliceai_0.5"] = {k: mcnemar(test, f, rules["spliceai_0.5"]) for k, f in rules.items() if k != "spliceai_0.5"}
    # rotation (change log item 1)
    rot = {}
    pooled = []
    for g in GROUPS:
        fit = [r for r in v if r["set"] != g]
        held = [r for r in v if r["set"] == g]
        ch = choose(fit)
        f = region_rule(ch)
        rot[g] = {"choice": ch, "held_out": table(held, f), "spliceai_0.5_same_rows": table(held, rules["spliceai_0.5"])}
        pooled += [(r, f(r)) for r in held]
    out["rotation"] = rot
    out["rotation_pooled"] = table([r for r, _ in pooled], lambda r, d={id(r): c for r, c in pooled}: d[id(r)])
    out["rotation_pooled_spliceai_0.5"] = table(v, rules["spliceai_0.5"])
    # direct SpliceAI against the stored Ensembl scores
    pairs = [(r["sai"], num(r["spliceai_stored"])) for r in v if r["sai"] is not None and num(r["spliceai_stored"]) is not None]
    out["spliceai_direct_vs_stored"] = {"pairs": len(pairs), "within_0.05": sum(abs(a - b) <= 0.05 for a, b in pairs),
                                        "largest_gaps": sorted(([r["variant"], r["sai"], num(r["spliceai_stored"])] for r in v
                                                                if r["sai"] is not None and num(r["spliceai_stored"]) is not None),
                                                               key=lambda x: -abs(x[1] - x[2]))[:8]}
    out["newly_scored_unchanged"] = [r["variant"] for r in v if num(r["spliceai_stored"]) is None and r["sai"] is not None and r["position"] != "canonical"]
    json.dump(out, open(HERE / "splice_compare_summary.json", "w"), indent=1)
    cols = ["split", "set", "variant", "truth", "position", "spliceai_stored", "sai", "pang", "mes", "ag", "ag_usage", "ag_junc", "sai_detail", "pang_detail", "mes_detail"]
    with open(HERE / "splice_compare_variants.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(cols); [w.writerow([r[c] for c in cols]) for r in v]
    print("counts", out["counts"], "scored", out["scored"])
    print("region choice (first set):", choice)
    for k, t in out["test_overall"].items():
        print(f"{k:15s} sens {t['sensitivity'][0]}/{t['sensitivity'][1]}  spec {t['specificity'][0]}/{t['specificity'][1]}  no score {t['no_score']}")
    for reg, d in out["test_by_region"].items():
        print("--", reg, {k: (f"{t['sensitivity'][0]}/{t['sensitivity'][1]}", f"{t['specificity'][0]}/{t['specificity'][1]}") for k, t in d.items()})
    print("mcnemar", out["test_mcnemar_vs_spliceai_0.5"])
    print("rotation pooled", out["rotation_pooled"]["sensitivity"][:2], out["rotation_pooled"]["specificity"][:2],
          "vs spliceai_0.5", out["rotation_pooled_spliceai_0.5"]["sensitivity"][:2], out["rotation_pooled_spliceai_0.5"]["specificity"][:2])
    print({g: d["choice"] for g, d in rot.items()})
    print("direct vs stored", out["spliceai_direct_vs_stored"])


if __name__ == "__main__":
    main()

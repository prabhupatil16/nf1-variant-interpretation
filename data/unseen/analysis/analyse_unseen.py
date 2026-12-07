"""Unseen test: the frozen rules on ClinVar NF1 variants not used to build or tune them (PLAN_UNSEEN_TEST.md).

Inputs (copies in this folder):
  unseen_variants.csv      from nf1study.unseen_build (both arms, test membership, AlphaMissense, flags, ThermoMPNN)
  pang_*.csv, mes_*.csv    Pangolin / MaxEntScan at exon edges (score_splice_predictors.py)
  alphagenome_unseen.csv   AlphaGenome 2 on the splicing-test variants
  foldx_unseen.csv         FoldX on the protein-test variants
Outputs: unseen_summary.json, unseen_scored.csv; prints the tables.
"""
import csv, glob, json, math
from pathlib import Path
from scipy.stats import beta

HERE = Path(__file__).parent            # data/unseen/analysis
UP = HERE.parent                         # data/unseen
AM_CUT, TH_CUT, FX_CUT, BIND_CUT = 0.564, 1.0, 1.6, 1.0


def read(p):
    with open(p, newline="") as f:
        return list(csv.DictReader(f))


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def ci(k, n):
    if n == 0:
        return [None, None]
    return [round(0.0 if k == 0 else float(beta.ppf(.025, k, n - k + 1)), 3), round(1.0 if k == n else float(beta.ppf(.975, k + 1, n - k)), 3)]


def table(rows, f):
    """Positive = pathogenic arm. f(row) -> True (called damaging / splicing change), False, or None (no call)."""
    tp = fn = tn = fp = none = 0
    for r in rows:
        c = f(r)
        if c is None:
            none += 1
        elif r["arm"] == "pathogenic":
            tp += c; fn += not c
        else:
            fp += c; tn += not c
    return {"pathogenic_caught": [tp, tp + fn, round(tp / (tp + fn), 3) if tp + fn else None, ci(tp, tp + fn)],
            "benign_passed": [tn, tn + fp, round(tn / (tn + fp), 3) if tn + fp else None, ci(tn, tn + fp)],
            "benign_false_alarms": fp, "no_call": none}


def mcnemar(rows, fa, fb):
    """Exact two-sided McNemar on rows where both rules give a call. a_right_b_wrong counts rule a's wins."""
    b = c = 0
    for r in rows:
        x, y = fa(r), fb(r)
        if x is None or y is None:
            continue
        truth = r["arm"] == "pathogenic"
        b += (x == truth) and (y != truth)
        c += (y == truth) and (x != truth)
    n = b + c
    p = 1.0 if n == 0 else min(1.0, 2 * sum(math.comb(n, i) for i in range(min(b, c) + 1)) / 2 ** n)
    return {"a_right_b_wrong": b, "b_right_a_wrong": c, "p": round(p, 4)}


def auc(rows, key):
    pos = [r[key] for r in rows if r["arm"] == "pathogenic" and r[key] is not None]
    neg = [r[key] for r in rows if r["arm"] == "benign" and r[key] is not None]
    if not pos or not neg:
        return None
    return {"auc": round(sum((a > b) + 0.5 * (a == b) for a in pos for b in neg) / (len(pos) * len(neg)), 3),
            "n_pathogenic": len(pos), "n_benign": len(neg)}


def load():
    rows = read(UP / "unseen_variants.csv")
    pang, mes = {}, {}
    for p in glob.glob(str(HERE / "pang_*.csv")):
        pang.update({r["variant"]: num(r["pangolin"]) for r in read(p)})
    for p in glob.glob(str(HERE / "mes_*.csv")):
        mes.update({r["variant"]: num(r["maxentscan"]) for r in read(p)})
    ag = {r["variant"]: num(r["ag_splice_sites"]) for r in read(UP / "alphagenome_unseen.csv")} if (UP / "alphagenome_unseen.csv").exists() else {}
    fx = {}
    if (UP / "foldx_unseen.csv").exists():
        for r in read(UP / "foldx_unseen.csv"):
            if r["error"] or r["model_has_swap"] == "0":
                continue
            fx.setdefault(r["name"], {})[r["structure"]] = r
    for r in rows:
        r["sai"] = num(r["spliceai_stored"]); r["am"] = num(r["am_score"]); r["thermo"] = num(r["thermompnn"])
        r["pang"] = pang.get(r["name"]); r["mes"] = mes.get(r["name"]); r["ag"] = ag.get(r["name"])
        f = fx.get(r["name"], {})
        r["foldx"] = num(f.get("whole_chain", {}).get("ddg"))
        r["bind_kras_6OB2"] = num(f.get("kras_6OB2", {}).get("binding_AB"))
        r["bind_spred1_6V65"] = num(f.get("spred1_kras_6V65", {}).get("binding_AB"))
        r["bind_kras_6V65"] = num(f.get("spred1_kras_6V65", {}).get("binding_BC"))
        r["in_complex"] = any(r[k] is not None for k in ("bind_kras_6OB2", "bind_spred1_6V65", "bind_kras_6V65"))
        fl = set((r["flags"] or "").split(";"))
        r["struct4"] = ("buried" in fl) or r["touches_ras"] == "1" or r["touches_spred1"] == "1" or r["lipid_landmark"] == "1"
        r["posthoc2"] = bool(fl & {"proline_breaks_helix", "arginine_finger", "near_arginine_finger"})
    return rows


def at(x, cut):
    return None if x is None else x >= cut


# ---- splicing rules (frozen)
def sai05(r): return at(r["sai"], 0.5)
def sai02(r): return at(r["sai"], 0.2)
def ag05(r): return at(r["ag"], 0.5)
def ag02(r): return at(r["ag"], 0.2)
def pang02(r): return at(r["pang"], 0.2)
def mes15(r): return at(r["mes"], 15.0)


def region(r):
    if r["position"] == "exon_edge":
        c = pang02(r)
        return sai05(r) if c is None else c
    return sai05(r)


def any_two(r):
    cs = [c for c in (sai05(r), pang02(r), mes15(r)) if c is not None]
    if not cs:
        return None
    return sum(cs) >= 2 if len(cs) >= 2 else cs[0]


# ---- protein rules (frozen)
def am_rule(r): return at(r["am"], AM_CUT)
def thermo_rule(r): return at(r["thermo"], TH_CUT)
def foldx_rule(r): return at(r["foldx"], FX_CUT)


def series(r):
    if r["am"] is None:
        return None
    return r["am"] >= AM_CUT and ((thermo_rule(r) is True) or (foldx_rule(r) is True) or r["struct4"])


def series_posthoc(r):
    if r["am"] is None:
        return None
    return r["am"] >= AM_CUT and ((thermo_rule(r) is True) or (foldx_rule(r) is True) or r["struct4"] or r["posthoc2"])


def binding(r):
    if not r["in_complex"]:
        return None
    return any(v is not None and v >= BIND_CUT for v in (r["bind_kras_6OB2"], r["bind_spred1_6V65"], r["bind_kras_6V65"]))


def main():
    rows = load()
    S = [r for r in rows if r["splicing_test"] == "1"]
    P = [r for r in rows if r["protein_test"] == "1"]
    E = [r for r in S if r["position"] == "exon_edge"]
    out = {"counts": {"splicing_test": {a: sum(r["arm"] == a for r in S) for a in ("pathogenic", "benign")},
                      "splicing_exon_edge": {a: sum(r["arm"] == a for r in E) for a in ("pathogenic", "benign")},
                      "protein_test": {a: sum(r["arm"] == a for r in P) for a in ("pathogenic", "benign")},
                      "excluded": {a: sum(1 for r in rows if r["excluded"] and r["arm"] == a) for a in ("pathogenic", "benign")}},
           "scored": {"pangolin_exon_edge": sum(r["pang"] is not None for r in E), "maxentscan_exon_edge": sum(r["mes"] is not None for r in E),
                      "alphagenome": sum(r["ag"] is not None for r in S), "spliceai_stored": sum(r["sai"] is not None for r in S),
                      "alphamissense": sum(r["am"] is not None for r in P), "thermompnn": sum(r["thermo"] is not None for r in P),
                      "foldx_whole_chain": sum(r["foldx"] is not None for r in P), "in_a_complex": sum(r["in_complex"] for r in P)}}
    srules = {"SpliceAI 0.5 (tool now)": sai05, "Region rule (Pangolin at exon edges)": region, "SpliceAI 0.2": sai02,
              "AlphaGenome 0.5": ag05, "AlphaGenome 0.2": ag02}
    out["splicing_all"] = {k: table(S, f) for k, f in srules.items()}
    out["splicing_by_position"] = {pos: {k: table([r for r in S if r["position"] == pos], f) for k, f in srules.items()}
                                   for pos in ("exon_edge", "deep_intron", "mid_exon")}
    out["splicing_exon_edge_only"] = {k: table(E, f) for k, f in {"Pangolin 0.2": pang02, "MaxEntScan 15%": mes15, "Any two": any_two,
                                                                     "SpliceAI 0.5": sai05}.items()}
    out["splicing_primary_mcnemar_region_vs_spliceai05"] = mcnemar(S, region, sai05)
    out["splicing_rare_benign_only"] = {k: table([r for r in S if r["arm"] == "pathogenic" or r["rarer_than_gate"] == "1"], f)
                                        for k, f in {"SpliceAI 0.5": sai05, "Region rule": region}.items()}
    prules = {"AlphaMissense 0.564 (tool now)": am_rule, "Series rule (AM then stability or structure)": series,
              "Series rule + 2 post hoc flags": series_posthoc, "ThermoMPNN alone": thermo_rule, "FoldX alone": foldx_rule}
    out["protein"] = {k: table(P, f) for k, f in prules.items()}
    out["protein_primary_mcnemar_series_vs_am"] = mcnemar(P, series, am_rule)
    out["protein_auc"] = {"AlphaMissense": auc(P, "am"), "ThermoMPNN": auc(P, "thermo"), "FoldX": auc(P, "foldx")}
    out["binding_alone_in_complex"] = table([r for r in P if r["in_complex"]], binding)
    # holds-up checks, exactly as written in the plan
    a, b = out["splicing_all"]["SpliceAI 0.5 (tool now)"], out["splicing_all"]["Region rule (Pangolin at exon edges)"]
    fa_a = a["benign_false_alarms"] / max(1, a["benign_passed"][1]); fa_b = b["benign_false_alarms"] / max(1, b["benign_passed"][1])
    out["holds_up_splicing"] = {"more_pathogenic_caught": b["pathogenic_caught"][0] > a["pathogenic_caught"][0],
                                "false_alarm_rate_rise_pct_points": round(100 * (fa_b - fa_a), 2),
                                "verdict": b["pathogenic_caught"][0] > a["pathogenic_caught"][0] and (fa_b - fa_a) <= 0.01}
    am_t, se_t = out["protein"]["AlphaMissense 0.564 (tool now)"], out["protein"]["Series rule (AM then stability or structure)"]
    kept = se_t["pathogenic_caught"][0] / max(1, am_t["pathogenic_caught"][0])
    out["holds_up_protein"] = {"benign_false_alarms_am": am_t["benign_false_alarms"], "benign_false_alarms_series": se_t["benign_false_alarms"],
                               "share_of_am_pathogenic_kept": round(kept, 3),
                               "verdict": se_t["benign_false_alarms"] < am_t["benign_false_alarms"] and kept >= 0.90}
    json.dump(out, open(HERE / "unseen_summary.json", "w"), indent=1)
    cols = ["arm", "name", "hgvs_c", "hgvs_p", "kind", "position", "splicing_test", "protein_test", "rarer_than_gate", "sai", "pang", "mes",
            "ag", "am", "thermo", "foldx", "bind_kras_6OB2", "bind_spred1_6V65", "bind_kras_6V65", "flags", "touches_ras", "touches_spred1",
            "lipid_landmark", "excluded"]
    with open(HERE / "unseen_scored.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(cols); [w.writerow([r.get(c, "") for c in cols]) for r in rows]
    print(json.dumps({k: out[k] for k in ("counts", "scored")}, indent=1))
    for sec in ("splicing_all", "splicing_exon_edge_only", "protein"):
        print("==", sec)
        for k, t in out[sec].items():
            print(f"  {k:48s} pathogenic {t['pathogenic_caught'][0]}/{t['pathogenic_caught'][1]}  benign passed {t['benign_passed'][0]}/{t['benign_passed'][1]}  no call {t['no_call']}")
    print("by position:", {p: {k: (t['pathogenic_caught'][:2], t['benign_passed'][:2]) for k, t in d.items() if k in ('SpliceAI 0.5 (tool now)', 'Region rule (Pangolin at exon edges)')} for p, d in out["splicing_by_position"].items()})
    print("mcnemar splicing", out["splicing_primary_mcnemar_region_vs_spliceai05"], "protein", out["protein_primary_mcnemar_series_vs_am"])
    print("auc", out["protein_auc"], "binding", out["binding_alone_in_complex"])
    print("holds up", out["holds_up_splicing"], out["holds_up_protein"])


if __name__ == "__main__":
    main()

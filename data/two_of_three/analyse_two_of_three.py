"""The 'two of three agree' splicing rule on RNA-confirmed NF1 variants (plan: PLAN_TWO_OF_THREE.md).

Usage: python analyse_two_of_three.py SET_CSV SAI_CSV PANG_CSV MES_CSV [more sets as groups of four ...]
Each SET_CSV comes from build_set.py (status: fresh / in ClinVar test (secondary only) / excluded ...).
Writes two_of_three_summary.json and two_of_three_scored.csv; prints the tables.
"""
import csv, json, math, sys
from scipy.stats import beta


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


def at(x, cut):
    return None if x is None else x >= cut


def sai05(r):
    return True if r["position"] == "canonical" else at(r["sai"], 0.5)


def two_of_three(r):
    if r["position"] == "canonical":
        return True
    if r["position"] == "exon_edge":
        votes = [at(r["sai"], 0.5), at(r["pang"], 0.2), at(r["mes"], 15.0)]
        votes = [v for v in votes if v is not None]
        if len(votes) < 2:                      # change log: fall back to SpliceAI 0.5, as the region rule does
            return at(r["sai"], 0.5)
        return sum(votes) >= 2
    return at(r["sai"], 0.5)


def region(r):
    if r["position"] == "canonical":
        return True
    if r["position"] == "exon_edge":
        c = at(r["pang"], 0.2)
        return at(r["sai"], 0.5) if c is None else c
    return at(r["sai"], 0.5)


def pang_alone(r):
    return at(r["pang"], 0.2) if r["position"] == "exon_edge" else None


def mes_alone(r):
    return at(r["mes"], 15.0) if r["position"] == "exon_edge" else None


RULES = {"SpliceAI 0.5 (tool now)": sai05, "Two of three agree": two_of_three, "Region rule (Pangolin at exon edges)": region,
         "Pangolin 0.2 (exon edges only)": pang_alone, "MaxEntScan 15% (exon edges only)": mes_alone}


def table(rows, f):
    tp = fn = tn = fp = none = 0
    for r in rows:
        c = f(r)
        if c is None:
            none += 1
        elif r["truth"] == "changed":
            tp += c; fn += not c
        else:
            fp += c; tn += not c
    return {"changed_caught": [tp, tp + fn, ci(tp, tp + fn)], "unchanged_passed": [tn, tn + fp, ci(tn, tn + fp)], "false_alarms": fp, "no_call": none}


def mcnemar(rows, fa, fb):
    b = c = 0
    for r in rows:
        x, y = fa(r), fb(r)
        if x is None or y is None:
            continue
        t = r["truth"] == "changed"
        b += (x == t) and (y != t)
        c += (y == t) and (x != t)
    n = b + c
    p = 1.0 if n == 0 else min(1.0, 2 * sum(math.comb(n, i) for i in range(min(b, c) + 1)) / 2 ** n)
    return {"two_of_three_right_other_wrong": b, "other_right_two_of_three_wrong": c, "p": round(p, 4)}


def main(args):
    rows = []
    for i in range(0, len(args), 4):
        sset, ssai, spang, smes = args[i:i + 4]
        sai = {r["variant"]: num(r["spliceai"]) for r in read(ssai)}
        pang = {r["variant"]: num(r["pangolin"]) for r in read(spang)}
        mes = {r["variant"]: num(r["maxentscan"]) for r in read(smes)}
        for r in read(sset):
            if r["status"] not in ("fresh", "in ClinVar test (secondary only)"):
                continue
            r.update(sai=sai.get(r["name"]), pang=pang.get(r["name"]), mes=mes.get(r["name"]))
            rows.append(r)
    sets = {"primary (fresh only)": [r for r in rows if r["status"] == "fresh"], "secondary (fresh + ClinVar-test variants)": rows}
    out = {}
    for label, sel in sets.items():
        tested = [r for r in sel if r["position"] != "canonical"]
        o = {"n": {"changed": sum(r["truth"] == "changed" for r in tested), "unchanged": sum(r["truth"] == "unchanged" for r in tested),
                   "canonical_not_tested": len(sel) - len(tested)},
             "rules": {k: table(tested, f) for k, f in RULES.items()},
             "exon_edge": {k: table([r for r in tested if r["position"] == "exon_edge"], f) for k, f in RULES.items()},
             "by_position": {p: {"changed": sum(1 for r in tested if r["position"] == p and r["truth"] == "changed"),
                                 "unchanged": sum(1 for r in tested if r["position"] == p and r["truth"] == "unchanged")}
                             for p in ("exon_edge", "deep_intron", "mid_exon", "other")},
             "mcnemar_vs_spliceai": mcnemar(tested, two_of_three, sai05), "mcnemar_vs_region": mcnemar(tested, two_of_three, region)}
        a, b = o["rules"]["SpliceAI 0.5 (tool now)"], o["rules"]["Two of three agree"]
        fa = lambda t: t["false_alarms"] / t["unchanged_passed"][1] if t["unchanged_passed"][1] else 0.0
        o["holds_up"] = {"more_changed_caught": b["changed_caught"][0] > a["changed_caught"][0],
                         "false_alarm_rise_pct_points": round(100 * (fa(b) - fa(a)), 2),
                         "verdict": b["changed_caught"][0] > a["changed_caught"][0] and fa(b) - fa(a) <= 0.01}
        o["discordant"] = [{"name": r["name"], "truth": r["truth"], "position": r["position"], "spliceai": r["sai"], "pangolin": r["pang"],
                            "maxentscan": r["mes"], "two_of_three": two_of_three(r), "spliceai_0.5": sai05(r), "region": region(r)}
                           for r in tested if len({sai05(r), two_of_three(r), region(r)}) > 1 or (r["truth"] == "changed" and not two_of_three(r))]
        out[label] = o
    json.dump(out, open("two_of_three_summary.json", "w"), indent=1)
    cols = ["source", "table", "row_order", "printed", "name", "truth", "status", "position", "start", "end", "alleles", "sai", "pang", "mes"]
    with open("two_of_three_scored.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(cols); [w.writerow([r.get(c, "") for c in cols]) for r in rows]
    for label, o in out.items():
        print("==", label, o["n"], o["by_position"])
        for k, t in o["rules"].items():
            print(f"   {k:40s} changed {t['changed_caught'][0]}/{t['changed_caught'][1]}  unchanged passed {t['unchanged_passed'][0]}/{t['unchanged_passed'][1]}  no call {t['no_call']}")
        print("   exon edge:", {k: (t["changed_caught"][:2], t["unchanged_passed"][:2]) for k, t in o["exon_edge"].items()})
        print("   McNemar vs SpliceAI", o["mcnemar_vs_spliceai"], "vs region", o["mcnemar_vs_region"])
        print("   holds up:", o["holds_up"])
        for d in o["discordant"]:
            print("     ", d)


if __name__ == "__main__":
    main(sys.argv[1:])

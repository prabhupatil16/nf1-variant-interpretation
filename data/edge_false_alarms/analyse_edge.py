"""Analysis for PLAN_EDGE_FALSE_ALARMS.md. Rules imported unchanged from analyse_two_of_three.py.
Writes edge_fa_summary.json, edge_fa_scored.csv; prints tables."""
import csv, json, math, sys
sys.path.insert(0, "/home/claude/nf1/twoofthree")
from analyse_two_of_three import sai05, two_of_three, region, table, ci, num, read

sai = {r["variant"]: num(r["spliceai"]) for r in read("all_sai.csv")}
det = {r["variant"]: r["spliceai_detail"] for r in read("all_sai.csv")}


def panel_pp3(r):
    """ClinGen NF1 panel PP3 (change log 2026-12-06): gain>=0.4 and loss>=0.4, or any score>=0.6. Canonical = PVS1 (counted as change)."""
    if r["position"] == "canonical":
        return True
    d = det.get(r["name"])
    try:
        ag, al, dg, dl = [float(x) for x in d.split("|")[:4]]
    except (AttributeError, ValueError):
        return None
    return (max(ag, dg) >= 0.4 and max(al, dl) >= 0.4) or max(ag, al, dg, dl) >= 0.6


RULES = {"SpliceAI 0.5 (tool now)": sai05, "Region rule (Pangolin at exon edges)": region, "Two of three agree": two_of_three,
         "ClinGen NF1 panel PP3": panel_pp3}
pang = {r["variant"]: num(r["pangolin"]) for r in read("all_pang.csv")}
mes = {r["variant"]: num(r["maxentscan"]) for r in read("all_mes.csv")}


def attach(rows):
    for r in rows:
        r.update(sai=sai.get(r["name"]), pang=pang.get(r["name"]), mes=mes.get(r["name"]))
    return rows


def exact_p(b, c):
    n = b + c
    return 1.0 if n == 0 else round(min(1.0, 2 * sum(math.comb(n, i) for i in range(min(b, c) + 1)) / 2 ** n), 4)


def paired(rows, fx, fy=sai05):
    """Unchanged variants: alarms by rule x only vs by SpliceAI only; all variants: x right & SpliceAI wrong vs reverse."""
    xo = yo = xr = yr = 0
    for r in rows:
        x, y = fx(r), fy(r)
        if x is None or y is None:
            continue
        t = r["truth"] == "changed"
        if r["truth"] == "unchanged":
            xo += x and not y; yo += y and not x
        xr += (x == t) and (y != t); yr += (y == t) and (x != t)
    return {"unchanged_alarm_rule_only": xo, "unchanged_alarm_spliceai_only": yo, "p_unchanged": exact_p(xo, yo),
            "all_rule_right_spliceai_wrong": xr, "all_spliceai_right_rule_wrong": yr, "p_all": exact_p(xr, yr)}


def verdict(rows, f):
    un = [r for r in rows if r["truth"] == "unchanged" and f(r) is not None and sai05(r) is not None]
    if not un:
        return None
    fa = lambda g: sum(bool(g(r)) for r in un) / len(un)
    ex = 100 * (fa(f) - fa(sai05))
    p = paired(un, f)["p_unchanged"]
    return {"n_unchanged": len(un), "excess_false_alarm_pct_points": round(ex, 1), "p": p, "holds_up": ex <= 10 and p >= 0.05}


def block(rows):
    tested = [r for r in rows if r["position"] != "canonical"]
    edge = [r for r in tested if r["position"] == "exon_edge"]
    return {"n": {"changed": sum(r["truth"] == "changed" for r in tested), "unchanged": sum(r["truth"] == "unchanged" for r in tested),
                  "exon_edge_changed": sum(r["truth"] == "changed" for r in edge), "exon_edge_unchanged": sum(r["truth"] == "unchanged" for r in edge),
                  "canonical_not_tested": len(rows) - len(tested)},
            "all_positions": {k: table(tested, f) for k, f in RULES.items()},
            "exon_edge": {k: table(edge, f) for k, f in RULES.items()},
            "paired_exon_edge": {k: paired(edge, f) for k, f in list(RULES.items())[1:]},
            "pass_mark_exon_edge": {k: verdict(edge, f) for k, f in list(RULES.items())[1:]},
            "variants": [{"name": r["name"], "truth": r["truth"], "position": r["position"], "spliceai": r["sai"], "pangolin": r["pang"],
                          "maxentscan": r["mes"], **{k: f(r) for k, f in RULES.items()}} for r in edge]}


def main():
    out = {}
    sv = attach(read("svdb_set.csv"))
    two = [r for r in sv if r["truth"] in ("changed", "unchanged")]
    out["A_splicevardb_primary_fresh"] = block([r for r in two if r["status"] == "fresh"])
    out["A_splicevardb_secondary_fresh_plus_clinvar"] = block([r for r in two if r["status"] in ("fresh", "in ClinVar test (secondary only)")])
    out["A_splicevardb_descriptive_all_incl_already_used"] = block([r for r in two if r["ref_ok"] == "1"])
    lf = [r for r in sv if r["truth"] == "low-frequency" and r["status"] in ("fresh", "in ClinVar test (secondary only)") and r["position"] == "exon_edge"]
    out["A_lowfrequency_exon_edge_flagged"] = {k: [sum(bool(f(r)) for r in lf), len(lf)] for k, f in RULES.items()}
    g = attach([r for r in read("gnomad_set.csv") if r["status"] == "eligible"])
    out["B_gnomad_primary_af_1e-4"] = block([r for r in g if r["tier"] == "af_1e-4"])
    out["B_gnomad_secondary_ac_2plus"] = block([r for r in g if r["tier"] in ("af_1e-4", "ac_2plus")])
    # check against gnomAD's own precomputed columns (read only now, after scoring)
    pre = {f"17:g.{r['Position']}{r['Reference']}>{r['Alternate']}": (num(r["spliceai_ds_max"]), num(r["pangolin_largest_ds"])) for r in csv.DictReader(open("gnomad.csv"))}
    pairs = [(r["sai"], pre[r["name"]][0], r["pang"], pre[r["name"]][1]) for r in g if r["tier"] != "singleton" and r["name"] in pre]
    sa = [(a, b) for a, b, _, _ in pairs if a is not None and b is not None]
    pa = [(c, d) for _, _, c, d in pairs if c is not None and d is not None]
    out["B_check_vs_gnomad_precomputed"] = {
        "spliceai_n": len(sa), "spliceai_same_call_0.5": sum((a >= .5) == (b >= .5) for a, b in sa), "spliceai_max_abs_diff": round(max((abs(a - b) for a, b in sa), default=0), 3),
        "pangolin_n": len(pa), "pangolin_same_call_0.2": sum((c >= .2) == (abs(d) >= .2) for c, d in pa), "pangolin_max_abs_diff": round(max((abs(c - abs(d)) for c, d in pa), default=0), 3)}
    json.dump(out, open("edge_fa_summary.json", "w"), indent=1, default=str)
    for k, o in out.items():
        if "variants" not in o:
            print("==", k, o); continue
        print("==", k, o["n"])
        for rk, t in o["exon_edge"].items():
            print(f"   exon edge {rk:38s} changed {t['changed_caught'][0]}/{t['changed_caught'][1]}  unchanged passed {t['unchanged_passed'][0]}/{t['unchanged_passed'][1]} {t['unchanged_passed'][2]}  no call {t['no_call']}")
        for rk, t in o["all_positions"].items():
            print(f"   all pos   {rk:38s} changed {t['changed_caught'][0]}/{t['changed_caught'][1]}  unchanged passed {t['unchanged_passed'][0]}/{t['unchanged_passed'][1]}")
        print("   paired:", o["paired_exon_edge"]); print("   pass mark:", o["pass_mark_exon_edge"])


main()

"""Exploratory: bands, a structural second vote and an NF1-specific cut for the protein score.
Plan: REPORT_PROTEIN_VOTES.md.   Run: python -m nf1study.analyze_protein_votes   (no internet needed)"""
import csv, json, random, re, statistics, sys
from pathlib import Path
from . import evidence, hgvs_tools

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "scored" / "protein_votes_summary.json"
MD = ROOT / "RESULTS_PROTEIN_VOTES.md"
CUT = 0.564


def load():
    used = json.loads((ROOT / "data/scored/function_summary.json").read_text())["protein_check"]["used"]
    with open(ROOT / "src/nf1study/resources/partner_context.csv", newline="") as f:
        partner = {int(r["classic_residue"]): r for r in csv.DictReader(f) if r["classic_residue"]}
    rows = []
    for u in used:
        pos = hgvs_tools.first_p_position(u["protein"])
        p = partner.get(pos, {})
        why = []
        if "buried" in u["flags"]: why.append("buried")
        if p.get("ras_status") == "contact": why.append("touches RAS")
        if p.get("spred1_status") == "contact": why.append("touches SPRED1")
        if p.get("lipid_landmark") == "1": why.append("lipid landmark")
        rows.append({"variant": u["variant"], "protein": u["protein"], "am": u["am"], "lost": bool(u["lost"]),
                     "domain": u["domain"], "support": why, "seen": "not_resolved" not in u["flags"]})
    return rows


def two_by_two(rows, call):
    tp = sum(1 for r in rows if r["lost"] and call(r)); fn = sum(1 for r in rows if r["lost"] and not call(r))
    fp = sum(1 for r in rows if not r["lost"] and call(r)); tn = sum(1 for r in rows if not r["lost"] and not call(r))
    return {"lost_called": tp, "lost_total": tp + fn, "kept_called": fp, "kept_total": fp + tn}


def bands(rows):
    out = {}
    for name, test in (("likely_damaging", lambda a: a >= evidence.AM_PP3_MODERATE),
                       ("uncertain", lambda a: evidence.AM_BP4_SUPPORTING < a < evidence.AM_PP3_MODERATE),
                       ("likely_tolerated", lambda a: a <= evidence.AM_BP4_SUPPORTING)):
        g = [r for r in rows if test(r["am"])]
        out[name] = {"lost": sum(r["lost"] for r in g), "kept": sum(not r["lost"] for r in g)}
    return out


def vote(rows):
    grp = {"damaging_score_and_structure": [], "uncertain_high_score_no_structure": [], "uncertain_middle_score": [], "tolerated": []}
    for r in rows:
        k = ("damaging_score_and_structure" if r["am"] >= CUT and r["support"] else
             "uncertain_high_score_no_structure" if r["am"] >= CUT else
             "tolerated" if r["am"] < 0.34 else "uncertain_middle_score")
        grp[k].append(r)
    out = {k: {"lost": sum(r["lost"] for r in g), "kept": sum(not r["lost"] for r in g),
               "variants": [f"{r['protein']} ({r['am']}; {'lost' if r['lost'] else 'kept'}; {', '.join(r['support']) or ('no support' if r['seen'] else 'not in the structures')})" for r in g]}
           for k, g in grp.items()}
    out["as_2x2"] = two_by_two(rows, lambda r: r["am"] >= CUT and bool(r["support"]))
    out["score_alone_2x2"] = two_by_two(rows, lambda r: r["am"] >= CUT)
    out["high_score_not_in_structures"] = sum(1 for r in rows if r["am"] >= CUT and not r["seen"])
    return out


def best_cut(rows, need_support):
    best = (-1, CUT)
    for c in sorted({r["am"] for r in rows}):
        t = two_by_two(rows, lambda r: r["am"] >= c and (bool(r["support"]) or not need_support))
        if not t["lost_total"] or not t["kept_total"]: continue
        j = t["lost_called"] / t["lost_total"] + 1 - t["kept_called"] / t["kept_total"]
        if j > best[0]: best = (j, c)
    return best[1]


def halves(rows, need_support, n=500, seed=20261206):
    rnd = random.Random(seed); cuts, sens, spec, sens0, spec0 = [], [], [], [], []
    for _ in range(n):
        idx = list(range(len(rows))); rnd.shuffle(idx)
        a = [rows[i] for i in idx[:len(rows) // 2]]; b = [rows[i] for i in idx[len(rows) // 2:]]
        c = best_cut(a, need_support)
        t = two_by_two(b, lambda r: r["am"] >= c and (bool(r["support"]) or not need_support))
        t0 = two_by_two(b, lambda r: r["am"] >= CUT and (bool(r["support"]) or not need_support))
        if not t["lost_total"] or not t["kept_total"]: continue
        cuts.append(c); sens.append(t["lost_called"] / t["lost_total"]); spec.append(1 - t["kept_called"] / t["kept_total"])
        sens0.append(t0["lost_called"] / t0["lost_total"]); spec0.append(1 - t0["kept_called"] / t0["kept_total"])
    q = lambda v: [round(x, 3) for x in (statistics.quantiles(v, n=20)[0], statistics.median(v), statistics.quantiles(v, n=20)[-1])]
    return {"splits": len(cuts), "fitted_cut_5_50_95": q(cuts), "unseen_half_sensitivity_5_50_95": q(sens), "unseen_half_specificity_5_50_95": q(spec),
            "fixed_0.564_sensitivity_median": round(statistics.median(sens0), 3), "fixed_0.564_specificity_median": round(statistics.median(spec0), 3)}


def main():
    rows = load()
    s = {"n": len(rows), "lost": sum(r["lost"] for r in rows), "kept": sum(not r["lost"] for r in rows),
         "bands": bands(rows), "second_vote": vote(rows),
         "nf1_bar": {"score_alone": halves(rows, False), "score_with_second_vote": halves(rows, True)},
         "stability": "not run: no stability program installed, licence terms unread"}
    OUT.write_text(json.dumps(s, indent=1))
    b, v, h = s["bands"], s["second_vote"], s["nf1_bar"]
    L = ["# Protein score: bands, second vote, NF1 bar (EXPLORATORY, POST HOC)", "",
         "Written by `python -m nf1study.analyze_protein_votes`. Plan: `REPORT_PROTEIN_VOTES.md`. Nothing here changes the tool's class.", "",
         f"{s['n']} lab-tested missense variants: {s['lost']} lost function, {s['kept']} kept it.", "",
         "## 1. Three bands", "", "| Band | Lost | Kept |", "|---|---|---|"] + \
        [f"| {k.replace('_', ' ')} | {d['lost']} | {d['kept']} |" for k, d in b.items()] + \
        ["", "## 2. Score plus a second vote from structure", "", "| Group | Lost | Kept |", "|---|---|---|"] + \
        [f"| {k.replace('_', ' ')} | {v[k]['lost']} | {v[k]['kept']} |" for k in ("damaging_score_and_structure", "uncertain_high_score_no_structure", "uncertain_middle_score", "tolerated")] + \
        ["", f"- Score alone at 0.564: flags {v['score_alone_2x2']['lost_called']} of {v['score_alone_2x2']['lost_total']} lost and {v['score_alone_2x2']['kept_called']} of {v['score_alone_2x2']['kept_total']} kept.",
         f"- Score and structure: flags {v['as_2x2']['lost_called']} of {v['as_2x2']['lost_total']} lost and {v['as_2x2']['kept_called']} of {v['as_2x2']['kept_total']} kept.",
         f"- High-score variants at positions the structures do not show: {v['high_score_not_in_structures']}.", "",
         "High score, no structural support:", ""] + [f"- {x}" for x in v["uncertain_high_score_no_structure"]["variants"]] + \
        ["", "Kept function but called damaging by score and structure:", ""] + [f"- {x}" for x in v["damaging_score_and_structure"]["variants"] if "; kept;" in x] + \
        ["", "## 3. Stability score", "", "Not run. " + s["stability"] + ".", "", "## 4. A bar set for NF1 (500 random halves; 5th, 50th, 95th percentile)", "",
         "| | Fitted cut | Sensitivity on the unseen half | Specificity on the unseen half | Fixed 0.564: sensitivity, specificity (medians) |", "|---|---|---|---|---|"] + \
        [f"| {k.replace('_', ' ')} | {d['fitted_cut_5_50_95']} | {d['unseen_half_sensitivity_5_50_95']} | {d['unseen_half_specificity_5_50_95']} | {d['fixed_0.564_sensitivity_median']}, {d['fixed_0.564_specificity_median']} |" for k, d in h.items()]
    MD.write_text("\n".join(L) + "\n")
    print(MD.read_text())
    return 0


if __name__ == "__main__":
    sys.exit(main())

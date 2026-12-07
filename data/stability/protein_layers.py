"""Stability + structure layers in series on the 68 lab-tested NF1 missense variants (PLAN_PROTEIN_LAYERS.md)."""
import csv, json, re, sys
from statistics import median as statistics_median
from scipy.stats import beta
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]          # the study folder
U = str(ROOT) + "/"
HERE = Path(__file__).resolve().parent
AM_CUT, TH_CUT, FX_CUT, BIND_CUT = 0.564, 1.0, 1.6, 1.0

def ci(k, n):
    if n == 0: return [None, None]
    return [round(0 if k == 0 else beta.ppf(.025, k, n-k+1), 3), round(1 if k == n else beta.ppf(.975, k+1, n-k), 3)]

used = {u["variant"]: u for u in json.load(open(U + "data/scored/function_summary.json"))["protein_check"]["used"]}
partner = {int(r["classic_residue"]): r for r in csv.DictReader(open(U + "src/nf1study/resources/partner_context.csv")) if r["classic_residue"]}
th = {}
for r in csv.DictReader(open(HERE / "thermompnn_7PGR_full_chain.csv")):
    th[(int(r["position_index"]) + 4, r["mutation"])] = float(r["ddG_pred"])

fx = {}
for r in csv.DictReader(open(U + "data/stability/foldx/foldx_results.csv")):
    fx[(r["numbering"], int(r["residue"]), r["mutation"])] = r
def num(x):
    try: return float(x)
    except (TypeError, ValueError): return None
rows = []
for r in csv.DictReader(open(HERE / "protein68.csv")):
    u = used[r["variant"]]; c = int(r["classic"]); p = partner.get(c, {})
    flags = u["flags"]
    orig = []
    if "buried" in flags: orig.append("buried")
    if p.get("ras_status") == "contact": orig.append("touches RAS")
    if p.get("spred1_status") == "contact": orig.append("touches SPRED1")
    if p.get("lipid_landmark") == "1": orig.append("lipid landmark")
    added = []
    if "proline_breaks_helix" in flags: added.append("proline in helix")
    if "arginine_finger" in flags or "near_arginine_finger" in flags: added.append("arginine finger or neighbour")
    d = th.get((int(r["mane"]), r["mut"])) if r["in_7PGR"] == "yes" else None
    fw = fx.get(("mane", int(r["mane"]), r["mut"]), {}); fc = fx.get(("classic", c, r["mut"]), {})
    binds = {k: num(fc.get(k)) for k in ("binding_kras_6OB2", "binding_spred1_6V65", "binding_kras_6V65")}
    rows.append(dict(variant=r["variant"], protein=r["protein"], lost=u["lost"], am=float(u["am"]), ddg=d,
                     foldx=num(fw.get("foldx_whole_chain")), binds=binds, orig=orig, added=added))

def table(f, sel=None):
    sel = sel or rows
    tp = sum(1 for r in sel if r["lost"] and f(r) is True); fn = sum(1 for r in sel if r["lost"] and f(r) is False)
    fp = sum(1 for r in sel if not r["lost"] and f(r) is True); tn = sum(1 for r in sel if not r["lost"] and f(r) is False)
    none = sum(1 for r in sel if f(r) is None)
    return {"lost_called_damaging": [tp, tp+fn, ci(tp, tp+fn)], "kept_called_not_damaging": [tn, tn+fp, ci(tn, tn+fp)], "no_call": none}

am = lambda r: r["am"] >= AM_CUT
stab = lambda r: None if r["ddg"] is None else r["ddg"] >= TH_CUT
struct_orig = lambda r: bool(r["orig"])
fold = lambda r: None if r["foldx"] is None else r["foldx"] >= FX_CUT
stab_either = lambda r: (stab(r) is True) or (fold(r) is True)
bind = lambda r: any(v is not None and v >= BIND_CUT for v in r["binds"].values())
in_complex = [r for r in rows if any(v is not None for v in r["binds"].values())]
struct_all = lambda r: bool(r["orig"] or r["added"])
def series(use_stab, struct):
    return lambda r: am(r) and ((use_stab and stab(r) is True) or struct(r))
rules = {
  "AlphaMissense alone": am,
  "ThermoMPNN alone (>=1.0)": stab,
  "AM + stability only": series(True, lambda r: False),
  "AM + earlier 4 structure flags": series(False, struct_orig),
  "AM + stability OR earlier 4 flags": series(True, struct_orig),
  "AM + stability OR all 6 flags (2 post hoc)": series(True, struct_all),
  "FoldX alone (>=1.6)": fold,
  "ThermoMPNN OR FoldX": lambda r: None if (r["ddg"] is None and r["foldx"] is None) else stab_either(r),
  "AM + (ThermoMPNN or FoldX) only": lambda r: am(r) and stab_either(r),
  "AM + (either stability OR earlier 4 flags)": lambda r: am(r) and (stab_either(r) or struct_orig(r)),
  "AM + (either stability OR 4 flags OR binding)": lambda r: am(r) and (stab_either(r) or struct_orig(r) or bind(r)),
}
out = {k: table(f) for k, f in rules.items()}
out["binding_alone_in_complex_variants"] = table(lambda r: bind(r), in_complex)
out["n_in_complex"] = len(in_complex)
fl = [r["foldx"] for r in rows if r["lost"] and r["foldx"] is not None]; fk = [r["foldx"] for r in rows if not r["lost"] and r["foldx"] is not None]
out["foldx_auc"] = round(sum((a > b) + 0.5*(a == b) for a in fl for b in fk) / (len(fl)*len(fk)), 3)
out["foldx_median_lost_kept"] = [round(statistics_median(fl), 2), round(statistics_median(fk), 2), len(fl), len(fk)]
import statistics as st
lost = [r["ddg"] for r in rows if r["lost"] and r["ddg"] is not None]; kept = [r["ddg"] for r in rows if not r["lost"] and r["ddg"] is not None]
out["thermompnn_median_lost_kept"] = [round(st.median(lost), 2), round(st.median(kept), 2), len(lost), len(kept)]
from scipy.stats import mannwhitneyu
out["thermompnn_mannwhitney_p"] = round(mannwhitneyu(lost, kept, alternative="greater").pvalue, 4)
# AUC
auc = sum((a > b) + 0.5*(a == b) for a in lost for b in kept) / (len(lost)*len(kept)); out["thermompnn_auc"] = round(auc, 3)
lst = []
for r in rows:
    f = rules["AM + stability OR all 6 flags (2 post hoc)"](r)
    f = rules["AM + (either stability OR 4 flags OR binding)"](r)
    lst.append({"protein": r["protein"], "lab": "lost" if r["lost"] else "kept", "am": r["am"], "thermompnn": r["ddg"], "foldx": r["foldx"],
                "binding_kras_6OB2": r["binds"]["binding_kras_6OB2"], "binding_spred1_6V65": r["binds"]["binding_spred1_6V65"], "binding_kras_6V65": r["binds"]["binding_kras_6V65"],
                "flags": "; ".join(r["orig"] + [a + " (post hoc)" for a in r["added"]]),
                "series_call": "damaging" if f else ("uncertain" if am(r) else "below AM cut")})
out["variants"] = lst
json.dump(out, open(HERE / "protein_layers_summary.json", "w"), indent=1)
with open(HERE / "protein_layers_variants.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(lst[0])); w.writeheader(); w.writerows(lst)
for k in rules: print(f"{k:45s} lost {out[k]['lost_called_damaging'][:2]}  kept-not-flagged {out[k]['kept_called_not_damaging'][:2]}  no call {out[k]['no_call']}")
print("binding alone, among", out["n_in_complex"], "variants in a complex:", out["binding_alone_in_complex_variants"])
print("FoldX median lost/kept", out["foldx_median_lost_kept"], "AUC", out["foldx_auc"])
print("ThermoMPNN median lost/kept", out["thermompnn_median_lost_kept"], "AUC", out["thermompnn_auc"], "p", out["thermompnn_mannwhitney_p"])
print("kept but series says damaging:", [(x["protein"], x["am"], x["thermompnn"], x["foldx"], x["flags"]) for x in lst if x["lab"]=="kept" and x["series_call"]=="damaging"])
print("lost but not damaging:", [(x["protein"], x["am"], x["thermompnn"], x["foldx"], x["binding_kras_6OB2"], x["binding_spred1_6V65"], x["binding_kras_6V65"], x["flags"], x["series_call"]) for x in lst if x["lab"]=="lost" and x["series_call"]!="damaging"])

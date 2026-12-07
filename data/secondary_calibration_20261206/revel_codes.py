"""Secondary (2026-12-06): missense codes at the ClinGen NF1 panel REVEL cut-offs, beside the pre-registered
AlphaMissense 0.564 call. REVEL joined independently by GRCh38 position and letters from the official v1.3
NF1-region extract, amino acids checked, then cross-checked against the Grok join file.
Rules fixed before counting: PP3 REVEL >= 0.641; BP4 REVEL <= 0.248; in between no code."""
import csv, json, re, sys
sys.path.insert(0, "/home/claude/nf1/twoofthree"); sys.path.insert(0, "/home/claude/nf1/splice_compare")
from cmap import Classic
from score_splice_predictors import Ref
from scipy.stats import beta

U = "/mnt/user-data/uploads/NF reasearch with calude. /nf1-variant-study/"
OUT = sys.argv[1]
C = Classic(31095310); R = Ref("/home/claude/nf1/splice_compare/chr17.fa")
REV = {}
for r in csv.DictReader(open(U + "data/sources/revel/revel_v1.3_NF1_region_grch38.tsv"), delimiter="\t"):
    REV.setdefault((int(r["grch38_pos"]), r["ref"], r["alt"]), []).append((r["aaref"], r["aaalt"], float(r["REVEL"])))
THREE = dict(Ala="A", Arg="R", Asn="N", Asp="D", Cys="C", Gln="Q", Glu="E", Gly="G", His="H", Ile="I", Leu="L", Lys="K", Met="M",
             Phe="F", Pro="P", Ser="S", Thr="T", Trp="W", Tyr="Y", Val="V")


def revel(pos, ref, alt, wt, mut):
    hits = REV.get((pos, ref, alt), [])
    good = [s for a, b, s in hits if a == wt and b == mut]
    if good:
        return max(good), "matched"
    return (None, "not found" if not hits else "amino acid mismatch")


def code(s):
    return "missing" if s is None else ("PP3" if s >= 0.641 else ("BP4" if s <= 0.248 else "no_code"))


def ci(k, n):
    return None if n == 0 else [round(0.0 if k == 0 else float(beta.ppf(.025, k, n - k + 1)), 3), round(1.0 if k == n else float(beta.ppf(.975, k + 1, n - k)), 3)]


def auc(rows, key):
    p = [r[key] for r in rows if r["truth"] and r[key] is not None]; n = [r[key] for r in rows if not r["truth"] and r[key] is not None]
    if not p or not n:
        return None
    return round(sum((a > b) + 0.5 * (a == b) for a in p for b in n) / (len(p) * len(n)), 3)


def lab68():
    rows = []
    for r in csv.DictReader(open(U + "data/stability/protein68.csv")):
        m = re.fullmatch(r"c\.(\d+)([ACGT])>([ACGT])", r["variant"])
        g = C.g(m.group(1)); ok = R.get(g, g) == m.group(2)
        s, st = revel(g, m.group(2), m.group(3), r["wt"], r["mut"]) if ok else (None, "reference mismatch")
        rows.append(dict(name=r["variant"], protein=r["protein"], truth=r["lost"] == "True", am=float(r["am"]) if r["am"] else None,
                         revel=s, status=st, genomic=f"17:g.{g}{m.group(2)}>{m.group(3)}"))
    return rows


def unseen():
    rows = []
    for r in csv.DictReader(open("/home/claude/nf1/unseen/unseen_variants.csv")):
        if r["protein_test"] != "1":
            continue
        m = re.fullmatch(r"17:g\.(\d+)([ACGT])>([ACGT])", r["name"])
        wt, mut = THREE.get(r["ref_aa"], r["ref_aa"]), THREE.get(r["alt_aa"], r["alt_aa"])
        s, st = revel(int(m.group(1)), m.group(2), m.group(3), wt, mut)
        rows.append(dict(name=r["name"], protein=r["hgvs_p"], truth=r["arm"] == "pathogenic", am=float(r["am_score"]) if r["am_score"] else None,
                         revel=s, status=st, genomic=r["name"]))
    return rows


def summary(rows):
    o = {}
    for lab, t in (("positive (lost / pathogenic)", True), ("negative (kept / benign)", False)):
        s = [r for r in rows if r["truth"] == t]
        c = {}
        for r in s:
            c[code(r["revel"])] = c.get(code(r["revel"]), 0) + 1
        am = sum(r["am"] is not None and r["am"] >= 0.564 for r in s)
        o[lab] = {"n": len(s), "revel_codes": c, "alphamissense_0.564_damaging": [am, len(s), ci(am, len(s))]}
    o["auc"] = {"revel": auc(rows, "revel"), "alphamissense": auc(rows, "am")}
    o["join_status"] = {k: sum(r["status"] == k for r in rows) for k in {r["status"] for r in rows}}
    return o


def main():
    L, V = lab68(), unseen()
    grok = {r["variant_id"]: r for r in csv.DictReader(open(U + "data/sources/revel_nf1_testsets_20261206.csv"))}
    diff = [(r["name"], r["revel"], grok[r["name"]]["revel_score"]) for r in L if r["name"] in grok and r["revel"] is not None
            and grok[r["name"]]["revel_score"] and abs(float(grok[r["name"]]["revel_score"]) - r["revel"]) > 1e-6]
    res = {"rules": __doc__, "lab68": summary(L), "unseen_protein": summary(V),
           "crosscheck_vs_grok_join_lab68": {"compared": sum(r["name"] in grok for r in L), "score_differences": diff}}
    json.dump(res, open(OUT + "/missense_codes_summary.json", "w"), indent=1)
    with open(OUT + "/missense_codes_per_variant.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["set", "name", "protein", "genomic", "truth_positive", "alphamissense", "am_0.564", "revel", "revel_code", "join"])
        for lab, rows in (("lab68", L), ("unseen_protein", V)):
            for r in rows:
                w.writerow([lab, r["name"], r["protein"], r["genomic"], r["truth"], r["am"], None if r["am"] is None else r["am"] >= 0.564,
                            r["revel"], code(r["revel"]), r["status"]])
    print(json.dumps({k: v for k, v in res.items() if k != "rules"}, indent=1))


main()

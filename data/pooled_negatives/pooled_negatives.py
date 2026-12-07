"""Pooled RNA-normal / RNA-abnormal exon-edge variants (PLAN_POOLED_NEGATIVES_AND_FREQUENCY.md, part 1). Descriptive, post hoc."""
import csv, json, re, sys
from scipy.stats import beta
sys.path.insert(0, "/home/claude/nf1/twoofthree")
from analyse_two_of_three import two_of_three, num

E = "/home/claude/nf1/edgefa/"


def ci(k, n):
    return None if n == 0 else [round(0.0 if k == 0 else float(beta.ppf(.025, k, n - k + 1)), 3), round(1.0 if k == n else float(beta.ppf(.975, k + 1, n - k)), 3)]


def mane_to_classic(name):
    def f(m):
        v = int(m.group(0))
        if 4111 <= v <= 4173:
            raise ValueError("alternative exon")
        return str(v - 63 if v > 4173 else v)
    try:
        return re.sub(r"(?<=c\.)\d+|(?<=_)\d+", f, name)
    except ValueError:
        return None


def deltas(d):
    try:
        return [float(x) for x in d.split("|")[:4]]
    except (AttributeError, ValueError):
        return None


def panel(r):
    d = r["d"]
    if not d:
        return None
    ag, al, dg, dl = d
    return (max(ag, dg) >= .4 and max(al, dl) >= .4) or max(d) >= .6


def sai05(r):
    return None if r["sai"] is None else r["sai"] >= .5


def pang02(r):
    return None if r["pang"] is None else r["pang"] >= .2


RULES = {"SpliceAI 0.5": sai05, "ClinGen panel PP3": panel, "Pangolin 0.2": pang02, "Two of three": two_of_three}


def main():
    pool, seen = [], set()

    def add(name, source, truth, sai, pang, mes, det):
        key = re.sub(r"(del|dup)[ACGT]+$", r"\1", name)   # c.X_Ydel and c.X_YdelGTT are the same variant
        if key in seen:
            return
        seen.add(key)
        pool.append(dict(name=name, source=source, truth=truth, position="exon_edge", sai=sai, pang=pang, mes=mes, d=deltas(det)))

    for r in csv.DictReader(open("/home/claude/nf1/splice_compare/splice_compare_variants.csv")):
        if r["position"] == "exon_edge":
            add(r["variant"], r["set"], "changed" if r["truth"] == "yes" else "unchanged", num(r["sai"]), num(r["pang"]), num(r["mes"]), r["sai_detail"])
    det = {}
    for f in ("evans_sai.csv", "agez_sai.csv"):
        for r in csv.DictReader(open("/home/claude/nf1/twoofthree/" + f)):
            det[r["variant"]] = r["spliceai_detail"]
    for r in csv.DictReader(open("/home/claude/nf1/twoofthree/two_of_three_scored.csv")):
        if r["position"] == "exon_edge":
            add(r["name"], "evans2016" if r["source"] == "27322474" else "agez2020", r["truth"], num(r["sai"]), num(r["pang"]), num(r["mes"]), det.get(r["name"]))
    sai = {r["variant"]: r for r in csv.DictReader(open(E + "all_sai.csv"))}
    pang = {r["variant"]: num(r["pangolin"]) for r in csv.DictReader(open(E + "all_pang.csv"))}
    mes = {r["variant"]: num(r["maxentscan"]) for r in csv.DictReader(open(E + "all_mes.csv"))}
    for r in csv.DictReader(open(E + "svdb_set.csv")):
        if r["position"] != "exon_edge" or r["truth"] not in ("changed", "unchanged") or r["ref_ok"] != "1":
            continue
        cl = mane_to_classic(r["name"])
        if cl is None:
            continue
        s = sai.get(r["name"], {})
        add(cl, "splicevardb", r["truth"], num(s.get("spliceai")), pang.get(r["name"]), mes.get(r["name"]), s.get("spliceai_detail"))

    def table(rows):
        o = {}
        for k, f in RULES.items():
            ch = [f(r) for r in rows if r["truth"] == "changed"]; un = [f(r) for r in rows if r["truth"] == "unchanged"]
            ch = [x for x in ch if x is not None]; un = [x for x in un if x is not None]
            o[k] = {"changed_caught": [sum(ch), len(ch), ci(sum(ch), len(ch))], "unchanged_false_alarms": [sum(un), len(un), ci(sum(un), len(un))]}
        return o

    res = {"n_by_source": {}, "pooled_all": table(pool), "pooled_without_first_set": table([r for r in pool if r["source"] != "first_set"]),
           "by_source": {}}
    for s in sorted({r["source"] for r in pool}):
        sub = [r for r in pool if r["source"] == s]
        res["n_by_source"][s] = {"changed": sum(r["truth"] == "changed" for r in sub), "unchanged": sum(r["truth"] == "unchanged" for r in sub)}
        res["by_source"][s] = table(sub)
    res["unchanged_variants"] = [{"name": r["name"], "source": r["source"], "spliceai": r["sai"], "pangolin": r["pang"], "maxentscan": r["mes"],
                                  **{k: f(r) for k, f in RULES.items()}} for r in pool if r["truth"] == "unchanged"]
    json.dump(res, open("pooled_summary.json", "w"), indent=1)
    print("n by source", res["n_by_source"])
    for lab in ("pooled_all", "pooled_without_first_set"):
        print("==", lab)
        for k, t in res[lab].items():
            print(f"  {k:18s} caught {t['changed_caught'][:2]}  false alarms {t['unchanged_false_alarms'][0]}/{t['unchanged_false_alarms'][1]} {t['unchanged_false_alarms'][2]}")
    print("unchanged:", [(u["name"], u["source"], u["Pangolin 0.2"], u["SpliceAI 0.5"]) for u in res["unchanged_variants"]])


main()

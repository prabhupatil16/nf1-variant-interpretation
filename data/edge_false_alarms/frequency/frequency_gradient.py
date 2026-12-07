"""gnomAD frequency gradient of flags (PLAN_POOLED_NEGATIVES_AND_FREQUENCY.md, part 2). Descriptive, post hoc.
Exon-edge single-letter changes eligible under Part B of PLAN_EDGE_FALSE_ALARMS.md (plan-literal: no answer-key exclusion),
now including singletons. Groups by allele count: 1; 2; 3-9; >=10. Cochran-Armitage trend test (two-sided)."""
import csv, json, math, sys
sys.path.insert(0, "/home/claude/nf1/twoofthree")
from analyse_two_of_three import two_of_three, num
from scipy.stats import norm, beta


def ci(k, n):
    return None if n == 0 else [round(0.0 if k == 0 else float(beta.ppf(.025, k, n - k + 1)), 3), round(1.0 if k == n else float(beta.ppf(.975, k + 1, n - k)), 3)]


def load(prefix):
    s = {r["variant"]: r for r in csv.DictReader(open(prefix + "sai.csv"))}
    p = {r["variant"]: num(r["pangolin"]) for r in csv.DictReader(open(prefix + "pang.csv"))}
    m = {r["variant"]: num(r["maxentscan"]) for r in csv.DictReader(open(prefix + "mes.csv"))}
    return s, p, m


S1, P1, M1 = load("all_")
S3, P3, M3 = load("excl4_")
S2, P2, M2 = load("single_")
S, P, M = {**S1, **S2, **S3}, {**P1, **P2, **P3}, {**M1, **M2, **M3}


def panel(r):
    try:
        ag, al, dg, dl = [float(x) for x in S[r["name"]]["spliceai_detail"].split("|")[:4]]
    except (KeyError, AttributeError, ValueError):
        return None
    return (max(ag, dg) >= .4 and max(al, dl) >= .4) or max(ag, al, dg, dl) >= .6


def sai05(r):
    v = num(S.get(r["name"], {}).get("spliceai"))
    return None if v is None else v >= .5


def pang02(r):
    v = P.get(r["name"])
    return None if v is None else v >= .2


def tot(r):
    return two_of_three({"position": "exon_edge", "sai": num(S.get(r["name"], {}).get("spliceai")), "pang": P.get(r["name"]), "mes": M.get(r["name"])})


RULES = {"SpliceAI 0.5": sai05, "ClinGen panel PP3": panel, "Pangolin 0.2": pang02, "Two of three": tot}
GROUPS = [("1", lambda a: a == 1), ("2", lambda a: a == 2), ("3-9", lambda a: 3 <= a <= 9), (">=10", lambda a: a >= 10)]


def trend(counts):
    """Cochran-Armitage, scores 0..k-1. counts: list of (flagged, n)."""
    N = sum(n for _, n in counts); R = sum(x for x, _ in counts)
    if N == 0 or R in (0, N):
        return None
    p = R / N
    t = sum(i * (x - n * p) for i, (x, n) in enumerate(counts))
    v = p * (1 - p) * (sum(i * i * n for i, (_, n) in enumerate(counts)) - sum(i * n for i, (_, n) in enumerate(counts)) ** 2 / N)
    z = t / math.sqrt(v)
    return {"z": round(z, 3), "p_two_sided": round(2 * (1 - norm.cdf(abs(z))), 5)}


def main():
    pa = "plan-literal" if len(sys.argv) < 2 else sys.argv[1]
    rows = [r for r in csv.DictReader(open("gnomad_set.csv"))
            if r["status"] == "eligible" or (pa == "plan-literal" and r["status"] == "excluded: in earlier answer key or panel")]
    res = {"set": pa, "n": len(rows), "groups": {}}
    for k, f in RULES.items():
        cnt = []
        for g, sel in GROUPS:
            sub = [f(r) for r in rows if sel(int(r["ac"]))]
            sub = [x for x in sub if x is not None]
            cnt.append((sum(sub), len(sub)))
            res["groups"].setdefault(g, {})[k] = [sum(sub), len(sub), ci(sum(sub), len(sub))]
        res.setdefault("trend", {})[k] = trend(cnt)
    json.dump(res, open(f"frequency_gradient_{pa}.json", "w"), indent=1)
    print(pa, "n =", res["n"])
    for g in res["groups"]:
        print(f"  allele count {g:5s}", {k: v[:2] for k, v in res["groups"][g].items()})
    print("  trend:", res["trend"])


main()

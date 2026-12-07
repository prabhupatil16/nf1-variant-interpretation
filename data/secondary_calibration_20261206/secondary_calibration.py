"""Secondary (dated 2026-12-06) analysis: splicing evidence codes at the ClinGen NF1 panel cut-offs
(CSpec GN109 v1.0, NF1), with Walker 2023 cut-offs as a sensitivity arm. The pre-registered results
(SpliceAI 0.5 etc.) stay primary. No score is recomputed: existing per-variant SpliceAI outputs are reused.

Rules, fixed before any count below was produced:
  Panel PP3 (splicing): SpliceAI gain >= 0.4 AND loss >= 0.4 (donor or acceptor), OR any one score >= 0.6.
  Panel BP4 (splicing): no SpliceAI score >= 0.18.  In between: no code.
  Walker 2023: PP3 if max >= 0.2; BP4 if max <= 0.1; in between: no code.
  Canonical +/-1,2: PVS1, not PP3 (counted, not coded).
  Triage flag (research): Pangolin >= 0.2 at an exon edge.
  SpliceAI detail order: DS_AG | DS_AL | DS_DG | DS_DL.
  Where only the maximum score is stored (unseen ClinVar set), panel PP3 = max >= 0.6, and variants with
  0.4 <= max < 0.6 are reported as 'undetermined' (the gain-and-loss arm cannot be checked).
"""
import csv, json, sys
from scipy.stats import beta

OUT = sys.argv[1]


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def ci(k, n):
    if n == 0:
        return None
    return [round(0.0 if k == 0 else float(beta.ppf(.025, k, n - k + 1)), 3), round(1.0 if k == n else float(beta.ppf(.975, k + 1, n - k)), 3)]


def deltas(d):
    if not d:
        return None
    p = d.split("|")
    try:
        return [float(x) for x in p[:4]]
    except ValueError:
        return None


def code_panel(r):
    d = r.get("d")
    if d:
        ag, al, dg, dl = d
        mx = max(d)
        if (max(ag, dg) >= 0.4 and max(al, dl) >= 0.4) or mx >= 0.6:
            return "PP3"
        return "BP4" if mx < 0.18 else "no_code"
    mx = r.get("max")
    if mx is None:
        return "no_score"
    if mx >= 0.6:
        return "PP3"
    if mx < 0.18:
        return "BP4"
    return "undetermined" if mx >= 0.4 else "no_code"


def code_walker(r):
    mx = max(r["d"]) if r.get("d") else r.get("max")
    if mx is None:
        return "no_score"
    return "PP3" if mx >= 0.2 else ("BP4" if mx <= 0.1 else "no_code")


def sai05(r):
    mx = max(r["d"]) if r.get("d") else r.get("max")
    return None if mx is None else mx >= 0.5


def flag(r):
    return r["position"] == "exon_edge" and r.get("pang") is not None and r["pang"] >= 0.2


def summarise(rows):
    out = {}
    for truth in ("changed", "unchanged"):
        s = [r for r in rows if r["truth"] == truth]
        o = {"n": len(s)}
        for name, f in (("panel", code_panel), ("walker", code_walker)):
            c = {}
            for r in s:
                c[f(r)] = c.get(f(r), 0) + 1
            o[name] = c
        k = sum(bool(sai05(r)) for r in s)
        o["spliceai_0.5_positive"] = [k, len(s), ci(k, len(s))]
        pp3 = o["panel"].get("PP3", 0)
        o["panel_PP3_rate"] = [pp3, len(s), ci(pp3, len(s))]
        bp4 = o["panel"].get("BP4", 0)
        o["panel_BP4_rate"] = [bp4, len(s), ci(bp4, len(s))]
        # triage: among variants the panel does not code PP3, how many Pangolin flags at exon edges
        nopp3 = [r for r in s if code_panel(r) != "PP3"]
        o["not_PP3_but_pangolin_flag"] = [sum(flag(r) for r in nopp3), len(nopp3)]
        o["BP4_but_pangolin_flag"] = [sum(flag(r) for r in s if code_panel(r) == "BP4"), bp4]
        out[truth] = o
    return out


def block(rows):
    tested = [r for r in rows if r["position"] != "canonical"]
    return {"canonical_not_coded": len(rows) - len(tested), "all_non_canonical": summarise(tested),
            "exon_edge": summarise([r for r in tested if r["position"] == "exon_edge"]),
            "outside_exon_edge": summarise([r for r in tested if r["position"] != "exon_edge"])}


def load_first():
    rows = []
    for r in csv.DictReader(open("/home/claude/nf1/splice_compare/splice_compare_variants.csv")):
        if r["split"] != "test":
            continue
        rows.append(dict(name=r["variant"], set=r["set"], truth="changed" if r["truth"] == "yes" else "unchanged", position=r["position"],
                         d=deltas(r["sai_detail"]), max=num(r["sai"]), pang=num(r["pang"])))
    return rows


def load_rna():
    det = {}
    for f in ("evans_sai.csv", "agez_sai.csv"):
        for r in csv.DictReader(open("/home/claude/nf1/twoofthree/" + f)):
            det[r["variant"]] = r["spliceai_detail"]
    rows = []
    for r in csv.DictReader(open("/home/claude/nf1/twoofthree/two_of_three_scored.csv")):
        rows.append(dict(name=r["name"], status=r["status"], truth=r["truth"], position=r["position"], d=deltas(det.get(r["name"])),
                         max=num(r["sai"]), pang=num(r["pang"])))
    return rows


def load_unseen():
    rows = []
    for r in csv.DictReader(open("/home/claude/nf1/unseen/unseen_scored.csv")):
        if r["splicing_test"] != "1":
            continue
        rows.append(dict(name=r["name"], truth="changed" if r["arm"] == "pathogenic" else "unchanged", position=r["position"],
                         d=None, max=num(r["sai"]), pang=num(r["pang"])))
    return rows


def main():
    first, rna, unseen = load_first(), load_rna(), load_unseen()
    res = {"rules": __doc__,
           "first_rna_set_test_split": block(first),
           "evans_agez_rna_primary_fresh": block([r for r in rna if r["status"] == "fresh"]),
           "evans_agez_rna_secondary_all": block(rna),
           "unseen_clinvar_splicing": block(unseen),
           "detail_coverage": {"first": sum(r["d"] is not None for r in first), "first_n": len(first),
                               "rna": sum(r["d"] is not None for r in rna), "rna_n": len(rna)}}
    json.dump(res, open(OUT + "/splice_codes_summary.json", "w"), indent=1)
    with open(OUT + "/splice_codes_per_variant.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["set", "name", "truth", "position", "ds_ag", "ds_al", "ds_dg", "ds_dl", "spliceai_max", "pangolin",
                    "panel_code", "walker_code", "spliceai_0.5", "pangolin_flag_exon_edge"])
        for label, rows in (("first_test", first), ("evans_agez", rna), ("unseen_clinvar", unseen)):
            for r in rows:
                d = r["d"] or [None] * 4
                w.writerow([label, r["name"], r["truth"], r["position"], *d, max(r["d"]) if r["d"] else r["max"], r["pang"],
                            code_panel(r) if r["position"] != "canonical" else "PVS1 (canonical)", code_walker(r), sai05(r), flag(r)])
    for k in ("first_rna_set_test_split", "evans_agez_rna_primary_fresh", "unseen_clinvar_splicing"):
        b = res[k]
        print("==", k, "canonical not coded:", b["canonical_not_coded"])
        for part in ("all_non_canonical", "exon_edge"):
            for t in ("changed", "unchanged"):
                o = b[part][t]
                print(f"  {part:18s} {t:9s} n={o['n']:4d} panel={o['panel']} walker={o['walker']} sai0.5={o['spliceai_0.5_positive'][0]} "
                      f"notPP3_but_pang={o['not_PP3_but_pangolin_flag']} BP4_but_pang={o['BP4_but_pangolin_flag']}")
    print("detail coverage", res["detail_coverage"])


main()

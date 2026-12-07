"""One page with the headline number of every analysis, copied by code from the analyses' own summaries.

    python -m nf1study.results_at_a_glance        (no internet needed; run it after the analyses)

Nothing is computed here and nothing is typed: each figure is read from the JSON file the analysis wrote.
A figure whose file is missing is shown as "not run yet". The page is rewritten on every run.
"""
import csv
import datetime
import json
import sys
from pathlib import Path

from . import __version__

ROOT = Path(__file__).resolve().parents[2]
SCORED = ROOT / "data" / "scored"
PANEL = ROOT / "data" / "panel"
OUT = ROOT / "RESULTS_AT_A_GLANCE.md"


def _json(path):
    try:
        return json.loads(Path(path).read_text())
    except (OSError, ValueError):
        return None


def _rows(path):
    try:
        with open(path, newline="") as f:
            return list(csv.DictReader(f))
    except OSError:
        return []


def _pct(k, n):
    return f"{k} of {n}" + (f" ({100 * k / n:.0f}%)" if n else "")


def _rate(d):
    """{'k':..,'n':..,'ci95':[lo,hi]} -> '12 of 14 (86%, 57 to 98)'."""
    if not d:
        return "not run yet"
    lo, hi = d.get("ci95", [None, None])
    span = f", {100 * lo:.0f} to {100 * hi:.0f}" if lo is not None else ""
    return f"{d['k']} of {d['n']} ({100 * d['k'] / d['n']:.0f}%{span})" if d.get("n") else f"{d.get('k', 0)} of 0"


def status_lines():
    scored, review = _rows(SCORED / "variants_scored.csv"), _rows(SCORED / "needs_review.csv")
    waiting = sorted({r["dna_change_reported"] for r in review if "needs one run with internet" in r["reason"]
                      or "no connection" in r["reason"]})
    partly = sorted({r["dna_change_reported"] for r in review if r["reason"].startswith("scored, but")})
    unread = sorted({r["dna_change_reported"] for r in review if "not a DNA change this tool can read" in r["reason"]})
    other = sorted({r["dna_change_reported"] for r in review} - set(waiting) - set(unread))
    L = [f"- Variant entries with a class: {len(scored)}.",
         f"- Waiting for a lookup (one run of `run_all.command` with internet): {len(waiting)}"
         + (f", of which {len(partly)} are scored already and wait only for a second lookup." if partly else "."),
         f"- Names the tool cannot read: {len(unread)}" + (f" ({'; '.join(unread)})." if unread else "."),
         f"- Left for a person for another reason: {len(other)}" + (f" ({'; '.join(other)})." if other else ".")]
    return L


def splicing_lines():
    L = []
    st = _json(SCORED / "stage2_summary.json")
    if st:
        a = st["splicing_holdout"]["all"]
        L.append(f"- First set (Milan, patient RNA, {a['n']} variants; the rule was fixed before it): caught {_rate(a['sensitivity'])}, "
                 f"correctly left alone {_rate(a['specificity'])}.")
    s = _json(SCORED / "splicing_sets_summary.json")
    if not s:
        return L + ["- Fresh sets: not run yet."]
    L += ["", "Fresh variants only, canonical sites included. \"Caught\" = splicing changes found; \"false alarms\" = called, but the laboratory saw no change.",
          "", "| Set | Fresh, with a call | Waiting for a lookup | 0.5 everywhere (the tool's rule): caught | false alarms | Exon-edge rule (candidate): caught | false alarms | 0.2 everywhere: caught | false alarms |",
          "|---|---|---|---|---|---|---|---|---|"]

    def cells(rules):
        out = []
        for key in ("rule_0.5", "rule_exon_edge", "rule_0.2"):
            a = rules[key]["all"]
            out += [f"{a['tp']} of {a['tp'] + a['fn']}", f"{a['fp']} of {a['fp'] + a['tn']}"]
        return out

    for name, d in s["sets"].items():
        wait = len(d["scoring_status"].get("not_yet_looked_up", []))
        L.append("| " + " | ".join([d["label"], str(d["scoring_status"]["with_a_call"]), str(wait)] + cells(d["rules"])) + " |")
    p = s["pooled_fresh_sets"]
    L.append("| " + " | ".join(["All four, each variant once (POST HOC)", str(p["scoring_status"]["with_a_call"]),
                                str(len(p["scoring_status"].get("not_yet_looked_up", [])))] + cells(p["rules"])) + " |")
    for key, label in (("rule_0.5", "0.5 everywhere"), ("rule_exon_edge", "exon-edge rule"), ("rule_0.2", "0.2 everywhere")):
        a = p["rules"][key]["all"]
        L.append(f"- Pooled, {label}: caught {_rate(a['sensitivity'])}; correctly left alone {_rate(a['specificity'])}.")
    pair = p.get("paired_without_canonical_sites", {}).get("exon_edge_rule_vs_0.5_everywhere", {}).get("called_by_rule_exon_edge_only", {})
    if pair:
        L.append(f"- What the exon-edge rule adds over 0.5 everywhere (pooled): {len(pair.get('splicing_changed', []))} more real changes "
                 f"({', '.join(pair.get('splicing_changed', [])) or 'none'}) and {len(pair.get('unchanged', []))} more false alarms.")
    ag = s["sets"].get("seoul", {}).get("score_agreement_with_printed")
    if ag:
        L.append(f"- Our SpliceAI score against the score the Seoul authors printed: within 0.05 for {ag['within_0.05']} of {ag['compared']}.")
    L.append("- Detail, every miss and every false alarm by name: `RESULTS_SPLICING_SETS.md`.")
    return L


def protein_lines():
    f = _json(SCORED / "function_summary.json")
    if not f:
        return ["- Not run yet."]
    pc = f["protein_check"]
    prim = pc["primary_alphamissense_0.564"]
    L = [f"- Missense variants with a laboratory result, after the planned exclusions: {prim['tp'] + prim['fn'] + prim['fp'] + prim['tn']} "
         f"({prim['tp'] + prim['fn']} lost function, {prim['fp'] + prim['tn']} kept it).",
         f"- AlphaMissense at the tool's cut (0.564): flagged {_pct(prim['sensitivity'][0], prim['sensitivity'][1])} of those that lost function "
         f"and left alone {_pct(prim['specificity'][0], prim['specificity'][1])} of those that kept it."]
    ph = f.get("protein_check_post_hoc", {})
    if ph.get("inside_gap_domain") and ph.get("outside_gap_domain"):
        i, o = ph["inside_gap_domain"], ph["outside_gap_domain"]
        L.append(f"- POST HOC, inside the GAP domain: {_pct(*i['sensitivity'][:2])} and {_pct(*i['specificity'][:2])}; "
                 f"outside it: {_pct(*o['sensitivity'][:2])} and {_pct(*o['specificity'][:2])}. The assays measure RAS and SPRED1 function, "
                 "so \"kept\" outside the GAP domain does not mean harmless.")
    cl = f.get("contact_layer", {})
    for key, label, what in (("ras", "RAS", "GAP activity"), ("spred1", "SPRED1", "SPRED1 binding")):
        m = cl.get(key, {}).get("contact_4.5", {}).get("main")
        if m:
            L.append(f"- Contact layer, {label} (exploratory): {what} lost in {m['lost_in_group']} of {m['lost_in_group'] + m['kept_in_group']} "
                     f"variants at residues that touch {label} and in {m['lost_outside']} of {m['lost_outside'] + m['kept_outside']} elsewhere "
                     f"(Fisher p = {m['fisher_p']}).")
    L.append("- Detail: `RESULTS_FUNCTION.md`.")
    return L


def benign_lines():
    b = _json(PANEL / "benign_controls_summary.json")
    if not b:
        return ["- Not run yet."]
    L = []
    for gene in ("NF1", "SPRED1"):
        d = b["results"].get(gene, {}).get("clinvar_benign")
        if not d:
            continue

        def fa(key):
            x = d[key]
            return f"{x['false_alarms']} of {x['n']} ({100 * x['rate']:.1f}%)"
        L.append(f"- {gene}, variants ClinVar lists as benign or likely benign ({d['n']}): protein score false alarms {fa('missense_alphamissense_0.564')} "
                 f"of the missense ones; splicing false alarms {fa('splicing_spliceai_0.5')} at 0.5, {fa('splicing_exon_edge_rule')} under the "
                 f"exon-edge rule, {fa('splicing_spliceai_0.2')} at 0.2 everywhere.")
    L.append("- ClinVar's benign labels partly rest on the same predictors, so these rates are a floor, not an independent test. Detail: `RESULTS_BENIGN_CONTROLS.md`.")
    return L


def cohort_lines():
    c = _json(SCORED / "cohorts_summary.json")
    L = []
    st = _json(SCORED / "stage2_summary.json")
    if st:
        sp = st["spinal_arm"]
        L.append(f"- First cohort (Milan), spinal against classical NF1: damaging missense {sp['damaging_missense']['spinal_nf']} against "
                 f"{sp['damaging_missense']['classical']} (p = {sp['damaging_missense']['fisher_p']}); truncating {sp['truncating']['spinal_nf']} "
                 f"against {sp['truncating']['classical']} (p = {sp['truncating']['fisher_p']}). No second cohort records spinal neurofibromas, "
                 "so this has not been tested again.")
    if not c:
        return L + ["- Other cohorts: not run yet."]
    p = c["scala"]["primary_plexiform_truncating_vs_damaging_missense"]["all_patients_with_a_variant"]
    t, m = p["rate"]["truncating"], p["rate"]["damaging_missense"]
    L.append(f"- Genoa cohort (Scala 2021, {c['scala']['patients_with_a_variant']} patients with a variant), planned primary test: plexiform "
             f"neurofibromas in {_pct(t['k'], t['n'])} with a truncating variant and {_pct(m['k'], m['n'])} with a damaging missense variant "
             f"(odds ratio {p['odds_ratio']}, Fisher p = {p['fisher_p_two_sided']}). The paper reports the same contrast with its own labels.")
    tot = c.get("totals", {})
    if tot:
        L.append(f"- Patients with a variant and clinical features across all cohorts: {tot['total_with_a_variant_entry']} "
                 f"({tot['total_with_a_tool_class_now']} with a tool class now).")
    L.append("- Detail: `RESULTS_COHORTS.md`.")
    return L


def build(now=None):
    L = ["# Results at a glance", "",
         f"Tool version {__version__}. Written by `python -m nf1study.results_at_a_glance` on {now or datetime.date.today().isoformat()}; "
         "rewritten on every run. Every figure is copied from the summary file of its own analysis. The plans (`REPORT_*.md`) were fixed "
         "before the scores were seen; anything marked POST HOC was not in a plan.", "",
         "## Where the scoring stands", ""] + status_lines() + [
         "", "## Splicing: does the tool find the variants that change RNA?", ""] + splicing_lines() + [
         "", "## Protein: does the score agree with laboratory function tests?", ""] + protein_lines() + [
         "", "## False alarms on variants believed harmless", ""] + benign_lines() + [
         "", "## Patients", ""] + cohort_lines() + [""]
    return "\n".join(L)


def main():
    OUT.write_text(build())
    print(f"wrote {OUT.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())

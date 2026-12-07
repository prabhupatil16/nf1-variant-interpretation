"""Splicing answer keys after the first holdout: Padova, Madrid, Seoul and Rotterdam.

Each set has a plan that was fixed in writing before its lookups were seen:

    padova   Morbidoni 2021, minigene assay           REPORT_COHORT2.md
    madrid   Valero 2011, patient RNA                 REPORT_COHORT3.md
    seoul    Ha, Kim and Jang 2021, patient RNA       REPORT_SPLICEAI2021.md, section 5 (open label)
    douben   Douben 2023, exon trap and patient RNA   REPORT_DOUBEN2023FULL.md (follows the Madrid plan)

This module turns those plans into code. It reads the extracted tables, the frozen list of which
variant belongs to which test set, and the tool's bulk table, all at run time. It writes

    data/scored/splicing_sets_summary.json      every count, interval, miss and false alarm
    data/scored/splicing_sets_variants.csv      one line per variant: laboratory result, score, call under each rule
    RESULTS_SPLICING_SETS.md                     the same in plain words

Nothing is decided here. A "call" is read from the tool's own output:

    rule 1  0.5 everywhere      splice_call is 'canonical' or 'predicted'            (the tool's rule)
    rule 2  exon-edge rule      rule 1, or SpliceAI >= 0.2 where Ensembl marks an exon edge   (candidate)
    rule 3  0.2 everywhere      splice_call is 'canonical', 'predicted' or 'possible'
    rule 4  above 0.22          the Seoul authors' own cut-off; reported for the Seoul set only

A variant at a canonical site counts as a positive call whatever its score. A variant that is not
at a canonical site and has no SpliceAI score is left out of the rates and listed. A variant whose
lookup has not been made yet is "not yet scored": left out and listed.

Which variants are "fresh" (never seen in an earlier set) is fixed in
data/panel/splicing_answer_key_sets.csv. That file was written once, on 2026-12-06, by freeze()
below, from the definitions in the four plans; a test checks it against the numbers the plans state.
The analysis uses the frozen file, so a later change to the name reader cannot move a variant in
or out of a test set unnoticed. Any difference between the frozen file and a fresh recomputation is
reported under "fresh_set_drift".

Run from the project folder:
    python -m nf1study.analyze_splicing_sets
    python -m nf1study.analyze_splicing_sets --out DIR      write the two result files elsewhere (trial runs)
    python -m nf1study.analyze_splicing_sets --freeze --force      rewrite the membership file. Only if a plan
                                                                   changes, and then with an entry in the change log.
"""
import collections
import csv
import hashlib
import json
import re
import sys
from pathlib import Path

from . import classify
from .analyze_stage2 import exact_ci, fnum, norm

ROOT = Path(__file__).resolve().parents[2]
SCORED = ROOT / "data" / "scored" / "variants_scored.csv"
REVIEW = ROOT / "data" / "scored" / "needs_review.csv"
MEMBERS = ROOT / "data" / "panel" / "splicing_answer_key_sets.csv"
SUMMARY_NAME = "splicing_sets_summary.json"
VARIANTS_NAME = "splicing_sets_variants.csv"
RESULTS_NAME = "RESULTS_SPLICING_SETS.md"

SEOUL_CUT = 0.22          # Ha, Kim and Jang 2021: "score above 0.22" (their ROC cut-off, not ours)
AGREE_WITHIN = 0.05       # REPORT_SPLICEAI2021.md section 5, item 1

FIRST_COHORTS = ("paterra2022_table3_families.csv", "paterra2022_table4_snf.csv",
                 "paterra2022_table5_classical.csv", "napolitano2022_table1.csv")
PANEL = "data/panel/vep_lookups_2026-12-05.csv"

# Order = the order in which the sets entered the project. In the pooled table a variant found in
# two sets is counted in the earlier one.
SETS = collections.OrderedDict([
    ("padova", {"label": "Padova (Morbidoni 2021)", "truth_from": "minigene assay",
                "file": "morbidoni2021_minigene.csv", "plan": "REPORT_COHORT2.md",
                "earlier": ("first_cohorts", "panel"), "kinds": "all variants in the table"}),
    ("madrid", {"label": "Madrid (Valero 2011)", "truth_from": "patient RNA",
                "file": "valero2011_tables.csv", "plan": "REPORT_COHORT3.md",
                "earlier": ("first_cohorts", "padova", "panel"), "kinds": "single-letter substitutions"}),
    ("seoul", {"label": "Seoul (Ha, Kim, Jang 2021)", "truth_from": "patient RNA",
               "file": "spliceai2021_variants.csv", "plan": "REPORT_SPLICEAI2021.md section 5",
               "earlier": ("first_cohorts", "madrid", "padova", "panel"), "kinds": "all variants in the table"}),
    ("douben", {"label": "Rotterdam (Douben 2023)", "truth_from": "exon trap and/or patient RNA",
                "file": "douben2023full_nf1_splicing.csv", "plan": "REPORT_DOUBEN2023FULL.md (c), Madrid plan",
                "earlier": ("first_cohorts", "padova", "madrid", "panel"), "kinds": "single-letter substitutions"}),
])

RULES = collections.OrderedDict([
    ("rule_0.5", "SpliceAI 0.5 or above; canonical sites always positive (the tool's rule)"),
    ("rule_exon_edge", "0.5 everywhere, 0.2 at exon-edge positions; canonical sites always positive (candidate rule)"),
    ("rule_0.2", "SpliceAI 0.2 or above everywhere; canonical sites always positive"),
    ("rule_seoul_0.22", "SpliceAI above 0.22 (the Seoul authors' cut-off); canonical sites always positive"),
])
# How each read-out stands in each set's plan.
STANDING = {
    "padova": {"rule_0.5": "pre-specified, primary", "rule_0.2": "pre-specified, secondary",
               "rule_exon_edge": "not in this set's plan as a yes/no rule (the plan fixed the exon-edge counts, item 3); "
                                 "shown for comparison, post hoc for this set"},
    "madrid": {"rule_0.5": "pre-specified, primary", "rule_exon_edge": "pre-specified, second",
               "rule_0.2": "pre-specified, third"},
    "seoul": {"rule_0.5": "pre-specified (a), open label", "rule_exon_edge": "pre-specified (b), open label",
              "rule_0.2": "pre-specified (c), open label", "rule_seoul_0.22": "pre-specified (d), open label"},
    "douben": {"rule_0.5": "pre-specified by reference to the Madrid plan, primary",
               "rule_exon_edge": "pre-specified by reference to the Madrid plan, second",
               "rule_0.2": "pre-specified by reference to the Madrid plan, third"},
}

SUBSTITUTION = re.compile(r"^c\.\d+(?:[+-]\d+)?[ACGT]>[ACGT]$")
CANONICAL_BY_NAME = re.compile(r"\d[+-][12](?!\d)")
CODING_TERMS = {"missense_variant", "synonymous_variant", "stop_gained", "frameshift_variant", "inframe_deletion",
                "inframe_insertion", "protein_altering_variant", "start_lost", "stop_lost", "coding_sequence_variant",
                "stop_retained_variant", "start_retained_variant", "incomplete_terminal_codon_variant"}
LOOKUP_WORDS = {"scored": "scored", "structural_by_rule": "exon-level or whole-gene change, classified by rule",
                "not_yet_looked_up": "not yet looked up", "needs_a_person": "the name needs a person",
                "not_in_table": "not in the bulk table", "two_variants_in_one_cell": "two variants in one row"}
MEMBER_COLUMNS = ["set", "row_order", "dna_change", "tidy_names", "kind", "truth", "truth_source", "status",
                  "seen_in", "pooled", "note"]


def read(path):
    path = Path(path)
    with open(path if path.is_absolute() else ROOT / path, newline="") as f:
        return list(csv.DictReader(f))


def rate(k, n):
    lo, hi = exact_ci(k, n)
    return {"k": k, "n": n, "value": round(k / n, 3) if n else None, "ci95": [lo, hi]}


# --------------------------------------------------------------------------------------------
# 1. Which variant belongs to which test set (written once, see the module text)
# --------------------------------------------------------------------------------------------

def tidy(raw):
    """Names as the tool's reader tidies them, classic numbering only. Used to compare sets."""
    from . import hgvs_tools           # imported here: the analysis itself does not need the reader
    rd = hgvs_tools.read_variant_name(raw)
    if rd["status"] != "ok" or rd["numbering"] != "clinical":
        return []
    return list(rd["notations"])


def truth_padova(r):
    return {"yes": "yes", "no": "no"}.get(r["minigene_splice_change"], ""), r["minigene_result"]


def truth_madrid(r):
    """REPORT_COHORT3.md: an r. name with del, ins or dup is a splicing change; a plain r.
    substitution is unchanged; names with '?' are left out. (For substitutions.)"""
    v = r["rna_change_reported"]
    if not v or "?" in v:
        return "", v
    return ("yes" if re.search(r"del|ins|dup", v) else "no"), v


def truth_madrid_indel(r):
    """Small insertions and deletions are outside the Madrid test set and are 'reported separately'.
    The plan gives no truth coding for them. This one was chosen on 2026-12-06 when this module was
    written, so the sub-table it feeds is descriptive and post hoc: the paper's type says splicing
    (SP) -> changed; the r. name is the DNA change copied letter for letter (same positions) ->
    unchanged; anything else -> no truth."""
    v, t = r["rna_change_reported"], r["type_reported"]
    if not v or "?" in v:
        return "", v
    if "SP" in t:
        return "yes", v
    if re.findall(r"\d+", r["dna_change"]) == re.findall(r"\d+", v):
        return "no", v
    return "", v


def truth_seoul(r):
    return {"yes": "yes", "no": "no"}.get(r["splice_change"], ""), r["rna_change_reported"]


def truth_douben(r):
    return {"yes": "yes", "no": "no"}.get(r["splice_change"], ""), (r["rna_change_reported"] if r["rna_change_reported"]
                                                                      not in ("", "not done") else r["exon_trap_result"])


def _names_of(file):
    out = set()
    for r in read(f"data/extracted/{file}"):
        out.update(tidy(r["dna_change"]))
    return out


def earlier_names():
    first = set()
    for f in FIRST_COHORTS:
        first |= _names_of(f)
    return {"first_cohorts": first, "panel": {norm(r["hgvs_c_clin"]) for r in read(PANEL)},
            "padova": _names_of(SETS["padova"]["file"]), "madrid": _names_of(SETS["madrid"]["file"])}


def build_members():
    """The membership table, computed from the extracted tables as the four plans define it."""
    earlier = earlier_names()
    out, taken = [], {}
    for sid, spec in SETS.items():
        seen_keys = set()
        for r in read(f"data/extracted/{spec['file']}"):
            raw = r["dna_change"]
            key = norm(raw)
            if key in seen_keys:
                continue                                   # the same variant in a second patient
            seen_keys.add(key)
            names = tidy(raw) if key else []
            is_sub = bool(SUBSTITUTION.match(key))
            is_indel = bool(not is_sub and len(names) == 1 and re.search(r"del|dup|ins", names[0]))
            kind = "substitution" if is_sub else "indel" if is_indel else "other"
            truth, source = {"padova": truth_padova, "madrid": truth_madrid, "seoul": truth_seoul,
                             "douben": truth_douben}[sid](r)
            seen_in = [e for e in spec["earlier"] if set(names) & earlier[e]]
            note = ""
            if sid in ("madrid", "douben") and not is_sub:
                status = "outside_plan"
                note = "not a single-letter substitution; this set's test is on substitutions"
                if sid == "madrid":
                    if r["type_reported"] in ("D", "ED", "MD", "EDUP") or not names:
                        kind = "other"
                    truth, source = truth_madrid_indel(r) if kind == "indel" else ("", source)
                if sid == "douben" and len(names) != 1:
                    kind = "other"
                    note = "two variants in one row, or no name on the classic transcript"
            elif not key or (not names and sid != "padova"):
                status, note = "outside_plan", "no usable DNA name"
            elif seen_in:
                status = "seen_before"
            elif truth == "":
                status, note = "no_truth", "the laboratory result is uncertain or the two assays disagree"
            else:
                status = "fresh"
            pooled = ""
            if status == "fresh":
                first_set = next((taken[n] for n in names if n in taken), None)
                pooled = "yes" if first_set is None else f"no, counted in {first_set}"
                for n in names:
                    taken.setdefault(n, sid)
            out.append({"set": sid, "row_order": r.get("row_order", ""), "dna_change": raw,
                        "tidy_names": ";".join(names), "kind": kind, "truth": truth, "truth_source": source,
                        "status": status, "seen_in": ";".join(seen_in), "pooled": pooled, "note": note})
    return out


def freeze(path=MEMBERS):
    rows = build_members()
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=MEMBER_COLUMNS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    return rows


def load_members(path=MEMBERS):
    return read(path)


def drift(members):
    """Differences between the frozen membership and a recomputation with today's name reader."""
    try:
        now = {(m["set"], m["dna_change"]): m for m in build_members()}
    except Exception as e:                                  # the reader is being edited, or a table is missing
        return {"checked": False, "reason": f"{type(e).__name__}: {e}"}
    then = {(m["set"], m["dna_change"]): m for m in members}
    changed = []
    for k in sorted(set(now) | set(then)):
        a, b = then.get(k), now.get(k)
        if a is None or b is None:
            changed.append({"set": k[0], "variant": k[1], "frozen": a and a["status"], "today": b and b["status"]})
        elif (a["status"], a["truth"], a["pooled"]) != (b["status"], b["truth"], b["pooled"]):
            changed.append({"set": k[0], "variant": k[1], "frozen": f"{a['status']} {a['truth']} {a['pooled']}".strip(),
                            "today": f"{b['status']} {b['truth']} {b['pooled']}".strip()})
    return {"checked": True, "differences": changed}


# --------------------------------------------------------------------------------------------
# 2. The tool's output for one variant, and the calls read from it
# --------------------------------------------------------------------------------------------

def load_scored(scored_path=SCORED, review_path=REVIEW):
    """The bulk table by name as reported (same convention as analyze_stage2). A cell that held two
    variants gives two rows with different notations; such cells are marked and never get a call here."""
    scored, notations = {}, collections.defaultdict(set)
    for r in read(scored_path):
        key = norm(r["dna_change_reported"])
        notations[key].add(r.get("notation_used") or "")
        if key not in scored or (r.get("consequence") and not scored[key].get("consequence")):
            scored[key] = r
    for key, used in notations.items():
        if len(used) > 1:
            scored[key] = dict(scored[key], two_variants_in_one_cell="yes")
    review = {norm(r["dna_change_reported"]): r["reason"] for r in read(review_path)} if Path(review_path).exists() else {}
    return scored, review


def position_type(row):
    """canonical: Ensembl says splice donor or acceptor variant (the two letters next to an exon).
    exon_edge: any of Ensembl's four splice-region terms (classify.SPLICE_REGION_TERMS), not canonical.
    deep_intron: in an intron, further out than those terms reach (this can still be near an exon).
    mid_exon: in an exon, further in than those terms reach."""
    t = classify.terms(row)
    if t & classify.CANONICAL_TERMS:
        return "canonical"
    if t & classify.SPLICE_REGION_TERMS:
        return "exon_edge"
    if "intron_variant" in t:
        return "deep_intron"
    return "mid_exon" if t & CODING_TERMS else "other"


def calls(row):
    """The yes/no call under each rule, read from the tool's output. None = no SpliceAI score."""
    ds = classify.max_splice_delta(row)
    call = row.get("splice_call") or classify.splice_call(row)
    if call == "canonical":
        return dict.fromkeys(RULES, True)
    if ds is None:
        return dict.fromkeys(RULES, None)
    edge = bool(classify.terms(row) & classify.SPLICE_REGION_TERMS)
    return {"rule_0.5": call == "predicted",
            "rule_exon_edge": call == "predicted" or (edge and ds >= classify.SPLICEAI_LOW),
            "rule_0.2": call in ("predicted", "possible"),
            "rule_seoul_0.22": ds > SEOUL_CUT}


def annotate(member, scored, review):
    """One membership row + what the tool says about it."""
    key = norm(member["dna_change"])
    v = {"set": member["set"], "variant": key, "shown": member["dna_change"].strip() or "(no name on the classic transcript)",
         "kind": member["kind"], "truth": member["truth"],
         "truth_source": member["truth_source"], "status": member["status"], "pooled": member["pooled"],
         "tidy": member["tidy_names"], "by_name_canonical": bool(CANONICAL_BY_NAME.search(key))}
    row = scored.get(key)
    if row is not None and "structural_by_rule" in (row.get("flags") or ""):
        v.update(lookup="structural_by_rule", score=None, position="structural", consequence="", calls=dict.fromkeys(RULES, None))
    elif row is not None and row.get("two_variants_in_one_cell"):
        v.update(lookup="two_variants_in_one_cell", score=None, position="not_scored", consequence="",
                 calls=dict.fromkeys(RULES, None))
    elif row is not None:
        stored, again = row.get("splice_call") or "", classify.splice_call(row)
        v.update(lookup="scored", score=classify.max_splice_delta(row), position=position_type(row),
                 consequence=row.get("consequence") or "", calls=calls(row), splice_call=stored or again,
                 splice_call_mismatch=bool(stored and stored != again), class_final=row.get("class_final") or "",
                 notation_used=row.get("notation_used") or "")
    else:
        reason = review.get(key, "")
        lookup = ("not_yet_looked_up" if "not looked up yet" in reason else "needs_a_person" if reason else "not_in_table")
        v.update(lookup=lookup, score=None, position="not_scored", consequence="", calls=dict.fromkeys(RULES, None),
                 reason=reason[:160])
    return v


# --------------------------------------------------------------------------------------------
# 3. Counting
# --------------------------------------------------------------------------------------------

def entry(v):
    return {"variant": v["variant"], "set": v["set"], "score": v["score"], "position": v["position"],
            "consequence": v["consequence"], "kind": v["kind"], "lab_result": v["truth_source"][:90]}


def describe(v):
    """One variant in plain words, for the lists of rows outside a test set."""
    text = f"{v['shown']}: {LOOKUP_WORDS.get(v['lookup'], v['lookup'])}"
    if v["lookup"] == "scored":
        text += (", no SpliceAI score" if v["score"] is None else ", score %.2f" % v["score"]) + f", {v['position'].replace('_', ' ')}"
    return text


def confusion(variants, rule):
    """2x2 table for one rule. Variants without a call (no score, or not looked up) are left out."""
    sel = [v for v in variants if v["truth"] in ("yes", "no") and v["calls"][rule] is not None]
    tp = [v for v in sel if v["truth"] == "yes" and v["calls"][rule]]
    fn = [v for v in sel if v["truth"] == "yes" and not v["calls"][rule]]
    tn = [v for v in sel if v["truth"] == "no" and not v["calls"][rule]]
    fp = [v for v in sel if v["truth"] == "no" and v["calls"][rule]]
    return {"n": len(sel), "tp": len(tp), "fn": len(fn), "tn": len(tn), "fp": len(fp),
            "sensitivity": rate(len(tp), len(tp) + len(fn)), "specificity": rate(len(tn), len(tn) + len(fp)),
            "misses": sorted((entry(v) for v in fn), key=lambda e: e["variant"]),
            "false_alarms": sorted((entry(v) for v in fp), key=lambda e: e["variant"])}


def short(c):
    """A confusion table without its lists (for sub-tables)."""
    return {k: c[k] for k in ("n", "tp", "fn", "tn", "fp", "sensitivity", "specificity")}


def scoring_status(variants):
    by = collections.defaultdict(list)
    for v in variants:
        if v["lookup"] == "scored" and v["score"] is None and v["position"] != "canonical":
            by["scored_but_no_spliceai_score"].append(v["variant"])
        elif v["lookup"] == "scored":
            by["scored"].append(v["variant"])
        else:
            by[v["lookup"]].append(v["variant"])
    out = {"with_a_call": len(by.get("scored", []))}
    for k in ("scored_but_no_spliceai_score", "not_yet_looked_up", "needs_a_person", "not_in_table", "structural_by_rule",
              "two_variants_in_one_cell"):
        out[k] = sorted(by.get(k, []))
    truth = {v["variant"]: v["truth"] for v in variants}
    out["no_spliceai_score_of_which_splicing_changed"] = sum(truth[n] == "yes" for n in out["scored_but_no_spliceai_score"])
    return out


def exon_edge_check(variants):
    """How hard the exon-edge rule is tested: it can only add a false alarm where a variant WITHOUT a
    splicing change sits at an exon edge. This counts those variants and where their scores fall."""
    edge = [v for v in variants if v["position"] == "exon_edge" and v["score"] is not None and v["truth"] in ("yes", "no")]
    low, high = classify.SPLICEAI_LOW, classify.SPLICEAI_HIGH
    neg, pos = [v for v in edge if v["truth"] == "no"], [v for v in edge if v["truth"] == "yes"]
    return {"unchanged_at_exon_edge": len(neg),
            "unchanged_scoring_0.2_to_0.5": sorted(f"{v['variant']} ({v['score']:.2f})" for v in neg if low <= v["score"] < high),
            "unchanged_scoring_0.5_or_above": sorted(f"{v['variant']} ({v['score']:.2f})" for v in neg if v["score"] >= high),
            "changed_at_exon_edge": len(pos),
            "changed_scoring_0.2_to_0.5": sorted(f"{v['variant']} ({v['score']:.2f})" for v in pos if low <= v["score"] < high),
            "changed_scoring_below_0.2": sorted(f"{v['variant']} ({v['score']:.2f})" for v in pos if v["score"] < low)}


def score_by_position(variants):
    """Where the scores fall. Padova plan, item 3; shown for every set. Canonical sites are a row of
    their own because they are called positive whatever the score."""
    out = collections.OrderedDict()
    for pos in ("canonical", "exon_edge", "deep_intron", "mid_exon"):
        sel = [v for v in variants if v["position"] == pos and v["truth"] in ("yes", "no")]
        bands = collections.OrderedDict()
        for name, test in (("0.5_or_above", lambda s: s is not None and s >= classify.SPLICEAI_HIGH),
                           ("0.2_to_0.5", lambda s: s is not None and classify.SPLICEAI_LOW <= s < classify.SPLICEAI_HIGH),
                           ("below_0.2", lambda s: s is not None and s < classify.SPLICEAI_LOW),
                           ("no_score", lambda s: s is None)):
            grp = [v for v in sel if test(v["score"])]
            bands[name] = {"splicing_changed": sum(v["truth"] == "yes" for v in grp), "n": len(grp),
                           "variants": sorted(f"{v['variant']} ({'changed' if v['truth'] == 'yes' else 'unchanged'}"
                                              f"{'' if v['score'] is None else ', %.2f' % v['score']})" for v in grp)
                           if name == "0.2_to_0.5" else None}
        out[pos] = bands
    return out


def rule_block(sid, variants, rules):
    block = collections.OrderedDict()
    non_canonical = [v for v in variants if v["position"] != "canonical"]
    for rule in rules:
        allc = confusion(variants, rule)
        block[rule] = {"definition": RULES[rule], "standing": STANDING.get(sid, {}).get(rule, "post hoc"),
                       "all": allc, "without_canonical_sites": short(confusion(non_canonical, rule))}
    return block


def paired(variants, a, b):
    """Variants whose call differs between two rules, counted by the laboratory result."""
    out = {"called_by_%s_only" % a: {"splicing_changed": [], "unchanged": []},
           "called_by_%s_only" % b: {"splicing_changed": [], "unchanged": []}}
    for v in variants:
        ca, cb = v["calls"][a], v["calls"][b]
        if ca is None or cb is None or ca == cb or v["truth"] not in ("yes", "no"):
            continue
        side = out["called_by_%s_only" % (a if ca else b)]
        side["splicing_changed" if v["truth"] == "yes" else "unchanged"].append(
            f"{v['variant']} ({v['score']:.2f}, {v['position']})")
    for side in out.values():
        for k in side:
            side[k] = sorted(side[k])
    return out


def analyse_set(sid, annotated):
    spec = SETS[sid]
    mine = [v for v in annotated if v["set"] == sid]
    fresh = [v for v in mine if v["status"] == "fresh"]
    rules = [r for r in RULES if r != "rule_seoul_0.22" or sid == "seoul"]
    out = collections.OrderedDict()
    out["label"], out["plan"], out["truth_from"], out["test_set_is"] = spec["label"], spec["plan"], spec["truth_from"], spec["kinds"]
    out["counts"] = {
        "distinct_variants_in_table": len(mine),
        "seen_in_an_earlier_set": sorted(v["variant"] for v in mine if v["status"] == "seen_before"),
        "no_usable_truth": sorted(v["variant"] for v in mine if v["status"] == "no_truth"),
        "outside_this_plan": len([v for v in mine if v["status"] == "outside_plan"]),
        "fresh": len(fresh),
        "fresh_splicing_changed": sum(v["truth"] == "yes" for v in fresh),
        "fresh_unchanged": sum(v["truth"] == "no" for v in fresh),
        "fresh_substitutions": sum(v["kind"] == "substitution" for v in fresh),
        "fresh_canonical_by_name_changed": sum(v["truth"] == "yes" and v["by_name_canonical"] for v in fresh),
    }
    out["scoring_status"] = scoring_status(fresh)
    out["rules"] = rule_block(sid, fresh, rules)
    out["score_by_position"] = score_by_position(fresh)
    out["exon_edge_check"] = exon_edge_check(fresh)
    out["canonical_by_name_but_not_by_lookup"] = sorted(
        v["variant"] for v in fresh if v["lookup"] == "scored" and v["by_name_canonical"] != (v["position"] == "canonical"))
    out["splice_call_differs_on_recomputation"] = sorted(v["variant"] for v in fresh if v.get("splice_call_mismatch"))
    sub = collections.OrderedDict()
    for kind in ("substitution", "indel"):
        grp = [v for v in fresh if v["kind"] == kind]
        if grp and len(grp) != len(fresh):
            sub[f"by_kind:{kind}"] = {r: short(confusion(grp, r)) for r in rules}
            sub[f"by_kind:{kind}"]["no_score"] = sorted(v["variant"] for v in grp if v["lookup"] == "scored"
                                                         and v["score"] is None and v["position"] != "canonical")
            sub[f"by_kind:{kind}:without_canonical_sites"] = {
                r: short(confusion([v for v in grp if v["position"] != "canonical"], r)) for r in rules}
    out["sub_tables"] = sub
    return out, mine, fresh


def padova_extras(out, fresh):
    """REPORT_COHORT2.md item 4: by the paper's own group."""
    groups = {norm(r["dna_change"]): r["group_reported"] for r in read(f"data/extracted/{SETS['padova']['file']}")}
    for g in ("Benign variant", "Canonical variant", "Non-canonical variant"):
        grp = [v for v in fresh if groups.get(v["variant"]) == g]
        out["sub_tables"][f"by_paper_group:{g}"] = {r: short(confusion(grp, r)) for r in ("rule_0.5", "rule_exon_edge", "rule_0.2")}


def madrid_extras(out, mine):
    """REPORT_COHORT3.md: small insertions and deletions with an RNA result, reported separately."""
    indels = [v for v in mine if v["status"] == "outside_plan" and v["kind"] == "indel"]
    out["small_indels_reported_separately"] = {
        "truth_coding": "post hoc, chosen 2026-12-06, not in the plan: paper type SP = changed; r. name copies the DNA change = unchanged",
        "n": len(indels),
        "rules": {r: short(confusion(indels, r)) for r in ("rule_0.5", "rule_exon_edge", "rule_0.2")},
        "with_splicing_change": sorted(f"{describe(v)}, lab {v['truth_source']}" for v in indels if v["truth"] == "yes"),
        "status": scoring_status(indels),
    }
    out["other_rows_not_tested"] = sorted(describe(v) for v in mine if v["status"] == "outside_plan" and v["kind"] != "indel")


def seoul_extras(out, mine, fresh):
    """REPORT_SPLICEAI2021.md section 5, items 1, 2 (canonical sites apart), 3."""
    printed = {norm(r["dna_change"]): fnum(r["reported_spliceai_ds"]) for r in read(f"data/extracted/{SETS['seoul']['file']}")}
    kinds = {v["variant"]: v["kind"] for v in mine}
    both, larger, no_ours = 0, [], []
    for v in mine:
        theirs = printed.get(v["variant"])
        if v["lookup"] != "scored" or v["score"] is None:
            no_ours.append(f"{v['variant']} (printed {theirs}, {v['lookup']})")
            continue
        if theirs is None:
            continue
        both += 1
        if abs(v["score"] - theirs) > AGREE_WITHIN + 1e-9:
            larger.append({"variant": v["variant"], "printed": theirs, "ours": v["score"], "difference": round(v["score"] - theirs, 2),
                           "kind": kinds[v["variant"]], "position": v["position"], "lab": "changed" if v["truth"] == "yes" else "unchanged",
                           "fresh": v["status"] == "fresh"})
    out["score_agreement_with_printed"] = {
        "on": "all variants in the table that have both scores (fresh or not)",
        "compared": both, "within_0.05": both - len(larger), "larger_differences": sorted(larger, key=lambda d: -abs(d["difference"])),
        "larger_differences_by_kind": dict(collections.Counter(d["kind"] for d in larger)),
        "no_score_from_our_lookup": sorted(no_ours)}
    canonical = [v for v in fresh if v["position"] == "canonical"]
    out["canonical_sites_apart"] = {
        "n": len(canonical), "splicing_changed": sum(v["truth"] == "yes" for v in canonical),
        "unchanged": sorted(v["variant"] for v in canonical if v["truth"] == "no"),
        "score_below_0.5_or_missing": sorted(f"{v['variant']} ({'no score' if v['score'] is None else '%.2f' % v['score']})"
                                             for v in canonical if v["score"] is None or v["score"] < classify.SPLICEAI_HIGH)}
    rest = [v for v in fresh if v["position"] != "canonical"]
    out["paired_comparisons_without_canonical_sites"] = {
        "exon_edge_rule_vs_0.2_everywhere": paired(rest, "rule_exon_edge", "rule_0.2"),
        "exon_edge_rule_vs_seoul_0.22": paired(rest, "rule_exon_edge", "rule_seoul_0.22"),
        "exon_edge_rule_vs_0.5_everywhere": paired(rest, "rule_exon_edge", "rule_0.5")}


def douben_extras(out, mine):
    lab = {"yes": "lab: changed", "no": "lab: unchanged", "": "lab: the two assays disagree"}
    out["other_rows_not_tested"] = sorted(f"{describe(v)}; {lab[v['truth']]}" for v in mine
                                          if v["status"] in ("outside_plan", "no_truth"))


def pooled_block(fresh_all, stage2):
    """Not in any plan as defined here (each variant once, earliest set wins): POST HOC."""
    once = [v for v in fresh_all if v["pooled"] == "yes"]
    rules = [r for r in RULES if r != "rule_seoul_0.22"]
    non_canonical = [v for v in once if v["position"] != "canonical"]
    out = collections.OrderedDict()
    out["standing"] = ("POST HOC. No plan defines this table. The Madrid plan only allows pooled figures to be shown "
                       "beside the per-set figures.")
    out["sets"] = list(SETS)
    out["variants_counted_once"] = len(once)
    twice = []
    for v in fresh_all:
        if v["pooled"] in ("yes", ""):
            continue
        first = next((w for w in once if set(w["tidy"].split(";")) & set(v["tidy"].split(";"))), None)
        twice.append({"variant": v["variant"], "counted_in": first["set"] if first else "", "also_in": v["set"],
                      "lab_results_agree": bool(first) and first["truth"] == v["truth"]})
    out["counted_in_an_earlier_fresh_set"] = sorted(twice, key=lambda d: d["variant"])
    out["truth"] = {"splicing_changed": sum(v["truth"] == "yes" for v in once), "unchanged": sum(v["truth"] == "no" for v in once)}
    out["scoring_status"] = scoring_status(once)
    out["rules"] = collections.OrderedDict()
    for r in rules:
        out["rules"][r] = {"all": short(confusion(once, r)), "without_canonical_sites": confusion(non_canonical, r),
                           "without_canonical_sites_substitutions_only": short(confusion(
                               [v for v in non_canonical if v["kind"] == "substitution"], r))}
    out["score_by_position"] = score_by_position(once)
    out["exon_edge_check"] = exon_edge_check(once)
    out["paired_without_canonical_sites"] = {
        "exon_edge_rule_vs_0.5_everywhere": paired(non_canonical, "rule_exon_edge", "rule_0.5"),
        "exon_edge_rule_vs_0.2_everywhere": paired(non_canonical, "rule_exon_edge", "rule_0.2")}
    # The three patient/minigene sets the Madrid plan names: first holdout + Padova + Madrid.
    three = collections.OrderedDict()
    three["standing"] = ("Allowed by the Madrid plan ('pooled figures across the three sets ... alongside the per-set figures'). "
                         "The first holdout is where the exon-edge rule was written, so that rule is not pooled with it.")
    if stage2 is not None:
        pm = [v for v in once if v["set"] in ("padova", "madrid")]
        h = stage2["splicing_holdout"]
        for label, rule, first in (("0.5", "rule_0.5", h["all"]), ("0.2", "rule_0.2", h["secondary_threshold_0.2_post_hoc"]["all"])):
            c = confusion(pm, rule)
            tp, fn, tn, fp = (first[k] + c[k] for k in ("tp", "fn", "tn", "fp"))
            three[label] = {"first_holdout": {k: first[k] for k in ("tp", "fn", "tn", "fp")},
                            "padova_plus_madrid_fresh": {k: c[k] for k in ("tp", "fn", "tn", "fp")},
                            "sensitivity": rate(tp, tp + fn), "specificity": rate(tn, tn + fp)}
        three["note"] = ("First-holdout counts come from analyze_stage2 (score only; its canonical sites below the cut: "
                         f"{h['by_location']['canonical_site']['fn']} at 0.5).")
    out["three_sets_named_in_the_madrid_plan"] = three
    return out


def fingerprint(path):
    return hashlib.sha1(Path(path).read_bytes()).hexdigest()[:12]


def build(scored_path=SCORED, review_path=REVIEW, members_path=MEMBERS, with_stage2=True, return_variants=False):
    """Everything this module reports, as one dictionary. With return_variants=True the per-variant
    lines are returned as well (for the table written by main)."""
    members = load_members(members_path)
    scored, review = load_scored(scored_path, review_path)
    annotated = [annotate(m, scored, review) for m in members]
    out = collections.OrderedDict()
    out["inputs"] = {"scored_table_rows": len(read(scored_path)), "scored_table_sha1": fingerprint(scored_path),
                     "membership_file_sha1": fingerprint(members_path), "tool_thresholds": {
                         "spliceai_primary": classify.SPLICEAI_HIGH, "spliceai_low": classify.SPLICEAI_LOW,
                         "seoul_authors_cut": SEOUL_CUT}}
    out["rules"] = dict(RULES)
    out["fresh_set_drift"] = drift(members) if Path(members_path) == MEMBERS else {"checked": False, "reason": "trial membership file"}
    out["sets"] = collections.OrderedDict()
    fresh_all = []
    for sid in SETS:
        block, mine, fresh = analyse_set(sid, annotated)
        if sid == "padova":
            padova_extras(block, fresh)
        elif sid == "madrid":
            madrid_extras(block, mine)
        elif sid == "seoul":
            seoul_extras(block, mine, fresh)
        elif sid == "douben":
            douben_extras(block, mine)
        out["sets"][sid] = block
        fresh_all += fresh
    stage2 = None
    if with_stage2 and Path(scored_path) == SCORED:        # analyze_stage2 always reads the project's own table
        try:
            from . import analyze_stage2
            stage2 = analyze_stage2.main()
        except Exception as e:                              # the first-set tables are not needed for the four sets
            out["first_holdout_not_available"] = f"{type(e).__name__}: {e}"
    out["pooled_fresh_sets"] = pooled_block(fresh_all, stage2)
    return (out, annotated) if return_variants else out


VARIANT_COLUMNS = ["set", "variant", "kind", "in_test_set", "lab_splicing_change", "lab_result", "lookup", "spliceai_max",
                   "position", "consequence", "splice_call", "call_0.5", "call_exon_edge", "call_0.2", "call_above_0.22",
                   "counted_in_pooled_table"]


def variant_rows(annotated):
    yn = {True: "yes", False: "no", None: ""}
    rows = []
    for v in annotated:
        rows.append({"set": v["set"], "variant": v["shown"], "kind": v["kind"], "in_test_set": v["status"],
                     "lab_splicing_change": v["truth"], "lab_result": v["truth_source"], "lookup": v["lookup"],
                     "spliceai_max": "" if v["score"] is None else v["score"], "position": v["position"],
                     "consequence": v["consequence"], "splice_call": v.get("splice_call", ""),
                     "call_0.5": yn[v["calls"]["rule_0.5"]], "call_exon_edge": yn[v["calls"]["rule_exon_edge"]],
                     "call_0.2": yn[v["calls"]["rule_0.2"]],
                     "call_above_0.22": yn[v["calls"]["rule_seoul_0.22"]] if v["set"] == "seoul" else "",
                     "counted_in_pooled_table": v["pooled"]})
    return rows


# --------------------------------------------------------------------------------------------
# 4. Plain-language report, written from the numbers above
# --------------------------------------------------------------------------------------------

SET_WORDS = {"padova": "Padova", "madrid": "Madrid", "seoul": "Seoul", "douben": "Rotterdam"}
RULE_WORDS = collections.OrderedDict([
    ("rule_0.5", "0.5 everywhere (the tool's rule)"), ("rule_exon_edge", "Exon-edge rule (candidate)"),
    ("rule_0.2", "0.2 everywhere"), ("rule_seoul_0.22", "Above 0.22 (Seoul authors)")])


def pct(r):
    if not r["n"]:
        return "no variants"
    lo, hi = r["ci95"]
    return f"{r['k']} of {r['n']} ({100 * r['value']:.0f}%, {100 * lo:.0f} to {100 * hi:.0f})"


def frac(k, n):
    return f"{k} of {n}" if n else "none to count"


def more(n, what):
    """'1 more real change', '4 more real changes'."""
    return f"{n} more {what}" + ("" if n == 1 else "s")


def rule_rows(block, which):
    lines = ["| Rule | Splicing changes caught (95% interval) | Correctly left alone (95% interval) | False alarms |",
             "|---|---|---|---|"]
    for rule, b in block.items():
        c = b[which]
        lines.append(f"| {RULE_WORDS[rule]} | {pct(c['sensitivity'])} | {pct(c['specificity'])} | {frac(c['fp'], c['tn'] + c['fp'])} |")
    return lines


def words(text):
    return text.replace("&", " + ").replace("_variant", "").replace("_", " ")


def listing(entries, show_set=False, limit=40):
    if not entries:
        return ["- none"]
    out = []
    for e in entries[:limit]:
        score = "no SpliceAI score" if e["score"] is None else "score %.2f" % e["score"]
        out.append(f"- {e['variant']}: {score}, {words(e['position'])}, {words(e['consequence']) or 'no consequence'}"
                   + (f" ({SET_WORDS.get(e['set'], e['set'])})" if show_set else ""))
    if len(entries) > limit:
        out.append(f"- and {len(entries) - limit} more (see the JSON file)")
    return out


def one_look(s, which):
    lines = ["| Set | Fresh | With a call | 0.5: caught | 0.5: false alarms | Exon-edge: caught | Exon-edge: false alarms | "
             "0.2: caught | 0.2: false alarms |", "|---|---|---|---|---|---|---|---|---|"]
    blocks = [(b["label"], b["counts"]["fresh"], b["scoring_status"]["with_a_call"],
               {r: b["rules"][r][which] for r in ("rule_0.5", "rule_exon_edge", "rule_0.2")}) for b in s["sets"].values()]
    p = s["pooled_fresh_sets"]
    blocks.append(("All four, each variant once (POST HOC)", p["variants_counted_once"], p["scoring_status"]["with_a_call"],
                   {r: p["rules"][r][which] for r in ("rule_0.5", "rule_exon_edge", "rule_0.2")}))
    for label, fresh, called, rules in blocks:
        cells = []
        for r in ("rule_0.5", "rule_exon_edge", "rule_0.2"):
            c = rules[r]
            cells += [frac(c["tp"], c["tp"] + c["fn"]), frac(c["fp"], c["tn"] + c["fp"])]
        lines.append(f"| {label} | {fresh} | {called} | " + " | ".join(cells) + " |")
    return lines


def render_markdown(s):
    L = []
    add = L.append
    p = s["pooled_fresh_sets"]
    add("# Splicing answer keys: four more sets, three rules")
    add("")
    add("Written by code (`python -m nf1study.analyze_splicing_sets`). Do not edit by hand: it is rewritten on every run.")
    add(f"Bulk table used: {s['inputs']['scored_table_rows']} rows, fingerprint {s['inputs']['scored_table_sha1']}.")
    add("")
    add("## How to read this")
    add("")
    add("- Each set is a published list of NF1 variants where a laboratory looked at the RNA.")
    add("- \"Fresh\" means the variant was in none of the sets used before it. Only fresh variants are counted.")
    add("- Three rules are compared. Nothing was tuned on these sets.")
    add("  - 0.5 everywhere: the tool's rule today.")
    add("  - Exon-edge rule: 0.5 everywhere, but 0.2 at positions Ensembl marks as an exon edge. Candidate, not yet the tool's rule.")
    add("  - 0.2 everywhere.")
    add("- A variant at a canonical site (the two letters next to an exon) is called positive whatever its score.")
    add("- \"Caught\" = splicing changes the rule called. \"False alarm\" = called, but the laboratory saw no change.")
    add("- Intervals are exact 95% intervals. The sets are small, so the intervals are wide.")
    add("- Position words. Exon edge = Ensembl gives the variant one of its four splice-region labels (the letters around the "
        "exon-intron boundary, other than the canonical two). Deep intron = in an intron, further out than those labels reach; "
        "this can still be a few dozen letters from the exon. Mid-exon = in an exon, further in than those labels reach.")
    add("")
    d = s["fresh_set_drift"]
    if d.get("checked") and d["differences"]:
        add(f"**Warning.** {len(d['differences'])} variant(s) would change test set if membership were recomputed with today's "
            "name reader. The frozen membership was used. See `fresh_set_drift` in the JSON file.")
        add("")
    elif not d.get("checked"):
        add(f"Membership check against today's name reader was not run ({d.get('reason', '')}). The frozen membership was used.")
        add("")
    add("## Still waiting for a lookup")
    add("")
    waiting = [(b["label"], len(b["scoring_status"]["not_yet_looked_up"]), b["counts"]["fresh"]) for b in s["sets"].values()
               if b["scoring_status"]["not_yet_looked_up"]]
    if waiting:
        for label, n, fresh in waiting:
            add(f"- {label}: {n} of {fresh} fresh variants. Its numbers below are provisional.")
        add("- One more run of `run_all.command` on the Mac fetches them. Then run this module again.")
    else:
        add("- Nothing. Every fresh variant has been looked up.")
    add("")
    add("## In one look")
    add("")
    add("Without canonical sites. This is the part that tests SpliceAI:")
    add("")
    L.extend(one_look(s, "without_canonical_sites"))
    add("")
    add("All fresh variants with a call, canonical sites included:")
    add("")
    L.extend(one_look(s, "all"))
    add("")
    add("What the numbers say (all four sets, each variant once, without canonical sites; post hoc):")
    up = p["paired_without_canonical_sites"]["exon_edge_rule_vs_0.5_everywhere"]["called_by_rule_exon_edge_only"]
    lower = p["paired_without_canonical_sites"]["exon_edge_rule_vs_0.2_everywhere"]["called_by_rule_0.2_only"]
    ec = p["exon_edge_check"]
    mid = p["score_by_position"]
    add(f"- From 0.5 to the exon-edge rule: {more(len(up['splicing_changed']), 'real splicing change')} caught, "
        f"{more(len(up['unchanged']), 'false alarm')}.")
    add(f"- From the exon-edge rule to 0.2 everywhere: {more(len(lower['splicing_changed']), 'real splicing change')} caught, "
        f"{more(len(lower['unchanged']), 'false alarm')}.")
    add(f"- Scores in the middle range (0.2 to 0.5): at exon edges {frac(mid['exon_edge']['0.2_to_0.5']['splicing_changed'], mid['exon_edge']['0.2_to_0.5']['n'])} "
        f"were real splicing changes; inside exons {frac(mid['mid_exon']['0.2_to_0.5']['splicing_changed'], mid['mid_exon']['0.2_to_0.5']['n'])}; "
        f"deep in introns {frac(mid['deep_intron']['0.2_to_0.5']['splicing_changed'], mid['deep_intron']['0.2_to_0.5']['n'])}.")
    add(f"- How hard the exon-edge rule was tested: it can only add a false alarm where a variant WITHOUT a splicing change sits "
        f"at an exon edge. There are {ec['unchanged_at_exon_edge']} such scored variants. {len(ec['unchanged_scoring_0.2_to_0.5'])} of them "
        f"scored 0.2 to 0.5 and {len(ec['unchanged_scoring_0.5_or_above'])} scored 0.5 or above. The false-alarm side of the rule "
        f"rests on these {ec['unchanged_at_exon_edge']} variants.")
    left = p["rules"]["rule_0.2"]["without_canonical_sites"]["misses"]
    where = collections.Counter(words(e["position"]) for e in left)
    add(f"- Still missed even at 0.2 everywhere: {len(left)} splicing changes"
        + (f" ({', '.join(f'{n} {w}' for w, n in sorted(where.items()))})." if left else "."))
    add("")
    for sid, b in s["sets"].items():
        c, st = b["counts"], b["scoring_status"]
        add(f"## {b['label']}")
        add("")
        add(f"- Truth: {b['truth_from']}. Plan: `{b['plan']}`. Test set: {b['test_set_is']}.")
        add(f"- Fresh variants: {c['fresh']} ({c['fresh_splicing_changed']} with a splicing change, {c['fresh_unchanged']} without). "
            f"Left out because seen before: {len(c['seen_in_an_earlier_set'])}.")
        bits = [f"With a call: {st['with_a_call']}"]
        if st["not_yet_looked_up"]:
            bits.append(f"not yet looked up: {len(st['not_yet_looked_up'])} ({', '.join(st['not_yet_looked_up'])})")
        if st["scored_but_no_spliceai_score"]:
            bits.append(f"no SpliceAI score, left out of the rates: {len(st['scored_but_no_spliceai_score'])}, of which "
                        f"{st['no_spliceai_score_of_which_splicing_changed']} changed splicing in the laboratory "
                        f"({', '.join(st['scored_but_no_spliceai_score'])})")
        other = st["needs_a_person"] + st["not_in_table"] + st["structural_by_rule"] + st["two_variants_in_one_cell"]
        if other:
            bits.append(f"not scorable: {len(other)} ({', '.join(other)})")
        add("- " + "; ".join(bits) + ".")
        add("")
        add("All fresh variants with a call:")
        add("")
        L.extend(rule_rows(b["rules"], "all"))
        add("")
        add("Without canonical sites:")
        add("")
        L.extend(rule_rows(b["rules"], "without_canonical_sites"))
        add("")
        add("Where each read-out stands in this set's plan:")
        for rule, r in b["rules"].items():
            add(f"- {RULE_WORDS[rule]}: {r['standing']}.")
        add("")
        add("Missed at 0.5 (the tool's rule):")
        L.extend(listing(b["rules"]["rule_0.5"]["all"]["misses"]))
        add("")
        add("Still missed by the exon-edge rule:")
        L.extend(listing(b["rules"]["rule_exon_edge"]["all"]["misses"]))
        add("")
        add("False alarms at 0.5:")
        L.extend(listing(b["rules"]["rule_0.5"]["all"]["false_alarms"]))
        add("")
        extra = [e for e in b["rules"]["rule_exon_edge"]["all"]["false_alarms"]
                 if e["variant"] not in {x["variant"] for x in b["rules"]["rule_0.5"]["all"]["false_alarms"]}]
        add("False alarms the exon-edge rule adds to those:")
        L.extend(listing(extra))
        add("")
        extra = [e for e in b["rules"]["rule_0.2"]["all"]["false_alarms"]
                 if e["variant"] not in {x["variant"] for x in b["rules"]["rule_exon_edge"]["all"]["false_alarms"]}]
        add("False alarms that 0.2 everywhere adds on top:")
        L.extend(listing(extra))
        add("")
        add("Scores in the middle range, 0.2 to 0.5, by position:")
        rows = []
        for pos in ("exon_edge", "deep_intron", "mid_exon"):
            band = b["score_by_position"][pos]["0.2_to_0.5"]
            if band["n"]:
                rows.append(f"- {words(pos)}: {band['splicing_changed']} of {band['n']} truly changed splicing "
                            f"({'; '.join(band['variants'])})")
        L.extend(rows or ["- none"])
        add("")
        if b["canonical_by_name_but_not_by_lookup"]:
            add("Named at a canonical site, but the standard spelling of the same change is not (or the reverse): "
                + ", ".join(b["canonical_by_name_but_not_by_lookup"]) + ". The lookup decides.")
            add("")
        if sid == "padova":
            e = b["score_by_position"]["exon_edge"]
            add(f"Plan item 3. At exon-edge positions: {frac(e['0.2_to_0.5']['splicing_changed'], e['0.2_to_0.5']['n'])} variants scoring "
                f"0.2 to 0.5 changed splicing; {frac(e['below_0.2']['splicing_changed'], e['below_0.2']['n'])} scoring below 0.2 did.")
            add("")
            add("Plan item 4. By the authors' own groups, at 0.5:")
            for g, label in (("Benign variant", "Benign variants"), ("Canonical variant", "Canonical sites"),
                             ("Non-canonical variant", "Other sites")):
                t = b["sub_tables"][f"by_paper_group:{g}"]["rule_0.5"]
                add(f"- {label}: caught {frac(t['tp'], t['tp'] + t['fn'])}; false alarms {frac(t['fp'], t['tn'] + t['fp'])}.")
            for kind, label in (("substitution", "Single-letter changes"), ("indel", "Small insertions and deletions")):
                t = b["sub_tables"].get(f"by_kind:{kind}")
                if t:
                    add(f"- {label}: caught {frac(t['rule_0.5']['tp'], t['rule_0.5']['tp'] + t['rule_0.5']['fn'])}; "
                        f"false alarms {frac(t['rule_0.5']['fp'], t['rule_0.5']['tn'] + t['rule_0.5']['fp'])}; "
                        f"without a score {len(t['no_score'])}.")
            add("")
        if sid == "madrid":
            ind = b["small_indels_reported_separately"]
            add(f"Small insertions and deletions, reported separately as the plan says. {ind['n']} variants. The plan gives no truth "
                "coding for them. The one used here was chosen when this code was written, so this part is post hoc (the paper's "
                "type says splicing = changed; the RNA name copies the DNA change = unchanged).")
            add("- With a splicing change in the laboratory:")
            for x in ind["with_splicing_change"] or ["none"]:
                add(f"  - {x}")
            r05 = ind["rules"]["rule_0.5"]
            add(f"- At 0.5, among those with a call: caught {frac(r05['tp'], r05['tp'] + r05['fn'])}; "
                f"false alarms {frac(r05['fp'], r05['tn'] + r05['fp'])}.")
            if ind["status"]["not_yet_looked_up"]:
                add(f"- {len(ind['status']['not_yet_looked_up'])} of these still wait for a lookup.")
            add("")
        if sid == "seoul":
            a = b["score_agreement_with_printed"]
            add("Plan item 1. Our SpliceAI score against the score the authors printed (every variant in their table):")
            add(f"- Compared: {a['compared']}. Within 0.05: {a['within_0.05']}. Larger differences: {len(a['larger_differences'])}"
                + (f" ({', '.join(f'{k}: {n}' for k, n in sorted(a['larger_differences_by_kind'].items()))})." if a["larger_differences"] else "."))
            add(f"- No score from our lookup: {len(a['no_score_from_our_lookup'])}. The authors scored theirs with a web lookup "
                "(their Methods 4.3); the stored Ensembl scores do not cover every insertion and deletion.")
            for x in a["larger_differences"][:12]:
                add(f"  - {x['variant']}: printed {x['printed']:.2f}, ours {x['ours']:.2f} ({x['kind']}, lab: {x['lab']})")
            if len(a["larger_differences"]) > 12:
                add(f"  - and {len(a['larger_differences']) - 12} more in the JSON file")
            add("")
            cs = b["canonical_sites_apart"]
            add(f"Plan item 2. Canonical sites, reported apart: {cs['n']} variants, {cs['splicing_changed']} with a splicing change."
                + (f" Without a splicing change: {', '.join(cs['unchanged'])}." if cs["unchanged"] else "")
                + (f" Called by rule although the score is below 0.5 or missing: {', '.join(cs['score_below_0.5_or_missing'])}."
                   if cs["score_below_0.5_or_missing"] else ""))
            add("")
            add("Plan item 3. Variants whose call changes between two rules, without canonical sites:")
            for name, pc in b["paired_comparisons_without_canonical_sites"].items():
                parts = []
                for side, d2 in pc.items():
                    who = RULE_WORDS[side.replace("called_by_", "").replace("_only", "")].split(" (")[0]
                    parts.append(f"called only by \"{who}\": {len(d2['splicing_changed'])} with a real splicing change, "
                                 f"{len(d2['unchanged'])} without")
                add("- " + "; ".join(parts) + ".")
            add("")
            add("Plan item 4. Without canonical sites, by kind of variant:")
            for kind, label in (("substitution", "Single-letter changes"), ("indel", "Insertions and deletions")):
                t = b["sub_tables"].get(f"by_kind:{kind}:without_canonical_sites")
                if t:
                    add(f"- {label}: " + "; ".join(
                        f"{RULE_WORDS[r].split(' (')[0]} caught {frac(t[r]['tp'], t[r]['tp'] + t[r]['fn'])}, false alarms "
                        f"{frac(t[r]['fp'], t[r]['tn'] + t[r]['fp'])}" for r in t) + ".")
            add("")
        if b.get("other_rows_not_tested"):
            add(f"Rows in the paper's table outside this set's test ({len(b['other_rows_not_tested'])}):")
            for x in b["other_rows_not_tested"]:
                add(f"- {x}")
            add("")
    add("## All four sets together (POST HOC)")
    add("")
    add("- No plan defines this table. It is shown beside the per-set figures, never in their place.")
    add(f"- Each variant is counted once; a variant in two sets is counted in the earlier one. Variants: {p['variants_counted_once']} "
        f"({p['truth']['splicing_changed']} with a splicing change, {p['truth']['unchanged']} without).")
    for t in p["counted_in_an_earlier_fresh_set"]:
        add(f"- {t['variant']} is in {SET_WORDS.get(t['counted_in'], t['counted_in'])} and {SET_WORDS.get(t['also_in'], t['also_in'])}; "
            f"counted in {SET_WORDS.get(t['counted_in'], t['counted_in'])}. "
            f"The two laboratories {'agree' if t['lab_results_agree'] else 'DISAGREE'}.")
    add("- A variant that a plan left out of a later set because it had been seen before is not added back here.")
    add("- The sets differ: Padova is a minigene assay and includes small insertions and deletions; Madrid and Rotterdam are "
        "substitutions only; Seoul is open label. Read the pooled figures with that in mind.")
    add("")
    add("Without canonical sites:")
    add("")
    L.extend(rule_rows(collections.OrderedDict((r, {"x": b2["without_canonical_sites"]}) for r, b2 in p["rules"].items()), "x"))
    add("")
    add("Without canonical sites, single-letter changes only:")
    add("")
    L.extend(rule_rows(collections.OrderedDict((r, {"x": b2["without_canonical_sites_substitutions_only"]})
                                               for r, b2 in p["rules"].items()), "x"))
    add("")
    add("All variants with a call:")
    add("")
    L.extend(rule_rows(collections.OrderedDict((r, {"x": b2["all"]}) for r, b2 in p["rules"].items()), "x"))
    add("")
    add("Where the scores fall (splicing changed / variants), each variant once:")
    add("")
    add("| Position | 0.5 or above | 0.2 to 0.5 | Below 0.2 | No score |")
    add("|---|---|---|---|---|")
    for pos in ("canonical", "exon_edge", "deep_intron", "mid_exon"):
        t = p["score_by_position"][pos]
        add(f"| {words(pos)} | " + " | ".join(f"{t[k]['splicing_changed']} / {t[k]['n']}" for k in
                                                ("0.5_or_above", "0.2_to_0.5", "below_0.2", "no_score")) + " |")
    add("")
    add("Still missed by the exon-edge rule (without canonical sites):")
    L.extend(listing(p["rules"]["rule_exon_edge"]["without_canonical_sites"]["misses"], show_set=True))
    add("")
    add("False alarms under the exon-edge rule (without canonical sites):")
    L.extend(listing(p["rules"]["rule_exon_edge"]["without_canonical_sites"]["false_alarms"], show_set=True))
    add("")
    t = p["three_sets_named_in_the_madrid_plan"]
    if "0.5" in t:
        add("First holdout + Padova + Madrid. This is the pooling the Madrid plan names. Only 0.5 and 0.2 are pooled, because "
            "the exon-edge rule was written from the first holdout's misses:")
        add(f"- 0.5: caught {pct(t['0.5']['sensitivity'])}; correctly left alone {pct(t['0.5']['specificity'])}.")
        add(f"- 0.2: caught {pct(t['0.2']['sensitivity'])}; correctly left alone {pct(t['0.2']['specificity'])}.")
        add("")
    add("## What is pre-specified and what is not")
    add("")
    add("- Pre-specified: which variants are fresh; 0.5 as the primary rule in every set; 0.2; the exon-edge rule in the Madrid, "
        "Seoul and Rotterdam plans; the Seoul comparison with the authors' 0.22 and with their printed scores.")
    add("- Open label: Seoul. The authors printed a SpliceAI score for every variant and those were seen before our lookups.")
    add("- Post hoc: the exon-edge rule as a yes/no rule on the Padova set (its plan fixed counts, not a rule); the truth coding "
        "for Madrid's small insertions and deletions; the four-set pooled table and everything under \"What the numbers say\".")
    add("- No threshold or rule was changed for any of this. The exon-edge rule is still a candidate; the tool's rule is 0.5.")
    add("")
    add("## Limits")
    add("")
    add("- Authors chose these variants because they were informative for splicing. Rates here are not rates in an unselected series.")
    add("- A minigene (Padova) and an exon trap (Rotterdam) are not patient RNA. Laboratories also disagree on some variants.")
    add("- Canonical sites are counted as caught by rule, so the figures without canonical sites are the ones that test SpliceAI.")
    add("- The exon-edge rule was written from the first holdout's misses. These four sets are where it is tested. Seoul, the "
        "largest, is open label.")
    add("")
    return "\n".join(L)


def main(argv=None):
    argv = list(argv if argv is not None else sys.argv[1:])
    if "--freeze" in argv:
        if MEMBERS.exists() and "--force" not in argv:
            print(f"{MEMBERS} exists and is the fixed definition of the test sets. Nothing written. "
                  "Add --force only if a plan has changed, and note it in the change log.")
            return None
        rows = freeze()
        print(f"wrote {MEMBERS}: {len(rows)} rows, {sum(r['status'] == 'fresh' for r in rows)} fresh")
        return None
    opt = lambda flag, default: Path(argv[argv.index(flag) + 1]) if flag in argv else default   # noqa: E731
    out_dir = opt("--out", None)
    summary, annotated = build(opt("--scored", SCORED), opt("--review", REVIEW), return_variants=True)
    json_path = (out_dir or ROOT / "data" / "scored") / SUMMARY_NAME
    csv_path = (out_dir or ROOT / "data" / "scored") / VARIANTS_NAME
    md_path = (out_dir or ROOT) / RESULTS_NAME
    json_path.parent.mkdir(parents=True, exist_ok=True)
    json_path.write_text(json.dumps(summary, indent=1))
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=VARIANT_COLUMNS, lineterminator="\n")
        w.writeheader()
        w.writerows(variant_rows(annotated))
    md_path.write_text(render_markdown(summary))
    print(f"{'set':8s} {'fresh':>5s} {'call':>5s} {'wait':>5s} | {'0.5: caught':>12s} {'alarms':>8s} | {'edge: caught':>12s} {'alarms':>8s} | "
          f"{'0.2: caught':>12s} {'alarms':>8s}   (all fresh variants with a call)")
    blocks = list(summary["sets"].items()) + [("pooled*", None)]
    for sid, b in blocks:
        if b is None:
            p = summary["pooled_fresh_sets"]
            rules = {r: p["rules"][r]["all"] for r in p["rules"]}
            fresh, st = p["variants_counted_once"], p["scoring_status"]
        else:
            rules = {r: b["rules"][r]["all"] for r in b["rules"]}
            fresh, st = b["counts"]["fresh"], b["scoring_status"]
        cells = []
        for r in ("rule_0.5", "rule_exon_edge", "rule_0.2"):
            c = rules[r]
            cells.append(f"{c['tp']:>5d}/{c['tp'] + c['fn']:<6d} {c['fp']:>3d}/{c['tn'] + c['fp']:<4d}")
        print(f"{sid:8s} {fresh:5d} {st['with_a_call']:5d} {len(st['not_yet_looked_up']):5d} | " + " | ".join(cells))
    print("* pooled = each variant once, earliest set wins; POST HOC")
    print(f"wrote {json_path}, {csv_path} and {md_path}")
    return summary


if __name__ == "__main__":
    main()

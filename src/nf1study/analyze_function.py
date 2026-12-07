"""Protein check against lab-measured function, and the test of the RAS / SPRED1 contact layer.

Both analyses were fixed in writing before any score or contact was looked at:
  REPORT_FUNCTION.md           primary, secondary, descriptive, and what is reported separately
  REPORT_DOUBEN2023FULL.md     the full Douben supplement replaces the main-text subset; its labels
  REPORT_COMPLEX_CONTACTS.md   "Test of whether the layer adds value, fixed in advance"

Lab results read (a variant counts once):
  data/extracted/function_thomas2012.csv, function_long2022.csv, douben2023full_nf1.csv
  data/extracted/function_douben2023.csv is NOT read. It is the main-text subset of the same paper,
  and reading both would count variants twice.
Scores: data/scored/variants_scored.csv, joined on the DNA name as the paper prints it.

Protein check
  primary      AlphaMissense >= 0.564 (the tool's cut) against "function lost", missense variants
  secondary    the ClinGen PP3 / BP4 bands (Bergquist 2025) against the same calls
  descriptive  structure flags from 7PGR among lost and kept
  set aside and listed, never pooled: the 22 known-answer variants, "intermediate" calls, variants on
  which two studies disagree, variants the tool itself calls a splicing change at DNA level, and rows
  that are not single missense variants (nonsense, in-frame, two variants in cis).
Contact layer
  RAS      GAP activity lost, at RAS-contact residues against non-contact residues (Fisher exact,
           two-sided, odds ratio); then the same counts within three AlphaMissense bands; then
           "near" (8 angstrom) in place of contact.
  SPRED1   the same form with SPRED1 binding, possible since Douben's Supplementary Table S2.

Nothing here assigns a class, changes a rule or changes a cut-off.

Run:  python -m nf1study.analyze_function
Writes data/scored/function_summary.json and RESULTS_FUNCTION.md (both are rebuilt on every run).
"""
import collections
import csv
import json
import re
from pathlib import Path

from . import classify, complex_contacts, evidence, hgvs_tools, regions, structure_features
from .analyze_stage2 import exact_ci, fisher

ROOT = Path(__file__).resolve().parents[2]
EXTRACTED = ROOT / "data" / "extracted"
SCORED = ROOT / "data" / "scored" / "variants_scored.csv"
PANEL = ROOT / "data" / "panel" / "vep_lookups_2026-12-05.csv"
OUT_JSON = ROOT / "data" / "scored" / "function_summary.json"
OUT_MD = ROOT / "RESULTS_FUNCTION.md"

# The three lab studies. The Douben file is the FULL supplement (Table S2).
SOURCES = (("Thomas 2012", "function_thomas2012.csv"),
           ("Long 2022", "function_long2022.csv"),
           ("Douben 2023", "douben2023full_nf1.csv"))
NOT_READ = "function_douben2023.csv"

# GAP-related domain, classic numbering, as written in REPORT_COMPLEX_CONTACTS.md (Yan 2020 construct)
GAP_FIRST, GAP_LAST = 1198, 1530
# AlphaMissense bands named in the contact plan: below 0.564; 0.564 to 0.99; 0.99 and above
BANDS = (("below 0.564", None, classify.AM_PATHOGENIC),
         ("0.564 to 0.99", classify.AM_PATHOGENIC, evidence.AM_PP3_STRONG),
         ("0.99 and above", evidence.AM_PP3_STRONG, None))
GRADE_CALL = {"lost_strong": "yes", "lost_partial": "intermediate", "kept": "no", "not_tested": "", "": ""}
SPLICING_BY_THE_TOOLS_RULE = ("canonical", "predicted")     # classify.splice_call: canonical site, or SpliceAI >= 0.5


def norm(s):
    s = re.sub(r"\s+", "", s or "")
    return re.sub(r"(del|dup)[ACGT]+$", r"\1", s)


def read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


# ---------------------------------------------------------------------------------------------
# Lab calls
# ---------------------------------------------------------------------------------------------

def douben_label(gap_grade, spred1_grade):
    """The label fixed in REPORT_DOUBEN2023FULL.md.

    'yes'           strong loss (more than 50%, P < 0.05) of RAS GAP activity or of SPRED1 binding
    'intermediate'  partial loss only
    'no'            neither reduced
    ''              neither assay was done
    """
    grades = {gap_grade, spred1_grade}
    if "lost_strong" in grades:
        return "yes"
    if "lost_partial" in grades:
        return "intermediate"
    return "no" if "kept" in grades else ""


def common_rows(extracted=EXTRACTED):
    """Every row of the three lab tables in one shape. gap_call / spred1_call are the per-assay calls."""
    rows = []
    for source, name in SOURCES:
        for r in read(Path(extracted) / name):
            row = {"source": source, "source_pmid": r["source_pmid"], "dna_change": r["dna_change"],
                   "protein_change": r["protein_change"], "type_reported": r["type_reported"],
                   "transcript_reported": r.get("transcript_reported", ""), "notes": r.get("notes", "")}
            if "ras_gap_grade" in r:                       # the full Douben supplement
                row.update(function_lost=douben_label(r["ras_gap_grade"], r["spred1_binding_grade"]),
                           gap_call=GRADE_CALL[r["ras_gap_grade"]], spred1_call=GRADE_CALL[r["spred1_binding_grade"]],
                           expression_grade=r["expression_grade"], group=r["classification_before"],
                           gap_printed=r["ras_gap_printed"], spred1_printed=r["spred1_coip_printed"],
                           authors_colour_coip=r.get("authors_colour_coip", ""))
            else:                                          # Thomas, Long: one RAS read-out, the paper's own call
                row.update(function_lost=r["function_lost"], gap_call=r["function_lost"], spred1_call="",
                           expression_grade="", group=r["group_reported"], gap_printed=r["functional_result"],
                           spred1_printed="", authors_colour_coip="")
            rows.append(row)
    return rows


def pooled(rows, field="function_lost", strict=False):
    """One call per DNA name. Returns {name: {'call': yes|no|intermediate|conflict, 'sources': [...], ...}}.

    Two studies that say yes and no are a 'conflict'. A clear call beside an 'intermediate' one keeps
    the clear call (the rule of the code written with the plan); strict=True makes any difference a conflict.
    Rows without a call in this field (assay not done) are left out.
    """
    by = collections.defaultdict(list)
    for r in rows:
        if r["dna_change"] and r["type_reported"] == "Missense" and r.get(field):
            by[norm(r["dna_change"])].append(r)
    out = {}
    for k, rs in by.items():
        calls = {r[field] for r in rs}
        if len(calls) == 1:
            call = calls.pop()
        elif strict or {"yes", "no"} <= calls:
            call = "conflict"
        else:
            call = (calls - {"intermediate"}).pop()
        out[k] = {"call": call, "sources": sorted({r["source_pmid"] for r in rs}), "protein": rs[0]["protein_change"],
                  "calls_by_source": {r.get("source", r["source_pmid"]): r[field] for r in rs},
                  "expression_grade": next((r.get("expression_grade") for r in rs if r.get("expression_grade")), "")}
    return out


# ---------------------------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------------------------

def domain_of(classic_pos, region_rows=None):
    """Plain label for where a residue lies. Annotation only."""
    if classic_pos is None:
        return ""
    if GAP_FIRST <= classic_pos <= GAP_LAST:
        return f"GAP-related domain ({GAP_FIRST}-{GAP_LAST})"
    names = []
    if region_rows:
        mane = hgvs_tools.clin_to_mane_p(classic_pos)
        names = [r["region_name"] for r in regions.regions_for(mane, region_rows)
                 if r["evidence_level"] == "structure_domain"]
    return "; ".join(dict.fromkeys(names)) if names else "outside the GAP-related domain"


def two_by_two(items, cut=classify.AM_PATHOGENIC):
    """Score at or above the cut against the lab call. items carry 'lost' (bool) and 'am' (float)."""
    tp = sum(x["lost"] and x["am"] >= cut for x in items)
    fn = sum(x["lost"] and x["am"] < cut for x in items)
    tn = sum((not x["lost"]) and x["am"] < cut for x in items)
    fp = sum((not x["lost"]) and x["am"] >= cut for x in items)
    return {"tp": tp, "fn": fn, "tn": tn, "fp": fp,
            "sensitivity": [tp, tp + fn, exact_ci(tp, tp + fn)],
            "specificity": [tn, tn + fp, exact_ci(tn, tn + fp)]}


def odds_ratio(a, b, c, d):
    return round((a * d) / (b * c), 2) if b and c else None      # None: a zero cell, no finite sample value


def association(a, b, c, d):
    """a, b = lost, kept in the first group; c, d = lost, kept in the second."""
    n = a + b + c + d
    return {"lost_in_group": a, "kept_in_group": b, "lost_outside": c, "kept_outside": d,
            "odds_ratio": odds_ratio(a, b, c, d),
            "fisher_p": round(fisher(a, b, c, d), 4) if n and (a + b) and (c + d) and (a + c) and (b + d) else None}


def band_of(am):
    if am is None:
        return "no score"
    for name, low, high in BANDS:
        if (low is None or am >= low) and (high is None or am < high):
            return name
    return "no score"


# ---------------------------------------------------------------------------------------------
# Protein check (REPORT_FUNCTION.md)
# ---------------------------------------------------------------------------------------------

def analyse(rows, scored, panel, table=None, region_rows=None, strict=False):
    calls = pooled(rows, "function_lost", strict=strict)
    res = {"unique_missense_with_dna_name": len(calls), "excluded_in_known_answer_panel": [], "conflict": [],
           "intermediate": [], "not_looked_up": [], "not_missense_at_dna_level": [], "splicing_at_dna_level": [],
           "used": [], "listed": {"known_answer_panel": [], "conflict": [], "intermediate": [], "splicing_at_dna_level": []}}
    possible_splice = []
    for k, c in sorted(calls.items()):
        s = scored.get(k)
        am = classify._f(s.get("am_score")) if s else None
        pos = hgvs_tools.first_p_position(c["protein"])
        brief = {"variant": k, "protein": c["protein"], "lab": c["calls_by_source"], "am": am,
                 "domain": domain_of(pos, region_rows)}
        if k in panel:
            res["excluded_in_known_answer_panel"].append(k); res["listed"]["known_answer_panel"].append(brief); continue
        if c["call"] == "conflict":
            res["conflict"].append(k); res["listed"]["conflict"].append(brief); continue
        if c["call"] == "intermediate":
            res["intermediate"].append(k); res["listed"]["intermediate"].append(brief); continue
        if not s or not s.get("consequence"):
            res["not_looked_up"].append(k); continue
        if "missense_variant" not in s["consequence"] or am is None:
            res["not_missense_at_dna_level"].append(k); continue
        flags = []
        if table is not None and str(s.get("protein_pos_mane", "")).isdigit():
            aa = (s.get("amino_acids") or "/").split("/")
            flags = structure_features.describe(int(s["protein_pos_mane"]), aa[0], aa[-1], table)["flags"]
        item = {"variant": k, "protein": c["protein"], "lost": c["call"] == "yes", "am": am,
                "band": "_".join(x for x in evidence.alphamissense_strength(am) if x) or "none",
                "splice_call": classify.splice_call(s), "flags": flags, "sources": c["sources"],
                "lab": c["calls_by_source"], "domain": domain_of(pos, region_rows),
                "expression_grade": c["expression_grade"], "class_final": s.get("class_final", ""),
                "clinvar_this_allele": s.get("clinvar_sig_this_allele", "") or ""}
        if item["splice_call"] in SPLICING_BY_THE_TOOLS_RULE:
            # plan item 4: a splicing change at DNA level is reported separately, not pooled
            res["splicing_at_dna_level"].append(k); res["listed"]["splicing_at_dna_level"].append(item); continue
        if item["splice_call"] == "possible":
            possible_splice.append(k)
        res["used"].append(item)
    u = res["used"]
    res["primary_alphamissense_0.564"] = two_by_two(u)
    res["secondary_clingen_bands"] = {g: dict(collections.Counter(x["band"] for x in u if x["lost"] == (g == "lost")))
                                      for g in ("lost", "kept")}
    res["descriptive_structure_flags"] = {g: dict(collections.Counter(f for x in u if x["lost"] == (g == "lost") for f in x["flags"]))
                                          for g in ("lost", "kept")}
    res["disagreements"] = {
        "lab_lost_score_below_cut": [x for x in u if x["lost"] and x["am"] < classify.AM_PATHOGENIC],
        "lab_kept_score_at_or_above_cut": [x for x in u if not x["lost"] and x["am"] >= classify.AM_PATHOGENIC]}
    # Read-outs for choices the plan left open. They are labelled; none replaces the primary.
    with_splicing = u + res["listed"]["splicing_at_dna_level"]
    res["readouts_for_open_choices"] = {
        "splicing_variants_kept_in": two_by_two(with_splicing),
        "possible_splicing_0.2_to_0.5_also_set_aside": dict(two_by_two([x for x in u if x["variant"] not in possible_splice]),
                                                            set_aside=possible_splice)}
    return res


def clinvar_says_pathogenic(text):
    return bool({"pathogenic", "likely_pathogenic", "pathogenic/likely_pathogenic"} & set((text or "").split("|")))


def post_hoc(res):
    """Added after the scores were seen. Descriptive only; labelled POST HOC wherever shown."""
    u = res["used"]
    by_source = {}
    for source, _ in SOURCES:
        by_source[source] = two_by_two([x for x in u if source in x["lab"]])
    p = res["primary_alphamissense_0.564"]
    kept_high = res["disagreements"]["lab_kept_score_at_or_above_cut"]
    return {"by_source": by_source,
            "fisher_p_primary_table": round(fisher(p["tp"], p["fn"], p["fp"], p["tn"]), 4) if u else None,
            "odds_ratio_primary_table": odds_ratio(p["tp"], p["fn"], p["fp"], p["tn"]),
            "kept_but_scored_high_with_strong_expression_loss": sorted(x["variant"] for x in kept_high if x["expression_grade"] == "lost_strong"),
            "kept_but_scored_high_with_any_expression_loss": sorted(x["variant"] for x in kept_high if x["expression_grade"].startswith("lost")),
            "kept_but_scored_high_with_pathogenic_clinvar_entry": sorted(x["variant"] for x in kept_high if clinvar_says_pathogenic(x["clinvar_this_allele"])),
            "lost_but_scored_low_with_pathogenic_clinvar_entry": sorted(x["variant"] for x in res["disagreements"]["lab_lost_score_below_cut"]
                                                                        if clinvar_says_pathogenic(x["clinvar_this_allele"])),
            "inside_gap_domain": two_by_two([x for x in u if x["domain"].startswith("GAP-related")]),
            "outside_gap_domain": two_by_two([x for x in u if not x["domain"].startswith("GAP-related")])}


def other_rows(rows, scored, panel):
    """Rows that are not single missense variants: lab call beside the tool's class. Listed, not tested."""
    out = []
    for r in rows:
        if r["type_reported"] == "Missense":
            continue
        k = norm(r["dna_change"])
        s = scored.get(k) or {}
        out.append({"variant": r["dna_change"], "protein": r["protein_change"], "type": r["type_reported"], "source": r["source"],
                    "lab": r["function_lost"], "gap": r["gap_call"], "spred1": r["spred1_call"],
                    "tool_class": s.get("class_final", "") if r["type_reported"] != "Two variants in cis" else "",
                    "scored": bool(s.get("class_final")) and r["type_reported"] != "Two variants in cis",
                    "in_known_answer_panel": k in panel,
                    "note": "DNA and protein names disagree in the paper" if "disagree" in (r.get("notes") or "") else ""})
    return out


# ---------------------------------------------------------------------------------------------
# Contact layer (REPORT_COMPLEX_CONTACTS.md)
# ---------------------------------------------------------------------------------------------

def rows_available(rows, field):
    """Rows (not distinct variants) per study: GAP-domain missense with a call in this assay."""
    out = {}
    for source, _ in SOURCES:
        c = collections.Counter()
        for r in rows:
            pos = hgvs_tools.first_p_position(r["protein_change"])
            if r["source"] == source and r["type_reported"] == "Missense" and pos and GAP_FIRST <= pos <= GAP_LAST:
                c[r.get(field) or "not tested"] += 1
        if c["yes"] + c["no"] + c["intermediate"]:           # a study that did not run this assay is left out
            out[source] = {"lost": c["yes"], "kept": c["no"], "intermediate": c["intermediate"], "not_tested": c["not tested"]}
    return out


def contact_items(rows, scored, panel, contacts, partner):
    """Distinct GAP-domain missense variants with a call in the partner's assay, and where each one sits."""
    field = "gap_call" if partner == "ras" else "spred1_call"
    calls = pooled(rows, field)
    used, listed = [], {"known_answer_panel": [], "intermediate": [], "conflict": []}
    checks = {"reference_residue_agrees": 0, "reference_residue_differs": [], "position_differs_from_lookup": []}
    for k, c in sorted(calls.items()):
        pos = hgvs_tools.first_p_position(c["protein"])
        if pos is None or not GAP_FIRST <= pos <= GAP_LAST:
            continue
        mane = hgvs_tools.clin_to_mane_p(pos)
        s = scored.get(k) or {}
        row = contacts.get(mane)
        item = {"variant": k, "protein": c["protein"], "classic_residue": pos, "mane_residue": mane,
                "lab": c["calls_by_source"], "am": classify._f(s.get("am_score")),
                "contact": None if row is None else row[f"{partner}_contact"] == "1",
                "near": None if row is None else row[f"{partner}_near"] == "1",
                "distance": None if row is None else classify._f(row[f"{partner}_min_dist"])}
        item["band"] = band_of(item["am"])
        # numbering checks: the paper's residue against the lookup, and against the residue seen in the crystal
        if s.get("protein_pos_clin") and (str(s["protein_pos_clin"]) != str(pos) or str(s.get("protein_pos_mane")) != str(mane)):
            checks["position_differs_from_lookup"].append(k)
        m = re.search(r"p\.\(?([A-Za-z]{3})\d+", c["protein"] or "")
        if row is not None and m:
            if m.group(1).upper() == row["residue"].upper():
                checks["reference_residue_agrees"] += 1
            else:
                checks["reference_residue_differs"].append(k)
        if k in panel:
            listed["known_answer_panel"].append(item); continue
        if c["call"] in ("conflict", "intermediate"):
            listed[c["call"]].append(item); continue
        item["lost"] = c["call"] == "yes"
        used.append(item)
    return used, listed, checks


def contact_tables(used, level):
    """level: 'contact' (4.5 angstrom or less) or 'near' (8 angstrom or less)."""
    seen = [x for x in used if x[level] is not None]
    unseen = [x for x in used if x[level] is None]

    def cells(items, unseen_items=()):
        a = sum(x["lost"] and x[level] for x in items); b = sum((not x["lost"]) and x[level] for x in items)
        c = sum(x["lost"] and not x[level] for x in items) + sum(x["lost"] for x in unseen_items)
        d = sum((not x["lost"]) and not x[level] for x in items) + sum(not x["lost"] for x in unseen_items)
        return a, b, c, d

    out = {"main": association(*cells(seen)),
           "residue_not_seen_in_any_crystal": sorted(x["variant"] for x in unseen),
           "unseen_counted_as_not_in_contact": association(*cells(seen, unseen)),
           "within_alphamissense_bands": {}}
    for name, _, _ in BANDS + (("no score", None, None),):
        a, b, c, d = cells([x for x in seen if x["band"] == name])
        if a + b + c + d or name != "no score":
            out["within_alphamissense_bands"][name] = {"lost_in_group": a, "kept_in_group": b, "lost_outside": c, "kept_outside": d}
    return out


def per_residue(used, level):
    """POST HOC. Several variants can sit at one residue and then share its contact value.

    Each residue counts once: lost if every variant tested there lost function, kept if every one kept it;
    residues with both are set aside and listed.
    """
    by = collections.defaultdict(list)
    for x in used:
        if x[level] is not None:
            by[x["classic_residue"]].append(x)
    a = b = c = d = 0
    mixed = []
    for pos, xs in sorted(by.items()):
        lost = {x["lost"] for x in xs}
        if len(lost) > 1:
            mixed.append(pos); continue
        at = xs[0][level]
        if lost.pop():
            a, c = a + at, c + (not at)
        else:
            b, d = b + at, d + (not at)
    return dict(association(a, b, c, d), residues=len(by), residues_with_both_calls_set_aside=mixed)


def contact_layer(rows, scored, panel, contacts):
    out = {"table_rows": len(contacts),
           "table_counts": {f"{p}_{lv}": sum(r[f"{p}_{lv}"] == "1" for r in contacts.values())
                            for p in ("ras", "spred1") for lv in ("contact", "near")}}
    for partner, field in (("ras", "gap_call"), ("spred1", "spred1_call")):
        used, listed, checks = contact_items(rows, scored, panel, contacts, partner)
        block = {"rows_available_by_study": rows_available(rows, field),
                 "distinct_variants_tested": len(used), "lost": sum(x["lost"] for x in used), "kept": sum(not x["lost"] for x in used),
                 "listed_not_tested": listed, "numbering_checks": checks,
                 "distinct_residues_tested": len({x["classic_residue"] for x in used}),
                 "contact_4.5": contact_tables(used, "contact"), "near_8": contact_tables(used, "near"),
                 "post_hoc_one_count_per_residue": {"contact_4.5": per_residue(used, "contact"), "near_8": per_residue(used, "near")},
                 "variants": used}
        if partner == "spred1":
            # sensitivity for the one cell where the authors' colour and the printed P disagree inside the GAP domain
            flip = [norm(r["dna_change"]) for r in rows if r["type_reported"] == "Missense" and r.get("spred1_call") == "no"
                    and r.get("authors_colour_coip") == "red"]
            alt = [dict(x, lost=True) if x["variant"] in flip else x for x in used]
            block["post_hoc_authors_colour_for_binding"] = {"cells_changed": sorted(v for v in flip if any(x["variant"] == v for x in used)),
                                                           "contact_4.5": contact_tables(alt, "contact")["main"],
                                                           "near_8": contact_tables(alt, "near")["main"]}
        out[partner] = block
    return out


# ---------------------------------------------------------------------------------------------
# Assembly
# ---------------------------------------------------------------------------------------------

def load_scored(path=SCORED):
    scored = {}
    for r in read(path):
        key = norm(r["dna_change_reported"])
        if key not in scored or (r.get("consequence") and not scored[key].get("consequence")):
            scored[key] = r
    return scored


def build(rows, scored, panel, table=None, contacts=None, region_rows=None):
    """Everything in one dictionary. Pure: the same inputs give the same output."""
    protein = analyse(rows, scored, panel, table, region_rows)
    strict = analyse(rows, scored, panel, table, region_rows, strict=True)
    protein["readouts_for_open_choices"]["any_difference_between_studies_sets_the_variant_aside"] = dict(
        strict["primary_alphamissense_0.564"], conflict=strict["conflict"])
    missense = [r for r in rows if r["type_reported"] == "Missense"]
    names = collections.defaultdict(set)
    for r in missense:
        if r["dna_change"]:
            names[norm(r["dna_change"])].add(r["source"])
    res = {
        "definitions": {
            "alphamissense_cut": classify.AM_PATHOGENIC,
            "function_lost": {"Thomas 2012": "the paper's Ras ELISA call 'Pathogenic'",
                              "Long 2022": "GTP-Ras significantly worse than wild type; 'intermediate' = not significantly worse but neurofibromin below 50%",
                              "Douben 2023": "strong loss (more than 50%, P < 0.05) of RAS GAP activity or of SPRED1 binding; 'intermediate' = partial loss only; 'kept' = neither reduced"},
            "gap_domain_classic": [GAP_FIRST, GAP_LAST], "contact_angstrom": 4.5, "near_angstrom": 8.0,
            "alphamissense_bands_for_contact_test": [b[0] for b in BANDS],
            "splicing_at_dna_level": "the tool's own splice call is canonical or predicted (SpliceAI 0.5 or above)",
            "pooling": "a variant counts once; yes against no between studies is a conflict and is set aside; a clear call beside an intermediate one keeps the clear call"},
        "inputs": {
            "files_read": [name for _, name in SOURCES], "file_not_read": NOT_READ,
            "rows_by_study": dict(collections.Counter(r["source"] for r in rows)),
            "missense_rows_by_study": dict(collections.Counter(r["source"] for r in missense)),
            "transcripts_named": {s: sorted({r["transcript_reported"] for r in rows if r["source"] == s}) for s, _ in SOURCES},
            "missense_variants_tested_in_two_or_more_studies": {k: sorted(v) for k, v in sorted(names.items()) if len(v) > 1},
            "single_missense_rows_not_scored": sorted({r["dna_change"] for r in missense if not (scored.get(norm(r["dna_change"])) or {}).get("consequence")}),
            "other_rows_not_scored": sorted({r["dna_change"] for r in rows if r["type_reported"] not in ("Missense", "Two variants in cis")
                                             and not (scored.get(norm(r["dna_change"])) or {}).get("class_final")}),
            "two_variant_rows_listed_only": sorted({r["dna_change"] for r in rows if r["type_reported"] == "Two variants in cis"})},
        "protein_check": protein,
        "protein_check_post_hoc": post_hoc(protein),
        "rows_that_are_not_single_missense": other_rows(rows, scored, panel),
        "contact_layer": contact_layer(rows, scored, panel, contacts) if contacts else {"table_rows": 0},
    }
    return res


def dump(res):
    return json.dumps(res, indent=1, sort_keys=True)


# ---------------------------------------------------------------------------------------------
# Plain-language results file, rebuilt from the same dictionary on every run
# ---------------------------------------------------------------------------------------------

def _rate(triple):
    k, n, ci = triple
    if not n:
        return "no variants"
    return f"{k} of {n} ({100 * k / n:.0f}%, 95% interval {100 * ci[0]:.0f}% to {100 * ci[1]:.0f}%)"


def _p(x):
    return "not computable" if x is None else ("less than 0.0001" if x < 0.0001 else f"{x:.4f}".rstrip("0").rstrip("."))


def _or(x):
    return "has no finite value (a zero cell)" if x is None else f"{x}"


def _calls(lab):
    word = {"yes": "lost", "no": "kept", "intermediate": "intermediate"}
    return "; ".join(f"{s}: {word.get(c, c)}" for s, c in sorted(lab.items()))


def _clinvar(text):
    return ", ".join(t.replace("_", " ") for t in (text or "").split("|") if t) or "no entry"


def _level(x):
    return {"lost_strong": "strongly reduced", "lost_partial": "partly reduced", "kept": "normal"}.get(x["expression_grade"], "not reported")


def _variant_table(items, extra=()):
    """extra: (column title, function of the item) pairs added on the right."""
    lines = ["| Variant | Protein | AlphaMissense | Where | Lab |" + "".join(f" {t} |" for t, _ in extra),
             "|---|---|---|---|---|" + "---|" * len(extra)]
    for x in sorted(items, key=lambda x: (x["am"] is None, -(x["am"] or 0), x["variant"])):
        am = "none" if x["am"] is None else f"{x['am']:.3f}"
        lines.append(f"| {x['variant']} | {x['protein']} | {am} | {x['domain']} | {_calls(x['lab'])} |"
                     + "".join(f" {f(x)} |" for _, f in extra))
    return lines


def _assoc_line(t, what, group, unit="variants"):
    a, b, c, d = t["lost_in_group"], t["kept_in_group"], t["lost_outside"], t["kept_outside"]
    return (f"{what} lost in {a} of {a + b} {unit} {group} and in {c} of {c + d} elsewhere. "
            f"Odds ratio {_or(t['odds_ratio'])}; Fisher exact p = {_p(t['fisher_p'])}.")


def _band_table(bands, in_label, out_label):
    lines = [f"| AlphaMissense | {in_label}: lost / kept | {out_label}: lost / kept |", "|---|---|---|"]
    for name, t in bands.items():
        lines.append(f"| {name} | {t['lost_in_group']} / {t['kept_in_group']} | {t['lost_outside']} / {t['kept_outside']} |")
    return lines


def render_markdown(res):
    pc, ph, inp, cl = res["protein_check"], res["protein_check_post_hoc"], res["inputs"], res["contact_layer"]
    p = pc["primary_alphamissense_0.564"]
    u = pc["used"]
    n_lost, n_kept = p["tp"] + p["fn"], p["tn"] + p["fp"]
    L = []
    add = L.append
    add("# Protein check against lab-measured function: results")
    add("")
    add("Rebuilt by `python -m nf1study.analyze_function` from `data/scored/variants_scored.csv`. Do not edit by hand;")
    add("the numbers are also in `data/scored/function_summary.json`. The plans were fixed before any score was seen:")
    add("REPORT_FUNCTION.md, REPORT_DOUBEN2023FULL.md and REPORT_COMPLEX_CONTACTS.md. Nothing below changes a rule or a cut-off.")
    add("")
    add("## In plain words")
    add("")
    add(f"- The tool's protein score (AlphaMissense, cut {classify.AM_PATHOGENIC}) flagged {_rate(p['sensitivity'])} of the variants that a laboratory found to have lost function.")
    add(f"- It left alone {_rate(p['specificity'])} of the variants that the laboratory found to work normally. The other {p['fp']} were flagged although the lab saw no loss.")
    if n_kept and p["fp"] / n_kept >= 0.5:
        add("- So a high score is common among lab-tested variants whether or not the lab saw a loss. In this set a high score alone does not separate the two groups well; a low score is the more informative result.")
    add("- These are hand-picked, mostly uncertain variants at conserved positions, tested in cell assays. \"Kept\" means no significant loss in the assays that were run. It does not mean benign.")
    if cl.get("table_rows"):
        r1, s1 = cl["ras"]["contact_4.5"]["main"], cl["spred1"]["contact_4.5"]["main"]
        add(f"- Contact layer, RAS: {_assoc_line(r1, 'GAP activity was', 'at residues that touch RAS')}")
        add(f"- Contact layer, SPRED1: {_assoc_line(s1, 'SPRED1 binding was', 'at residues that touch SPRED1')}")
        add("- Both contact tests are exploratory. They show a direction at most.")
    add("")
    add("## What went in")
    add("")
    add("| Study | Rows | Single missense rows |")
    add("|---|---|---|")
    for s, _ in SOURCES:
        add(f"| {s} | {inp['rows_by_study'].get(s, 0)} | {inp['missense_rows_by_study'].get(s, 0)} |")
    add("")
    add(f"`{inp['file_not_read']}` (the main-text subset of Douben 2023) is not read; the full supplement replaces it.")
    add(f"All three tables name the classic transcript ({', '.join(sorted({t for v in inp['transcripts_named'].values() for t in v}))}), so residue numbers are the classic ones.")
    add("")
    add("| Step | Variants |")
    add("|---|---|")
    add(f"| Distinct single missense variants with a DNA name | {pc['unique_missense_with_dna_name']} |")
    add(f"| Set aside: in the 22-variant known-answer panel | {len(pc['excluded_in_known_answer_panel'])} |")
    add(f"| Set aside: two studies disagree (lost against kept) | {len(pc['conflict'])} |")
    add(f"| Set aside: intermediate call | {len(pc['intermediate'])} |")
    add(f"| Not scored (no lookup yet) | {len(pc['not_looked_up'])} |")
    add(f"| Not a missense change at DNA level, or no AlphaMissense value | {len(pc['not_missense_at_dna_level'])} |")
    add(f"| Set aside: the tool itself calls a splicing change at DNA level | {len(pc['splicing_at_dna_level'])} |")
    add(f"| **Left for the test** | **{len(u)}: {n_lost} lost, {n_kept} kept** |")
    add("")
    add("Thomas 2012's two positive controls (p.Arg1391Ser, p.Lys1423Glu) are counted as lost, as in the plan's own counts; p.Lys1423Glu is in the known-answer panel.")
    two = inp["missense_variants_tested_in_two_or_more_studies"]
    add(f"Tested in two or more studies: {len(two)} ({', '.join(two) if two else 'none'}). Each counts once.")
    if inp["single_missense_rows_not_scored"] or inp["other_rows_not_scored"]:
        add(f"Not scored: {', '.join(inp['single_missense_rows_not_scored'] + inp['other_rows_not_scored'])}.")
    else:
        add("Every single-variant row has a score.")
    add("")
    add("## Primary (pre-specified): AlphaMissense at 0.564 against the lab call")
    add("")
    add("| | Score 0.564 or above | Score below 0.564 |")
    add("|---|---|---|")
    add(f"| Lab: function lost | {p['tp']} | {p['fn']} |")
    add(f"| Lab: function kept | {p['fp']} | {p['tn']} |")
    add("")
    add(f"- Sensitivity: {_rate(p['sensitivity'])}.")
    add(f"- Specificity: {_rate(p['specificity'])}.")
    add("")
    add("## Secondary (pre-specified): ClinGen strength bands")
    add("")
    add("| Band (Bergquist 2025) | Lab: lost | Lab: kept |")
    add("|---|---|---|")
    sb = pc["secondary_clingen_bands"]
    for band, label in (("PP3_strong", "PP3 strong (0.990 or above)"), ("PP3_moderate", "PP3 moderate (0.906 to 0.989)"),
                        ("PP3_supporting", "PP3 supporting (0.792 to 0.905)"), ("none", "no code (0.170 to 0.791)"),
                        ("BP4_supporting", "BP4 supporting (0.100 to 0.169)"), ("BP4_moderate", "BP4 moderate (0.099 or below)")):
        add(f"| {label} | {sb['lost'].get(band, 0)} | {sb['kept'].get(band, 0)} |")
    add("")
    add("## Where the lab and the score disagree")
    add("")
    fn_, fp_ = pc["disagreements"]["lab_lost_score_below_cut"], pc["disagreements"]["lab_kept_score_at_or_above_cut"]
    add(f"Lab says lost, score below the cut ({len(fn_)}):")
    add("")
    cv = ("ClinVar, this exact change (from the lookup)", lambda x: _clinvar(x["clinvar_this_allele"]))
    L.extend(_variant_table(fn_, (cv,)) if fn_ else ["None."])
    add("")
    add(f"Lab says kept, score at or above the cut ({len(fp_)}):")
    add("")
    L.extend(_variant_table(fp_, (("Protein level in the same paper", _level), cv)) if fp_ else ["None."])
    add("")
    add("The protein-level and ClinVar columns are context added after the scores were seen (POST HOC). They are not part of the test.")
    add(f"\"Where\": the GAP-related domain is taken as classic residues {GAP_FIRST} to {GAP_LAST}, the crystal construct, as in the plan.")
    add("")
    add("## Descriptive (pre-specified, no test): structure flags from 7PGR")
    add("")
    fl = pc["descriptive_structure_flags"]
    names = sorted(set(fl["lost"]) | set(fl["kept"]))
    add(f"| Flag | Lost (n = {n_lost}) | Kept (n = {n_kept}) |")
    add("|---|---|---|")
    for f in names:
        add(f"| {f} | {fl['lost'].get(f, 0)} | {fl['kept'].get(f, 0)} |")
    add("")
    add("## Reported separately, not pooled (pre-specified)")
    add("")
    for key, title in (("known_answer_panel", "In the known-answer panel"), ("intermediate", "Intermediate lab call"),
                       ("conflict", "Two studies disagree"), ("splicing_at_dna_level", "Splicing change at DNA level by the tool's own rule")):
        items = pc["listed"][key]
        add(f"{title} ({len(items)}):")
        add("")
        L.extend(_variant_table(items) if items else ["None."])
        add("")
    others = res["rows_that_are_not_single_missense"]
    add(f"Rows that are not single missense variants ({len(others)}): lab call beside the tool's class.")
    add("")
    add("| Variant | Protein | Type | Study | Lab | Tool class | Note |")
    add("|---|---|---|---|---|---|---|")
    word = {"yes": "lost", "no": "kept", "intermediate": "intermediate", "": "no call"}
    for x in others:
        cls = x["tool_class"] or ("two variants on one construct: not scored as one" if x["type"] == "Two variants in cis" else "not scored")
        add(f"| {x['variant']} | {x['protein']} | {x['type']} | {x['source']} | {word.get(x['lab'], x['lab'])} | {cls} | {x['note']} |")
    add("")
    add("## Choices the plans left open, and how each was made")
    add("")
    add("These were settled while writing the code, with the scores already in the table. Each is shown both ways where it can matter.")
    add("")
    add("1. \"A splicing change at DNA level\" was read as the tool's own splicing call: a canonical site, or SpliceAI 0.5 or above.")
    add("2. A variant tested in two studies counts once. Lost against kept is a disagreement and sets the variant aside. A clear call beside an"
        " intermediate one keeps the clear call; this is the rule of the code written with the plan.")
    add("3. Contact test: a residue that is not seen in any of the four crystals has no contact value, so its variants are left out of the table."
        " The other reading, counting them as not in contact, is printed beside it.")
    add("4. Contact test, SPRED1: the plan wrote the RAS test in full and said the SPRED1 test would wait for Douben's Table S2. The RAS form is used unchanged.")
    add("5. Per-assay calls from Douben's table are the grades computed from the printed numbers, as REPORT_DOUBEN2023FULL.md fixed.")
    add("")
    add("### Read-outs for these choices (labelled; none replaces the primary)")
    add("")
    ro = pc["readouts_for_open_choices"]
    add("| Choice | Sensitivity | Specificity |")
    add("|---|---|---|")
    add(f"| Primary as run | {_rate(p['sensitivity'])} | {_rate(p['specificity'])} |")
    add(f"| Splicing variants kept in | {_rate(ro['splicing_variants_kept_in']['sensitivity'])} | {_rate(ro['splicing_variants_kept_in']['specificity'])} |")
    x = ro["possible_splicing_0.2_to_0.5_also_set_aside"]
    add(f"| Also set aside SpliceAI 0.2 to 0.5 ({', '.join(x['set_aside']) or 'none'}) | {_rate(x['sensitivity'])} | {_rate(x['specificity'])} |")
    x = ro["any_difference_between_studies_sets_the_variant_aside"]
    add(f"| Any difference between studies sets a variant aside | {_rate(x['sensitivity'])} | {_rate(x['specificity'])} |")
    add("")
    add("## POST HOC (added after the scores were seen; descriptive only)")
    add("")
    add("| Subset | Sensitivity | Specificity |")
    add("|---|---|---|")
    for s, _ in SOURCES:
        t = ph["by_source"][s]
        add(f"| {s} | {_rate(t['sensitivity'])} | {_rate(t['specificity'])} |")
    add(f"| Inside the GAP-related domain | {_rate(ph['inside_gap_domain']['sensitivity'])} | {_rate(ph['inside_gap_domain']['specificity'])} |")
    add(f"| Outside it | {_rate(ph['outside_gap_domain']['sensitivity'])} | {_rate(ph['outside_gap_domain']['specificity'])} |")
    add("")
    add(f"- Fisher exact test on the primary table: p = {_p(ph['fisher_p_primary_table'])}, odds ratio {_or(ph['odds_ratio_primary_table'])}. The plan did not ask for it.")
    add(f"- Of the {len(fp_)} variants the lab called kept but the score flagged, {len(ph['kept_but_scored_high_with_strong_expression_loss'])} had a strongly reduced protein level in the same paper"
        f" and {len(ph['kept_but_scored_high_with_any_expression_loss'])} had any reduction. Protein level was not part of the pre-specified label.")
    add(f"- Of the same {len(fp_)}, {len(ph['kept_but_scored_high_with_pathogenic_clinvar_entry'])} carry a pathogenic or likely pathogenic ClinVar entry for the exact change."
        " ClinVar entries are not independent of prediction tools, so this is context, not a second answer key.")
    add("")
    if cl.get("table_rows"):
        add("## Contact layer (pre-specified in REPORT_COMPLEX_CONTACTS.md; exploratory)")
        add("")
        tc = cl["table_counts"]
        add(f"Contact table: {cl['table_rows']} residues seen in the four crystal structures; {tc['ras_contact']} touch RAS and {tc['spred1_contact']} touch SPRED1 (4.5 angstrom or less);")
        add(f"{tc['ras_near']} and {tc['spred1_near']} are near (8 angstrom or less). Variants are GAP-domain missense, classic residues {GAP_FIRST} to {GAP_LAST}.")
        add("")
        for partner, name, what in (("ras", "RAS", "GAP activity"), ("spred1", "SPRED1", "SPRED1 binding")):
            b = cl[partner]
            add(f"### {name}: {what}")
            add("")
            add("| Study | Lost | Kept | Intermediate | Not tested |")
            add("|---|---|---|---|---|")
            for s, c in b["rows_available_by_study"].items():
                add(f"| {s} | {c['lost']} | {c['kept']} | {c['intermediate']} | {c['not_tested']} |")
            add("")
            lst = b["listed_not_tested"]
            names = lambda key: ", ".join(f"{x['variant']} {x['protein']}" for x in lst[key]) or "none"   # noqa: E731
            add(f"Distinct variants tested: {b['distinct_variants_tested']} ({b['lost']} lost, {b['kept']} kept), at {b['distinct_residues_tested']} residues.")
            add(f"Listed, not tested: known-answer panel: {names('known_answer_panel')}. Intermediate: {names('intermediate')}. Studies disagree: {names('conflict')}.")
            for level, label, group, word in (("contact_4.5", "Contact (4.5 angstrom)", f"at residues that touch {name}", "in contact"),
                                              ("near_8", "Near (8 angstrom), the pre-specified sensitivity read-out", f"at residues near {name}", "near")):
                t = b[level]
                add("")
                add(f"{label}. {_assoc_line(t['main'], what + ' was', group)}")
                if t["residue_not_seen_in_any_crystal"]:
                    add(f"Left out of that table because the residue is not seen in any of the four crystals: {', '.join(t['residue_not_seen_in_any_crystal'])}."
                        f" Counting them as not {word}: {_assoc_line(t['unseen_counted_as_not_in_contact'], what + ' was', group)}")
                add("")
                L.extend(_band_table(t["within_alphamissense_bands"], "In contact" if word == "in contact" else "Near", "Elsewhere"))
            add("")
            ck = b["numbering_checks"]
            pr = b["post_hoc_one_count_per_residue"]
            add("POST HOC, one count per residue (variants at one residue share its contact value, so they are not independent).")
            for level, label in (("contact_4.5", f"residues that touch {name}"), ("near_8", f"residues near {name}")):
                t = pr[level]
                a, b_, c, d = t["lost_in_group"], t["kept_in_group"], t["lost_outside"], t["kept_outside"]
                add(f"- {what} was lost at {a} of {a + b_} {label} and at {c} of {c + d} other residues."
                    f" Odds ratio {_or(t['odds_ratio'])}; Fisher exact p = {_p(t['fisher_p'])}."
                    + (f" Set aside, both calls at one residue: {', '.join(str(r) for r in t['residues_with_both_calls_set_aside'])}." if t["residues_with_both_calls_set_aside"] else ""))
            add("")
            add(f"Numbering check: the residue named in the paper is the residue seen in the crystal for {ck['reference_residue_agrees']} variants"
                f" and differs for {len(ck['reference_residue_differs'])}; position differs from the lookup for {len(ck['position_differs_from_lookup'])}.")
            add("")
            add("| Variant | Protein | Lab | Nearest distance (angstrom) | Contact | Near | AlphaMissense |")
            add("|---|---|---|---|---|---|---|")
            for x in sorted(b["variants"], key=lambda x: x["classic_residue"]):
                yn = lambda v: "not seen" if v is None else ("yes" if v else "no")   # noqa: E731
                am = "none" if x["am"] is None else f"{x['am']:.3f}"
                dist = "not seen" if x["distance"] is None else f"{x['distance']:.1f}"
                add(f"| {x['variant']} | {x['protein']} | {'lost' if x['lost'] else 'kept'} | {dist} | {yn(x['contact'])} | {yn(x['near'])} | {am} |")
            add("")
            if partner == "spred1":
                ph2 = b["post_hoc_authors_colour_for_binding"]
                add(f"POST HOC sensitivity: {len(ph2['cells_changed'])} tested variant(s) ({', '.join(ph2['cells_changed']) or 'none'}) are printed red by the authors although P is 0.05 or more."
                    f" Counted as lost instead: contact p = {_p(ph2['contact_4.5']['fisher_p'])}, near p = {_p(ph2['near_8']['fisher_p'])}.")
                add("")
    add("## Limits")
    add("")
    add("- Small and selected. The variants were chosen by the laboratories, mostly uncertain variants at conserved positions, which is where AlphaMissense scores highest.")
    add("- \"Kept\" means no significant loss in the assays run. Several such variants had a reduced protein level in the same paper, and none is thereby shown to be benign.")
    add("- Three different constructs (a GAP-domain fragment, a mouse full-length cDNA, human constructs). One variant can pass one and fail another.")
    add("- Lab assays use cDNA, so they cannot see a splicing effect. Variants the tool calls a splicing change are therefore listed apart.")
    add("- The contact layer is geometry on wild-type crystals. It says where a change sits, not what it does. With about 20 to 40 variants it can show a direction only.")
    add("- Multiple read-outs are shown. Only the primary and the two contact tests at 4.5 angstrom were the pre-specified tests; no correction for multiple testing was planned or applied.")
    add("")
    return "\n".join(L)


def main(out_json=OUT_JSON, out_md=OUT_MD):
    rows = common_rows()
    scored = load_scored()
    panel = {norm(r["hgvs_c_clin"]) for r in read(PANEL)}
    res = build(rows, scored, panel, structure_features.load_table(), complex_contacts.load_table(), regions.load())
    Path(out_json).write_text(dump(res) + "\n")
    Path(out_md).write_text(render_markdown(res))
    p = res["protein_check"]["primary_alphamissense_0.564"]
    print(f"Protein check: {len(res['protein_check']['used'])} variants; sensitivity {p['sensitivity'][0]}/{p['sensitivity'][1]}, "
          f"specificity {p['specificity'][0]}/{p['specificity'][1]}.")
    cl = res["contact_layer"]
    if cl.get("table_rows"):
        for partner in ("ras", "spred1"):
            t = cl[partner]["contact_4.5"]["main"]
            print(f"Contact layer, {partner}: {cl[partner]['distinct_variants_tested']} variants; lost at contact {t['lost_in_group']}/{t['lost_in_group'] + t['kept_in_group']}, "
                  f"elsewhere {t['lost_outside']}/{t['lost_outside'] + t['kept_outside']}; Fisher p = {t['fisher_p']}")
    else:
        print("Contact layer: src/nf1study/resources/complex_contacts.csv is absent, so the contact test was not run.")
    print(f"Wrote {out_json} and {out_md}")
    return res


if __name__ == "__main__":
    main()

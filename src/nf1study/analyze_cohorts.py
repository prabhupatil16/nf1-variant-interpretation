"""Patient-cohort analyses, each one fixed in writing before any tool class for its patients was seen.

Plans (read them first; this module only carries them out):
    REPORT_COHORT_SCALA.md        Scala 2021, Genoa: 583 patients, 351 with an NF1 change
    REPORT_COHORTS_PHENOTYPE.md   Fei 2025 (China, 28 patients) and Alkindy 2012 (UK, 18 patients)
    REPORT_COHORTS_THREE.md       Gjorgjievska 2023 (North Macedonia) and Idrissova 2025 (Kazakhstan)
    REPORT_BETTINAGLIO2023.md     the Paterra patients again: exploratory counts only, no replication

What it reads, every time it runs (nothing is stored between runs):
    data/extracted/*.csv                          the patient tables
    data/scored/variants_scored.csv               the tool's class for every variant name
    data/scored/needs_review.csv, reader_notes.csv
    data/annotations/scala2021_table_s2_criteria.csv   the Scala authors' own ACMG criteria

What it writes:
    data/scored/cohorts_summary.json    every number
    RESULTS_COHORTS.md                  the same numbers in plain language

No class, rule or threshold is set here. Classes come from classify.py through the scored table.
Anything that is not in one of the four plans is marked POST HOC in both outputs.

Run from the project folder:  python -m nf1study.analyze_cohorts
"""
import collections
import csv
import hashlib
import json
import math
import re
from pathlib import Path

from . import classify, hgvs_tools
from . import evidence_v02 as evidence   # frozen version 0.2 rules used for this analysis
from .analyze_stage2 import exact_ci, fisher

ROOT = Path(__file__).resolve().parents[2]
EXTRACTED = ROOT / "data" / "extracted"
SCORED = ROOT / "data" / "scored"
S2_FILE = ROOT / "data" / "annotations" / "scala2021_table_s2_criteria.csv"
OUT_JSON = SCORED / "cohorts_summary.json"
OUT_MD = ROOT / "RESULTS_COHORTS.md"

# ---- class groups used by the plans (names of classes only; no thresholds live here)
TRUNCATING = {"NULL_TRUNCATING"}
DAMAGING_MISSENSE = {"MISSENSE_DAMAGING_GRD", "MISSENSE_DAMAGING_NONGRD"}
SPLICE = {"SPLICE_CANONICAL", "SPLICE_PREDICTED"}
STRUCTURAL = {"WHOLE_GENE_DELETION", "MULTI_EXON_CNV"}
MISSENSE_ANY = {c for c in classify.CATEGORY if c.startswith("MISSENSE_")}
# When one patient has two variants in one cell and the plan does not say which one stands for the
# patient, the more severe category wins. The first three places are the instruction given for this
# job; the order of the remaining three is this module's own choice and is stated in the results.
CATEGORY_ORDER = ["PATHOGENIC_NULL", "PATHOGENIC_SPLICE", "PATHOGENIC_MISSENSE", "NOT_ASSESSED", "UNCERTAIN", "BENIGN"]
AGE_BANDS = ("0-12", "13-18", "19 and over")        # the three bands of the Scala paper
RNA_SPLICE_CHANGE = re.compile(r"del|ins|dup|spl")  # same reading of an RNA result as analyze_stage2


# --------------------------------------------------------------------------------------------
# small tools
# --------------------------------------------------------------------------------------------
def read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def extracted(name):
    return read(EXTRACTED / name)


def rate(k, n):
    return {"k": k, "n": n, "value": round(k / n, 3) if n else None, "ci95": list(exact_ci(k, n))}


def _log_comb(n, k):
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def _sig(x, digits=4):
    """Round to four significant figures (three decimals would turn a small odds ratio into 0.002)."""
    return 0.0 if x == 0 else round(x, digits - 1 - int(math.floor(math.log10(abs(x)))))


def odds_ratio_exact_ci(a, b, c, d, alpha=0.05):
    """Exact (conditional, Fisher) 95% interval for the odds ratio of the table [[a, b], [c, d]].

    Returns (low, high); high is None when there is no upper limit. The limits are the odds ratios at
    which the chance of a table at least as extreme as the one seen is alpha/2 on each side.
    """
    r1, r2, c1 = a + b, c + d, a + c
    lo_x, hi_x = max(0, c1 - r2), min(r1, c1)
    if r1 == 0 or r2 == 0 or lo_x == hi_x:
        return (None, None)
    xs = list(range(lo_x, hi_x + 1))
    logw = [_log_comb(r1, x) + _log_comb(r2, c1 - x) for x in xs]

    def tail(log_psi, upper):
        t = [w + x * log_psi for w, x in zip(logw, xs)]
        m = max(t)
        p = [math.exp(v - m) for v in t]
        part = sum(v for v, x in zip(p, xs) if (x >= a if upper else x <= a))
        return part / sum(p)

    def solve(upper):
        lo, hi = -60.0, 60.0
        for _ in range(200):
            mid = (lo + hi) / 2
            # P(X >= a) rises with the odds ratio; P(X <= a) falls with it
            if (tail(mid, True) < alpha / 2) if upper else (tail(mid, False) > alpha / 2):
                lo = mid
            else:
                hi = mid
        return math.exp((lo + hi) / 2)

    low = 0.0 if a == lo_x else solve(True)
    high = None if a == hi_x else solve(False)
    return (_sig(low), None if high is None else _sig(high))


def two_by_two(a, b, c, d, rows=("group 1", "group 2")):
    """a/b = with/without the feature in group 1, c/d = the same in group 2."""
    n = a + b + c + d
    out = {"table": {rows[0]: {"with": a, "without": b}, rows[1]: {"with": c, "without": d}}}
    out["rate"] = {rows[0]: rate(a, a + b), rows[1]: rate(c, c + d)}
    out["odds_ratio"] = round((a * d) / (b * c), 3) if b and c else None
    out["odds_ratio_ci95_exact"] = list(odds_ratio_exact_ci(a, b, c, d)) if n else [None, None]
    out["fisher_p_two_sided"] = round(fisher(a, b, c, d), 5) if (a + b) and (c + d) else None
    return out


def bh_adjust(pvalues):
    """Benjamini-Hochberg adjusted p values, in the order given."""
    m = len(pvalues)
    order = sorted(range(m), key=lambda i: pvalues[i])
    adj, running = [None] * m, 1.0
    for rank in range(m, 0, -1):
        i = order[rank - 1]
        running = min(running, pvalues[i] * m / rank)
        adj[i] = round(running, 5)
    return adj


def age_band(age):
    a = int(age)
    return AGE_BANDS[0] if a <= 12 else (AGE_BANDS[1] if a <= 18 else AGE_BANDS[2])


def category(cls):
    return classify.CATEGORY.get(cls, "UNCERTAIN")


def representative(classes):
    """One class for a patient who has more than one variant: the most severe category, see CATEGORY_ORDER."""
    known = list(classify.CATEGORY)
    return min(classes, key=lambda c: (CATEGORY_ORDER.index(category(c)), known.index(c) if c in known else len(known), c))


def rule_to_mane(name):
    """A tidy name in the classic numbering -> the same name in the longer (MANE) numbering, by the tool's rule.

    Only positions in the coding sequence move (the number after 'c.' or after '_'); distances into an
    intron ('+5', '-3') and positions before the start or after the stop ('-22', '*10') stay as they are.
    """
    return re.sub(r"(?:(?<=c\.)|(?<=_))(\d+)", lambda m: str(hgvs_tools.clin_to_mane_c(int(m.group(1)))), name)


def tidy(name, numbering="clinical"):
    """The reader's tidy form of one printed name, or None when it is not a single readable DNA name."""
    rd = hgvs_tools.read_variant_name(name, default_numbering=numbering)
    # an exon-level change written with positions (c.205_288del) is 'structural' for scoring but still a DNA name
    named = rd["status"] in ("ok", "structural") and len(rd["notations"]) == 1 and bool(hgvs_tools._C_OK.match(rd["notations"][0]))
    return rd["notations"][0] if named else None


def printed_kind(type_reported, protein="", dna=""):
    """What kind of change the PAPER says it is: from its type column, else from the printed protein name.

    Returns one of: frameshift, nonsense, truncating (a heading that covers both), missense, splice,
    start_loss, synonymous, inframe, deletion_or_duplication, mixed, none, unknown.
    """
    t = re.sub(r"\s+", " ", (type_reported or "").strip().lower())
    if t and t not in ("/", "-"):
        found = []
        for kind, pat in (("frameshift", r"\bfs\b|frameshift|frame-shift"),
                          ("nonsense", r"\bns\b|nonsense|stop gain"),
                          ("missense", r"\bms\b|missense"),
                          ("splice", r"\bss\b|splic"),
                          ("start_loss", r"start los"),
                          ("synonymous", r"synonym|silent")):
            if re.search(pat, t):
                found.append(kind)
        if "nonsense variants (as titled by the authors)" in t:
            return "truncating"
        if len(found) > 1:
            return "synonymous" if set(found) == {"synonymous"} else "mixed"
        if found:
            return found[0]
        if re.search(r"wild type|no variant|negative", t):
            return "none"
        if re.search(r"\bld\b|^ld|deletion|duplication|del-|indel", t):
            return "deletion_or_duplication"
        return "unknown"
    d = re.sub(r"\s+", "", dna or "")
    if d and (hgvs_tools.is_structural(d) or re.search(r"exon|whole", d, re.I)):
        return "deletion_or_duplication"
    p = re.sub(r"[\s()\[\]]", "", protein or "")
    if p and p not in ("p.?", "?"):
        if "fs" in p:
            return "frameshift"
        if re.search(r"(\*|Ter|X)$", p):
            return "nonsense"
        if p.endswith("="):
            return "synonymous"
        if re.search(r"del|dup|ins", p):
            return "inframe"
        if re.fullmatch(r"(p\.)?[A-Z][a-z]{2}\d+[A-Z][a-z]{2}", p) or re.fullmatch(r"(p\.)?[A-Z]\d+[A-Z]", p):
            return "missense"
        return "unknown"
    if re.search(r"\d[+-]\d+[ACGT]>[ACGT]$", d) or re.search(r"\d[+-]\d+(_|del|dup|ins)", d):
        return "splice"
    return "unknown"


def names_canonical_site(dna):
    """True when the printed DNA name points at one of the two bases next to an exon (+1, +2, -1, -2)."""
    return bool(re.search(r"\d[+-][12](?!\d)", re.sub(r"\s+", "", dna or "")))


# --------------------------------------------------------------------------------------------
# the scored table, joined by the name exactly as the paper prints it
# --------------------------------------------------------------------------------------------
class Scored:
    def __init__(self, rows=None, review=None, notes=None):
        rows = read(SCORED / "variants_scored.csv") if rows is None else rows
        review = read(SCORED / "needs_review.csv") if review is None else review
        notes = read(SCORED / "reader_notes.csv") if notes is None else notes
        self.n_rows = len(rows)
        self.by = collections.defaultdict(list)
        for r in rows:
            self.by[r["dna_change_reported"]].append(r)
        self.review = collections.defaultdict(list)
        for r in review:
            self.review[r["dna_change_reported"]].append(r["reason"])
        self.notes = collections.defaultdict(list)
        for r in notes:
            self.notes[r["dna_change_reported"]].append((r["kind"], r["note"]))

    def cell(self, raw, typ=""):
        """Everything the scored table holds for one printed cell (one patient's variant entry).

        status: no_variant | scored | partly_scored | not_scored
        The same printed name can sit in the table more than once (one row per paper that prints it with
        a different type label); such rows are identical and are counted once here.
        """
        raw_s = (raw or "").strip()
        out = {"status": "no_variant", "variants": [], "class": None, "reason": "", "two_variants": False,
               "in_review": "; ".join(self.review.get(raw, []))}
        if raw_s in ("", "/"):
            if (typ or "").strip().upper().startswith("LD"):
                # Paterra prints whole-gene deletions as a type with no name; analyze_stage2 classes them
                # by the same rule, so the two modules agree.
                cls = classify.classify_structural(raw_s, typ)
                out.update(status="scored", variants=[{"notation": "", "class": cls, "by": "type column"}], **{"class": cls})
            return out
        rd = hgvs_tools.read_variant_name(raw)
        if rd["status"] == "no_variant":
            return out
        structural = hgvs_tools.is_structural(raw, typ) or rd["status"] == "structural"
        cand = self.by.get(raw, [])
        rows = [r for r in cand if bool(r.get("notation_used")) != structural] or cand
        seen, variants = set(), []
        for r in rows:
            key = r.get("notation_used") or ""
            if key in seen:
                continue
            seen.add(key)
            variants.append({"notation": key, "class": r["class_final"], "by": "rule" if not key else "lookup", "row": r})
        expected = len(rd["notations"]) if rd["status"] == "ok" else 1
        out["two_variants"] = expected > 1
        if not variants:
            out["status"] = "not_scored"
            out["reason"] = out["in_review"] or rd["message"] or "not in the scored table"
            return out
        out["variants"] = variants
        out["class"] = representative([v["class"] for v in variants])
        out["status"] = "scored" if len(variants) >= expected else "partly_scored"
        if out["status"] == "partly_scored":
            out["reason"] = out["in_review"] or "one of the two variants in this cell is not scored"
        return out


def fingerprint():
    data = (SCORED / "variants_scored.csv").read_bytes()
    return {"rows": max(0, data.count(b"\n") - 1), "sha1": hashlib.sha1(data).hexdigest()}


def type_conflict(kind, cell, dna):
    """A plain reason when the paper's own type and the tool's class do not fit, else ''.

    This does not judge who is right. A misread name, a slip in the paper, and a loose label in the
    paper all end up here, to be looked at by a person.
    """
    cls = cell["class"]
    if cell["status"] not in ("scored", "partly_scored") or cell["two_variants"]:
        return ""
    cat = category(cls)
    if kind in ("frameshift", "nonsense", "truncating") and cat not in ("PATHOGENIC_NULL", "PATHOGENIC_SPLICE"):
        return f"the paper calls it {kind}; the tool's class is {cls}"
    if kind == "splice" and names_canonical_site(dna) and cls != "SPLICE_CANONICAL":
        return f"the printed name points at a canonical splice site; the tool's class is {cls}"
    if kind == "missense":
        row = cell["variants"][0].get("row") or {}
        if "missense_variant" not in classify.terms(row) and cls not in SPLICE:
            return f"the paper calls it missense; the tool's class is {cls}"
    return ""


def numbering_check(pairs, sc):
    """pairs: [(printed classic name, printed MANE name)], one per distinct variant.

    by_rule    the tool's numbering rule applied to the classic name, against the printed MANE name
    by_lookup  the MANE name the lookup service returned for the scored variant, against the printed MANE name
    """
    rule = {"checked": 0, "agree": 0, "disagree": [], "not_checked": []}
    look = {"checked": 0, "agree_same_spelling": 0, "agree_standard_spelling_differs": 0, "disagree": [], "not_scored": []}
    for classic, mane in pairs:
        tc, tm = tidy(classic), tidy(mane, "mane")
        if tc is None or tm is None:
            rule["not_checked"].append({"classic_printed": classic, "mane_printed": mane})
            continue
        rule["checked"] += 1
        if rule_to_mane(tc) == tm:
            rule["agree"] += 1
        else:
            rule["disagree"].append({"classic_printed": classic, "mane_printed": mane, "tool_rule_gives": rule_to_mane(tc)})
        cell = sc.cell(classic)
        rows = [v["row"] for v in cell["variants"] if v.get("row")]
        if len(rows) != 1 or not rows[0].get("notation_used"):
            # no single looked-up row: not scored, or an exon-level change that is classed by rule without a lookup
            look["not_scored"].append(classic)
            continue
        r = rows[0]
        look["checked"] += 1
        if r["hgvs_c_mane"] == tm:
            look["agree_same_spelling"] += 1
        elif rule_to_mane(r["hgvs_c_clin"]) == r["hgvs_c_mane"] and rule_to_mane(r["notation_used"]) == tm:
            # the lookup names an insertion or deletion at its standard (right-most) position
            look["agree_standard_spelling_differs"] += 1
        else:
            look["disagree"].append({"classic_printed": classic, "mane_printed": mane,
                                     "lookup_classic": r["hgvs_c_clin"], "lookup_mane": r["hgvs_c_mane"]})
    look["agree"] = look["agree_same_spelling"] + look["agree_standard_spelling_differs"]
    return {"by_rule": rule, "by_lookup": look}


def lookup_names_follow_rule(sc):
    """Across every looked-up row: do the lookup service's own two names differ exactly as the rule says?"""
    n, bad = 0, []
    for rows in sc.by.values():
        for r in rows:
            if r.get("notation_used") and r.get("hgvs_c_clin") and r.get("hgvs_c_mane"):
                n += 1
                if rule_to_mane(r["hgvs_c_clin"]) != r["hgvs_c_mane"]:
                    bad.append({"classic": r["hgvs_c_clin"], "mane": r["hgvs_c_mane"]})
    return {"rows_checked": n, "follow_the_rule": n - len(bad), "do_not": bad}


def reader_outcomes(names):
    """How the reader takes each distinct printed name (computed with the reader as it is at run time)."""
    out = collections.Counter()
    listed = collections.defaultdict(list)
    for n in sorted(set(names)):
        rd = hgvs_tools.read_variant_name(n)
        key = rd["status"] if rd["status"] != "ok" else ("read_with_repair" if rd["repairs"] else "read_no_repair")
        out[key] += 1
        if key != "read_no_repair":
            listed[key].append({"name": n, "note": "; ".join(rd["repairs"]) or rd["message"]})
    return {"distinct_names": len(set(names)), "counts": dict(sorted(out.items())), "listed": dict(sorted(listed.items()))}


def class_counts(cells):
    c = collections.Counter(x["class"] if x["status"] in ("scored", "partly_scored") else "NOT_SCORED" for x in cells)
    return dict(sorted(c.items()))


# --------------------------------------------------------------------------------------------
# Scala 2021
# --------------------------------------------------------------------------------------------
SCALA_SEEN_BEFORE = (
    "Seen before the plan was fixed: the extraction printed plexiform counts by the AUTHORS' variant type "
    "(stop gain 29/100, frameshift 15/77, missense 6/85, splicing 10/49, whole-gene deletion 4/12). Those are the "
    "paper's own labels, not tool output, and the paper reports the same comparison. No tool score or class for these "
    "variants had been seen when the plan was fixed: about 250 names still needed a lookup."
)


def _criteria_tokens(text):
    """'PM2, PP2, PP3 (se aggiungo PP4 cambia)' -> {'PM2', 'PP2', 'PP3'}. Remarks in brackets are dropped."""
    out = set()
    for tok in re.split(r"[,;]", re.sub(r"\(.*?\)", "", text or "")):
        tok = tok.strip().upper()
        if tok and tok != "NA":
            out.add(tok)
    return out


def scala(sc):
    rows = extracted("cohort_scala2021.csv")
    pos = [r for r in rows if r["dna_change"].strip()]
    cells = {r["patient_id"]: sc.cell(r["dna_change"], r["type_reported"]) for r in pos}
    out = {"source": "Scala 2021, Cancers 13:1879, PMID 33919865; Supplementary Tables S1 and S2",
           "seen_before_the_plan": SCALA_SEEN_BEFORE,
           "patients": len(rows), "patients_with_a_variant": len(pos),
           "distinct_variant_names": len({r["dna_change"] for r in pos}),
           "plexiform_all_patients": rate(sum(r["plexiform_neurofibromas"] == "1" for r in rows), len(rows)),
           "plexiform_patients_with_a_variant": rate(sum(r["plexiform_neurofibromas"] == "1" for r in pos), len(pos))}

    # the counts that had been seen before the plan (by the authors' own type), recomputed for the record
    by_type = collections.OrderedDict()
    for r in pos:
        k = by_type.setdefault(r["type_reported"], [0, 0])
        k[0] += r["plexiform_neurofibromas"] == "1"
        k[1] += 1
    out["plexiform_by_authors_type_seen_before"] = {t: f"{k}/{n}" for t, (k, n) in sorted(by_type.items())}

    # patients whose variant has no class
    out["not_scored"] = [{"patient": r["patient_id"], "variant_printed": r["dna_change"], "reason": cells[r["patient_id"]]["reason"]}
                         for r in pos if cells[r["patient_id"]]["status"] == "not_scored"]
    out["partly_scored"] = [{"patient": r["patient_id"], "variant_printed": r["dna_change"]}
                            for r in pos if cells[r["patient_id"]]["status"] == "partly_scored"]
    out["scored_but_flagged_for_a_person"] = sorted({(r["dna_change"], cells[r["patient_id"]]["in_review"])
                                                     for r in pos if cells[r["patient_id"]]["status"] == "scored"
                                                     and cells[r["patient_id"]]["in_review"]})
    out["two_variants_in_one_cell"] = [r["dna_change"] for r in pos if cells[r["patient_id"]]["two_variants"]]

    # ---- 1. numbering check (plan item 1)
    pairs = list(collections.OrderedDict(((r["dna_change"], r["dna_change_mane_reported"]), 1)
                                         for r in pos if r["dna_change"].startswith("c.")))
    out["numbering_check"] = numbering_check(pairs, sc)
    out["numbering_check"]["variants_with_a_c_name"] = len(pairs)

    # ---- 2. primary: plexiform neurofibromas, truncating against damaging missense (plan item 2)
    def cls(r):
        c = cells[r["patient_id"]]
        return c["class"] if c["status"] in ("scored", "partly_scored") else None

    def primary(sel):
        return plexiform_truncating_vs_damaging_missense(sel, cls)

    out["primary_plexiform_truncating_vs_damaging_missense"] = {
        "all_patients_with_a_variant": primary(pos),
        "by_age_band": {band: primary([r for r in pos if age_band(r["age"]) == band]) for band in AGE_BANDS},
        "definition": "truncating = NULL_TRUNCATING; damaging missense = MISSENSE_DAMAGING_GRD or MISSENSE_DAMAGING_NONGRD; "
                      "odds ratio above 1 means plexiform neurofibromas are more frequent with truncating variants",
    }

    # ---- 3. secondary, descriptive (plan item 3)
    per_class = collections.OrderedDict()
    for r in pos:
        k = per_class.setdefault(cls(r) or "NOT_SCORED", [0, 0])
        k[0] += r["plexiform_neurofibromas"] == "1"
        k[1] += 1
    out["plexiform_by_tool_class"] = {c: rate(k, n) for c, (k, n) in sorted(per_class.items(), key=lambda kv: (-kv[1][1], kv[0]))}
    out["plexiform_by_tool_class_and_age_band"] = _class_by_band(pos, cls)

    relabel = {}
    for kind, label in (("Missense", "missense"), ("Synonymous (exon skipping)", "synonymous"), ("Stop gain", "nonsense")):
        names = sorted({r["dna_change"] for r in pos if r["type_reported"] == kind})
        hits, call_only = [], []
        for n in names:
            cell = sc.cell(n, kind)
            row = (cell["variants"][0].get("row") or {}) if cell["variants"] else {}
            entry = {"variant": n, "tool_class": cell["class"], "splice_call": row.get("splice_call", ""),
                     "spliceai_highest": classify.max_splice_delta(row) if row else None,
                     "patients": sum(1 for r in pos if r["dna_change"] == n)}
            if cell["class"] in SPLICE:
                hits.append(entry)
            elif row.get("splice_call") in ("canonical", "predicted"):
                call_only.append(entry)
        relabel[label] = {"authors_type": kind, "distinct_variants": len(names),
                          "tool_classes_as_splicing": len(hits), "listed": hits,
                          "class_unchanged_but_splicing_also_predicted": call_only}
    out["authors_label_vs_tool_splicing"] = relabel

    wgd = [r for r in pos if cls(r) == "WHOLE_GENE_DELETION"]
    out["whole_gene_deletions"] = {"patients": len(wgd),
                                   "plexiform": rate(sum(r["plexiform_neurofibromas"] == "1" for r in wgd), len(wgd)),
                                   "ages": sorted(int(r["age"]) for r in wgd),
                                   "by_age_band": dict(collections.Counter(age_band(r["age"]) for r in wgd))}

    # how many patients share their variant with another patient (the table has no family number)
    shared = collections.Counter(r["dna_change"] for r in pos)
    out["patients_sharing_a_variant"] = {"variants_found_in_more_than_one_patient": sum(1 for v in shared.values() if v > 1),
                                         "patients_involved": sum(v for v in shared.values() if v > 1)}

    # ---- 4. evidence codes against the authors' criteria (plan item 4)
    out["evidence_codes_vs_authors"] = scala_evidence(pos, sc)

    # ---- POST HOC, not in the plan
    first = collections.OrderedDict()
    for r in pos:
        first.setdefault(r["dna_change"], r)
    out["POST_HOC_primary_one_patient_per_variant"] = dict(
        primary(list(first.values())),
        note="POST HOC sensitivity check, added when the code was written and before any result was seen: the table has "
             "no family number, so relatives cannot be removed. Keeping only the first-listed patient for each distinct "
             "variant is a crude stand-in; it also drops unrelated carriers of recurrent variants.")
    # context: the same contrast with the AUTHORS' labels (the counts the plan says had already been seen)
    plex = lambda sel: sum(r["plexiform_neurofibromas"] == "1" for r in sel)      # noqa: E731
    a_tr = [r for r in pos if r["type_reported"] in ("Stop gain", "Frameshift")]
    a_ms = [r for r in pos if r["type_reported"] == "Missense"]
    ctx = two_by_two(plex(a_tr), len(a_tr) - plex(a_tr), plex(a_ms), len(a_ms) - plex(a_ms), rows=("truncating", "missense"))
    where = collections.OrderedDict()
    for r in a_ms:
        k = where.setdefault(cls(r) or "NOT_SCORED", [0, 0])
        k[0] += r["plexiform_neurofibromas"] == "1"
        k[1] += 1
    out["POST_HOC_context_authors_labels"] = dict(
        ctx, authors_missense_patients_by_tool_class={c: f"{k}/{n}" for c, (k, n) in sorted(where.items(), key=lambda kv: (-kv[1][1], kv[0]))},
        note="Context, not a new test: the same contrast with the authors' own labels (stop gain or frameshift against missense). "
             "These counts had been seen before the plan, and the paper reports the comparison itself. It shows how much of the "
             "primary result is the paper's own finding and what the tool's classes change.")
    recurrent = {}
    for label, classes in (("truncating", TRUNCATING), ("damaging_missense", DAMAGING_MISSENSE)):
        tally = collections.OrderedDict()
        for r in pos:
            if cls(r) in classes:
                k = tally.setdefault(r["dna_change"], [0, 0])
                k[0] += r["plexiform_neurofibromas"] == "1"
                k[1] += 1
        recurrent[label] = [{"variant": v, "patients": n, "with_plexiform": k}
                            for v, (k, n) in sorted(tally.items(), key=lambda kv: (-kv[1][1], kv[0])) if n >= 3]
    out["POST_HOC_recurrent_variants_in_the_primary_groups"] = dict(
        recurrent, note="POST HOC, descriptive: variants carried by three or more patients in each group of the primary test. "
                        "They show how much a few recurrent variants (or families) weigh in the result.")
    out["POST_HOC_spliceai_vs_authors_printed"] = scala_spliceai_agreement(pos, sc)
    out["POST_HOC_authors_annotation_rows"] = scala_authors_rows(pos, sc)
    out["class_counts_patients"] = class_counts(cells.values())
    return out


def plexiform_truncating_vs_damaging_missense(patients, cls):
    """The primary Scala comparison (plan item 2) for any group of patients.

    patients: rows with 'plexiform_neurofibromas' ('1' = yes); cls: function giving a patient's tool class.
    Patients in any other class, or with no class, are in neither row and are counted apart.
    """
    a = sum(cls(r) in TRUNCATING and r["plexiform_neurofibromas"] == "1" for r in patients)
    b = sum(cls(r) in TRUNCATING and r["plexiform_neurofibromas"] != "1" for r in patients)
    c = sum(cls(r) in DAMAGING_MISSENSE and r["plexiform_neurofibromas"] == "1" for r in patients)
    d = sum(cls(r) in DAMAGING_MISSENSE and r["plexiform_neurofibromas"] != "1" for r in patients)
    t = two_by_two(a, b, c, d, rows=("truncating", "damaging_missense"))
    t["patients_in_this_group"] = len(patients)
    t["patients_in_neither_class"] = len(patients) - (a + b + c + d)
    return t


def _class_by_band(pos, cls):
    table = {band: collections.OrderedDict() for band in AGE_BANDS}
    for r in pos:
        k = table[age_band(r["age"])].setdefault(cls(r) or "NOT_SCORED", [0, 0])
        k[0] += r["plexiform_neurofibromas"] == "1"
        k[1] += 1
    return {band: {c: f"{k}/{n}" for c, (k, n) in sorted(t.items())} for band, t in table.items()}


def s2_row_status(r):
    """Does the authors' annotation row describe the variant it is filed under?

    The authors' Table S2 gives, beside each variant name (classic numbering), the name their annotation
    program printed for both transcripts. 'as_filed': the classic-transcript name is the variant itself
    (or the same change spelled the standard way). 'read_in_the_longer_numbering': the annotation is for
    the position that carries this number in the longer transcript: 63 coding positions earlier, or
    inside the exon that only the longer transcript has.
    """
    up = tidy(r["variant"]) or r["variant"]
    ac, am = r["hgvsc_classic_printed"].split(":")[-1], r["hgvsc_mane_printed"].split(":")[-1]
    p_up, p_ac, p_am = (hgvs_tools.first_c_position(x) for x in (up, ac, am))
    if tidy(ac) == up or (p_up is not None and p_ac is not None and abs(p_up - p_ac) <= 8):
        return "as_filed"
    if p_up is not None and p_am is not None and abs(p_up - p_am) <= 8:
        return "read_in_the_longer_numbering"
    return "other"


def scala_authors_rows(pos, sc):
    """POST HOC: found while comparing evidence codes. Counted from the authors' own columns."""
    if not S2_FILE.exists():
        return {"not_run": "authors' table not extracted"}
    s2 = read(S2_FILE)
    patients = collections.Counter(r["dna_change"] for r in pos)
    status = collections.Counter(s2_row_status(r) for r in s2)
    listed = []
    for r in s2:
        if s2_row_status(r) == "as_filed":
            continue
        cell = sc.cell(r["variant"])
        rows = [v["row"] for v in cell["variants"] if v.get("row")]
        ours = rows[0] if len(rows) == 1 else {}
        listed.append({"variant": r["variant"], "status": s2_row_status(r),
                       "authors_annotation_classic": r["hgvsc_classic_printed"].split(":")[-1],
                       "authors_annotation_mane": r["hgvsc_mane_printed"].split(":")[-1],
                       "authors_consequence": r["consequence_printed"], "authors_criteria": r["criteria_printed"],
                       "our_lookup": ours.get("hgvs_c_clin", ""), "our_consequence": ours.get("consequence", ""),
                       "our_class": ours.get("class_final", ""), "patients": patients.get(r["variant"], 0)})

    def kind(cons):
        c = cons.replace(",", "&")
        if not re.fullmatch(r"[a-z_0-9&]+_variant|[a-z_0-9&]*(stop_gained|start_lost|stop_lost|inframe_deletion|inframe_insertion)[a-z_0-9&]*", c):
            return None                      # the authors' own word (for example 'splicing'), not a program term
        for k, pat in (("stop or frameshift", r"stop_gained|frameshift"), ("canonical splice site", r"splice_donor_variant|splice_acceptor_variant"),
                       ("missense", r"missense"), ("in-frame", r"inframe"), ("intronic or silent", r"intron|synonymous")):
            if re.search(pat, c):
                return k
        return "other"

    # compared only where both sides are program terms; rows carrying the authors' own word are counted apart
    by_type = collections.Counter()
    for r in s2:
        up = tidy(r["variant"]) or r["variant"]
        pos1 = hgvs_tools.first_c_position(up)
        if pos1 is not None and pos1 >= hgvs_tools.C_SHIFT_START:
            form = "substitutions" if re.search(r"[ACGT]>[ACGT]$", up) else "deletions_duplications_insertions"
            by_type[(form, s2_row_status(r) != "as_filed")] += 1
    changed = [x for x in listed if x["our_consequence"] and kind(x["authors_consequence"]) is not None
               and kind(x["authors_consequence"]) != kind(x["our_consequence"])]
    own_word = [x["variant"] for x in listed if kind(x["authors_consequence"]) is None]
    first = [hgvs_tools.first_c_position(tidy(r["variant"]) or r["variant"]) for r in s2]
    return {"note": "POST HOC, found while comparing evidence codes. In the authors' Table S2 each variant is filed under its classic "
                    "name, with the annotation their program produced. For the variants listed here the annotation is for another "
                    "position: the one that carries the same number in the longer numbering, 63 coding positions away, as if the "
                    "classic name had been read in the longer numbering. That reading of the cause is ours; the counts are the authors' columns.",
            "from_c4111_on_by_form": {form: {"affected": by_type[(form, True)], "of": by_type[(form, True)] + by_type[(form, False)]}
                                      for form in ("substitutions", "deletions_duplications_insertions")},
            "variants_in_authors_table": len(s2), "rows": dict(sorted(status.items())),
            "variants_from_c4111_on": sum(1 for x in first if x is not None and x >= hgvs_tools.C_SHIFT_START),
            "not_as_filed_all_from_c4111_on": all((hgvs_tools.first_c_position(tidy(x["variant"]) or x["variant"]) or 0) >= hgvs_tools.C_SHIFT_START for x in listed),
            "patients_carrying_them": sum(x["patients"] for x in listed),
            "kind_of_change_differs_from_our_lookup": [{"variant": x["variant"], "authors": x["authors_consequence"], "ours": x["our_consequence"]} for x in changed],
            "rows_with_the_authors_own_word_not_compared": own_word,
            "listed": listed}


def scala_evidence(pos, sc):
    if not S2_FILE.exists():
        return {"not_run": f"{S2_FILE.name} is missing; run python -m nf1study.extract_cohort_scala2021_s2"}
    s2 = {r["variant"]: r for r in read(S2_FILE)}
    names = sorted({r["dna_change"] for r in pos if r["dna_change"].startswith("c.")})
    out = {"authors_table": "Supplementary Table S2, the NM_000267.3 row of each variant",
           "variants_in_patient_table": len(names), "variants_in_authors_table": len(s2),
           "in_patient_table_but_not_in_authors_table": [n for n in names if n not in s2],
           "in_authors_table_but_not_in_patient_table": sorted(set(s2) - set(names)),
           "authors_remarks_left_in_the_table": [{"variant": r["variant"], "remark": r["remark_printed"]}
                                                 for r in s2.values() if r["remark_printed"]],
           "authors_two_rows_differ": [{"variant": r["variant"], "classic_row": r["criteria_printed"], "mane_row": r["criteria_printed_mane_row"],
                                        "class_classic_row": r["acmg_class_printed"], "class_mane_row": r["acmg_class_printed_mane_row"]}
                                       for r in s2.values()
                                       if _criteria_tokens(r["criteria_printed"]) != _criteria_tokens(r["criteria_printed_mane_row"])
                                       or r["acmg_class_printed"] != r["acmg_class_printed_mane_row"]]}
    compared, not_scored = [], []
    for n in names:
        if n not in s2:
            continue
        cell = sc.cell(n)
        rows = [v["row"] for v in cell["variants"] if v.get("row")]
        if len(rows) != 1:
            not_scored.append(n)
            continue
        row = rows[0]
        ev = evidence.evidence_codes(row, {"class_tools_only": row["class_tools_only"], "flags": row.get("flags", "")})
        tool = {c["code"]: c["strength"] for c in ev["codes"]}
        compared.append({"variant": n, "tool": tool, "authors": _criteria_tokens(s2[n]["criteria_printed"]),
                         "authors_printed": s2[n]["criteria_printed"], "authors_class": s2[n]["acmg_class_printed"], "row": row,
                         "authors_row": s2_row_status(s2[n])})
    out["variants_compared"] = len(compared)
    out["compared_where_authors_row_is_for_another_position"] = sum(c["authors_row"] != "as_filed" for c in compared)
    out["not_scored"] = not_scored
    out["authors_class_of_compared_variants"] = dict(sorted(collections.Counter(c["authors_class"] for c in compared).items()))
    codes = {}
    for code in ("PVS1", "PM2", "PP3"):
        both = [c for c in compared if code in c["tool"] and code in c["authors"]]
        tool_only = [c for c in compared if code in c["tool"] and code not in c["authors"]]
        authors_only = [c for c in compared if code not in c["tool"] and code in c["authors"]]
        neither = [c for c in compared if code not in c["tool"] and code not in c["authors"]]
        n = len(compared)
        entry = {"both": len(both), "tool_only": len(tool_only), "authors_only": len(authors_only), "neither": len(neither),
                 "agree": rate(len(both) + len(neither), n)}

        def show(c):
            row = c["row"]
            return {"variant": c["variant"], "authors_criteria": c["authors_printed"], "tool_class": row["class_final"],
                    "tool_codes": ", ".join(f"{k} ({v})" for k, v in c["tool"].items()),
                    "alphamissense": classify._f(row.get("am_score")), "spliceai_highest": classify.max_splice_delta(row),
                    "gnomad_highest": classify.max_population_af(row),
                    "authors_row_is_for_another_position": c["authors_row"] != "as_filed"}

        if code == "PVS1":
            entry["tool_strength_when_both"] = dict(sorted(collections.Counter(c["tool"]["PVS1"] for c in both).items()))
            entry["tool_only_listed"] = [show(c) for c in tool_only]
            entry["authors_only_listed"] = [show(c) for c in authors_only]
        elif code == "PM2":
            entry["tool_only_listed"] = [show(c) for c in tool_only]
            entry["authors_only_listed"] = [show(c) for c in authors_only]
            entry["authors_only_reason"] = dict(sorted(collections.Counter(
                "the tool gives BS1 or BA1 (too common for NF1)" if {"BS1", "BA1"} & set(c["tool"])
                else ("no frequency lookup (structural)" if not (c["row"].get("alleles") or c["row"].get("consequence"))
                      else "gnomAD frequency between the tool's PM2 limit and its too-common limit: no code")
                for c in authors_only).items()))
        else:
            with_pvs1 = [c for c in authors_only if "PVS1" in c["tool"]]
            entry["authors_only_because_tool_has_PVS1"] = len(with_pvs1)
            entry["authors_only_other_listed"] = [show(c) for c in authors_only if "PVS1" not in c["tool"]]
            entry["tool_only_listed"] = [show(c) for c in tool_only]
            entry["tool_strength_when_both"] = dict(sorted(collections.Counter(c["tool"]["PP3"] for c in both).items()))
            no_pvs1 = [c for c in compared if "PVS1" not in c["tool"] and "PVS1" not in c["authors"]]
            agree = sum(("PP3" in c["tool"]) == ("PP3" in c["authors"]) for c in no_pvs1)
            entry["where_neither_side_uses_PVS1"] = {"variants": len(no_pvs1), "agree": rate(agree, len(no_pvs1))}
        entry["differences_where_authors_row_is_for_another_position"] = sum(c["authors_row"] != "as_filed" for c in tool_only + authors_only)
        as_filed = [c for c in compared if c["authors_row"] == "as_filed"]
        entry["agree_where_authors_row_is_as_filed"] = rate(sum((code in c["tool"]) == (code in c["authors"]) for c in as_filed), len(as_filed))
        codes[code] = entry
    out["codes"] = codes
    out["note"] = ("The tool follows the ClinGen rule that PP3 is not added once PVS1 applies; the authors list both. "
                   "The authors used other predictors, so PP3 differences are listed, not scored as errors (plan item 4). "
                   "PVS1 'under review' by the tool counts as PVS1 present.")
    return out


def scala_spliceai_agreement(pos, sc):
    """POST HOC: the SpliceAI numbers our lookup returned against those printed in the authors' Table S2."""
    if not S2_FILE.exists():
        return {"not_run": "authors' table not extracted"}
    s2 = {r["variant"]: r for r in read(S2_FILE)}
    n = close = 0
    far, no_number = [], 0
    split = {"as_filed": [0, 0], "another_position": [0, 0]}
    for name in sorted({r["dna_change"] for r in pos if r["dna_change"] in s2}):
        cell = sc.cell(name)
        rows = [v["row"] for v in cell["variants"] if v.get("row")]
        theirs = [classify._f(s2[name][k]) for k in ("spliceai_ds_ag_printed", "spliceai_ds_al_printed", "spliceai_ds_dg_printed", "spliceai_ds_dl_printed")]
        theirs = [v for v in theirs if v is not None]
        ours = classify.max_splice_delta(rows[0]) if len(rows) == 1 else None
        if ours is None or not theirs:
            no_number += 1
            continue
        n += 1
        where = "as_filed" if s2_row_status(s2[name]) == "as_filed" else "another_position"
        split[where][1] += 1
        if abs(ours - max(theirs)) <= 0.05:
            close += 1
            split[where][0] += 1
        else:
            far.append({"variant": name, "ours": ours, "authors_printed": max(theirs), "lookup_name": rows[0]["hgvs_c_clin"],
                        "authors_row": where})
    return {"note": "POST HOC lookup check, not an accuracy test: highest of the four SpliceAI scores, ours against the "
                    "authors' printed value, counted as the same when within 0.05.",
            "variants_with_both_numbers": n, "within_0.05": close, "differ_by_more": far, "without_both_numbers": no_number,
            "where_authors_row_is_as_filed": f"{split['as_filed'][0]}/{split['as_filed'][1]}",
            "where_authors_row_is_for_another_position": f"{split['another_position'][0]}/{split['another_position'][1]}"}


# --------------------------------------------------------------------------------------------
# Fei 2025 and Alkindy 2012
# --------------------------------------------------------------------------------------------
def fei(sc):
    rows = sorted(extracted("cohort_fei2025.csv"), key=lambda r: int(r["row_order"]))
    cells = {r["patient_id"]: sc.cell(r["dna_change"], r["type_reported"]) for r in rows}
    has_nf = lambda r: r["Neurofibromas"].strip() != "-"                       # noqa: E731
    cls = lambda r: cells[r["patient_id"]]["class"]                           # noqa: E731
    out = {"source": "Fei 2025, Orphanet J Rare Dis, PMID 40410838; Tables 1 and 2",
           "patients": len(rows), "families": len({r["family"] for r in rows}),
           "class_counts_patients": class_counts(cells.values()),
           "not_scored": [{"patient": r["patient_id"], "variant_printed": r["dna_change"], "reason": cells[r["patient_id"]]["reason"]}
                          for r in rows if cells[r["patient_id"]]["status"] == "not_scored"]}
    # 1. descriptive: class per patient against the kind of change the paper prints
    per_patient, listed = [], []
    for r in rows:
        kind = printed_kind(r["type_reported"], r["protein_change"], r["dna_change"])
        per_patient.append({"patient": r["patient_id"], "family": r["family"], "age": int(r["Age (year)"]),
                            "variant_printed": r["dna_change"], "protein_printed": r["protein_change"],
                            "printed_kind": kind, "tool_class": cls(r) or "NOT_SCORED",
                            "neurofibromas_printed": r["Neurofibromas"]})
        if kind in ("missense", "synonymous") and cls(r) in SPLICE:
            listed.append({"patient": r["patient_id"], "variant_printed": r["dna_change"], "tool_class": cls(r)})
    out["per_patient"] = per_patient
    out["kind_printed_vs_tool_class"] = _crosstab((p["printed_kind"], p["tool_class"]) for p in per_patient)
    out["printed_kind_note"] = "Fei 2025 has no type column; the kind is read from the printed protein name, or from the DNA name when there is none."
    out["missense_or_silent_called_splicing"] = listed

    # 2. exploratory: neurofibromas present, loss-type classes against missense, in adults (18 or more)
    loss = TRUNCATING | SPLICE | STRUCTURAL

    def test(sel):
        adults = [r for r in sel if int(r["Age (year)"]) >= 18]
        a = sum(cls(r) in loss and has_nf(r) for r in adults)
        b = sum(cls(r) in loss and not has_nf(r) for r in adults)
        c = sum(cls(r) in MISSENSE_ANY and has_nf(r) for r in adults)
        d = sum(cls(r) in MISSENSE_ANY and not has_nf(r) for r in adults)
        t = two_by_two(a, b, c, d, rows=("truncating_splice_structural", "missense"))
        t["adults"] = len(adults)
        t["adults_in_neither_group"] = len(adults) - (a + b + c + d)
        return t

    first = collections.OrderedDict()
    for r in rows:
        first.setdefault(r["family"], r)
    out["exploratory_neurofibromas_in_adults"] = {
        "all_patients": test(rows), "one_patient_per_family": test(list(first.values())),
        "definition": "adults are 18 or older; neurofibromas present = anything but '-' in the paper's column; "
                      "one patient per family = the first row of each family, as the plan says, so a family whose first "
                      "row is a child drops out of the adult test",
        "status": "exploratory and descriptive whatever it shows (plan, Fei item 2)"}
    # 3. the p.Arg1809Cys family
    r1809 = [p for p, r in zip(per_patient, rows) if "Arg1809Cys" in r["protein_change"]]
    out["arg1809cys_family"] = {"patients": r1809, "all_without_neurofibromas": bool(r1809) and all(p["neurofibromas_printed"].strip() == "-" for p in r1809),
                                "status": "consistency check on two people, not a test (plan, Fei item 3)"}
    return out


def _crosstab(pairs):
    c = collections.Counter(pairs)
    return [{"paper": a, "tool": b, "patients": n} for (a, b), n in sorted(c.items())]


def alkindy(sc):
    rows = sorted(extracted("cohort_alkindy2012.csv"), key=lambda r: int(r["row_order"]))
    per_patient = []
    for r in rows:
        cell = sc.cell(r["dna_change"], r["type_reported"])
        if not r["dna_change"].strip():
            state, cls = "no DNA name (protein name only)", None
        elif cell["status"] == "not_scored":
            state, cls = "no class yet: " + cell["reason"], None
        else:
            state, cls = "scored", cell["class"]
        kind = printed_kind(r["type_reported"], r["protein_change"], r["dna_change"])
        per_patient.append({"patient": r["patient_id"], "printed": r["mutation_as_printed"], "paper_type": r["type_reported"],
                            "state": state, "tool_class": cls, "plexiform_printed": r["PNF"], "spinal_printed": r["SpNF"],
                            "type_and_class_do_not_fit": type_conflict(kind, cell, r["dna_change"]) if cls else ""})
    scored = [p for p in per_patient if p["tool_class"]]
    return {"source": "Alkindy 2012, Hum Genomics, PMID 23244495; Table 2 (patients without cutaneous or subcutaneous neurofibromas)",
            "patients": len(rows),
            "by_paper_type": dict(sorted(collections.Counter(r["type_reported"] for r in rows).items())),
            "with_a_dna_name": sum(1 for r in rows if r["dna_change"].strip()),
            "protein_name_only": sum(1 for r in rows if not r["dna_change"].strip()),
            "scored": len(scored), "no_class_yet": sum(1 for p in per_patient if p["state"].startswith("no class yet")),
            "tool_class_share_among_scored": {c: f"{n}/{len(scored)}" for c, n in sorted(collections.Counter(p["tool_class"] for p in scored).items())},
            "state_by_paper_type": _crosstab((p["paper_type"], p["tool_class"] or p["state"].split(":")[0]) for p in per_patient),
            "plexiform_printed_yes": sum(1 for r in rows if r["PNF"].strip().upper() == "Y"),
            "spinal_printed_yes": sum(1 for r in rows if r["SpNF"].strip().upper() == "Y"),
            "per_patient": per_patient,
            "status": "descriptive only (plan). A selected group: every patient was chosen for having no cutaneous neurofibromas."}


# --------------------------------------------------------------------------------------------
# Gjorgjievska 2023 and Idrissova 2025
# --------------------------------------------------------------------------------------------
def gjorgjievska(sc):
    rows = sorted(extracted("cohort_gjorgjievska2023.csv"), key=lambda r: int(r["row_order"]))
    usable = [r for r in rows if r["dna_change"].strip()]
    cells = {r["patient_id"]: sc.cell(r["dna_change"], r["type_reported"]) for r in usable}
    cls = lambda r: cells[r["patient_id"]]["class"] or "NOT_SCORED"            # noqa: E731
    table = collections.OrderedDict()
    for r in usable:
        t = table.setdefault(cls(r), {"1": [], "0": [], "NA": []})
        t.setdefault(r["neurofibromas_gt2_or_plexiform"], []).append(int(r["age"]))
    by_class = {c: {"with_neurofibromas": len(t["1"]), "without": len(t["0"]), "not_recorded": len(t["NA"]),
                    "ages_with": sorted(t["1"]), "ages_without": sorted(t["0"])} for c, t in sorted(table.items())}
    small = [r for r in usable if r["dna_change"].startswith("c.")]
    pairs = list(collections.OrderedDict(((r["dna_change"], r["dna_change_mane_reported"]), 1) for r in small))
    num = numbering_check(pairs, sc)
    listed = []
    for r in usable:
        kind = printed_kind(r["type_reported"], r["protein_change"], r["dna_change"])
        if kind in ("missense", "synonymous") and cls(r) in SPLICE:
            listed.append({"patient": r["patient_id"], "variant_printed": r["dna_change_mane_reported"], "tool_class": cls(r)})
    return {"source": "Gjorgjievska 2023, Balkan Med J 40:252; Tables 1 and 2",
            "cases_in_table": len(rows), "with_a_usable_name": len(usable),
            "withheld_as_doubtful": [{"patient": r["patient_id"], "printed": r["dna_change_mane_reported"], "why": r["doubtful"]}
                                     for r in rows if not r["dna_change"].strip()],
            "class_counts_patients": class_counts(cells.values()),
            "not_scored": [{"patient": r["patient_id"], "variant_printed": r["dna_change"], "reason": cells[r["patient_id"]]["reason"]}
                           for r in usable if cells[r["patient_id"]]["status"] == "not_scored"],
            "merged_neurofibroma_column_by_tool_class": by_class,
            "merged_column_note": "the paper has ONE column for 'more than two neurofibromas or a plexiform neurofibroma'; "
                                  "counts with ages, no test (plan). Phenotypes were read by character position from rotated headings.",
            "reader": reader_outcomes([r["dna_change"] for r in usable]),
            "numbering_check_lookup": dict(num["by_lookup"], note="the paper prints the longer (MANE) numbering; the classic name in "
                                           "the file was derived by the tool's rule, so only the lookup is an independent check"),
            "missense_or_silent_called_splicing": listed,
            "printed_kind_note": "no type column; the kind is read from the printed protein name where there is one"}


def idrissova(sc):
    rows = sorted(extracted("cohort_idrissova2025_variants.csv"), key=lambda r: (r["table"], int(r["row_order"])))
    names = collections.OrderedDict(((r["dna_change"], r["dna_change_mane_reported"]), r) for r in rows if r["dna_change"].strip())
    cells = {c: sc.cell(c, r["type_reported"]) for (c, m), r in names.items()}
    num = numbering_check(list(names), sc)
    listed = []
    for (c, m), r in names.items():
        if printed_kind(r["type_reported"], r["protein_change"], c) in ("missense", "synonymous") and cells[c]["class"] in SPLICE:
            listed.append({"variant_printed": m, "tool_class": cells[c]["class"]})
    return {"source": "Idrissova 2025, Genes 16:1390; Supplementary Tables S1 and S2 (variant level, no patient rows)",
            "rows": len(rows), "distinct_names": len(names),
            "class_counts_variants": class_counts(cells.values()),
            "class_by_authors_heading": _crosstab((r["type_reported"], cells[c]["class"] or "NOT_SCORED") for (c, m), r in names.items()),
            "not_scored": [{"variant_printed": c, "reason": cells[c]["reason"]} for c in cells if cells[c]["status"] == "not_scored"],
            "reader": reader_outcomes([c for c, m in names]),
            "numbering_check_lookup": dict(num["by_lookup"], note="the paper prints the longer (MANE) numbering; only the lookup is an independent check"),
            "printed_missense_variants": sum(1 for r in names.values() if printed_kind(r["type_reported"], r["protein_change"]) == "missense"),
            "missense_or_silent_called_splicing": listed,
            "status": "variant level only: no phenotype can be attached (plan)"}


# --------------------------------------------------------------------------------------------
# Bettinaglio 2023 (the Paterra patients again)
# --------------------------------------------------------------------------------------------
def _norm(s):
    return re.sub(r"\s+", "", s or "")


def bettinaglio(sc):
    rows = sorted(extracted("bettinaglio2023_patients.csv"), key=lambda r: int(r["row_order"]))
    t3, t4, t5 = (extracted(f"paterra2022_table{n}.csv") for n in ("3_families", "4_snf", "5_classical"))
    paterra_group = collections.defaultdict(set)
    for r in t4:
        paterra_group[_norm(r["dna_change"])].add("SNF")
    for r in t5:
        paterra_group[_norm(r["dna_change"])].add("Classic NF1")
    for r in t3:
        paterra_group[_norm(r["dna_change"])].add({"SNF": "SNF", "Classical": "Classic NF1"}.get(r["phenotype"], r["phenotype"]))
    matched = sum(1 for r in rows if r["clinical_group"] in paterra_group.get(_norm(r["dna_change"]), ()))

    def informed(r):
        cell = sc.cell(r["dna_change"], r["type_reported"])
        c = cell["class"] or "NOT_SCORED"
        v = r["rna_change_reported"]
        if v and "?" not in v and RNA_SPLICE_CHANGE.search(v) and (c.startswith("MISSENSE") or c == "NO_PREDICTED_EFFECT"):
            return c, "SPLICE_MEASURED"
        return c, c

    groups = ("SNF", "Classic NF1")
    per_row = [{"group": r["clinical_group"], "variant_printed": r["dna_change"], "rna_printed": r["rna_change_reported"],
                "paper_type": r["type_reported"], "tool_class": informed(r)[0], "class_with_rna": informed(r)[1]} for r in rows]
    n_group = {g: sum(1 for p in per_row if p["group"] == g) for g in groups}
    by_class = collections.OrderedDict()
    for p in per_row:
        by_class.setdefault(p["class_with_rna"], {g: 0 for g in groups})[p["group"]] += 1
    mechanism = collections.OrderedDict([
        ("truncating", TRUNCATING), ("splicing (predicted, canonical or measured in RNA)", SPLICE | {"SPLICE_MEASURED"}),
        ("damaging missense", DAMAGING_MISSENSE), ("exon-level or whole-gene deletion", STRUCTURAL)])
    comparisons = []
    for label, classes in mechanism.items():
        a = sum(1 for p in per_row if p["group"] == "SNF" and p["class_with_rna"] in classes)
        c = sum(1 for p in per_row if p["group"] == "Classic NF1" and p["class_with_rna"] in classes)
        if a + c == 0:
            continue
        comparisons.append({"mechanism": label, "spinal": f"{a}/{n_group['SNF']}", "classic": f"{c}/{n_group['Classic NF1']}",
                            "fisher_p_raw": round(fisher(a, n_group["SNF"] - a, c, n_group["Classic NF1"] - c), 5)})
    for comp, adj in zip(comparisons, bh_adjust([c["fisher_p_raw"] for c in comparisons])):
        comp["p_benjamini_hochberg"] = adj
    other = sum(1 for p in per_row if not any(p["class_with_rna"] in cl for cl in mechanism.values()))

    # the ten patients with a variant in another gene: their NF1 change, where the label is a Paterra number
    by_id = {}
    for r in t3 + t4 + t5:
        if r["dna_change"].strip():
            by_id.setdefault(r["patient_id"].strip(), r)
    modifiers = []
    for m in sorted(extracted("bettinaglio2023_modifier_variants.csv"), key=lambda r: (r["table"], int(r["row_order"]))):
        p = by_id.get(m["patient_id"].strip())
        entry = {"patient": m["patient_id"], "group": m["clinical_group"], "other_gene": m["gene"],
                 "other_gene_variant_printed": m["variant_reported"], "authors_call": m["authors_classification"]}
        if p is None:
            entry.update(nf1_change="label not matched to a Paterra patient", nf1_tool_class=None)
        else:
            cell = sc.cell(p["dna_change"], p.get("type_reported", ""))
            entry.update(nf1_change=p["dna_change"], nf1_tool_class=cell["class"] or ("no NF1 change found" if cell["status"] == "no_variant" else "NOT_SCORED"))
        modifiers.append(entry)
    return {"source": "Bettinaglio 2023, Eur J Hum Genet, PMID 37217626; Supplementary Tables S3, S6, S7",
            "rule_a": "No replication claim: these are the Paterra 2022 patients. Nothing here is a second test of the spinal finding.",
            "rows_in_3prime_third": len(rows), "group_sizes": n_group,
            "rows_matching_a_paterra_row_same_change_same_group": matched,
            "class_with_rna_by_group": {c: v for c, v in sorted(by_class.items())},
            "exploratory_comparisons": comparisons, "rows_in_no_listed_mechanism": other,
            "comparisons_note": "exploratory, counts first (rule b); every comparison made on this file is shown with its raw p and "
                                "its Benjamini-Hochberg value over all comparisons made on this file (rule c). No rule or threshold "
                                "of the tool changes on the strength of it.",
            "rna_rule": "where the paper's RNA column shows a splicing change, that measured result replaces a missense or "
                        "no-effect call (the same rule as the first cohort's sensitivity analysis)",
            "per_row": per_row, "other_gene_patients": modifiers,
            "other_gene_note": "a list, no test: ten patients (rule b). The other-gene variants are not sent through the tool."}


# --------------------------------------------------------------------------------------------
# how many patients, in all
# --------------------------------------------------------------------------------------------
def totals(sc):
    """Patients per cohort: in the file, with a variant entry, and with a tool class in this run."""
    out, earlier_rule = collections.OrderedDict(), collections.OrderedDict()

    def add(label, people, has_name):
        """people: [(person key, printed name, type, has a variant entry of some kind)]"""
        persons = collections.OrderedDict()
        for key, raw, typ, entry in people:
            persons.setdefault(key, []).append((raw, typ, entry))
        with_entry = classed = 0
        pending = []
        for key, items in persons.items():
            if not any(e for _, _, e in items):
                continue
            with_entry += 1
            cells = [(raw, sc.cell(raw, typ)) for raw, typ, e in items if e]
            if any(c["status"] in ("scored", "partly_scored") for _, c in cells):
                classed += 1
            else:
                pending.append({"patient": key[1] if isinstance(key, tuple) else str(key),
                                "variant_printed": "; ".join(raw for raw, _ in cells),
                                "reason": "; ".join(sorted({c["reason"] for _, c in cells if c["reason"]}))})
        out[label] = {"individuals_in_file": len(persons), "with_a_variant_entry": with_entry,
                      "with_a_tool_class_now": classed, "without_a_class_yet": pending}
        earlier_rule[label] = has_name

    def named(raw):
        return bool((raw or "").strip()) and _norm(raw).upper() not in ("/", "NEGATIVE")

    pat = []
    rows_named = 0
    for name in ("paterra2022_table3_families.csv", "paterra2022_table4_snf.csv", "paterra2022_table5_classical.csv"):
        for r in extracted(name):
            key = (name, r["patient_id"] if r["patient_id"].strip() not in ("", "/") else "row" + r["row_order"])
            entry = named(r["dna_change"]) or r["type_reported"].strip().upper().startswith("LD")
            pat.append((key, r["dna_change"], r["type_reported"], entry))
            rows_named += named(r["dna_change"])
    add("Paterra 2022 (three tables)", pat, rows_named)
    relatives = {r["patient_id"] for r in extracted("paterra2022_table3_families.csv")
                 if not named(r["dna_change"]) and r["inherits_family_variant"].strip().lower() == "yes"}
    out["Paterra 2022 (three tables)"]["relatives_listed_under_the_family_variant"] = len(relatives)
    for label, name, key in (("Napolitano 2022", "napolitano2022_table1.csv", "patient_id"),
                             ("Scala 2021", "cohort_scala2021.csv", "patient_id"),
                             ("Fei 2025", "cohort_fei2025.csv", "patient_id"),
                             ("Gjorgjievska 2023", "cohort_gjorgjievska2023.csv", "patient_id"),
                             ("Alkindy 2012", "cohort_alkindy2012.csv", "patient_id")):
        rows = extracted(name)
        add(label, [(r[key], r["dna_change"], r.get("type_reported", ""), named(r["dna_change"])) for r in rows],
            sum(named(r["dna_change"]) for r in rows))
    return {"per_cohort": out,
            "total_individuals_in_files": sum(v["individuals_in_file"] for v in out.values()),
            "total_with_a_variant_entry": sum(v["with_a_variant_entry"] for v in out.values()),
            "total_with_a_tool_class_now": sum(v["with_a_tool_class_now"] for v in out.values()),
            "earlier_counting_rule": {"rule": "rows with a printed variant name (not empty, not '/', not NEGATIVE), as in REPORT_COHORTS_THREE.md",
                                      "per_cohort": earlier_rule, "total": sum(earlier_rule.values())},
            "not_counted": "Valero 2011 (variant and RNA only, no clinical features), Idrissova 2025 (no patient rows), "
                           "Bettinaglio 2023 (the Paterra patients again), relatives in Paterra Table 3 who are listed without "
                           "their own variant entry",
            "note": "Paterra Table 3 lists five people on two rows each (two variants), and eight whole-gene deletions in "
                    "Tables 4 and 5 are printed as a type with no name. The earlier rule counted rows and skipped those eight; "
                    "the patient columns here count people and include them."}


def conflicts(sc):
    """Across the cohorts: the paper's own type against the tool's class, wherever they do not fit."""
    out = []
    for label, name in (("Paterra 2022 T3", "paterra2022_table3_families.csv"), ("Paterra 2022 T4", "paterra2022_table4_snf.csv"),
                        ("Paterra 2022 T5", "paterra2022_table5_classical.csv"), ("Napolitano 2022", "napolitano2022_table1.csv"),
                        ("Scala 2021", "cohort_scala2021.csv"), ("Fei 2025", "cohort_fei2025.csv"),
                        ("Alkindy 2012", "cohort_alkindy2012.csv"), ("Gjorgjievska 2023", "cohort_gjorgjievska2023.csv"),
                        ("Idrissova 2025", "cohort_idrissova2025_variants.csv")):
        seen = set()
        for r in extracted(name):
            raw = r["dna_change"]
            if not raw.strip() or (raw, r.get("type_reported", "")) in seen:
                continue
            seen.add((raw, r.get("type_reported", "")))
            cell = sc.cell(raw, r.get("type_reported", ""))
            why = type_conflict(printed_kind(r.get("type_reported", ""), r.get("protein_change", ""), raw), cell, raw)
            if why:
                row = (cell["variants"][0].get("row") or {}) if cell["variants"] else {}
                out.append({"cohort": label, "variant_printed": raw, "paper_type": r.get("type_reported", ""),
                            "paper_protein": r.get("protein_change", ""), "looked_up_as": row.get("hgvs_c_clin", ""), "why": why})
    return out


# --------------------------------------------------------------------------------------------
# plain-language results file
# --------------------------------------------------------------------------------------------
def _p(x):
    return "not computed" if x is None else (f"{x:.4f}" if x >= 0.0001 else f"{x:.1e}")


def _ci(pair):
    lo, hi = pair
    if lo is None and hi is None:
        return "not defined"
    return f"{lo} to {'no upper limit' if hi is None else hi}"


def _frac(r):
    return f"{r['k']}/{r['n']}" + (f" ({100 * r['value']:.0f}%)" if r["value"] is not None else "")


def _why(reason):
    """A lookup or reader message in plain words, short enough for a table cell."""
    r = reason or ""
    if "not looked up yet" in r:
        head = r.split("not looked up yet")[0].rstrip(" (;:")
        return (head + "; " if head else "") + "waiting for a lookup (one run with internet)"
    if "HTTP 400" in r:
        return "the lookup service refused the name as written"
    return r if len(r) <= 120 else r[:117] + "..."


def _tt(t, g1, g2):
    return (f"{_frac(t['rate'][g1])} | {_frac(t['rate'][g2])} | "
            f"{'not defined' if t['odds_ratio'] is None else t['odds_ratio']} | {_ci(t['odds_ratio_ci95_exact'])} | {_p(t['fisher_p_two_sided'])}")


def render_markdown(s):
    sca, fe, al, gj, idr, be, tot = s["scala"], s["fei"], s["alkindy"], s["gjorgjievska"], s["idrissova"], s["bettinaglio"], s["totals"]
    L = []
    w = L.append
    w("# Patient cohorts: results of the analyses fixed in advance")
    w("")
    w("Written by `python -m nf1study.analyze_cohorts`. Do not edit by hand: run the module again and this file is rewritten.")
    w(f"Scored table used: {s['scored_table']['rows']} rows, fingerprint `{s['scored_table']['sha1'][:12]}`. "
      "If the scored table is regenerated, the numbers below change with it.")
    w("")
    w("Plans: REPORT_COHORT_SCALA.md, REPORT_COHORTS_PHENOTYPE.md, REPORT_COHORTS_THREE.md, REPORT_BETTINAGLIO2023.md. "
      "No rule or threshold of the tool was changed. Anything not in a plan is marked POST HOC.")
    w("")
    w("## What to take from this, in six lines")
    w("")
    pr = sca["primary_plexiform_truncating_vs_damaging_missense"]["all_patients_with_a_variant"]
    w(f"1. Scala, primary test: plexiform neurofibromas in {_frac(pr['rate']['truncating'])} patients with a truncating variant "
      f"and in {_frac(pr['rate']['damaging_missense'])} with a damaging missense variant. "
      f"Odds ratio {pr['odds_ratio']}, exact 95% interval {_ci(pr['odds_ratio_ci95_exact'])}, Fisher p = {_p(pr['fisher_p_two_sided'])}. "
      f"The paper's own labels give {_frac(sca['POST_HOC_context_authors_labels']['rate']['truncating'])} against {_frac(sca['POST_HOC_context_authors_labels']['rate']['missense'])}, "
      "so this is the paper's finding seen through the tool's classes. It weakens in adults (see 1b).")
    nr, nl = sca["numbering_check"]["by_rule"], sca["numbering_check"]["by_lookup"]
    w(f"2. Scala, numbering check: the tool's conversion agrees with the authors' two columns for {nr['agree']} of {nr['checked']} variants by rule "
      f"and {nl['agree']} of {nl['checked']} by lookup. Each disagreement is listed below.")
    ev = sca["evidence_codes_vs_authors"]
    if "codes" in ev:
        w(f"3. Scala, evidence codes against the authors' own ({ev['variants_compared']} variants): PVS1 agrees in {_frac(ev['codes']['PVS1']['agree'])}, "
          f"PM2 in {_frac(ev['codes']['PM2']['agree'])}, PP3 in {_frac(ev['codes']['PP3']['agree'])}. "
          f"Most PP3 differences ({ev['codes']['PP3']['authors_only_because_tool_has_PVS1']}) are one rule: the tool does not add PP3 once PVS1 applies.")
    ar = sca["POST_HOC_authors_annotation_rows"]
    if "rows" in ar:
        w(f"4. POST HOC, Scala: in the authors' own annotation table, {ar['rows'].get('read_in_the_longer_numbering', 0)} of {ar['variants_in_authors_table']} variants "
          "are annotated at another place: the annotation carries the same number in the longer numbering (63 coding positions away), "
          "as if the classic name had been read in the longer numbering. "
          f"For {len(ar['kind_of_change_differs_from_our_lookup'])} of them the kind of change comes out different there (for example a splice-site change annotated as missense).")
    w("5. The small cohorts are descriptive. None of them can test the spinal finding, and Scala does not record spinal neurofibromas.")
    w(f"6. Patients with a variant entry and clinical features: {tot['total_with_a_variant_entry']} people "
      f"({tot['total_with_a_tool_class_now']} with a tool class in this run). The earlier count of {tot['earlier_counting_rule']['total']} counted rows; see the last section.")
    w("")

    # ---------------- Scala
    w("## 1. Scala 2021 (Genoa): 583 patients, 351 with an NF1 change")
    w("")
    w(sca["seen_before_the_plan"])
    w("The analysis code was written from the plan before any plexiform count by tool class was looked at.")
    w("")
    w(f"Checks on the file: {sca['patients']} patients, {sca['patients_with_a_variant']} with a variant, {sca['distinct_variant_names']} distinct names; "
      f"plexiform neurofibromas in {_frac(sca['plexiform_all_patients'])} of all and {_frac(sca['plexiform_patients_with_a_variant'])} of those with a variant.")
    ns = sca["not_scored"]
    w(f"Patients whose variant has no tool class: {len(ns)}" + (": " + "; ".join(f"{x['variant_printed']} ({_why(x['reason'])})" for x in ns) + "." if ns else "."))
    if sca["scored_but_flagged_for_a_person"]:
        w("Scored, but flagged for a person to look at: " + "; ".join(f"{n} ({why})" for n, why in sca["scored_but_flagged_for_a_person"]) + ".")
    w("")
    w("### 1a. Numbering check (plan item 1)")
    w("")
    w(f"- By rule (classic name, plus 63 from c.4111 on, against the authors' second column): {nr['agree']} of {nr['checked']} agree.")
    for d in nr["disagree"]:
        w(f"  - `{d['classic_printed']}` is printed as `{d['mane_printed']}` in the second column; the tool's rule gives `{d['tool_rule_gives']}`.")
    w(f"- By lookup (the name the lookup service returns in the longer numbering): {nl['agree']} of {nl['checked']} agree "
      f"({nl['agree_same_spelling']} letter for letter, {nl['agree_standard_spelling_differs']} the same change with the insertion or deletion named at its standard position).")
    for d in nl["disagree"]:
        w(f"  - `{d['classic_printed']}`: authors print `{d['mane_printed']}`, the lookup gives `{d['lookup_mane']}`.")
    if nl["not_scored"]:
        w(f"  - Not checked by lookup (no single looked-up row; exon-level changes are classed by rule without a lookup): {', '.join(nl['not_scored'])}.")
    lf = s["lookup_names_follow_rule"]
    w(f"- Across every looked-up variant in the project, the lookup service's own two names differ exactly as the rule says in {lf['follow_the_rule']} of {lf['rows_checked']} rows.")
    w("")
    w("### 1b. Primary: plexiform neurofibromas, truncating against damaging missense (plan item 2)")
    w("")
    w("| Patients | Truncating: with plexiform | Damaging missense: with plexiform | Odds ratio | Exact 95% interval | Fisher p |")
    w("|---|---|---|---|---|---|")
    w(f"| All 351 with a variant | {_tt(pr, 'truncating', 'damaging_missense')} |")
    for band in AGE_BANDS:
        t = sca["primary_plexiform_truncating_vs_damaging_missense"]["by_age_band"][band]
        w(f"| Age {band} (n = {t['patients_in_this_group']}) | {_tt(t, 'truncating', 'damaging_missense')} |")
    w("")
    w("An odds ratio above 1 means plexiform neurofibromas are more frequent with truncating variants. "
      "One overall test and three age-band tests were planned; no correction for the four was planned and none is applied. "
      "The table has no family number, so relatives are counted as separate patients "
      f"({sca['patients_sharing_a_variant']['patients_involved']} patients carry a variant that another patient in the table also carries).")
    ph = sca["POST_HOC_primary_one_patient_per_variant"]
    w(f"POST HOC sensitivity check (first-listed patient for each distinct variant): truncating {_frac(ph['rate']['truncating'])}, "
      f"damaging missense {_frac(ph['rate']['damaging_missense'])}, odds ratio {ph['odds_ratio']}, Fisher p = {_p(ph['fisher_p_two_sided'])}.")
    rv = sca["POST_HOC_recurrent_variants_in_the_primary_groups"]
    w("POST HOC, descriptive: variants carried by three or more patients (with plexiform / patients). Damaging missense: "
      + (", ".join(f"`{x['variant']}` {x['with_plexiform']}/{x['patients']}" for x in rv["damaging_missense"]) or "none")
      + ". Truncating: " + (", ".join(f"`{x['variant']}` {x['with_plexiform']}/{x['patients']}" for x in rv["truncating"]) or "none") + ".")
    cx = sca["POST_HOC_context_authors_labels"]
    w(f"Context, not a new test: with the authors' own labels the same contrast is {_frac(cx['rate']['truncating'])} for stop gain or frameshift against "
      f"{_frac(cx['rate']['missense'])} for missense (odds ratio {cx['odds_ratio']}, Fisher p = {_p(cx['fisher_p_two_sided'])}). Those counts had been seen before the plan and the paper reports this comparison itself. "
      "So the primary result is the paper's finding seen through the tool's classes, not an independent discovery. "
      "What the tool changes: of the patients the authors label missense, by tool class (with plexiform / patients): "
      + ", ".join(f"{c} {v}" for c, v in cx["authors_missense_patients_by_tool_class"].items()) + ".")
    w("")
    w("### 1c. Secondary, descriptive (plan item 3)")
    w("")
    w("| Tool class | Patients | With plexiform | Exact 95% interval |")
    w("|---|---|---|---|")
    for c, r in sca["plexiform_by_tool_class"].items():
        w(f"| {c} | {r['n']} | {_frac(r)} | {r['ci95'][0]} to {r['ci95'][1]} |")
    w("")
    for label in ("missense", "synonymous", "nonsense"):
        e = sca["authors_label_vs_tool_splicing"][label]
        line = f"- Authors' label \"{e['authors_type']}\": {e['distinct_variants']} distinct variant{'s' if e['distinct_variants'] != 1 else ''}; the tool classes {e['tool_classes_as_splicing']} as splicing"
        if e["listed"]:
            line += ": " + ", ".join(f"`{x['variant']}` ({x['tool_class'].replace('SPLICE_', '').lower()}, SpliceAI {x['spliceai_highest']}, {x['patients']} patient{'s' if x['patients'] != 1 else ''})" for x in e["listed"])
        w(line + ".")
        if e["class_unchanged_but_splicing_also_predicted"]:
            w("  - Class unchanged (a stop or frameshift comes first in the rules) but a splicing change is also predicted: "
              + ", ".join(f"`{x['variant']}` (SpliceAI {x['spliceai_highest']})" for x in e["class_unchanged_but_splicing_also_predicted"]) + ".")
    wg = sca["whole_gene_deletions"]
    w(f"- Whole-gene deletions: {wg['patients']} patients, plexiform in {_frac(wg['plexiform'])}; ages {', '.join(map(str, wg['ages']))}.")
    w("")
    w("### 1d. Evidence codes against the authors' criteria (plan item 4)")
    w("")
    if "codes" not in ev:
        w(f"Not run: {ev.get('not_run')}")
    else:
        w(f"{ev['variants_compared']} variants are in both the patient table and the authors' Table S2 and have one scored row. "
          f"Not in Table S2: {', '.join('`' + n + '`' for n in ev['in_patient_table_but_not_in_authors_table']) or 'none'}. "
          f"In Table S2 but with no patient under that name: {len(ev['in_authors_table_but_not_in_patient_table'])}.")
        w("")
        w("| Code | Both | Tool only | Authors only | Neither | Agree |")
        w("|---|---|---|---|---|---|")
        for code in ("PVS1", "PM2", "PP3"):
            c = ev["codes"][code]
            w(f"| {code} | {c['both']} | {c['tool_only']} | {c['authors_only']} | {c['neither']} | {_frac(c['agree'])} |")
        w("")
        mark = lambda x: " The authors' annotation row is for another position (see 1e)." if x["authors_row_is_for_another_position"] else ""   # noqa: E731
        w(f"In {ev['compared_where_authors_row_is_for_another_position']} of these {ev['variants_compared']} variants the authors' annotation row is for another position (section 1e). "
          "Agreement where the authors' row is for the variant itself: "
          + ", ".join(f"{code} {_frac(ev['codes'][code]['agree_where_authors_row_is_as_filed'])}" for code in ("PVS1", "PM2", "PP3")) + ".")
        w("")
        c = ev["codes"]["PVS1"]
        w(f"- PVS1. Where both give it, the tool's strength is: {', '.join(f'{k} {v}' for k, v in c['tool_strength_when_both'].items())} "
          "('review' means the decision tree needs a person: canonical splice sites, start loss, last-exon stops, exon-level changes).")
        for x in c["tool_only_listed"]:
            w(f"  - Tool only: `{x['variant']}` (tool class {x['tool_class']}; authors: {x['authors_criteria']}).{mark(x)}")
        for x in c["authors_only_listed"]:
            w(f"  - Authors only: `{x['variant']}` (tool class {x['tool_class']}; authors: {x['authors_criteria']}).{mark(x)}")
        c = ev["codes"]["PM2"]
        w(f"- PM2. Authors only, by reason: {'; '.join(f'{k}: {v}' for k, v in c['authors_only_reason'].items()) or 'none'}.")
        for x in c["authors_only_listed"]:
            w(f"  - `{x['variant']}`: highest gnomAD frequency {x['gnomad_highest']}; tool codes: {x['tool_codes'] or 'none'}.")
        for x in c["tool_only_listed"]:
            w(f"  - Tool only: `{x['variant']}` (authors: {x['authors_criteria']}).")
        c = ev["codes"]["PP3"]
        w(f"- PP3. Authors only: {c['authors_only']}, of which {c['authors_only_because_tool_has_PVS1']} because the tool already gives PVS1 and by the ClinGen rule does not add PP3. "
          f"Where neither side uses PVS1 ({c['where_neither_side_uses_PVS1']['variants']} variants), PP3 agrees in {_frac(c['where_neither_side_uses_PVS1']['agree'])}. "
          "The authors used other predictors, so these are differences, not errors:")
        for x in c["authors_only_other_listed"]:
            w(f"  - Authors only: `{x['variant']}` (tool class {x['tool_class']}, AlphaMissense {x['alphamissense']}, SpliceAI {x['spliceai_highest']}).{mark(x)}")
        for x in c["tool_only_listed"]:
            w(f"  - Tool only: `{x['variant']}` (tool class {x['tool_class']}, AlphaMissense {x['alphamissense']}, SpliceAI {x['spliceai_highest']}; authors: {x['authors_criteria']}).{mark(x)}")
        if ev["authors_two_rows_differ"]:
            w(f"- The authors' table has two rows per variant. In {len(ev['authors_two_rows_differ'])} variants the two rows differ "
              "(for example PP5 on one row and PP6 on the other); the NM_000267.3 row is used: "
              + ", ".join(f"`{x['variant']}`" for x in ev["authors_two_rows_differ"]) + ".")
        if ev["authors_remarks_left_in_the_table"]:
            w("- Remarks the authors left in their table, kept as printed: " + "; ".join(f"`{x['variant']}` \"{x['remark']}\"" for x in ev["authors_remarks_left_in_the_table"]) + ".")
    w("")
    w("### 1e. POST HOC: the authors' annotation table reads some names in the wrong numbering")
    w("")
    if "rows" not in ar:
        w(f"Not run: {ar.get('not_run')}")
    else:
        w("This was not in the plan. It was found while comparing evidence codes, and it is counted from the authors' own columns, not from memory.")
        w(f"Table S2 files each of its {ar['variants_in_authors_table']} variants under the classic name and prints beside it what the authors' annotation program made of it. "
          f"For {ar['rows'].get('as_filed', 0)} variants the annotation is for the variant itself. "
          f"For {ar['rows'].get('read_in_the_longer_numbering', 0)} it is for the position that carries the same number in the longer transcript (63 coding positions earlier, or inside the exon only that transcript has)"
          + (f"; {ar['rows']['other']} could not be placed" if ar["rows"].get("other") else "") + ". "
          f"All of these names lie at c.4111 or beyond ({'yes' if ar['not_as_filed_all_from_c4111_on'] else 'NO'}); the table holds {ar['variants_from_c4111_on']} names from c.4111 on, so about half of them are affected. "
          f"{ar['patients_carrying_them']} patients in Table S1 carry one of them.")
        bf = ar["from_c4111_on_by_form"]
        w(f"From c.4111 on, {bf['deletions_duplications_insertions']['affected']} of {bf['deletions_duplications_insertions']['of']} deletions, duplications and insertions are affected, "
          f"and {bf['substitutions']['affected']} of {bf['substitutions']['of']} substitutions. That is the pattern expected if the program can notice the mistake "
          "only when the reference letter does not fit at the wrong place, which is about one time in four by chance; this explanation is ours and was not tested.")
        w("")
        w(f"For {len(ar['kind_of_change_differs_from_our_lookup'])} of them the kind of change is different at the wrong place:")
        w("")
        w("| Filed under | Authors' annotation is for | Authors' consequence | Our lookup of the filed name |")
        w("|---|---|---|---|")
        by_name = {x["variant"]: x for x in ar["listed"]}
        for x in ar["kind_of_change_differs_from_our_lookup"]:
            y = by_name[x["variant"]]
            w(f"| `{x['variant']}` | `{y['authors_annotation_classic']}` | {x['authors'].replace(',', ', ')} | {x['ours'].replace('&', ', ')[:60]} ({y['our_class']}) |")
        if ar["rows_with_the_authors_own_word_not_compared"]:
            w("")
            w("Not compared, because the authors typed their own word instead of a program term: "
              + ", ".join(f"`{v}`" for v in ar["rows_with_the_authors_own_word_not_compared"]) + ".")
        w("")
        w("What this does and does not mean. The patients' variants in Table S1 are not in question: our lookups use the classic names and the lookup service confirms the reference letter of every substitution. "
          "What is affected is the authors' computed evidence for these rows (consequence, predictor scores, population frequency), and through it some of their criteria. "
          "It is one table in one paper; we have not asked the authors. It is the mistake the tool's numbering check exists to catch.")
    sp = sca["POST_HOC_spliceai_vs_authors_printed"]
    if "variants_with_both_numbers" in sp:
        w("")
        w(f"POST HOC lookup check (not an accuracy test): the highest SpliceAI score from our lookup is within 0.05 of the value printed in the authors' table for "
          f"{sp['within_0.05']} of {sp['variants_with_both_numbers']} variants: {sp['where_authors_row_is_as_filed']} where the authors' row is for the variant itself, "
          f"{sp['where_authors_row_is_for_another_position']} where it is for another position."
          + (" Larger differences among rows that are for the variant itself: " + (", ".join(f"`{x['variant']}` (ours {x['ours']}, theirs {x['authors_printed']})" for x in sp["differ_by_more"] if x["authors_row"] == "as_filed") or "none") + "."))
    w("")
    w("Limits (from the plan): a children's hospital; 164 patients were tested from RNA and the rest from DNA, so splicing changes are found unevenly; "
      "232 patients with no variant are described, not analysed; one centre; overlap with other Italian series was not checked patient by patient. "
      "Spinal neurofibromas are not recorded, so this cohort cannot test the spinal finding.")
    w("")

    # ---------------- Fei
    w("## 2. Fei 2025 (China): 28 patients, 22 families")
    w("")
    w(f"Tool class per patient: {', '.join(f'{c} {n}' for c, n in fe['class_counts_patients'].items())}. {fe['printed_kind_note']}")
    w("")
    w("| Kind of change the paper prints | Tool class | Patients |")
    w("|---|---|---|")
    for x in fe["kind_printed_vs_tool_class"]:
        w(f"| {x['paper']} | {x['tool']} | {x['patients']} |")
    w("")
    w("Missense or silent changes that the tool calls splicing: " + (", ".join(f"`{x['variant_printed']}` ({x['patient']})" for x in fe["missense_or_silent_called_splicing"]) or "none") + ".")
    w("")
    w("Exploratory, adults only (18 or older): neurofibromas present, loss-type classes (truncating, splicing, structural) against missense.")
    w("")
    w("| Patients | Loss-type: with neurofibromas | Missense: with neurofibromas | Odds ratio | Exact 95% interval | Fisher p |")
    w("|---|---|---|---|---|---|")
    for label, key in (("All adults", "all_patients"), ("One per family", "one_patient_per_family")):
        t = fe["exploratory_neurofibromas_in_adults"][key]
        w(f"| {label} (n = {t['adults']}) | {_tt(t, 'truncating_splice_structural', 'missense')} |")
    w("")
    w("This is descriptive whatever it shows (plan): few adults, and the only missense adults are one family. "
      "The paper's neurofibroma column mixes cutaneous and plexiform tumours.")
    a = fe["arg1809cys_family"]
    w("p.Arg1809Cys family (consistency check on two people, not a test): "
      + "; ".join(f"{p['patient']}, age {p['age']}, neurofibromas printed as '{p['neurofibromas_printed']}', tool class {p['tool_class']}" for p in a["patients"])
      + (". Both without neurofibromas, as the published mild phenotype expects." if a["all_without_neurofibromas"] else ". NOT all without neurofibromas."))
    w("")

    # ---------------- Alkindy
    w("## 3. Alkindy 2012 (UK): 18 patients chosen for having no cutaneous neurofibromas")
    w("")
    w(f"Descriptive only (plan). By the paper's own type: {', '.join(f'{k} {v}' for k, v in al['by_paper_type'].items())}. "
      f"{al['protein_name_only']} are named by protein only and cannot be scored; {al['with_a_dna_name']} have a DNA name, of which "
      f"{al['scored']} have a tool class in this run and {al['no_class_yet']} have none yet (not read, or read and waiting for a lookup).")
    w("")
    w("| Patient | As printed | Tool class or state |")
    w("|---|---|---|")
    for p in al["per_patient"]:
        state = p["tool_class"] or (p["state"] if not p["state"].startswith("no class yet: ") else "no class yet: " + _why(p["state"][len("no class yet: "):]))
        w(f"| {p['patient']} | {p['printed']} | {state}{' — DOES NOT FIT THE PAPER TYPE' if p['type_and_class_do_not_fit'] else ''} |")
    w("")
    bad = [p for p in al["per_patient"] if p["type_and_class_do_not_fit"]]
    if bad:
        w("Pending: " + "; ".join(f"`{p['printed']}`: {p['type_and_class_do_not_fit']}" for p in bad)
          + ". These names were found misread on 2026-12-06 (a hyphen used for a range; an intron position that is not at an exon edge) "
            "and are being repaired in the reader; the class shown for them is not to be used.")
    w(f"Plexiform neurofibroma printed in {al['plexiform_printed_yes']} of 18; spinal neurofibroma in {al['spinal_printed_yes']} of 18. No test is possible or planned.")
    w("")

    # ---------------- Gjorgjievska
    w("## 4. Gjorgjievska 2023 (North Macedonia): 30 cases, 28 with a usable name")
    w("")
    w(f"Withheld as printed (not repaired): {', '.join('`' + x['printed'] + '` (' + x['patient'] + ')' for x in gj['withheld_as_doubtful']) or 'none'}. "
      f"Tool class per patient: {', '.join(f'{c} {n}' for c, n in gj['class_counts_patients'].items())}.")
    w("")
    w("| Tool class | With \"more than two neurofibromas or a plexiform\" (ages) | Without (ages) | Not recorded |")
    w("|---|---|---|---|")
    for c, t in gj["merged_neurofibroma_column_by_tool_class"].items():
        w(f"| {c} | {t['with_neurofibromas']} ({', '.join(map(str, t['ages_with'])) or '-'}) | {t['without']} ({', '.join(map(str, t['ages_without'])) or '-'}) | {t['not_recorded']} |")
    w("")
    w("Counts with ages, no test (plan). The paper merges plexiform with \"more than two neurofibromas\", so this is not pooled with Scala. "
      "Phenotypes were read by character position from rotated headings; six cases were checked by eye.")
    g = gj["numbering_check_lookup"]
    rd = gj["reader"]
    w(f"Reader: {rd['distinct_names']} distinct names; {', '.join(f'{k} {v}' for k, v in rd['counts'].items())}. "
      f"Numbering, by lookup: {g['agree']} of {g['checked']} agree with the printed longer-numbering name"
      + (" (disagree: " + ", ".join(f"`{d['mane_printed']}` vs `{d['lookup_mane']}`" for d in g["disagree"]) + ")" if g["disagree"] else "")
      + (f"; not scored: {', '.join(g['not_scored'])}" if g["not_scored"] else "") + ". "
      "Missense or silent changes that the tool calls splicing: " + (", ".join(f"`{x['variant_printed']}`" for x in gj["missense_or_silent_called_splicing"]) or "none") + ".")
    w("")

    # ---------------- Idrissova
    w("## 5. Idrissova 2025 (Kazakhstan): variant level only")
    w("")
    g = idr["numbering_check_lookup"]
    rd = idr["reader"]
    w(f"{idr['distinct_names']} distinct names, no patient rows, so no phenotype analysis (plan). "
      f"Tool class per variant: {', '.join(f'{c} {n}' for c, n in idr['class_counts_variants'].items())}. "
      f"Reader: {', '.join(f'{k} {v}' for k, v in rd['counts'].items())}. "
      f"Numbering, by lookup: {g['agree']} of {g['checked']} agree"
      + (" (disagree: " + ", ".join(f"`{d['mane_printed']}` vs `{d['lookup_mane']}`" for d in g["disagree"]) + ")" if g["disagree"] else "") + ". "
      + ("Not scored: " + "; ".join(f"`{x['variant_printed']}` ({_why(x['reason'])})" for x in idr["not_scored"]) + ". " if idr["not_scored"] else "")
      + f"Of {idr['printed_missense_variants']} variants the authors list as missense, the tool calls "
      + (", ".join(f"`{x['variant_printed']}`" for x in idr["missense_or_silent_called_splicing"]) or "none") + " splicing.")
    w("")

    # ---------------- Bettinaglio
    w("## 6. Bettinaglio 2023 (Milan): the Paterra patients again")
    w("")
    w(be["rule_a"])
    w(f"Check: {be['rows_matching_a_paterra_row_same_change_same_group']} of {be['rows_in_3prime_third']} rows of their Table S3 match a Paterra row with the same change in the same group.")
    w("")
    w(f"Exploratory counts (rule b): tool class of the {be['rows_in_3prime_third']} changes in the 3' third of the gene, using the RNA result where the paper gives one.")
    w("")
    w(f"| Class (with RNA) | Spinal (n = {be['group_sizes']['SNF']}) | Classic (n = {be['group_sizes']['Classic NF1']}) |")
    w("|---|---|---|")
    for c, v in be["class_with_rna_by_group"].items():
        w(f"| {c} | {v['SNF']} | {v['Classic NF1']} |")
    w("")
    w("| Mechanism | Spinal | Classic | Fisher p, raw | Benjamini-Hochberg |")
    w("|---|---|---|---|---|")
    for c in be["exploratory_comparisons"]:
        w(f"| {c['mechanism']} | {c['spinal']} | {c['classic']} | {_p(c['fisher_p_raw'])} | {_p(c['p_benjamini_hochberg'])} |")
    w("")
    w("Exploratory, reported with raw and adjusted p as rule (c) requires. 39 patients from one third of the gene, already part of the first cohort: no claim is made from this table.")
    w("")
    w("Patients with a variant in another gene (a list, no test):")
    w("")
    w("| Patient | Group | Other gene | Authors' call | NF1 change | Tool class of the NF1 change |")
    w("|---|---|---|---|---|---|")
    for m in be["other_gene_patients"]:
        w(f"| {m['patient']} | {m['group']} | {m['other_gene']} | {m['authors_call']} | {m['nf1_change']} | {m['nf1_tool_class'] or '-'} |")
    w("")

    # ---------------- conflicts and totals
    w("## 7. Where the paper's type and the tool's class do not fit")
    w("")
    w("A generic check across every cohort. It does not say who is right: a misread name, a slip in the paper and a loose label all land here.")
    w("")
    if s["type_conflicts"]:
        w("| Cohort | As printed | Paper type | Looked up as | What does not fit |")
        w("|---|---|---|---|---|")
        for c in s["type_conflicts"]:
            w(f"| {c['cohort']} | `{c['variant_printed']}` | {c['paper_type'] or c['paper_protein']} | `{c['looked_up_as']}` | {c['why']} |")
    else:
        w("None in this run.")
    w("")
    w("History: on 2026-12-06 three names were found misread in the scored table (`c.7892-7893delAA` and `c.589-2 A > G` in Alkindy, `c.3502-3519del` in Napolitano: "
      "a hyphen used for a range, and an intron position that is not at an exon edge), and four old-style insertions in Alkindy were not read. "
      "The reader was changed that night. This module does not treat those names specially: whether they have a class in this run is shown in the table above and in section 8.")
    w("")
    w("## 8. How many patients")
    w("")
    w("| Cohort | People in the file | With a variant entry | With a tool class in this run |")
    w("|---|---|---|---|")
    for label, v in tot["per_cohort"].items():
        w(f"| {label} | {v['individuals_in_file']} | {v['with_a_variant_entry']} | {v['with_a_tool_class_now']} |")
    w(f"| **Total** | **{tot['total_individuals_in_files']}** | **{tot['total_with_a_variant_entry']}** | **{tot['total_with_a_tool_class_now']}** |")
    w("")
    er = tot["earlier_counting_rule"]
    w(f"The earlier figure, recomputed by its own rule ({er['rule']}): "
      + " + ".join(f"{n} ({label.split(' (')[0]})" for label, n in er["per_cohort"].items()) + f" = {er['total']}.")
    waiting = [(label, x) for label, v in tot["per_cohort"].items() for x in v["without_a_class_yet"]]
    if waiting:
        w("Without a tool class in this run: " + "; ".join(f"{label.split(' (')[0]} patient {x['patient']}, `{x['variant_printed']}` ({_why(x['reason'])})" for label, x in waiting) + ".")
    w(tot["note"])
    w(f"Not counted: {tot['not_counted']} ({tot['per_cohort']['Paterra 2022 (three tables)']['relatives_listed_under_the_family_variant']} such relatives; they carry the family's variant and could be added).")
    w("")
    w("## What was not verified")
    w("")
    w("- Two-variant cells: the plans do not say which variant stands for the patient. The more severe category was used "
      f"({' > '.join(CATEGORY_ORDER)}); the first three places were given for this job, the order of the last three is this module's choice.")
    w("- The Scala Table S2 extraction (authors' criteria) is new and was checked by counts only, not cell by cell against the spreadsheet.")
    w("- Phenotype cells of Gjorgjievska were read by position; Fei and Alkindy tables were copied through the PubMed connector (see the plans).")
    w("- Nothing here was compared with the numbers printed in the papers' own result sections beyond the totals the tests pin.")
    w("")
    return "\n".join(L)


# --------------------------------------------------------------------------------------------
def build():
    sc = Scored()
    return collections.OrderedDict([
        ("plans", ["REPORT_COHORT_SCALA.md", "REPORT_COHORTS_PHENOTYPE.md", "REPORT_COHORTS_THREE.md", "REPORT_BETTINAGLIO2023.md"]),
        ("scored_table", fingerprint()),
        ("two_variant_rule", "most severe category first: " + " > ".join(CATEGORY_ORDER)),
        ("lookup_names_follow_rule", lookup_names_follow_rule(sc)),
        ("scala", scala(sc)),
        ("fei", fei(sc)),
        ("alkindy", alkindy(sc)),
        ("gjorgjievska", gjorgjievska(sc)),
        ("idrissova", idrissova(sc)),
        ("bettinaglio", bettinaglio(sc)),
        ("type_conflicts", conflicts(sc)),
        ("totals", totals(sc)),
    ])


def _plain(o):
    """Drop the raw lookup rows kept for internal use, so the JSON holds results only."""
    if isinstance(o, dict):
        return {k: _plain(v) for k, v in o.items() if k != "row"}
    if isinstance(o, (list, tuple)):
        return [_plain(v) for v in o]
    if isinstance(o, set):
        return sorted(o)
    return o


def main():
    summary = _plain(build())
    OUT_JSON.write_text(json.dumps(summary, indent=1, ensure_ascii=False) + "\n")
    OUT_MD.write_text(render_markdown(summary))
    return summary


if __name__ == "__main__":
    s = main()
    p = s["scala"]["primary_plexiform_truncating_vs_damaging_missense"]["all_patients_with_a_variant"]
    print(f"wrote {OUT_JSON.name} and {OUT_MD.name}")
    print("Scala primary:", json.dumps(p))

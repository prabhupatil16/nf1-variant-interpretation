"""Lipid module and SPRED1 route: the one check fixed in advance (counts only, no test of association).

Plan: REPORT_REGIONS.md, section "One pre-specified check with data already in hand (counts only)":
count how many distinct missense and in-frame variants in data/extracted fall in (a) the Sec14-like
domain, (b) the PH-like domain, (c) the lid-lock residues, (d) GAPex Nex and Cex, and how many of the
lab-function variants fall in GAPex with a SPRED1-binding result. Report counts and names.

Run from the project folder (no internet needed):   python -m nf1study.regions_check
Writes RESULTS_REGIONS_CHECK.md and data/annotations/regions_check.json.

How a variant is placed:
  - Region boundaries are read from data/annotations/neurofibromin_regions.csv (classic numbering).
    No residue number is written in this code.
  - A variant counts as missense or in-frame by the consequence the lookup service gives its DNA name,
    and its residues are read from the protein name on the classic transcript (data/scored/variants_scored.csv).
    No prediction score is read.
  - A variant that has not been looked up yet is listed separately, placed by the protein name the paper prints.
Lying in a region is not evidence that lipid binding, membrane recruitment or SPRED1 binding is lost.
"""
import csv
import hashlib
import json
import re
import sys
from pathlib import Path

from . import classify, hgvs_tools

ROOT = Path(__file__).resolve().parents[2]
ANNOT = ROOT / "data" / "annotations"
EXTRACTED = ROOT / "data" / "extracted"
SCORED = ROOT / "data" / "scored"
REGIONS = ANNOT / "neurofibromin_regions.csv"
MODULE_VARIANTS = ANNOT / "sec14ph_patient_variants.csv"
OUT_MD = ROOT / "RESULTS_REGIONS_CHECK.md"
OUT_JSON = ANNOT / "regions_check.json"

# The four groups the plan names, as (label, plain words, how to pick their rows in the regions file)
PLAN_GROUPS = (
    ("a", "Sec14-like domain (the lipid cage)", ("Sec14-like domain",)),
    ("b", "PH-like domain", ("PH-like domain",)),
    ("c", "lid and lock residues named in the file", ("Lid basic residue", "Lock residue")),
    ("d", "GAPex, the SPRED1-binding parts (Nex and Cex)", ("GAPex",)),
)
FUNCTION_FILES = ("function_thomas2012.csv", "function_long2022.csv", "function_douben2023.csv")
DOUBEN_FULL = "douben2023full_nf1.csv"
PROTEIN_ALTERING = {"missense_variant"} | classify.INFRAME_TERMS


def read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def fingerprint(paths):
    h = hashlib.sha256()
    for p in sorted(Path(p) for p in paths):
        h.update(p.name.encode())
        h.update(p.read_bytes())
    return h.hexdigest()[:16]


def input_files():
    files = [REGIONS, MODULE_VARIANTS, SCORED / "variants_scored.csv", SCORED / "needs_review.csv", EXTRACTED / DOUBEN_FULL]
    files += [EXTRACTED / f for f in FUNCTION_FILES]
    files += sorted(EXTRACTED.glob("*.csv"))
    return sorted(set(files))


# ------------------------------------------------------------------ regions
def load_regions(path=REGIONS):
    out = []
    for r in read(path):
        out.append({"name": r["region_name"], "start": int(r["start_classic"]), "end": int(r["end_classic"]),
                    "evidence": r["evidence_level"], "pmid": r["pmid"]})
    return out


def plan_rows(regions, prefixes):
    rows = [r for r in regions if r["name"].startswith(prefixes)]
    if not rows:
        raise ValueError(f"no row of the regions file starts with {prefixes}")
    return rows


# ------------------------------------------------------------------ protein names
_AA3 = "Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val"
_ONE = "ACDEFGHIKLMNPQRSTVWY"
_SPAN = re.compile(rf"(?:{_AA3}|[{_ONE}])(\d+)(?:[_-](?:{_AA3}|[{_ONE}])(\d+))?")
_MISSENSE = re.compile(rf"^(?:{_AA3})(\d+)(?:{_AA3})$|^[{_ONE}](\d+)[{_ONE}]$")


def span_of(protein_name, fallback=None):
    """'p.Ile1658_Tyr1659del' -> (1658, 1659); 'p.(Lys1750del)' -> (1750, 1750); None if no residue number."""
    body = re.sub(r"^p\.?", "", re.sub(r"[()\[\]\s]", "", protein_name or ""))
    m = _SPAN.search(body)
    if not m:
        return (int(fallback), int(fallback)) if str(fallback or "").isdigit() else None
    lo = int(m.group(1))
    hi = int(m.group(2)) if m.group(2) else lo
    return (lo, hi) if lo <= hi else (hi, lo)


def printed_kind(protein_name):
    """What a protein name printed in a paper says: 'missense', 'in-frame' or None (anything else)."""
    body = re.sub(r"^p\.?", "", re.sub(r"[()\[\]\s]", "", protein_name or ""))
    if not body or re.search(r"fs|Ter|\*|X\d*$|=|\?", body):
        return None
    if _MISSENSE.match(body):
        return "missense"
    if re.search(r"del|dup|ins", body) and _SPAN.search(body):
        return "in-frame"
    return None


def overlaps(span, region):
    return span is not None and span[0] <= region["end"] and span[1] >= region["start"]


# ------------------------------------------------------------------ the variants
def scored_variants(rows):
    """Distinct missense and in-frame variants of the scored table, keyed by the standard DNA name."""
    out = {}
    for r in rows:
        cons = {t for t in (r.get("consequence") or "").split("&") if t}
        if not cons & PROTEIN_ALTERING or not r.get("hgvs_c_clin"):
            continue
        span = span_of(r.get("hgvs_p_clin"), r.get("protein_pos_clin"))
        v = out.setdefault(r["hgvs_c_clin"], {
            "dna": r["hgvs_c_clin"], "protein": r.get("hgvs_p_clin") or "",
            "kind": "in-frame" if cons & classify.INFRAME_TERMS else "missense",
            "span": span, "sources": set(), "printed_as": set()})
        v["sources"].update(s for s in (r.get("sources") or "").split(";") if s)
        v["printed_as"].add(r.get("dna_change_reported") or "")
    return out


def unscored_variants(review_rows, extracted_tables):
    """Names still waiting for a lookup or a reader fix, placed by the protein name the paper prints."""
    waiting = {r["dna_change_reported"] for r in review_rows}
    out = {}
    for fname, rows in extracted_tables.items():
        for r in rows:
            raw = r.get("dna_change") or ""
            if raw not in waiting or (r.get("gene") or "NF1").strip().upper() != "NF1":
                continue
            kind = printed_kind(r.get("protein_change"))
            span = span_of(r.get("protein_change"))
            if kind is None or span is None:
                continue
            v = out.setdefault(raw, {"dna": raw, "protein": r.get("protein_change") or "", "kind": kind,
                                     "span": span, "sources": set(), "printed_as": {raw}})
            v["sources"].add(fname)
    return out


def _listing(variants):
    return [{"dna": v["dna"], "protein": v["protein"], "kind": v["kind"], "residues": list(v["span"]),
             "sources": sorted(v["sources"])}
            for v in sorted(variants, key=lambda v: (v["span"], v["dna"]))]


def count_in(regions, variants):
    """For a list of region rows: the distinct variants touching any of them."""
    hit = [v for v in variants if any(overlaps(v["span"], g) for g in regions)]
    return {"n": len(hit), "missense": sum(v["kind"] == "missense" for v in hit),
            "in_frame": sum(v["kind"] == "in-frame" for v in hit), "variants": _listing(hit)}


# ------------------------------------------------------------------ lab-function variants in GAPex
def function_in_gapex(gapex_rows, tables):
    """The plan's file set (function_*.csv): rows whose assay names SPRED1, placed by the printed protein name."""
    out, other = [], []
    for fname in FUNCTION_FILES:
        for r in tables.get(fname, []):
            span = span_of(r.get("protein_change"))
            if not any(overlaps(span, g) for g in gapex_rows):
                continue
            item = {"file": fname, "dna": r.get("dna_change", ""), "protein": r.get("protein_change", ""),
                    "assay": r.get("assay", ""), "function_lost": r.get("function_lost", ""),
                    "part": "; ".join(g["name"] for g in gapex_rows if overlaps(span, g))}
            (out if "SPRED1" in r.get("assay", "") else other).append(item)
    return out, other


def douben_full_in_gapex(gapex_rows, rows):
    """The full Douben table (it replaces function_douben2023.csv): single variants in GAPex with a SPRED1 result."""
    out, skipped_two = [], 0
    for r in rows:
        names = re.findall(r"p\.\(?[A-Za-z]", r.get("protein_change") or "")
        if len(names) != 1:
            skipped_two += 1
            continue
        span = span_of(r.get("protein_change"))
        if not any(overlaps(span, g) for g in gapex_rows) or r.get("spred1_binding_grade") in ("", "not_tested"):
            continue
        out.append({"dna": r["dna_change"], "protein": r["protein_change"], "type": r.get("type_reported", ""),
                    "spred1_binding": r["spred1_binding_grade"], "spred1_printed": r.get("spred1_coip_printed", ""),
                    "authors_colour": r.get("authors_colour_coip", ""),
                    "ras_gap": r.get("ras_gap_grade", ""),
                    "part": "; ".join(g["name"] for g in gapex_rows if overlaps(span, g))})
    return sorted(out, key=lambda x: (span_of(x["protein"]), x["dna"])), skipped_two


# ------------------------------------------------------------------ the published module variants among our patients
_THREE = {"A": "Ala", "C": "Cys", "D": "Asp", "E": "Glu", "F": "Phe", "G": "Gly", "H": "His", "I": "Ile", "K": "Lys",
          "L": "Leu", "M": "Met", "N": "Asn", "P": "Pro", "Q": "Gln", "R": "Arg", "S": "Ser", "T": "Thr", "V": "Val",
          "W": "Trp", "Y": "Tyr"}


def three_letter(name):
    """'p.N1662K' -> 'p.Asn1662Lys'; 'p.I1658_Y1659del' -> 'p.Ile1658_Tyr1659del'. None for anything less simple."""
    body = re.sub(r"^p\.", "", (name or "").strip())
    m = re.fullmatch(rf"([{_ONE}])(\d+)([{_ONE}])", body)
    if m:
        return f"p.{_THREE[m.group(1)]}{m.group(2)}{_THREE[m.group(3)]}"
    m = re.fullmatch(rf"([{_ONE}])(\d+)(?:_([{_ONE}])(\d+))?del", body)
    if m:
        second = f"_{_THREE[m.group(3)]}{m.group(4)}" if m.group(3) else ""
        return f"p.{_THREE[m.group(1)]}{m.group(2)}{second}del"
    return None


def module_variants_seen(module_rows, scored_rows):
    """Extra, not in the plan: which of the Sec14-PH variants with a published measurement appear in the extracted tables.

    A match by DNA name is the same variant. A match by protein name only (the paper prints no DNA name, or a
    different one) is the same protein change, not necessarily the same DNA change.
    """
    by_dna, by_protein = {}, {}
    for r in scored_rows:
        src = {s for s in (r.get("sources") or "").split(";") if s}
        for key in (r.get("hgvs_c_clin"), r.get("notation_used")):
            if key:
                by_dna.setdefault(key, set()).update(src)
        if r.get("hgvs_p_clin"):
            by_protein.setdefault(r["hgvs_p_clin"], {"sources": set(), "dna": set()})
            by_protein[r["hgvs_p_clin"]]["sources"].update(src)
            by_protein[r["hgvs_p_clin"]]["dna"].add(r.get("hgvs_c_clin") or "")
    out = []
    for m in module_rows:
        printed = m["dna_change_as_printed"]
        tidy = hgvs_tools.read_variant_name(printed)["notations"] if printed else []
        found = sorted(set().union(*[by_dna.get(t, set()) for t in tidy])) if tidy else []
        p3 = three_letter(m["protein_change_as_printed"])
        prot = by_protein.get(p3) if (p3 and not found) else None
        out.append({"dna_as_printed": printed, "protein_as_printed": m["protein_change_as_printed"],
                    "melting": m["melting_temperature"], "in_extracted_tables": bool(found), "sources": found,
                    "same_protein_change_only": bool(prot),
                    "same_protein_change_dna": sorted(prot["dna"]) if prot else [],
                    "same_protein_change_sources": sorted(prot["sources"]) if prot else []})
    return out


# ------------------------------------------------------------------ run
def compute():
    regions = load_regions()
    scored_rows = read(SCORED / "variants_scored.csv")
    review_rows = read(SCORED / "needs_review.csv")
    tables = {p.name: read(p) for p in sorted(EXTRACTED.glob("*.csv"))}
    scored = scored_variants(scored_rows)
    waiting = unscored_variants(review_rows, tables)
    gapex = plan_rows(regions, ("GAPex",))
    fn, fn_other = function_in_gapex(gapex, tables)
    full, skipped_two = douben_full_in_gapex(gapex, tables.get(DOUBEN_FULL, []))
    result = {
        "inputs_fingerprint": fingerprint(input_files()),
        "distinct_missense_and_inframe_variants_scored": len(scored),
        "of_which_missense": sum(v["kind"] == "missense" for v in scored.values()),
        "of_which_in_frame": sum(v["kind"] == "in-frame" for v in scored.values()),
        "plan_groups": {}, "every_region": {}, "waiting_for_lookup": {},
        "function_files_spred1_in_gapex": fn, "function_files_other_assay_in_gapex": fn_other,
        "douben_full_spred1_in_gapex": full, "douben_full_rows_with_two_variants_left_out": skipped_two,
        "module_variants_seen": module_variants_seen(read(MODULE_VARIANTS), scored_rows),
    }
    for label, plain, prefixes in PLAN_GROUPS:
        rows = plan_rows(regions, prefixes)
        result["plan_groups"][label] = dict(count_in(rows, scored.values()), what=plain,
                                            rows_used=[f"{r['name']} ({r['start']}-{r['end']})" for r in rows])
        result["waiting_for_lookup"][label] = count_in(rows, waiting.values())
    res_a = {r for g in plan_rows(regions, PLAN_GROUPS[0][2]) for r in range(g["start"], g["end"] + 1)}
    res_d = {r for g in plan_rows(regions, PLAN_GROUPS[3][2]) for r in range(g["start"], g["end"] + 1)}
    result["shared_residues_a_and_d"] = len(res_a & res_d)
    in_a = {v["dna"] for v in result["plan_groups"]["a"]["variants"]}
    result["variants_in_both_a_and_d"] = len(in_a & {v["dna"] for v in result["plan_groups"]["d"]["variants"]})
    for g in regions:
        c = count_in([g], scored.values())
        result["every_region"][g["name"]] = {"start": g["start"], "end": g["end"], "n": c["n"],
                                             "missense": c["missense"], "in_frame": c["in_frame"],
                                             "variants": [v["dna"] for v in c["variants"]]}
    return result


def _names(listing):
    return "; ".join(f"{v['dna']} ({v['protein']})" for v in listing) or "none"


def markdown(res):
    L = []
    add = L.append
    add("# Lipid module and SPRED1 route: the pre-specified check (counts only)")
    add("")
    add("Plan: REPORT_REGIONS.md, \"One pre-specified check with data already in hand\". Written by")
    add("`python -m nf1study.regions_check`; every number is computed, none typed. Region boundaries come from")
    add("`data/annotations/neurofibromin_regions.csv` (classic numbering).")
    add("")
    add("## What was counted")
    add("")
    add(f"Distinct missense and in-frame variants in the extracted patient and laboratory tables that have a lookup: "
        f"{res['distinct_missense_and_inframe_variants_scored']} ({res['of_which_missense']} missense, {res['of_which_in_frame']} in-frame).")
    add("A variant is missense or in-frame by the consequence the lookup service gives its DNA name; its residues are")
    add("read from the protein name on the classic transcript. No prediction score was read. The same variant printed")
    add("in several papers counts once.")
    add("")
    add("## The four groups named in the plan")
    add("")
    add("| Group | Rows of the regions file | Variants | Missense | In-frame |")
    add("|---|---|---|---|---|")
    for label, plain, _ in PLAN_GROUPS:
        g = res["plan_groups"][label]
        add(f"| ({label}) {plain} | {'; '.join(g['rows_used'])} | {g['n']} | {g['missense']} | {g['in_frame']} |")
    add("")
    for label, plain, _ in PLAN_GROUPS:
        g = res["plan_groups"][label]
        add(f"**({label}) {plain}: {g['n']}.** {_names(g['variants'])}.")
        add("")
    if res["shared_residues_a_and_d"]:
        add(f"Groups (a) and (d) share {res['shared_residues_a_and_d']} residues in the file (the end of GAPex Cex runs into the start of the")
        add(f"Sec14-like domain), so a variant there is in both. Variants counted in both: {res['variants_in_both_a_and_d']}.")
        add("")
    add("## Names still waiting for a lookup")
    add("")
    add("Not in the counts above. Placed by the protein name the paper prints (numbering as printed, not checked).")
    add("")
    any_wait = False
    for label, plain, _ in PLAN_GROUPS:
        w = res["waiting_for_lookup"][label]
        if w["n"]:
            any_wait = True
            add(f"- ({label}) {plain}: {w['n']}. {_names(w['variants'])}.")
    if not any_wait:
        add("- None falls in the four groups.")
    add("")
    add("## Lab-function variants in GAPex with a SPRED1-binding result")
    add("")
    fn, full = res["function_files_spred1_in_gapex"], res["douben_full_spred1_in_gapex"]
    add(f"By the plan's file set (`function_*.csv`, where the assay names SPRED1): **{len(fn)}**.")
    if fn:
        add("")
        add("| DNA change | Protein | Part of GAPex | Assay | Function lost (paper's call) | File |")
        add("|---|---|---|---|---|---|")
        for x in sorted(fn, key=lambda x: (span_of(x["protein"]), x["dna"])):
            add(f"| {x['dna']} | {x['protein']} | {x['part']} | {x['assay']} | {x['function_lost']} | {x['file']} |")
    other = res["function_files_other_assay_in_gapex"]
    add("")
    add(f"Rows of those files in GAPex whose assay does not name SPRED1 (not counted): {len(other)}.")
    add("")
    by = {}
    for x in full:
        by[x["spred1_binding"]] = by.get(x["spred1_binding"], 0) + 1
    add(f"By the full Douben 2023 table, which replaces `function_douben2023.csv` (single variants with a SPRED1 "
        f"co-precipitation result): **{len(full)}**"
        + (" (" + ", ".join(f"{v} {k.replace('_', ' ')}" for k, v in sorted(by.items())) + ")." if full else "."))
    if full:
        add("")
        add("| DNA change | Protein | Part of GAPex | SPRED1 binding | Printed value (P) | RAS GAP activity |")
        add("|---|---|---|---|---|---|")
        for x in full:
            add(f"| {x['dna']} | {x['protein']} | {x['part']} | {x['spred1_binding'].replace('_', ' ')} | {x['spred1_printed']} | {x['ras_gap'].replace('_', ' ')} |")
    odd = [x for x in full if x["spred1_binding"] == "kept" and x.get("authors_colour") not in ("", "black")]
    if odd:
        add("")
        add("Grade and the authors' text colour differ for: "
            + "; ".join(f"{x['dna']} {x['protein']} (printed {x['spred1_printed']}, coloured {x['authors_colour']}, graded kept because P is 0.05 or more)" for x in odd)
            + ". The grade computed from the printed numbers is the one used, as in REPORT_DOUBEN2023FULL.md.")
    if res["douben_full_rows_with_two_variants_left_out"]:
        add("")
        add(f"Rows with two variants on one construct were left out ({res['douben_full_rows_with_two_variants_left_out']}).")
    add("")
    add("## Every row of the regions file")
    add("")
    add("| Region | Residues (classic) | Variants | Missense | In-frame |")
    add("|---|---|---|---|---|")
    for name, g in res["every_region"].items():
        add(f"| {name} | {g['start']}-{g['end']} | {g['n']} | {g['missense']} | {g['in_frame']} |")
    add("")
    add("## Extra, not in the plan: the published module variants among the extracted tables")
    add("")
    seen = [m for m in res["module_variants_seen"] if m["in_extracted_tables"]]
    add(f"Of the {len(res['module_variants_seen'])} Sec14-PH patient variants listed from Welti 2011 "
        f"(`sec14ph_patient_variants.csv`), {len(seen)} appear by the same DNA name in the extracted tables"
        + (": " + "; ".join(f"{m['dna_as_printed']} ({m['protein_as_printed']}; melting: {m['melting']}; in {', '.join(m['sources'])})" for m in seen) + "." if seen else "."))
    prot = [m for m in res["module_variants_seen"] if m["same_protein_change_only"]]
    if prot:
        add("Same protein change but no DNA name to compare (so not necessarily the same DNA change): "
            + "; ".join(f"{m['protein_as_printed']} (in our tables as {', '.join(m['same_protein_change_dna'])}; {', '.join(m['same_protein_change_sources'])})" for m in prot) + ".")
    measured = [m for m in res["module_variants_seen"] if (m["in_extracted_tables"] or m["same_protein_change_only"]) and m["melting"] not in ("", "no entry")]
    add(f"Of these, the ones with a melting temperature in the published table: {len(measured)}.")
    add("")
    add("## What this does and does not show")
    add("")
    add("- It shows only that the annotation would fire on real patients, and how often. It is not a test of association.")
    add("- Lying in a region is not evidence that lipid binding, membrane recruitment or SPRED1 binding is lost.")
    add("  REPORT_REGIONS.md records the opposite for most patient variants in the lipid module: the 2011 study found")
    add("  the cage lipid content unchanged in the mutants it could purify.")
    add("- The GAPex ranges are derived from construct boundaries, not printed as ranges in the source.")
    add("- A report may say \"this position lies in the Sec14-like lipid cage\" or \"in the region SPRED1 needs to bind\".")
    add("  It may not say the function is lost, except for the three variants with a published measurement")
    add("  (p.K1750del, the linker duplication, delM1215).")
    add("- Counts change when more names are looked up; re-run this module after any new scoring run.")
    add("")
    add(f"Inputs fingerprint: `{res['inputs_fingerprint']}`. Full lists: `data/annotations/regions_check.json`.")
    return "\n".join(L) + "\n"


def main():
    res = compute()
    OUT_JSON.write_text(json.dumps(res, indent=1))
    OUT_MD.write_text(markdown(res))
    print(f"wrote {OUT_MD.name} and {OUT_JSON.name}")
    for label, plain, _ in PLAN_GROUPS:
        print(f"  ({label}) {plain}: {res['plan_groups'][label]['n']}  (+{res['waiting_for_lookup'][label]['n']} waiting for a lookup)")
    print("  GAPex with SPRED1 result: function files", len(res["function_files_spred1_in_gapex"]),
          "| full Douben table", len(res["douben_full_spred1_in_gapex"]))
    return 0


if __name__ == "__main__":
    sys.exit(main())

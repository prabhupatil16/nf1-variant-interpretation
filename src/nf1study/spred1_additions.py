"""SPRED1 panel: what the Douben 2023 supplement would add. Preparation only; the panel is not edited.

Run from the project folder (no internet needed):   python -m nf1study.spred1_additions
With internet, to get the lookups done:             python -m nf1study.spred1_additions --lookup
Writes data/panel/spred1_additions_proposed.csv and SPRED1_NEXT.md.

Inputs: data/extracted/douben2023full_spred1.csv (Supplementary Table S3 as extracted),
data/panel/spred1_known_answer_panel.csv (the current panel) and, if present,
data/panel/spred1_vep_lookups.csv (the lookups already stored for the panel).

Expected answers follow the convention the panel already uses (REPORT_SPRED1.md):
  loss of function shown in the laboratory            -> PATHOGENIC_MISSENSE
  binding kept AND the source itself labels it benign -> BENIGN
  anything else                                       -> no keyed answer (looked up and shown beside the
                                                         lab result, but left out of the agreement count)
DNA names are copied from the extracted table. None is worked out here. Every lookup still has to be
made on the Mac.
"""
import csv
import re
import sys
from pathlib import Path

from . import classify, spred1_panel

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "data" / "extracted" / "douben2023full_spred1.csv"
PANEL = spred1_panel.PANEL
LOOKUPS = spred1_panel.LOOKUPS
OUT_CSV = ROOT / "data" / "panel" / "spred1_additions_proposed.csv"
OUT_MD = ROOT / "SPRED1_NEXT.md"
COLUMNS = ["id", "name_in_source", "lookup_name", "truth_category", "what_is_known", "sources_pmid",       # the panel's own six
           "dna_change_as_extracted", "protein_change_as_extracted", "transcript_reported",
           "nf_binding_printed", "nf_binding_grade", "authors_class_before", "authors_class_reported",
           "keyed_under_panel_convention", "proposed_use", "check_against_stored_codon", "lookup_needed"]

# The standard genetic code, in the usual T, C, A, G order. Used only to CHECK a printed DNA name against the
# printed protein name, and to count how many single-letter DNA changes can give one protein change.
_BASES = "TCAG"
_AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODE = {a + b + c: _AMINO[16 * i + 4 * j + k] for i, a in enumerate(_BASES) for j, b in enumerate(_BASES) for k, c in enumerate(_BASES)}
THREE = {"A": "Ala", "C": "Cys", "D": "Asp", "E": "Glu", "F": "Phe", "G": "Gly", "H": "His", "I": "Ile", "K": "Lys",
         "L": "Leu", "M": "Met", "N": "Asn", "P": "Pro", "Q": "Gln", "R": "Arg", "S": "Ser", "T": "Thr", "V": "Val",
         "W": "Trp", "Y": "Tyr", "*": "Ter"}
ONE = {v: k for k, v in THREE.items()}


def read(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def bare(protein_name):
    """'p.(Val42Asp)' -> 'p.Val42Asp'."""
    return re.sub(r"[()\s]", "", protein_name or "")


def routes(ref_aa, alt_aa):
    """How many single-letter DNA changes turn each codon of ref_aa into alt_aa: {'TGG': 2} for Trp -> Cys."""
    out = {}
    for codon, aa in CODE.items():
        if aa != ref_aa:
            continue
        n = 0
        for i in range(3):
            for b in _BASES:
                if b != codon[i] and CODE[codon[:i] + b + codon[i + 1:]] == alt_aa:
                    n += 1
        out[codon] = n
    return out


def protein_parts(name):
    """'p.Trp31Cys' -> ('W', 31, 'C'); None if it is not a plain substitution."""
    m = re.fullmatch(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})", bare(name))
    if not m or m.group(1) not in ONE or m.group(3) not in ONE:
        return None
    return ONE[m.group(1)], int(m.group(2)), ONE[m.group(3)]


def stored_codons(lookups):
    """{residue number: reference codon} from the lookups already stored, e.g. 'aCg/aGg' at 102 -> 'ACG'."""
    out = {}
    for r in lookups:
        pos, cod = str(r.get("protein_pos_clin") or ""), (r.get("codons") or "")
        if pos.isdigit() and "/" in cod and len(cod.split("/")[0]) == 3:
            out[int(pos)] = cod.split("/")[0].upper()
    return out


def codon_check(dna, protein, codons):
    """Does a printed single-letter DNA change give the printed protein change, judged by a codon already on file?

    Returns a plain sentence. It never produces a DNA name.
    """
    m = re.fullmatch(r"c\.(\d+)([ACGT])>([ACGT])", dna or "")
    parts = protein_parts(protein)
    if not m or not parts:
        return "not checked (not a single-letter change)"
    pos, ref, alt = int(m.group(1)), m.group(2), m.group(3)
    residue, place = (pos - 1) // 3 + 1, (pos - 1) % 3
    if residue != parts[1]:
        return f"DOES NOT FIT: c.{pos} is in codon {residue}, the protein name says {parts[1]}"
    codon = codons.get(residue)
    if codon is None:
        return f"codon {residue} is not in the stored lookups: not checkable until the lookup is made"
    if codon[place] != ref:
        return f"DOES NOT FIT: stored codon {residue} is {codon}, letter {place + 1} is {codon[place]}, the name says {ref}"
    new = codon[:place] + alt + codon[place + 1:]
    got = CODE[new]
    return (f"fits: stored codon {residue} is {codon}; {ref}>{alt} at letter {place + 1} gives {new} = {THREE[got]}"
            if got == parts[2] and CODE[codon] == parts[0] else
            f"DOES NOT FIT: stored codon {residue} is {codon}; the change gives {THREE[got]}, the protein name says {THREE[parts[2]]}")


def expected(row):
    """(truth_category or '', keyed yes/no, proposed use, why) under the panel's own convention."""
    grade = row["nf_binding_grade"]
    authors = (row.get("classification_reported") or "").lower()
    if grade == "lost_strong":
        return "PATHOGENIC_MISSENSE", "yes", "answer key", "loss of neurofibromin binding shown in the laboratory"
    if grade == "kept" and re.match(r"(likely )?benign", authors):
        return "BENIGN", "yes", "answer key", "binding kept and the source labels it benign"
    if grade == "kept":
        return "", "no", "look up and show beside the lab result; not in the agreement count", \
               f"binding kept, but the source classes it '{row.get('classification_reported', '')}', not benign"
    return "", "no", "look up and show beside the lab result; not in the agreement count", f"binding grade '{grade}' is not a clear loss"


def build(source_rows=None, panel_rows=None, lookup_rows=None):
    source_rows = read(SOURCE) if source_rows is None else source_rows
    panel_rows = read(PANEL) if panel_rows is None else panel_rows
    lookup_rows = (read(LOOKUPS) if LOOKUPS.exists() else []) if lookup_rows is None else lookup_rows
    codons = stored_codons(lookup_rows)
    in_panel_protein = {bare(p["name_in_source"]): p["id"] for p in panel_rows if p["name_in_source"].startswith("p.")}
    in_panel_lookup = {p["lookup_name"].split(":", 1)[-1]: p["id"] for p in panel_rows}
    stored_dna = {r["hgvs_c_clin"]: r["id"] for r in lookup_rows if r.get("hgvs_c_clin")}
    next_id = max(int(p["id"][1:]) for p in panel_rows) + 1
    additions, already = [], []
    for r in source_rows:
        if (r.get("gene") or "").upper() != "SPRED1":
            continue
        protein, dna = bare(r["protein_change"]), r["dna_change"]
        pid = in_panel_protein.get(protein) or in_panel_lookup.get(dna) or in_panel_lookup.get(protein) or stored_dna.get(dna)
        if pid:
            already.append({"id": pid, "protein": protein, "dna_in_supplement": dna,
                            "dna_in_stored_lookup": next((k for k, v in stored_dna.items() if v == pid), ""),
                            "nf_binding_grade": r["nf_binding_grade"]})
            continue
        truth, keyed, use, why = expected(r)
        additions.append({
            "id": f"S{next_id:02d}", "name_in_source": protein, "lookup_name": f"{spred1_panel.TX}:{dna}",
            "truth_category": truth,
            "what_is_known": (f"Co-precipitation of neurofibromin {r['nf_coip_rel']} of wild type (P = {r['nf_coip_p']}), graded "
                              f"{r['nf_binding_grade'].replace('_', ' ')}; the source classes it {r['classification_reported']}"),
            "sources_pmid": r["source_pmid"],
            "dna_change_as_extracted": dna, "protein_change_as_extracted": r["protein_change"],
            "transcript_reported": r["transcript_reported"],
            "nf_binding_printed": r["nf_coip_printed"], "nf_binding_grade": r["nf_binding_grade"],
            "authors_class_before": r["classification_before"], "authors_class_reported": r["classification_reported"],
            "keyed_under_panel_convention": keyed, "proposed_use": use + " (" + why + ")",
            "check_against_stored_codon": codon_check(dna, protein, codons),
            "lookup_needed": "no (already stored)" if dna in stored_dna else "yes",
        })
        next_id += 1
    unresolved = []
    looked_up = {r["id"] for r in lookup_rows}
    for p in panel_rows:
        if p["id"] in looked_up or not p["lookup_name"].startswith("ENSP"):
            continue
        parts = protein_parts(p["name_in_source"])
        rt = routes(parts[0], parts[2]) if parts else {}
        unresolved.append({"id": p["id"], "name": p["name_in_source"], "truth_category": p["truth_category"],
                           "sources_pmid": p["sources_pmid"], "routes_by_codon": rt,
                           "always_more_than_one": bool(rt) and min(rt.values()) > 1})
    accepted = []
    for r in lookup_rows:
        parts = protein_parts(r.get("hgvs_p_clin") or "")
        cod = (r.get("codons") or "").split("/")[0].upper()
        if parts and len(cod) == 3:
            accepted.append({"id": r["id"], "name": r["hgvs_p_clin"], "codon": cod, "routes": routes(parts[0], parts[2]).get(cod)})
    return {"additions": additions, "already_in_panel": already, "unresolved": unresolved, "accepted_routes": accepted,
            "panel_size": len(panel_rows), "stored_lookups": len(lookup_rows),
            "panel_benign": sum(p["truth_category"] == "BENIGN" for p in panel_rows)}


def markdown(res):
    L = []
    add = L.append
    add("# SPRED1 panel: what comes next")
    add("")
    add("Written by `python -m nf1study.spred1_additions`. Preparation only: the panel file is unchanged, and no")
    add("lookup has been made for the rows below (lookups only work on the Mac).")
    add("")
    add(f"Now: {res['panel_size']} variants in the panel, {res['stored_lookups']} with a stored lookup.")
    add("")
    add("## Rows the Douben 2023 supplement would add")
    add("")
    add("From Supplementary Table S3 (PMID 40225167), as extracted in `data/extracted/douben2023full_spred1.csv`.")
    add("Full rows, in the panel's own column layout: `data/panel/spred1_additions_proposed.csv`.")
    add("")
    add("| Proposed id | Protein | DNA name as printed | Lookup name | Lab result (neurofibromin binding) | The source's class | Expected answer | Use |")
    add("|---|---|---|---|---|---|---|---|")
    for a in res["additions"]:
        add(f"| {a['id']} | {a['name_in_source']} | {a['dna_change_as_extracted']} | {a['lookup_name']} | "
            f"{a['nf_binding_grade'].replace('_', ' ')}, {a['nf_binding_printed']} | {a['authors_class_reported']} | "
            f"{a['truth_category'] or 'none'} | {a['proposed_use']} |")
    add("")
    keyed = [a for a in res["additions"] if a["keyed_under_panel_convention"] == "yes"]
    add(f"Under the panel's own convention, {len(keyed)} of the {len(res['additions'])} {'gets' if len(keyed) == 1 else 'get'} a keyed answer"
        + (": " + ", ".join(f"{a['name_in_source']} ({a['truth_category']})" for a in keyed) + "." if keyed else "."))
    rest = [a for a in res["additions"] if a["keyed_under_panel_convention"] != "yes"]
    if rest:
        add("The others kept binding in this assay but the source does not call them benign ("
            + "; ".join(f"{a['name_in_source']}: {a['authors_class_reported']}" for a in rest)
            + "). The panel's three benign controls are variants their source itself labels benign, so these do not")
        add("qualify. They can be looked up and shown beside the lab result, outside the agreement count.")
    add("")
    add("Check of each printed DNA name against codons already on file (a check only; no name was worked out):")
    for a in res["additions"]:
        add(f"- {a['dna_change_as_extracted']} / {a['name_in_source']}: {a['check_against_stored_codon']}.")
    if res["already_in_panel"]:
        add("")
        add("Already in the panel: " + "; ".join(
            f"{x['protein']} ({x['id']}); the supplement prints {x['dna_in_supplement']}"
            + (f", the stored lookup is {x['dna_in_stored_lookup']}"
               + (" (the same)" if x["dna_in_stored_lookup"] == x["dna_in_supplement"] else " (DIFFERENT: check)") if x["dna_in_stored_lookup"] else "")
            for x in res["already_in_panel"]) + ".")
    trs = sorted({a["transcript_reported"] for a in res["additions"]})
    add("")
    add(f"Transcript: the supplement names {', '.join(trs)}; the panel looks names up on {spred1_panel.TX}. Where both exist "
        "for one variant (above), the DNA name is the same. After each lookup the protein change the service returns")
    add("must equal the printed one: that is the check that the numbering agrees. (A single-letter name whose")
    add("reference letter does not fit is refused outright; a deletion-insertion is not checked that way.)")
    add("")
    add("If these rows go into the panel, `tests/test_spred1_panel.py` has to change with it: it fixes the panel at")
    add(f"{res['panel_size']} rows and {res['panel_benign']} benign controls.")
    add("")
    add("## The protein-only names the lookup service refused")
    add("")
    add("| Id | Name in the source | Expected answer | Single-letter DNA changes that give it, by possible codon | Source (PMID) |")
    add("|---|---|---|---|---|")
    for u in res["unresolved"]:
        rt = ", ".join(f"{c}: {n}" for c, n in sorted(u["routes_by_codon"].items()))
        add(f"| {u['id']} | {u['name']} | {u['truth_category']} | {rt} | {u['sources_pmid'].replace(';', ', ')} |")
    add("")
    n_always = sum(u["always_more_than_one"] for u in res["unresolved"])
    ok = [a for a in res["accepted_routes"] if a["routes"] is not None]
    add(f"Why they were refused, as far as can be told without the service's own message: a protein name does not say which DNA")
    add(f"change made it. For {n_always} of these {len(res['unresolved'])}, every possible codon allows more than one single-letter change;")
    add("for the rest it depends on which codon the gene has there. By contrast, each of the "
        f"{len(ok)} protein names with a stored lookup and a known codon has "
        + ("exactly one such change." if ok and all(a["routes"] == 1 for a in ok) else "these counts: " + ", ".join(f"{a['name']} {a['routes']}" for a in ok) + "."))
    add("")
    add("What each one needs:")
    add("- The DNA name as printed by the paper that first reported the patient (the laboratory papers cited in the panel")
    add("  name these variants at protein level), or the DNA name in ClinVar's record for that protein change, saved with")
    add("  its accession number. Never one chosen or worked out by hand.")
    add("- If two DNA changes are on record for one protein change, both go in as separate rows.")
    add("- Until then they stay out of the count. A possible rule for later, not adopted: look up every single-letter")
    add("  change that gives the protein change and report a class only if all of them agree. AlphaMissense scores the")
    add("  protein change, so it would be the same for each; SpliceAI and the population frequency would not.")
    add("")
    add("## One step on the Mac")
    add("")
    add("After the chosen rows are appended to `data/panel/spred1_known_answer_panel.csv`, double-click `run_spred1.command`.")
    return "\n".join(L) + "\n"


OUT_LOOKUPS = ROOT / "data" / "panel" / "spred1_additions_lookups.csv"


def lookup(fetch=None, out=OUT_LOOKUPS):
    """Look the proposed additions up (needs internet the first time) and store what the tool makes of them.

    The panel itself is not touched and nothing is added to its agreement count: this only gets the
    lookups done, so that the rows can be judged beside their laboratory result.
    """
    from . import vep_client
    res = build()
    fetch = fetch or (lambda names: vep_client.fetch(names, spred1_panel.CACHE))
    names = [a["lookup_name"] for a in res["additions"]]
    live = fetch(names) if names else {}
    rows = []
    for a in res["additions"]:
        rec = live.get(a["lookup_name"], {"error": "no answer"})
        flat = {} if "error" in rec else spred1_panel.flatten(rec)
        row = {"id": a["id"], "name_in_source": a["name_in_source"], "lookup_name": a["lookup_name"],
               "lab_binding_grade": a["nf_binding_grade"], "expected_under_panel_convention": a["truth_category"]}
        if flat:
            got = classify.classify(flat)
            row.update(hgvs_c=flat["hgvs_c_clin"], hgvs_p=flat["hgvs_p_clin"], consequence=flat["consequence"],
                       am_score=flat["am_score"], gnomad_exome_af=flat["gnomad_exome_af"], gnomad_genome_af=flat["gnomad_genome_af"],
                       clinvar_this_allele=flat["clinvar_sig_this_allele"], class_tools_only=got["class_tools_only"],
                       class_final=got["class_final"], category=classify.CATEGORY[got["class_final"]], lookup_error="")
        else:
            row["lookup_error"] = rec.get("error", "transcript not in the answer")[:200]
        rows.append(row)
    cols = ["id", "name_in_source", "lookup_name", "lab_binding_grade", "expected_under_panel_convention", "hgvs_c", "hgvs_p",
            "consequence", "am_score", "gnomad_exome_af", "gnomad_genome_af", "clinvar_this_allele", "class_tools_only",
            "class_final", "category", "lookup_error"]
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(rows)
    for r in rows:
        print("  ", r["id"], r["name_in_source"], "->", r.get("class_final") or ("NOT LOOKED UP: " + r["lookup_error"]))
    return rows


def main():
    if "--lookup" in sys.argv[1:]:
        lookup()
        return 0
    res = build()
    with open(OUT_CSV, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS); w.writeheader(); w.writerows(res["additions"])
    OUT_MD.write_text(markdown(res))
    print(f"wrote {OUT_CSV.name} ({len(res['additions'])} rows) and {OUT_MD.name}")
    for a in res["additions"]:
        print("  ", a["id"], a["name_in_source"], a["lookup_name"], "->", a["truth_category"] or "no keyed answer", "|", a["check_against_stored_codon"])
    print("   unresolved:", [(u["id"], u["name"]) for u in res["unresolved"]])
    return 0


if __name__ == "__main__":
    sys.exit(main())

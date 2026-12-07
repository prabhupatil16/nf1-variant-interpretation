"""One variant in, one report out.

    python -m nf1study.report "c.5425C>T"            needs internet for a variant not looked up before
    python -m nf1study.report "c.5425C>T" --open     also opens the report in the browser

The same functions run inside the no-install web page, so the page and this command give the same
report. A report states what the lookups and the written rules say. It is for research use and is
not a diagnosis. No language model takes part.
"""
import datetime
import html
import json
import re
import sys
from pathlib import Path

from . import __version__, classify, evidence, hgvs_tools, resolve, partners, rna_flag, structure_features, vep_client

ROOT = Path(__file__).resolve().parents[2]
PROTEIN_LENGTH = {"clinical": 2818, "mane": 2839}

CLASS_LABEL = {
    "NULL_TRUNCATING": "Truncating",
    "SPLICE_CANONICAL": "Splice site",
    "SPLICE_PREDICTED": "Splicing change predicted",
    "START_LOSS": "Start signal lost",
    "STOP_LOSS": "Stop signal lost",
    "MISSENSE_DAMAGING_GRD": "Damaging missense in the GAP domain",
    "MISSENSE_DAMAGING_NONGRD": "Damaging missense outside the GAP domain",
    "MISSENSE_AMBIGUOUS": "Missense with an uncertain prediction",
    "MISSENSE_TOLERATED": "Missense predicted to be tolerated",
    "INFRAME_INDEL": "In-frame insertion or deletion",
    "NO_PREDICTED_EFFECT": "No effect predicted",
    "REGULATORY_NOT_ASSESSED": "Outside the coding sequence: not assessed",
    "BENIGN_BY_FREQUENCY": "Too common to cause NF1",
    "WHOLE_GENE_DELETION": "Whole-gene deletion",
    "MULTI_EXON_CNV": "Exon-level deletion or duplication",
    "OTHER": "Not covered by the rules",
}
CLASS_PLAIN = {
    "NULL_TRUNCATING": "The change stops the protein early. No working neurofibromin is expected from this copy of the gene.",
    "SPLICE_CANONICAL": "The change destroys one of the two-letter signals that mark an exon edge. The RNA message is expected to be cut wrongly.",
    "SPLICE_PREDICTED": "The change is predicted to alter how the RNA message is cut. That is the main expected effect, whatever the DNA name suggests.",
    "START_LOSS": "The change destroys the start signal of the protein.",
    "STOP_LOSS": "The change removes the stop signal, so the protein would be extended.",
    "MISSENSE_DAMAGING_GRD": "One amino acid changes in the RAS-GAP domain, the part that switches RAS off, and the change is predicted to damage the protein.",
    "MISSENSE_DAMAGING_NONGRD": "One amino acid changes outside the RAS-GAP domain, and the change is predicted to damage the protein.",
    "MISSENSE_AMBIGUOUS": "One amino acid changes. The prediction falls in the uncertain range.",
    "MISSENSE_TOLERATED": "One amino acid changes. The change is predicted to be tolerated.",
    "INFRAME_INDEL": "Amino acids are removed or added without shifting the reading frame. The tools used here do not score this type of change.",
    "NO_PREDICTED_EFFECT": "The tools used here predict no effect on the protein and none on RNA splicing.",
    "REGULATORY_NOT_ASSESSED": "The change lies outside the coding sequence. This version does not assess effects on how much of the gene is made.",
    "BENIGN_BY_FREQUENCY": "The change is too common in the general population to cause NF1 by itself.",
    "WHOLE_GENE_DELETION": "One whole copy of the gene is missing.",
    "MULTI_EXON_CNV": "One or more whole exons are deleted or duplicated. The effect depends on whether the reading frame is kept.",
    "OTHER": "This type of change is not covered by the written rules.",
}
TONE = {"PATHOGENIC_MISSENSE": "damaging", "PATHOGENIC_SPLICE": "damaging", "PATHOGENIC_NULL": "damaging",
        "BENIGN": "benign", "UNCERTAIN": "uncertain", "NOT_ASSESSED": "uncertain"}
FLAG_PLAIN = {
    "splice_signal_on_truncating_variant": "A splicing signal is predicted as well. An RNA study would show which effect dominates.",
    "last_exon_truncation": "The stop lies in the last exon. The shortened message may escape decay, so a shortened protein may be made.",
    "start_loss_strength_needs_review": "How strongly this counts depends on whether another start signal lies close downstream.",
    "annotated_missense_but_splicing_predicted": "The DNA name reads as an amino acid change, but the predicted effect is on RNA splicing.",
    "possible_splice_effect": "A splicing effect is possible (SpliceAI between 0.2 and 0.5). An RNA study is recommended.",
    "exon_edge_position": "The change lies at an exon edge, the place where splicing changes are most easily missed by prediction.",
    "missense_without_alphamissense_score": "AlphaMissense returned no score for this change.",
    "in_exon_only_in_longer_transcript": "The change lies in the 63-letter exon that only the longer transcript (NM_001042492) contains.",
    "tool_called_damaging_but_too_common": "A tool called this change damaging, but it is too common in the population for that to hold.",
    "structural_by_rule": "Large deletions and duplications are classed by rule and are not sent to the lookup service.",
}
TYPE_PLAIN = [
    ("frameshift_variant", "Insertion or deletion that shifts the reading frame"),
    ("stop_gained", "Single change that creates a stop signal (nonsense)"),
    ("start_lost", "Change in the start signal"),
    ("stop_lost", "Change in the stop signal"),
    ("splice_donor_variant", "Change in the two-letter signal at the end of an exon (donor site)"),
    ("splice_acceptor_variant", "Change in the two-letter signal at the start of an exon (acceptor site)"),
    ("missense_variant", "Single amino acid change (missense)"),
    ("inframe_deletion", "Deletion of whole amino acids, reading frame kept"),
    ("inframe_insertion", "Insertion of whole amino acids, reading frame kept"),
    ("protein_altering_variant", "Change to several amino acids, reading frame kept"),
    ("synonymous_variant", "Silent change: the amino acid stays the same"),
    ("5_prime_UTR_variant", "Change before the coding sequence (5' untranslated region)"),
    ("3_prime_UTR_variant", "Change after the coding sequence (3' untranslated region)"),
    ("intron_variant", "Change inside an intron"),
]
SPLICE_LABEL = {"ds_ag": "acceptor gain", "ds_al": "acceptor loss", "ds_dg": "donor gain", "ds_dl": "donor loss"}
LIMITS = [
    "Research use. This is not a diagnostic report and not a classification.",
    "Values come from the Ensembl service on genome build GRCh38: AlphaMissense, SpliceAI, REVEL, gnomAD and ClinVar. "
    "Pangolin scores at exon edges were computed once for every possible single-letter change and are shipped with the tool.",
    "SpliceAI scores are free for academic and not-for-profit use.",
    "Not assessed: mosaic changes, copy-number changes hidden in sequence data, effects on gene regulation, and a second change in the same person.",
    "A prediction is not a measurement. An RNA study settles a splicing question.",
]


def _one_in(af):
    return f"about 1 in {round(1 / af):,} chromosomes ({af:.2g})"


def plain_type(cons):
    for term, text in TYPE_PLAIN:
        if term in cons:
            return text
    return ", ".join(sorted(cons)).replace("_", " ") or "not given"


def _aa_pair(flat):
    a = (flat.get("amino_acids") or "").split("/")
    return (a[0], a[1]) if len(a) == 2 and len(a[0]) == 1 and len(a[1]) == 1 else ("", "")


def _tool():
    return {"name": "NF1 variant tool", "version": __version__,
            "note": "Written rules applied to public lookups. No language model takes part."}


def build_report(flat, reader=None, table=None, looked_up_as="", when=None):
    """flat: the row from vep_client.flatten. Returns a plain dictionary that can be saved as JSON."""
    cls = classify.classify(flat)
    ev = evidence.evidence_codes(flat, cls)
    cons = classify.terms(flat)
    final = cls["class_final"]
    flags = [f for f in cls["flags"].split(";") if f]
    am, ds, af = classify._f(flat.get("am_score")), classify.max_splice_delta(flat), classify.max_population_af(flat)
    sections = []

    # ---- the variant
    rows = []
    if reader:
        rows.append(("You typed", reader.get("typed", "")))
    if looked_up_as:
        rows.append(("Looked up as", looked_up_as))
    rows += [
        ("Classic name (NM_000267)", " ".join(x for x in (flat.get("hgvs_c_clin"), flat.get("hgvs_p_clin")) if x)),
        ("ClinVar name (NM_001042492)", " ".join(x for x in (flat.get("hgvs_c_mane"), flat.get("hgvs_p_mane")) if x)),
        ("Position (GRCh38)", f"chromosome {flat.get('chrom')}: {flat.get('start')}"
                              + (f" to {flat.get('end')}" if flat.get("end") not in (None, "", flat.get("start")) else "")
                              + f", {flat.get('alleles')}"),
        ("Type of change", plain_type(cons)),
    ]
    where = [f"exon {flat['exon_clin']}" if flat.get("exon_clin") else "", f"intron {flat['intron_clin']}" if flat.get("intron_clin") else ""]
    if any(where):
        rows.append(("Location", ", ".join(w for w in where if w) + " (classic transcript)"))
    sections.append({"title": "The variant", "lead": "", "rows": rows,
                     "notes": list((reader or {}).get("repairs", []))})

    # ---- protein check
    rows, notes, lead, structure = [], [], "", None
    ref, alt = _aa_pair(flat)
    pos_clin = flat.get("protein_pos_clin") or ""
    if "missense_variant" in cons:
        if am is None:
            lead = "AlphaMissense returned no score."
        else:
            band = ("likely damaging (0.564 or above)" if am >= classify.AM_PATHOGENIC else
                    "likely tolerated (below 0.34)" if am < classify.AM_BENIGN else "uncertain (0.34 to 0.564)")
            rows.append(("AlphaMissense score", f"{am:.3f}, {band} (research context; the NF1 panel uses REVEL)"))
            lead = f"AlphaMissense rates the amino acid change as {band.split(' (')[0]}."
        rv = classify._f(flat.get("revel"))
        if rv is not None:
            rows.insert(0, ("REVEL score", f"{rv:.3f} (NF1 panel: PP3 at {evidence.REVEL_PP3} or more, BP4 at {evidence.REVEL_BP4} or less)"))
        else:
            rows.insert(0, ("REVEL score", "not returned"))
        rows.append(("RAS-GAP domain", "inside" if str(flat.get("in_rasgap_domain")) == "1" else "outside"))
        if table is not None:
            mane_pos = flat.get("protein_pos_mane")
            structure = structure_features.describe(int(mane_pos) if str(mane_pos).isdigit() else None, ref, alt, table)
            if structure["resolved"]:
                v = structure["values"]
                rows.append(("Structure 7PGR", f"burial {v['burial_pct']:.0f} of 100; "
                                               f"{'in a helix' if v['in_helix'] else 'not in a helix'}; "
                                               f"{v['to_partner_angstrom']:.0f} angstrom from the partner copy"))
                if structure["reference_matches"] is False:
                    notes.append(f"The structure shows {v['residue_in_structure']} at this position, which differs from the gene sequence.")
            notes += [structure_features.SENTENCE[f] for f in structure["flags"] if f not in ("buried", "exposed")]
            notes.append("Structure notes are descriptive. They do not enter the class.")
    elif cons & classify.TRUNCATING_TERMS and str(pos_clin).isdigit():
        frac = int(pos_clin) / PROTEIN_LENGTH["clinical"]
        lead = f"The protein would stop near amino acid {pos_clin} of {PROTEIN_LENGTH['clinical']:,}, after {frac:.0%} of its length."
        if "last_exon_truncation" not in flags:
            notes.append("A message with an early stop is usually destroyed by the cell, so little or no shortened protein is expected.")
    elif cons & classify.INFRAME_TERMS:
        lead = "The reading frame is kept. No tool in this version scores this type of change."
        rows.append(("RAS-GAP domain", "inside" if str(flat.get("in_rasgap_domain")) == "1" else "outside"))
    else:
        lead = "The DNA change does not alter the amino acid sequence directly."
    sections.append({"title": "Protein check", "lead": lead, "rows": rows, "notes": notes})

    # ---- partners and lipid module (descriptive; never enters the class)
    partner_info = partners.describe_protein_change(flat.get("hgvs_p_mane"))
    if partner_info and partner_info["has_information"]:
        sections.append(partners.section(partner_info))

    # ---- RNA splicing check
    call = cls["splice_call"]
    lead = {
        "canonical": "One of the two letters that mark the exon edge is changed. A splicing error is expected.",
        "predicted": f"SpliceAI {ds:.2f}, at or above 0.5: a splicing change is predicted." if ds is not None else "",
        "possible": f"SpliceAI {ds:.2f}, between 0.2 and 0.5: a splicing change is possible. An RNA study would settle it." if ds is not None else "",
        "uninformative": f"SpliceAI {ds:.2f}, between 0.1 and 0.2: no conclusion either way." if ds is not None else "",
        "not_predicted": f"SpliceAI {ds:.2f}, at or below 0.1: no splicing change predicted." if ds is not None else "",
        "no_score": "SpliceAI gave no score for this change.",
    }[call]
    rows = []
    scores = {k: classify._f(flat.get(k)) for k in SPLICE_LABEL}
    if any(v is not None for v in scores.values()):
        rows.append(("SpliceAI scores", "; ".join(f"{SPLICE_LABEL[k]} {v:.2f}" for k, v in scores.items() if v is not None)))
        top = max((k for k in scores if scores[k] is not None), key=lambda k: scores[k])
        dp = classify._f(flat.get("dp" + top[2:]))
        if scores[top] and scores[top] >= classify.SPLICEAI_LOW and dp is not None:
            side = "downstream" if dp > 0 else "upstream"
            rows.append(("Strongest signal", f"{SPLICE_LABEL[top]}, {abs(int(dp))} bases {side} of the change" if dp else f"{SPLICE_LABEL[top]}, at the change itself"))
    sc = ev.get("splice_code")
    if sc:
        rows.append(("NF1 panel splicing rule", {"PP3": "PP3 (gain and loss 0.4 or more, or any score 0.6 or more)",
                                                 "BP4": "BP4 (no score of 0.18 or more)",
                                                 "no_code": "no code (between the two cut-offs)"}[sc]))
    notes = []
    fl = ev.get("rna_flag") or {}
    if fl.get("pangolin") is not None:
        rows.append(("Pangolin (exon edge)", f"{fl['pangolin']:.2f}"))
    if fl.get("status") == "flag":
        lead = "RNA testing recommended. " + lead
        notes.append(fl["text"])
    elif fl.get("text") and fl.get("status") != "not_needed":
        notes.append(fl["text"])
    sections.append({"title": "RNA splicing check", "lead": lead, "rows": rows, "notes": notes})

    # ---- population
    if af is None or af <= 0:
        lead = "Not seen in the gnomAD population database."
    elif af > classify.MAX_CREDIBLE_AF:
        lead = (f"Seen in {_one_in(af)}. That is too common for a change that causes NF1 by itself "
                f"(limit used: 1 in {round(1 / classify.MAX_CREDIBLE_AF):,}).")
    else:
        lead = f"Seen in {_one_in(af)}: rare enough to be compatible with NF1."
    rows = [(name, f"{classify._f(flat.get(k)):.3g}") for k, name in
            (("gnomad_exome_af", "gnomAD exomes"), ("gnomad_genome_af", "gnomAD genomes")) if classify._f(flat.get(k)) is not None]
    sections.append({"title": "Population frequency", "lead": lead, "rows": rows, "notes": []})

    # ---- ClinVar
    here = [x for x in (flat.get("clinvar_sig_this_allele") or "").split("|") if x]
    anywhere = [x for x in (flat.get("clinvar_sig") or "").split("|") if x]
    snv = bool(re.fullmatch(r"[ACGT]/[ACGT]", flat.get("alleles") or ""))
    notes = []
    if here:
        lead = "ClinVar lists this exact change as: " + ", ".join(x.replace("_", " ") for x in here) + "."
    elif anywhere and not snv:
        lead = "ClinVar has entries at this position: " + ", ".join(x.replace("_", " ") for x in anywhere) + "."
        notes.append("For insertions and deletions the lookup cannot tell which entry belongs to this exact change.")
    elif anywhere:
        lead = "No ClinVar entry was returned for this exact change."
        notes.append("Other changes at the same position are listed as: " + ", ".join(x.replace("_", " ") for x in anywhere) + ".")
    else:
        lead = "No ClinVar entry was returned for this position."
    rows = [("Identifiers", ", ".join((flat.get("rs_ids") or "").split("|")[:3]))] if flat.get("rs_ids") else []
    sections.append({"title": "ClinVar", "lead": lead, "rows": rows, "notes": notes})

    sections.append(_evidence_section(ev))
    sections.append({"title": "What this report does not cover", "lead": "", "rows": [], "notes": LIMITS})
    return {
        "tool": _tool(), "date": when or datetime.date.today().isoformat(),
        "headline": {"class": final, "label": CLASS_LABEL.get(final, final), "plain": CLASS_PLAIN.get(final, ""),
                     "tone": TONE.get(classify.CATEGORY.get(final, "UNCERTAIN"), "uncertain"),
                     "notes": [FLAG_PLAIN[f] for f in flags if f in FLAG_PLAIN]
                              + (["RNA testing recommended: Pangolin flags a possible splicing defect at this exon edge."]
                                 if (ev.get("rna_flag") or {}).get("status") == "flag" else [])},
        "sections": sections,
        "data": {"lookup": flat, "classification": cls, "evidence": ev, "structure": structure, "partners": partner_info},
    }


def _evidence_section(ev):
    rows = [(f"{c['code']} ({c['strength']}, {c['direction']})", c["basis"]) for c in ev["codes"]]
    if ev["stand_alone_benign"]:
        lead = "The frequency alone meets the stand-alone benign code BA1."
    elif not ev["codes"]:
        lead = "The lookups support no evidence code for this change."
    else:
        lo, hi = ev["points_min"], ev["points_max"]
        pts = f"{lo:+d}" if lo == hi else f"{lo:+d} to {hi:+d}"
        lead = (f"From the lookups alone: {pts} points. On the ClinGen points scale 6 or more is likely pathogenic "
                "and 10 or more pathogenic, once the clinical and laboratory codes below are added.")
    notes = [f"Rules: {evidence.RULESET}. Points follow the ClinGen points scale.",
             "The panel does not use PS3, BS3 or PM4. AlphaMissense is shown as context, not as a code.",
             "Codes that need a person: " + "; ".join(f"{code} ({what})" for code, what in evidence.NEEDS_A_PERSON) + "."]
    return {"title": "Evidence codes for a laboratory", "lead": lead, "rows": rows, "notes": notes}


def build_structural_report(reader, type_reported="", when=None):
    """Large deletions and duplications given in words or with unknown breakpoints."""
    name = (reader.get("notations") or [reader.get("typed", "")])[0]
    final = classify.classify_structural(name, type_reported)
    cls = {"class_tools_only": final, "class_final": final, "flags": "structural_by_rule", "splice_call": "no_score"}
    ev = evidence.evidence_codes({}, cls)
    return {
        "tool": _tool(), "date": when or datetime.date.today().isoformat(),
        "headline": {"class": final, "label": CLASS_LABEL[final], "plain": CLASS_PLAIN[final], "tone": "damaging",
                     "notes": [FLAG_PLAIN["structural_by_rule"]]},
        "sections": [{"title": "The variant", "lead": "",
                      "rows": [("You typed", reader.get("typed", ""))] + ([("Read as", name)] if name != reader.get("typed", "") else []),
                      "notes": list(reader.get("repairs", []))},
                     _evidence_section(ev),
                     {"title": "What this report does not cover", "lead": "", "rows": [], "notes": LIMITS}],
        "data": {"lookup": {}, "classification": cls, "evidence": ev, "structure": None},
    }


def explain_lookup_error(error_text):
    """Plain words for the lookup service's error messages."""
    e = error_text or ""
    m = re.search(r"\(([ACGT]+)\) does not match reference allele", e)
    if m:
        return f"The gene has {m.group(1)} at this position, which is not the starting letter in the name you gave."
    if resolve.TWO_WAYS in e:
        return e.split(": ", 1)[-1][0].upper() + e.split(": ", 1)[-1][1:] if ": " in e else e
    if vep_client.is_pending({"error": e}):
        return "The lookup service could not be reached. An internet connection is needed for a variant not looked up before."
    if resolve.NOT_AT_EDGE in e:
        return ("An intron position has to be counted from the first or last base of an exon, and the one in this "
                "name is not. Please check the position.")
    if "Could not parse" in e or "not recognised" in e or "could not be correctly recognized" in e:
        return "The lookup service could not read this name."
    return "The lookup service returned no result for this name."


# ------------------------------------------------------------------------------------------ rendering
def render_text(report):
    h = report["headline"]
    out = [f"NF1 variant report, research use    tool {report['tool']['version']}, {report['date']}",
           "", f"RESULT: {h['label']}", h["plain"]]
    out += [f"  - {n}" for n in h["notes"]]
    for s in report["sections"]:
        out += ["", f"== {s['title']} =="]
        if s["lead"]:
            out.append(s["lead"])
        out += [f"  {k}: {v}" for k, v in s["rows"]]
        out += [f"  - {n}" for n in s["notes"]]
    return "\n".join(out)


STYLE = """
.nf-report{font:17px/1.55 system-ui,-apple-system,"Segoe UI",Roboto,sans-serif;color:var(--nf-ink);max-width:54rem}
.nf-report{--nf-ink:#1c2330;--nf-soft:#5a6475;--nf-line:#d9dee7;--nf-card:#fff;--nf-bad:#b3261e;--nf-good:#1e7a46;--nf-mid:#9a6700}
@media (prefers-color-scheme:dark){.nf-report{--nf-ink:#e8ebf0;--nf-soft:#a5adba;--nf-line:#3a4250;--nf-card:#1d232c;--nf-bad:#ff8a80;--nf-good:#7bd69b;--nf-mid:#f2c14e}}
.nf-head{border:1px solid var(--nf-line);border-left:.5rem solid var(--nf-mid);border-radius:.6rem;padding:1rem 1.2rem;background:var(--nf-card);margin:0 0 1rem}
.nf-head.nf-damaging{border-left-color:var(--nf-bad)}.nf-head.nf-benign{border-left-color:var(--nf-good)}
.nf-head h2{margin:0 0 .3rem;font-size:1.45rem;line-height:1.25}.nf-head p{margin:.2rem 0}
.nf-kicker{font-size:.8rem;letter-spacing:.06em;text-transform:uppercase;color:var(--nf-soft);margin:0 0 .3rem}
.nf-sec{border:1px solid var(--nf-line);border-radius:.6rem;padding:.8rem 1.2rem;background:var(--nf-card);margin:0 0 .8rem}
.nf-sec h3{margin:0 0 .4rem;font-size:1.05rem}.nf-sec p{margin:.2rem 0 .5rem}
.nf-sec table{border-collapse:collapse;width:100%}.nf-sec th,.nf-sec td{text-align:left;vertical-align:top;padding:.3rem 0;border-top:1px solid var(--nf-line)}
.nf-sec th{width:15rem;font-weight:600;color:var(--nf-soft);padding-right:1rem}.nf-sec td{font-variant-numeric:tabular-nums;overflow-wrap:anywhere}
.nf-sec ul,.nf-head ul{margin:.3rem 0 .2rem;padding-left:1.2rem;color:var(--nf-soft)}.nf-sec li,.nf-head li{margin:.15rem 0}
.nf-foot{font-size:.85rem;color:var(--nf-soft);margin:.6rem 0 0}
@media (max-width:40rem){.nf-sec th{width:auto;display:block;padding-bottom:0}.nf-sec td{display:block;border-top:0;padding-top:0}}
"""


def render_html(report, standalone=False):
    e = html.escape
    h = report["headline"]
    out = [f'<article class="nf-report"><section class="nf-head nf-{e(h["tone"])}">',
           '<p class="nf-kicker">Result</p>', f"<h2>{e(h['label'])}</h2>", f"<p>{e(h['plain'])}</p>"]
    if h["notes"]:
        out.append("<ul>" + "".join(f"<li>{e(n)}</li>" for n in h["notes"]) + "</ul>")
    out.append("</section>")
    for s in report["sections"]:
        out.append(f'<section class="nf-sec"><h3>{e(s["title"])}</h3>')
        if s["lead"]:
            out.append(f"<p>{e(s['lead'])}</p>")
        if s["rows"]:
            out.append("<table>" + "".join(f"<tr><th scope=\"row\">{e(str(k))}</th><td>{e(str(v))}</td></tr>" for k, v in s["rows"]) + "</table>")
        if s["notes"]:
            out.append("<ul>" + "".join(f"<li>{e(n)}</li>" for n in s["notes"]) + "</ul>")
        out.append("</section>")
    out.append(f'<p class="nf-foot">{e(report["tool"]["name"])} {e(report["tool"]["version"])}, {e(report["date"])}. '
               f'{e(report["tool"]["note"])} Research use only.</p></article>')
    body = "\n".join(out)
    if not standalone:
        return body
    title = e(f"NF1 variant report: {report['data']['lookup'].get('hgvs_c_clin') or h['label']}")
    return ("<!DOCTYPE html>\n<html lang=\"en\"><head><meta charset=\"utf-8\">"
            "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">"
            f"<title>{title}</title><style>body{{margin:1.5rem;background:#f5f6f8}}"
            "@media (prefers-color-scheme:dark){body{background:#12161c}}" + STYLE + "</style></head><body>\n"
            + body + "\n</body></html>\n")


# ------------------------------------------------------------------------------------------ one call
def report_for_text(text, cache_dir, table=None, offline=False, numbering="clinical", fetch=None):
    """What a person typed -> list of (report or None, message). fetch can be replaced in tests."""
    fetch = fetch or (lambda names: vep_client.fetch(names, cache_dir, offline=offline))
    reader = hgvs_tools.read_variant_name(text, numbering)
    if reader["status"] == "structural":
        return [(build_structural_report(reader), "")]
    if reader["status"] != "ok":
        return [(None, reader["message"])]
    out = []
    for i, note in enumerate(reader["notations"]):
        printed = (reader.get("printed") or [None] * len(reader["notations"]))[i]
        res = resolve.resolve(note, reader["numbering"], fetch, printed=printed, auto_repair=False)
        if res["structural"]:
            shown = dict(reader, notations=[res["used"]],
                         repairs=list(reader.get("repairs", [])) + [text for _, text in res["notes"]])
            out.append((build_structural_report(shown), ""))
            continue
        if res["flat"] is None:
            msg = f"{note}: {explain_lookup_error(res['error'])}"
            if res["suggestions"]:
                msg += " Names that do fit the gene: " + "; ".join(res["suggestions"]) + "."
            out.append((None, msg))
            continue
        flat = res["flat"]
        flat.pop("spelling_note", None)
        shown = dict(reader, numbering=res["numbering"],
                     repairs=list(reader.get("repairs", [])) + [text for _, text in res["notes"]])
        out.append((build_report(flat, shown, table, looked_up_as=res["name"]), ""))
    return out


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description="NF1 variant report (research use)")
    ap.add_argument("variants", nargs="+", help='for example "c.5425C>T"')
    ap.add_argument("--out", default=str(ROOT / "reports"), help="folder for the report files")
    ap.add_argument("--numbering", choices=["clinical", "mane"], default="clinical",
                    help="numbering of a bare c. name: clinical = NM_000267 (default), mane = NM_001042492")
    ap.add_argument("--offline", action="store_true", help="use saved answers only")
    ap.add_argument("--open", action="store_true", help="open the report in the browser (Mac)")
    a = ap.parse_args(argv)
    table = structure_features.load_table()
    out_dir = Path(a.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    status = 0
    # version 0.3 asks for REVEL as well, so its answers are kept apart from the stored version 0.2 answers
    for text in a.variants:
        for rep, msg in report_for_text(text, ROOT / "data" / "cache" / "vep_v03", table, a.offline, a.numbering):
            if rep is None:
                print(f"\n{text}: {msg}")
                status = 1
                continue
            print("\n" + render_text(rep))
            name = rep["data"]["lookup"].get("hgvs_c_clin") or re.sub(r"\W+", "_", text)
            safe = re.sub(r"[^A-Za-z0-9._-]+", "_", "NF1_" + name.replace(">", "-to-").replace("+", "plus"))[:120]
            (out_dir / f"{safe}.json").write_text(json.dumps(rep, indent=1))
            page = out_dir / f"{safe}.html"
            page.write_text(render_html(rep, standalone=True))
            print(f"\nSaved: {page}")
            if a.open:
                import subprocess
                subprocess.run(["open", str(page)], check=False)
    return status


if __name__ == "__main__":
    sys.exit(main())

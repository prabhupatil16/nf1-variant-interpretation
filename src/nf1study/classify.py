"""Rule-based mechanism class for an NF1 variant.

No language model takes part in this step. The class comes only from written rules applied to
tool outputs (Ensembl VEP consequence, AlphaMissense, SpliceAI, gnomAD frequency).
Thresholds are the tools' own published defaults; none was tuned on the known-answer panel.

Version 0.2 (2026-12-06) adds, without changing any class given by version 0.1 to a variant it
already covered:
  START_LOSS, STOP_LOSS, REGULATORY_NOT_ASSESSED   variant types that used to fall into OTHER
  splice_call                                      a second, graded read-out of the splicing score
  flags for exon-edge positions and for stops in the last exon
"""

AM_PATHOGENIC = 0.564     # AlphaMissense: >= this is "likely pathogenic"
AM_BENIGN = 0.34          # AlphaMissense: < this is "likely benign"
SPLICEAI_HIGH = 0.5       # SpliceAI: recommended cut-off (primary analysis)
SPLICEAI_LOW = 0.2        # SpliceAI: high-recall cut-off; also the ClinGen PP3 threshold (Walker 2023)
SPLICEAI_NONE = 0.1       # SpliceAI: at or below this, ClinGen BP4 "no splicing impact" (Walker 2023)
MAX_CREDIBLE_AF = 1e-4    # frequency gate, derivation in STUDY_PLAN.md section 4

TRUNCATING_TERMS = {"stop_gained", "frameshift_variant"}
CANONICAL_TERMS = {"splice_donor_variant", "splice_acceptor_variant"}
SPLICE_REGION_TERMS = {"splice_region_variant", "splice_donor_5th_base_variant",
                       "splice_donor_region_variant", "splice_polypyrimidine_tract_variant"}
INFRAME_TERMS = {"inframe_deletion", "inframe_insertion", "protein_altering_variant"}
REGULATORY_TERMS = {"5_prime_UTR_variant", "3_prime_UTR_variant", "upstream_gene_variant", "downstream_gene_variant"}

BENIGN_CLASSES = {"MISSENSE_TOLERATED", "NO_PREDICTED_EFFECT", "BENIGN_BY_FREQUENCY"}
CATEGORY = {
    "MISSENSE_DAMAGING_GRD": "PATHOGENIC_MISSENSE",
    "MISSENSE_DAMAGING_NONGRD": "PATHOGENIC_MISSENSE",
    "SPLICE_PREDICTED": "PATHOGENIC_SPLICE",
    "SPLICE_CANONICAL": "PATHOGENIC_SPLICE",
    "NULL_TRUNCATING": "PATHOGENIC_NULL",
    "START_LOSS": "PATHOGENIC_NULL",
    "WHOLE_GENE_DELETION": "PATHOGENIC_NULL",
    "MULTI_EXON_CNV": "PATHOGENIC_NULL",
    "INFRAME_INDEL": "NOT_ASSESSED",       # no current tool in the pipeline scores in-frame indels
    "REGULATORY_NOT_ASSESSED": "NOT_ASSESSED",
    "MISSENSE_AMBIGUOUS": "UNCERTAIN",
    "STOP_LOSS": "UNCERTAIN",
    "MISSENSE_TOLERATED": "BENIGN",
    "NO_PREDICTED_EFFECT": "BENIGN",
    "BENIGN_BY_FREQUENCY": "BENIGN",
    "OTHER": "UNCERTAIN",
}


def _f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def max_splice_delta(row):
    vals = [_f(row.get(k)) for k in ("ds_ag", "ds_al", "ds_dg", "ds_dl")]
    vals = [v for v in vals if v is not None]
    return max(vals) if vals else None


def max_population_af(row):
    vals = [_f(row.get(k)) for k in ("gnomad_exome_af", "gnomad_genome_af")]
    vals = [v for v in vals if v is not None]
    return max(vals) if vals else None


def terms(row):
    return set(t for t in (row.get("consequence") or "").split("&") if t)


def in_last_exon(row):
    """True when Ensembl numbers the exon as the last one, for example '57/57'."""
    for key in ("exon_clin", "exon_mane"):
        v = str(row.get(key) or "")
        if "/" in v:
            a, b = v.split("/")[:2]
            a = a.split("-")[-1]
            return a.isdigit() and b.isdigit() and int(a) == int(b)
    return False


def splice_call(row):
    """Graded read-out of the splicing prediction. It does not change the mechanism class.

    canonical      one of the two bases at an exon edge is changed
    predicted      SpliceAI >= 0.5 (primary threshold)
    possible       0.2 <= SpliceAI < 0.5 (ClinGen PP3 range; an RNA study is the way to settle it)
    uninformative  0.1 < SpliceAI < 0.2
    not_predicted  SpliceAI <= 0.1 (ClinGen BP4 range)
    no_score       SpliceAI gave no value
    """
    if terms(row) & CANONICAL_TERMS:
        return "canonical"
    ds = max_splice_delta(row)
    if ds is None:
        return "no_score"
    if ds >= SPLICEAI_HIGH:
        return "predicted"
    if ds >= SPLICEAI_LOW:
        return "possible"
    return "not_predicted" if ds <= SPLICEAI_NONE else "uninformative"


def classify_tools_only(row):
    """Class from consequence + AlphaMissense + SpliceAI, ignoring population frequency."""
    cons = terms(row)
    ds = max_splice_delta(row)
    am = _f(row.get("am_score"))
    flags = []
    grey = ds is not None and SPLICEAI_LOW <= ds < SPLICEAI_HIGH
    if cons & TRUNCATING_TERMS:
        cls = "NULL_TRUNCATING"
        if ds is not None and ds >= SPLICEAI_LOW:
            flags.append("splice_signal_on_truncating_variant")
        if in_last_exon(row):
            flags.append("last_exon_truncation")
    elif cons & CANONICAL_TERMS:
        cls = "SPLICE_CANONICAL"
    elif "start_lost" in cons:
        cls = "START_LOSS"
        flags.append("start_loss_strength_needs_review")
    elif ds is not None and ds >= SPLICEAI_HIGH:
        cls = "SPLICE_PREDICTED"           # overrules a missense / synonymous / intronic label
        if "missense_variant" in cons:
            flags.append("annotated_missense_but_splicing_predicted")
    elif "stop_lost" in cons:
        cls = "STOP_LOSS"
    elif "missense_variant" in cons:
        if am is None:
            cls = "OTHER"; flags.append("missense_without_alphamissense_score")
        elif am >= AM_PATHOGENIC:
            cls = "MISSENSE_DAMAGING_GRD" if str(row.get("in_rasgap_domain")) == "1" else "MISSENSE_DAMAGING_NONGRD"
        elif am < AM_BENIGN:
            cls = "MISSENSE_TOLERATED"
        else:
            cls = "MISSENSE_AMBIGUOUS"
        if grey:
            flags.append("possible_splice_effect")
    elif cons & INFRAME_TERMS:
        cls = "INFRAME_INDEL"
        if grey:
            flags.append("possible_splice_effect")
    elif cons & ({"synonymous_variant", "intron_variant"} | SPLICE_REGION_TERMS):
        cls = "NO_PREDICTED_EFFECT"
        if grey:
            flags.append("possible_splice_effect")
    elif cons & REGULATORY_TERMS:
        cls = "REGULATORY_NOT_ASSESSED"
    else:
        cls = "OTHER"
    if cons & SPLICE_REGION_TERMS and not cons & CANONICAL_TERMS:
        flags.append("exon_edge_position")
    if row.get("scored_on") == "mane":
        flags.append("in_exon_only_in_longer_transcript")
    return cls, flags


def classify(row):
    """Final class: the frequency gate is applied before any tool score."""
    tools_cls, flags = classify_tools_only(row)
    af = max_population_af(row)
    call = splice_call(row)
    if af is not None and af > MAX_CREDIBLE_AF:
        if CATEGORY[tools_cls].startswith("PATHOGENIC"):
            flags = flags + ["tool_called_damaging_but_too_common"]
        return {"class_tools_only": tools_cls, "class_final": "BENIGN_BY_FREQUENCY",
                "flags": ";".join(flags), "splice_call": call}
    return {"class_tools_only": tools_cls, "class_final": tools_cls, "flags": ";".join(flags), "splice_call": call}


def classify_structural(hgvs_c, type_reported=""):
    """Large deletions and duplications, named in words or with unknown breakpoints."""
    s = (hgvs_c or "").lower() + " " + (type_reported or "").lower()
    whole = ("type 1", "type 2", "type 3", "type1", "type2", "type3", "whole", "entire", "complete gene",
             "microdel", "17q11.2", " mb")
    if any(w in s for w in whole):
        return "WHOLE_GENE_DELETION"
    # 'c.(?_-383)_(*3522_?)del': starts before the gene and ends after it. A name that only starts before
    # the gene, such as a duplication of exons 1 to 4 written 'c.(?_-383-1)_(479+1_480-1)dup', is exon-level.
    name = (hgvs_c or "").replace(" ", "")
    if "(?_-" in name and "*" in name and "dup" not in name:
        return "WHOLE_GENE_DELETION"
    return "MULTI_EXON_CNV"

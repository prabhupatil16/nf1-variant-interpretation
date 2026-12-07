"""ACMG/AMP evidence codes that the computed data can support, by the ClinGen NF1 rules.

This is not a classification. A laboratory classifies a variant by adding clinical and laboratory
evidence (de novo status, segregation, RNA studies, phenotype) that no sequence-based tool can see.
This module lists only the codes that follow from the lookups, with the rule behind each one, and
names the codes that still need a person.

Version 0.3 (2026-12-06): the codes follow the ClinGen Neurofibromatosis and Schwannomatosis Expert
Panel specification for NF1, CSpec GN109 version 1.0 (released 19 November 2026), copied from the
registry record (cspec.genome.network, GN109). In short:

  PP3 supporting  splicing: SpliceAI gain >= 0.4 and loss >= 0.4 (donor or acceptor), or any one score >= 0.6
                  missense: REVEL >= 0.641                    (PP3 is used once; never added to PVS1)
  BP4 supporting  splicing: no SpliceAI score >= 0.18; missense also needs REVEL <= 0.248
  BP7 supporting  synonymous, or intronic beyond +7 / -21, with splicing BP4 (conservation is not checked here)
  PM2 supporting  absent from gnomAD
  BS1 strong      allele frequency greater than 0.00002
  BA1 stand-alone allele frequency greater than 0.0002
  PM1 strong      missense or in-frame change at p.844-848, Met1149, Arg1276, Lys1423 or Arg1809, or an
                  in-frame change in the central GAP-related domain (1235-1451) or the SPRED1-binding parts
                  (1170-1218, 1510-1570)
  PM1 moderate    missense in the central GAP-related domain or the SPRED1-binding parts, or an in-frame
                  change elsewhere
  PVS1            very strong for nonsense, frameshift and canonical splice changes expected to cause decay
                  of the message or in-frame loss of a critical exon; moderate for canonical sites of exons
                  17, 51 or 57 and for stops after c.8264 (classic numbering, NM_000267.3)

The panel does not use PS3, BS3 or PM4. AlphaMissense is shown as research context only.

Separate from the codes, the study behind this tool (see README) found that Pangolin at 0.2 recovers
most RNA-proven splicing defects at exon edges that the panel's splicing rule misses, at a false-alarm
rate too high for an evidence code. The tool therefore raises a flag that recommends an RNA study; the
flag never adds points.
"""
import re

from . import classify, rna_flag

RULESET = "ClinGen NF1 expert panel specification CSpec GN109 v1.0 (released 19 November 2026)"

# frequency (CSpec GN109 BA1, BS1, PM2)
BA1_AF = 0.0002
BS1_AF = 0.00002
# computational (CSpec GN109 PP3, BP4)
SPLICE_PAIR = 0.4
SPLICE_ANY = 0.6
SPLICE_BP4 = 0.18
REVEL_PP3 = 0.641
REVEL_BP4 = 0.248
# PVS1 (CSpec GN109)
NMD_LAST_BASE = 8264                 # most 3' position expected to lead to decay of the message (c.8264)
PVS1_MODERATE_EXONS = {17, 51, 57}
CRITICAL_EXONS = {2, 3, 9, 10, 11, 12, 13, 14, 20, 21, 23, 24, 25, 28, 31, 33, 34, 35, 40, 45, 46, 48}
# PM1 (CSpec GN109), classic protein numbering (NM_000267.3)
PM1_STRONG_RESIDUES = set(range(844, 849)) | {1149, 1276, 1423, 1809}
PM1_DOMAINS = ((1235, 1451, "central GAP-related domain"), (1170, 1218, "SPRED1-binding part"),
               (1510, 1570, "SPRED1-binding part"))

# research context only (Bergquist et al. 2025, Table 1); not used as a code by the NF1 panel
AM_BP4_MODERATE = 0.099
AM_BP4_SUPPORTING = 0.169
AM_PP3_SUPPORTING = 0.792
AM_PP3_MODERATE = 0.906
AM_PP3_STRONG = 0.990

POINTS = {"supporting": 1, "moderate": 2, "strong": 4, "very strong": 8}
ORDER = ["supporting", "moderate", "strong", "very strong"]

NEEDS_A_PERSON = [
    ("PS2 / PM6", "whether the change is new in the patient (de novo), with or without parental testing"),
    ("PVS1_RNA / BP7_RNA", "an RNA study of this change (the NF1 panel uses RNA results through these codes)"),
    ("PS4", "how often the change is seen in affected people compared with controls"),
    ("PP1 / BS4", "whether the change tracks with NF1 in the family"),
    ("PP4", "how specific the patient's findings are for NF1"),
    ("BS2", "whether the change is seen in healthy adults (points per the NF1 panel)"),
    ("PS1 / PM5", "whether the same or another amino acid change at this position is already classified"),
]


def alphamissense_strength(am):
    """(direction, strength) of an AlphaMissense score in the Bergquist 2025 bands. Context only."""
    if am is None:
        return None, None
    if am >= AM_PP3_STRONG:
        return "PP3", "strong"
    if am >= AM_PP3_MODERATE:
        return "PP3", "moderate"
    if am >= AM_PP3_SUPPORTING:
        return "PP3", "supporting"
    if am <= AM_BP4_MODERATE:
        return "BP4", "moderate"
    if am <= AM_BP4_SUPPORTING:
        return "BP4", "supporting"
    return None, None


def intron_offset(hgvs_c):
    """'c.5749+332A>G' -> 332, 'c.61-7486G>T' -> -7486, exonic -> None."""
    m = re.match(r"c\.[-*]?\d+([+-]\d+)", hgvs_c or "")
    return int(m.group(1)) if m else None


def coding_position(hgvs_c):
    """'c.8265C>T' -> 8265; intronic or untranslated names -> None."""
    name = hgvs_c or ""
    if re.match(r"c\.\d+[+-]\d", name):
        return None
    m = re.match(r"c\.(\d+)", name)
    return int(m.group(1)) if m else None


def splice_code(row):
    """'PP3', 'BP4', 'no_code' or None (no SpliceAI score), by the NF1 panel's SpliceAI rule."""
    v = {k: classify._f(row.get(k)) for k in ("ds_ag", "ds_al", "ds_dg", "ds_dl")}
    if all(x is None for x in v.values()):
        return None
    ag, al, dg, dl = (v[k] or 0.0 for k in ("ds_ag", "ds_al", "ds_dg", "ds_dl"))
    mx = max(ag, al, dg, dl)
    if (max(ag, dg) >= SPLICE_PAIR and max(al, dl) >= SPLICE_PAIR) or mx >= SPLICE_ANY:
        return "PP3"
    return "BP4" if mx < SPLICE_BP4 else "no_code"


def revel_code(row):
    s = classify._f(row.get("revel"))
    if s is None:
        return None
    return "PP3" if s >= REVEL_PP3 else ("BP4" if s <= REVEL_BP4 else "no_code")


def _exon_of_canonical(row):
    """Exon whose edge a canonical splice change hits: donor in intron N -> exon N, acceptor -> exon N+1."""
    intron = str(row.get("intron_clin") or "")
    if "/" not in intron or not intron.split("/")[0].isdigit():
        return None
    n = int(intron.split("/")[0])
    cons = classify.terms(row)
    if "splice_donor_variant" in cons:
        return n
    if "splice_acceptor_variant" in cons:
        return n + 1
    return None


def _exon_in_frame(k):
    from . import exon_boundaries as eb
    if k is None or k < 2 or k > len(eb.LAST_BASES):
        return None
    return (eb.LAST_BASES[k - 1] - eb.FIRST_BASES[k - 2] + 1) % 3 == 0


def pm1(row, tools_cls):
    """(strength, basis) for PM1, or (None, '')."""
    cons = classify.terms(row)
    pos = row.get("protein_pos_clin")
    if not str(pos).isdigit():
        return None, ""
    p = int(pos)
    domain = next((name for a, b, name in PM1_DOMAINS if a <= p <= b), None)
    if "missense_variant" in cons:
        if p in PM1_STRONG_RESIDUES:
            return "strong", f"residue {p} is one of the NF1 panel's high genotype-phenotype residues"
        if domain:
            return "moderate", f"residue {p} lies in the {domain}"
    elif tools_cls == "INFRAME_INDEL":
        if p in PM1_STRONG_RESIDUES or domain:
            return "strong", f"in-frame change at residue {p}" + (f", in the {domain}" if domain else "")
        return "moderate", f"in-frame change at residue {p}, outside the central GAP-related domain and SPRED1-binding parts"
    return None, ""


def evidence_codes(row, cls=None, pangolin_table=None):
    """row: the flat lookup row. Returns {'codes', 'points_min', 'points_max', 'stand_alone_benign', 'rna_flag', 'ruleset'}.

    Each code is {'code', 'strength', 'direction', 'basis'}; strength 'review' means a person must choose
    within the range the rules allow; such a code carries that range of points.
    """
    cls = cls or classify.classify(row)
    tools_cls = cls["class_tools_only"]
    cons = classify.terms(row)
    af = classify.max_population_af(row)
    codes = []

    def add(code, strength, direction, basis, review_range=None):
        c = {"code": code, "strength": strength, "direction": direction, "basis": basis}
        if review_range:
            c["points_range"] = list(review_range)
        codes.append(c)

    # ---- population frequency (only when a lookup was made; large deletions are not looked up)
    looked_up = bool(row.get("alleles") or row.get("consequence"))
    if looked_up:
        if af is not None and af > BA1_AF:
            add("BA1", "stand-alone", "benign", f"allele frequency {af:.3g} in gnomAD is greater than {BA1_AF:g}")
        elif af is not None and af > BS1_AF:
            add("BS1", "strong", "benign", f"allele frequency {af:.3g} in gnomAD is greater than {BS1_AF:g}")
        elif af is None or af == 0:
            add("PM2", "supporting", "pathogenic", "absent from gnomAD")

    # ---- loss of function (PVS1, NF1 panel rules)
    pvs1 = True
    cpos = coding_position(row.get("hgvs_c_clin"))
    if tools_cls == "NULL_TRUNCATING":
        if cpos is not None and cpos > NMD_LAST_BASE:
            add("PVS1", "moderate", "pathogenic", f"stop or frameshift after c.{NMD_LAST_BASE}: the message is not expected to decay")
        elif cpos is None:
            add("PVS1", "review", "pathogenic", "nonsense or frameshift change; position could not be read", (2, 8))
        else:
            add("PVS1", "very strong", "pathogenic", f"nonsense or frameshift change before c.{NMD_LAST_BASE + 1}, expected to remove the protein")
    elif tools_cls == "SPLICE_CANONICAL":
        k = _exon_of_canonical(row)
        frame = _exon_in_frame(k)
        if k in PVS1_MODERATE_EXONS:
            add("PVS1", "moderate", "pathogenic", f"canonical splice site of exon {k} (the NF1 panel gives moderate for exons 17, 51 and 57)")
        elif frame is False:
            add("PVS1", "very strong", "pathogenic", f"canonical splice site of exon {k}: skipping it shifts the reading frame")
        elif k in CRITICAL_EXONS:
            add("PVS1", "very strong", "pathogenic", f"canonical splice site of exon {k}, an exon critical to protein function")
        else:
            add("PVS1", "review", "pathogenic", "canonical splice site: strength depends on the exon and the reading frame", (2, 8))
    elif tools_cls == "START_LOSS":
        add("PVS1", "review", "pathogenic", "start codon lost: strength by the PVS1 decision tree", (1, 2))
    elif tools_cls == "WHOLE_GENE_DELETION":
        add("PVS1", "very strong", "pathogenic", "deletion of the whole gene")
    elif tools_cls == "MULTI_EXON_CNV":
        add("PVS1", "review", "pathogenic", "exon-level change: strength depends on the reading frame and the exons involved", (2, 8))
    else:
        pvs1 = False

    # ---- hotspots and domains (PM1)
    strength, basis = pm1(row, tools_cls)
    if strength:
        add("PM1", strength, "pathogenic", basis)

    # ---- computational evidence (PP3 once; never added to PVS1)
    sc = splice_code(row)
    mc = revel_code(row) if "missense_variant" in cons else None
    ds = classify.max_splice_delta(row)
    if not pvs1:
        if sc == "PP3" or mc == "PP3":
            why = []
            if mc == "PP3":
                why.append(f"REVEL {classify._f(row.get('revel')):.3f} (>= {REVEL_PP3})")
            if sc == "PP3":
                why.append(f"SpliceAI {ds:.2f} meets the NF1 panel's splicing rule")
            add("PP3", "supporting", "pathogenic", " and ".join(why))
        elif "missense_variant" in cons:
            if mc == "BP4" and sc == "BP4":
                add("BP4", "supporting", "benign",
                    f"REVEL {classify._f(row.get('revel')):.3f} (<= {REVEL_BP4}) and no SpliceAI score of {SPLICE_BP4} or more")
        elif sc == "BP4" and cons & ({"synonymous_variant", "intron_variant"} | classify.SPLICE_REGION_TERMS):
            add("BP4", "supporting", "benign", f"no SpliceAI score of {SPLICE_BP4} or more")
            off = intron_offset(row.get("hgvs_c_clin"))
            deep = off is not None and (off > 7 or off < -21)
            if "synonymous_variant" in cons or deep:
                add("BP7", "supporting", "benign",
                    ("synonymous change" if off is None else "intronic change beyond +7 / -21")
                    + " with no predicted splicing effect (conservation not checked by this tool)")

    flag = rna_flag.assess(row, sc, pvs1, pangolin_table)

    lo = hi = 0
    for c in codes:
        sign = 1 if c["direction"] == "pathogenic" else -1
        if c["strength"] in POINTS:
            lo += sign * POINTS[c["strength"]]
            hi += sign * POINTS[c["strength"]]
        elif "points_range" in c:                    # under review: the range the rules allow
            lo += c["points_range"][0]
            hi += c["points_range"][1]
    return {"codes": codes, "points_min": lo, "points_max": hi, "ruleset": RULESET,
            "stand_alone_benign": any(c["code"] == "BA1" for c in codes), "rna_flag": flag,
            "splice_code": sc, "revel_code": mc}

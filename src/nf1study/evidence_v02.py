"""FROZEN COPY of the version 0.2 rules, kept so that analyses run with them (patient cohorts, saturation)
reproduce exactly. The tool itself uses evidence.py (version 0.3, ClinGen NF1 panel rules).

ACMG/AMP evidence codes that the computed data can support.

This is not a classification. A laboratory classifies a variant by adding clinical and laboratory
evidence (de novo status, segregation, RNA or functional studies, phenotype) that no sequence-based
tool can see. This module only lists the codes that follow from the lookups, with the published
threshold behind each one, and names the codes that still need a person.

Sources for the thresholds (general ClinGen recommendations; none was fitted to NF1 data here):
  Richards et al. 2015, Genet Med 17:405      the ACMG/AMP framework
  Abou Tayoun et al. 2018, Hum Mutat 39:1517  PVS1 decision tree
  ClinGen SVI, 2020                           PM2 applied at supporting strength
  Tavtigian et al. 2020, Hum Mutat 41:1734    points: supporting 1, moderate 2, strong 4, very strong 8
  Walker et al. 2023, Am J Hum Genet 110:1046 (PMID 37352859)
                                              SpliceAI >= 0.2 -> PP3, <= 0.1 -> BP4, in between nothing;
                                              BP7 for silent and deep intronic changes with BP4;
                                              canonical sites go through PVS1; PP3 is not added to PVS1
  Bergquist et al. 2025, Genet Med 27:101402 (doi 10.1016/j.gim.2025.101402), Table 1, AlphaMissense:
                                              BP4 moderate <= 0.099, BP4 supporting 0.100-0.169,
                                              no code 0.170-0.791, PP3 supporting 0.792-0.905,
                                              PP3 moderate 0.906-0.989, PP3 strong >= 0.990

NF1-specific rules are being written by the International NF-SWN Genes Variant Curation Expert Panel
(ClinGen). When they are released they take precedence over the general rules used here.
"""
import re

from . import classify

BA1_AF = 0.05            # stand-alone benign: more common than 5% (Richards 2015)
PM2_AF = 1e-5            # "absent or extremely rare": tool default, to be replaced by the NF1 panel's value
AM_BP4_MODERATE = 0.099
AM_BP4_SUPPORTING = 0.169
AM_PP3_SUPPORTING = 0.792
AM_PP3_MODERATE = 0.906
AM_PP3_STRONG = 0.990
POINTS = {"supporting": 1, "moderate": 2, "strong": 4, "very strong": 8}
ORDER = ["supporting", "moderate", "strong", "very strong"]

NEEDS_A_PERSON = [
    ("PS2 / PM6", "whether the change is new in the patient (de novo), with or without parental testing"),
    ("PS3 / BS3", "an RNA or functional study of this change"),
    ("PS4", "how often the change is seen in affected people compared with controls"),
    ("PP1 / BS4", "whether the change tracks with NF1 in the family"),
    ("PP4", "how specific the patient's findings are for NF1"),
    ("PS1 / PM5", "whether the same or another amino acid change at this position is already classified"),
    ("PM1", "hotspot or critical domain: waits for the NF1-specific rules"),
]


def alphamissense_strength(am):
    """(code, strength) for an AlphaMissense score, or (None, None) in the no-code range."""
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


def evidence_codes(row, cls=None):
    """row: the flat lookup row. Returns {'codes': [...], 'points_min', 'points_max', 'stand_alone_benign'}.

    Each code is {'code', 'strength', 'direction', 'basis'}; strength 'review' means the decision tree
    needs a person; such a code carries the range of points the tree allows.
    """
    cls = cls or classify.classify(row)
    tools_cls = cls["class_tools_only"]
    flags = set(filter(None, (cls.get("flags") or "").split(";")))
    cons = classify.terms(row)
    af = classify.max_population_af(row)
    ds = classify.max_splice_delta(row)
    am = classify._f(row.get("am_score"))
    codes = []

    def add(code, strength, direction, basis, review_range=None):
        c = {"code": code, "strength": strength, "direction": direction, "basis": basis}
        if review_range:
            c["points_range"] = list(review_range)
        codes.append(c)

    # ---- population frequency (only when a lookup was made; large deletions are not looked up)
    looked_up = bool(row.get("alleles") or row.get("consequence"))
    if not looked_up:
        pass
    elif af is not None and af > BA1_AF:
        add("BA1", "stand-alone", "benign", f"allele frequency {af:.3g} in gnomAD is above {BA1_AF}")
    elif af is not None and af > classify.MAX_CREDIBLE_AF:
        add("BS1", "strong", "benign",
            f"allele frequency {af:.3g} in gnomAD is above the highest frequency compatible with NF1 ({classify.MAX_CREDIBLE_AF:g})")
    elif af is None:
        add("PM2", "supporting", "pathogenic", "not found in gnomAD")
    elif af <= PM2_AF:
        add("PM2", "supporting", "pathogenic", f"allele frequency {af:.3g} in gnomAD is at or below {PM2_AF:g}")

    # ---- loss of function (NF1 disease arises through loss of function)
    pvs1 = True
    if tools_cls == "NULL_TRUNCATING" and "last_exon_truncation" in flags:
        add("PVS1", "review", "pathogenic",
            "stop in the last exon: the message may escape decay; strong or moderate by the PVS1 decision tree", (2, 4))
    elif tools_cls == "NULL_TRUNCATING":
        add("PVS1", "very strong", "pathogenic", "nonsense or frameshift change expected to remove the protein")
    elif tools_cls == "SPLICE_CANONICAL":
        add("PVS1", "review", "pathogenic",
            "canonical splice site: strength depends on whether the exon loss shifts the reading frame (PVS1 decision tree)", (2, 8))
    elif tools_cls == "START_LOSS":
        add("PVS1", "review", "pathogenic", "start codon lost: moderate or supporting by the PVS1 decision tree", (1, 2))
    elif tools_cls == "WHOLE_GENE_DELETION":
        add("PVS1", "very strong", "pathogenic", "deletion of the whole gene")
    elif tools_cls == "MULTI_EXON_CNV":
        add("PVS1", "review", "pathogenic", "exon-level change: strength depends on the reading frame and the exons involved", (2, 8))
    else:
        pvs1 = False

    # ---- computational evidence (never added to PVS1)
    if not pvs1:
        splice_pp3 = ds is not None and ds >= classify.SPLICEAI_LOW
        splice_bp4 = ds is not None and ds <= classify.SPLICEAI_NONE
        if "missense_variant" in cons:
            code, strength = alphamissense_strength(am)
            if code == "PP3" or splice_pp3:
                why = []
                if code == "PP3":
                    why.append(f"AlphaMissense {am:.3f}")
                else:
                    strength = "supporting"
                if splice_pp3:
                    why.append(f"SpliceAI {ds:.2f}")
                add("PP3", strength, "pathogenic", " and ".join(why))
            elif code == "BP4" and splice_bp4:
                add("BP4", strength, "benign", f"AlphaMissense {am:.3f} and SpliceAI {ds:.2f}")
        else:
            if splice_pp3:
                add("PP3", "supporting", "pathogenic", f"SpliceAI {ds:.2f} predicts a splicing change")
            elif splice_bp4 and cons & ({"synonymous_variant", "intron_variant"} | classify.SPLICE_REGION_TERMS):
                add("BP4", "supporting", "benign", f"SpliceAI {ds:.2f}: no splicing change predicted")
                off = intron_offset(row.get("hgvs_c_clin"))
                edge = bool(cons & classify.SPLICE_REGION_TERMS)
                deep = off is not None and (off >= 7 or off <= -21)
                if not edge and ("synonymous_variant" in cons or deep):
                    add("BP7", "supporting", "benign",
                        "silent change away from the exon edge" if off is None else "intronic change at or beyond +7 / -21")
        if tools_cls == "INFRAME_INDEL":
            add("PM4", "moderate", "pathogenic", "protein length changes without a frameshift (check that the region is not a repeat)")
        if tools_cls == "STOP_LOSS":
            add("PM4", "moderate", "pathogenic", "stop codon lost: the protein is extended")

    lo = hi = 0
    for c in codes:
        sign = 1 if c["direction"] == "pathogenic" else -1
        if c["strength"] in POINTS:
            lo += sign * POINTS[c["strength"]]
            hi += sign * POINTS[c["strength"]]
        elif "points_range" in c:                    # under review: the range the decision tree allows
            lo += c["points_range"][0]
            hi += c["points_range"][1]
    return {"codes": codes, "points_min": lo, "points_max": hi,
            "stand_alone_benign": any(c["code"] == "BA1" for c in codes)}

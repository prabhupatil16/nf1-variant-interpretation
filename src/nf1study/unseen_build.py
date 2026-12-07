"""Unseen test (plan: PLAN_UNSEEN_TEST.md): build the variant list from the two ClinVar arms, apply the
exclusions, assign each variant to the splicing or protein test, attach the protein context.
No internet needed.   Run: python -m nf1study.unseen_build

Writes data/unseen/:
  unseen_variants.csv        every variant of both arms, with exclusion reason and test membership
  unseen_vcf_style.csv       splicing-test variants for AlphaGenome (chr17, 1-based)
  exon_edge_for_pangolin.csv splicing-test variants at exon edges (Pangolin, MaxEntScan)
  missense_for_foldx.csv     protein-test variants (FoldX)
  build_summary.json         counts
"""
import csv
import json
import re
import sys
from pathlib import Path

from . import analyze_splicing_sets as A
from . import structure_features as SF

ROOT = Path(__file__).resolve().parents[2]
UNSEEN = ROOT / "data" / "unseen"
BENIGN = ROOT / "data" / "panel" / "benign_controls_NF1.csv"
PATHOGENIC = UNSEEN / "clinvar_pathogenic_NF1.csv"
THERMO = ROOT / "data" / "stability" / "thermompnn_7PGR_full_chain.csv"
PARTNER = ROOT / "src" / "nf1study" / "resources" / "partner_context.csv"
SPLICE_SET = ROOT / "data" / "splice_compare" / "variants_for_predictors.csv"
EXTRACTED = ROOT / "data" / "extracted"
EXCLUDE_TABLES = ["paterra2022_table3_families.csv", "paterra2022_table4_snf.csv", "paterra2022_table5_classical.csv",
                  "function_thomas2012.csv", "function_long2022.csv", "function_douben2023.csv",
                  "douben2023full_nf1.csv", "douben2023full_nf1_splicing.csv", "valero2011_tables.csv",
                  "morbidoni2021_minigene.csv", "napolitano2022_table1.csv", "spliceai2021_variants.csv"]
SPLICEAI_PROTEIN_CUT = 0.5
AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H",
       "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
       "Tyr": "Y", "Val": "V"}


def read(p):
    with open(p, newline="") as f:
        return list(csv.DictReader(f))


def c_norm(s):
    return re.sub(r"\s+", "", s or "")


def p_norm(s):
    s = re.sub(r"\s+", "", s or "").replace("(", "").replace(")", "")
    return s if s.startswith("p.") and len(s) > 2 else ""


def mane_of(classic):
    """Classic (NM_000267) residue -> MANE (NM_001042492) residue: +21 from 1371 (the extra 63-base exon)."""
    return classic + 21 if classic >= 1371 else classic


def parse_missense(p):
    m = re.fullmatch(r"p\.\(?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)?", c_norm(p))
    if not m or m.group(1) not in AA3 or m.group(3) not in AA3:
        return None
    return AA3[m.group(1)], int(m.group(2)), AA3[m.group(3)]


def snv(name):
    m = re.fullmatch(r"(\w+):g\.(\d+)([ACGT])>([ACGT])", name)
    return (int(m.group(2)), m.group(3), m.group(4)) if m else None


def exclusion_sets():
    dna, prot, genomic, sources = set(), set(), set(), {}
    for r in read(ROOT / "data" / "panel" / "splicing_answer_key_sets.csv"):
        for t in [r.get("dna_change")] + (r.get("tidy_names") or "").split(";"):
            if c_norm(t):
                dna.add(c_norm(t))
    for name in EXCLUDE_TABLES:
        p = EXTRACTED / name
        if not p.exists():
            continue
        for r in read(p):
            if c_norm(r.get("dna_change")):
                dna.add(c_norm(r.get("dna_change")))
            if p_norm(r.get("protein_change")):
                prot.add(p_norm(r.get("protein_change")))
    for r in read(ROOT / "data" / "panel" / "known_answer_panel.csv"):
        if c_norm(r.get("variant_clin")):
            dna.add(c_norm(r.get("variant_clin")))
    for r in read(ROOT / "data" / "panel" / "vep_lookups_2026-12-05.csv"):
        if c_norm(r.get("hgvs_c_clin")):
            dna.add(c_norm(r.get("hgvs_c_clin")))
        if p_norm(r.get("hgvs_p_clin")):
            prot.add(p_norm(r.get("hgvs_p_clin")))
    fs = json.loads((ROOT / "data" / "scored" / "function_summary.json").read_text())["protein_check"]
    for u in fs["used"] + sum((fs["listed"][k] for k in fs["listed"]), []):
        if c_norm(u.get("variant")):
            dna.add(c_norm(u.get("variant")))
        if p_norm(u.get("protein")):
            prot.add(p_norm(u.get("protein")))
    if SPLICE_SET.exists():
        for r in read(SPLICE_SET):
            a, b = (r["alleles"].split("/") + [""])[:2]
            if len(a) == 1 and len(b) == 1 and a != "-" and b != "-" and r["start"] == r["end"]:
                genomic.add(f"17:g.{r['start']}{a}>{b}")
    dna.discard(""); prot.discard("")
    return dna, prot, genomic


def thermo_table():
    out = {}
    if THERMO.exists():
        for r in read(THERMO):
            out[(int(r["position_index"]) + 4, r["mutation"])] = float(r["ddG_pred"])
    return out


def build():
    arms = [("benign", [r for r in read(BENIGN) if "clinvar_benign" in r["sources"].split("|")])]
    if PATHOGENIC.exists():
        arms.append(("pathogenic", read(PATHOGENIC)))
    dna, prot, genomic = exclusion_sets()
    partner = {int(r["classic_residue"]): r for r in read(PARTNER) if r["classic_residue"]}
    table = SF.load_table()
    thermo = thermo_table()
    rows = []
    for arm, src in arms:
        for r in src:
            name, hc, hp = r["name"], c_norm(r["hgvs_c"]), c_norm(r["hgvs_p"])
            pos_type = A.position_type({"consequence": r["consequence"]})
            mis = parse_missense(hp) if r["kind"] == "missense" else None
            reason = ""
            if name in genomic:
                reason = "in a splicing answer key (genome position)"
            elif hc in dna:
                reason = "in an answer key, function table or panel (DNA name)"
            elif mis and p_norm(hp) in prot:
                reason = "same amino-acid change as a function-table or panel variant"
            try:
                ds = float(r["spliceai_max"]) if r["spliceai_max"] != "" else None
            except ValueError:
                ds = None
            splicing_test = int(not reason and r["kind"] in ("intronic", "synonymous") and pos_type != "canonical")
            protein_test = int(not reason and r["kind"] == "missense" and pos_type not in ("exon_edge", "canonical")
                               and (ds is None or ds < SPLICEAI_PROTEIN_CUT))
            out = {"arm": arm, "name": name, "hgvs_c": r["hgvs_c"], "hgvs_p": r["hgvs_p"], "consequence": r["consequence"],
                   "kind": r["kind"], "position": pos_type, "gnomad_af": r["gnomad_af"], "rarer_than_gate": r["rarer_than_gate"],
                   "clinvar": r["clinvar_this_allele"], "am_score": r["am_score"], "spliceai_stored": r["spliceai_max"],
                   "excluded": reason, "splicing_test": splicing_test, "protein_test": protein_test,
                   "classic_residue": "", "mane_residue": "", "ref_aa": "", "alt_aa": "", "ref_matches_7PGR": "",
                   "flags": "", "touches_ras": "", "touches_spred1": "", "lipid_landmark": "", "thermompnn": ""}
            if mis:
                ref, cpos, alt = mis
                mpos = mane_of(cpos)
                d = SF.describe(mpos, ref, alt, table)
                p = partner.get(cpos, {})
                th = thermo.get((mpos, alt)) if d["resolved"] and d["reference_matches"] else None
                out.update(classic_residue=cpos, mane_residue=mpos, ref_aa=ref, alt_aa=alt,
                           ref_matches_7PGR="" if d["reference_matches"] is None else int(d["reference_matches"]),
                           flags=";".join(d["flags"]), touches_ras=int(p.get("ras_status") == "contact"),
                           touches_spred1=int(p.get("spred1_status") == "contact"), lipid_landmark=int(p.get("lipid_landmark") == "1"),
                           thermompnn="" if th is None else th)
            rows.append(out)
    return rows, [a for a, _ in arms]


def main():
    UNSEEN.mkdir(parents=True, exist_ok=True)
    rows, arms = build()
    with open(UNSEEN / "unseen_variants.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    sp = [r for r in rows if r["splicing_test"]]
    with open(UNSEEN / "unseen_vcf_style.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["variant", "chrom", "pos", "ref", "alt", "note"])
        for r in sp:
            s = snv(r["name"])
            w.writerow([r["name"], "chr17", s[0], s[1], s[2], ""] if s else [r["name"], "", "", "", "", "not a single-letter name"])
    with open(UNSEEN / "exon_edge_for_pangolin.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["variant", "chrom", "start", "end", "alleles", "position", "arm"])
        for r in sp:
            s = snv(r["name"])
            if s and r["position"] == "exon_edge":
                w.writerow([r["name"], "17", s[0], s[0], f"{s[1]}/{s[2]}", r["position"], r["arm"]])
    with open(UNSEEN / "missense_for_foldx.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["name", "arm", "hgvs_p", "classic_residue", "mane_residue", "ref_aa", "alt_aa"])
        for r in rows:
            if r["protein_test"] and r["classic_residue"] != "":
                w.writerow([r["name"], r["arm"], r["hgvs_p"], r["classic_residue"], r["mane_residue"], r["ref_aa"], r["alt_aa"]])
    count = {}
    for r in rows:
        k = f"{r['arm']}|{'excluded' if r['excluded'] else 'kept'}|{r['kind']}|{r['position']}"
        count[k] = count.get(k, 0) + 1
    summary = {"arms": arms,
               "splicing_test": {a: sum(1 for r in sp if r["arm"] == a) for a in arms},
               "splicing_test_exon_edge": {a: sum(1 for r in sp if r["arm"] == a and r["position"] == "exon_edge") for a in arms},
               "protein_test": {a: sum(1 for r in rows if r["protein_test"] and r["arm"] == a) for a in arms},
               "excluded": {a: sum(1 for r in rows if r["excluded"] and r["arm"] == a) for a in arms},
               "missense_reference_mismatch_7PGR": sum(1 for r in rows if r["ref_matches_7PGR"] == 0),
               "by_arm_status_kind_position": dict(sorted(count.items()))}
    (UNSEEN / "build_summary.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps({k: v for k, v in summary.items() if k != "by_arm_status_kind_position"}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())

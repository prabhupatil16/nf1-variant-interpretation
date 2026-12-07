"""Build the time-travel sets (PLAN_TIME_TRAVEL.md). Writes tt_set.csv, tt_to_score.csv, tt_build.txt."""
import csv, json, re, sys, collections
sys.path.insert(0, "/home/claude/nf1/edgefa")
csv.field_size_limit(10 ** 8)
from build_edge import gclass, REF  # noqa: E402  (build_edge runs main() on import; guarded below)

U = "/mnt/user-data/uploads/NF reasearch with calude. /nf1-variant-study/data/sources/clinvar_archive/"
X = json.load(open("/home/claude/nf1/twoofthree/exclusions_for_two_of_three.json"))
EXG, EXN = set(X["genomic"]), set(X["dna"])
P = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
B = {"Benign", "Likely benign", "Benign/Likely benign"}


def load(f):
    out = {}
    for r in csv.DictReader(open(U + f), delimiter="\t"):
        if r["GeneSymbol"] != "NF1" or r["Assembly"] != "GRCh38" or r["Type"] != "single nucleotide variant":
            continue
        out[r["VariationID"]] = r
    return out


def classic_name(name):
    m = re.search(r"(NM_\d+\.\d+)\(NF1\):(c\.[^ ]+)", name)
    if not m:
        return None
    tx, c = m.groups()
    if tx.startswith("NM_000267"):
        return c
    if tx.startswith("NM_001042492"):
        def sh(x):
            v = int(x)
            return None if 4111 <= v <= 4173 else str(v - 63 if v > 4173 else v)
        mm = re.fullmatch(r"c\.(-?\d+)(.*)", c)
        if not mm or mm.group(1).startswith("-"):
            return c
        b = sh(mm.group(1))
        return None if b is None else f"c.{b}{mm.group(2)}"
    return None


def kind(name):
    m = re.search(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|=|Ter|\*)\)", name)
    if not m:
        return "noncoding_or_other"
    a, _, b = m.groups()
    if b in ("=",) or a == b:
        return "synonymous"
    if b in ("Ter", "*"):
        return "nonsense"
    return "missense"


def main():
    cur = load("NF1_SPRED1_variant_summary_2026-12.tsv")
    rows = []
    for win, f in (("2022-01", "NF1_SPRED1_variant_summary_2022-01.tsv"), ("2024-01", "NF1_SPRED1_variant_summary_2024-01.tsv")):
        old = load(f)
        for vid, r in old.items():
            if r["ClinicalSignificance"] != "Uncertain significance":
                continue
            c = cur.get(vid)
            now = c["ClinicalSignificance"] if c else "not in current file"
            outcome = "pathogenic" if now in P else ("benign" if now in B else "unresolved")
            pos, ref, alt = int(r["PositionVCF"]), r["ReferenceAlleleVCF"], r["AlternateAlleleVCF"]
            key = f"17:g.{pos}{ref}>{alt}"
            cn = classic_name(r["Name"])
            utr = bool(re.search(r":c\.[-*]", r["Name"]))
            cl = gclass(pos)
            if utr and cl in ("mid_exon", "exon_edge"):
                cl = "other"
            ok = REF.get(pos, pos) == ref
            status = ("excluded: reference mismatch" if not ok else
                      "excluded: in rule-choosing set" if (key in EXG or (cn and cn in EXN)) else "eligible")
            rows.append(dict(window=win, variation_id=vid, name=r["Name"], classic=cn or "", genomic=key, start=pos, end=pos,
                             alleles=f"{ref}/{alt}", kind=kind(r["Name"]), position=cl, then=r["ClinicalSignificance"], now=now,
                             outcome=outcome, now_review=c["ReviewStatus"] if c else "", status=status))
    cols = list(rows[0])
    with open("tt_set.csv", "w", newline="") as f:
        w = csv.DictWriter(f, cols); w.writeheader(); w.writerows(rows)
    need = {}
    for r in rows:
        if r["status"] == "eligible" and r["outcome"] != "unresolved" and r["position"] != "canonical":
            need[r["genomic"]] = r
    with open("tt_to_score.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["variant", "chrom", "start", "end", "alleles"])
        for k, r in need.items():
            w.writerow([k, 17, r["start"], r["end"], r["alleles"]])
    with open("tt_build.txt", "w") as f:
        for win in ("2022-01", "2024-01"):
            s = [r for r in rows if r["window"] == win]
            f.write(f"{win}: VUS single-letter changes {len(s)}\n")
            f.write("  status x outcome: " + str(collections.Counter((r["status"], r["outcome"]) for r in s)) + "\n")
            e = [r for r in s if r["status"] == "eligible" and r["outcome"] != "unresolved"]
            f.write("  eligible resolved by kind/outcome: " + str(collections.Counter((r["kind"], r["outcome"]) for r in e)) + "\n")
            f.write("  eligible resolved by position/outcome: " + str(collections.Counter((r["position"], r["outcome"]) for r in e)) + "\n")
        f.write(f"unique variants to score: {len(need)}\n")
    print(open("tt_build.txt").read())


main()

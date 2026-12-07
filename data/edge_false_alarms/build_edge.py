"""Build the SpliceVarDB and gnomAD sets for PLAN_EDGE_FALSE_ALARMS.md.
Genomic position -> position class on the classic 57-exon structure (cmap.Classic), checked
against the c.-name route on the Evans/AGEZ sets. Score columns in the gnomAD export are not read.
Writes svdb_set.csv, gnomad_set.csv, *_to_score.csv, build_check.txt."""
import csv, json, sys, collections
sys.path.insert(0, "/home/claude/nf1/twoofthree")
from cmap import Classic, SEVERITY
sys.path.insert(0, "/home/claude/nf1/splice_compare")
from score_splice_predictors import Ref

C = Classic(31095310)
EX = C.ex
REF = Ref("/home/claude/nf1/splice_compare/chr17.fa")
X = json.load(open("/home/claude/nf1/twoofthree/exclusions_for_two_of_three.json"))
EXCL_G, CV_G = set(X["genomic"]), set(X["clinvar_test_genomic"])


def gclass(g):
    for i, (s, e) in enumerate(EX):
        if s <= g <= e:
            if (i > 0 and g - s <= 2) or (i < len(EX) - 1 and e - g <= 2):
                return "exon_edge"
            return "mid_exon"
        if i < len(EX) - 1 and e < g < EX[i + 1][0]:
            d, a = g - e, EX[i + 1][0] - g
            off = d if d <= a else -a
            if abs(off) <= 2:
                return "canonical"
            if (off > 0 and off <= 8) or (off < 0 and -off <= 17):
                return "exon_edge"
            return "deep_intron"
    return "other"


def vcf_to_ens(pos, ref, alt):
    if len(ref) == 1 and len(alt) == 1:
        return pos, pos, f"{ref}/{alt}", [pos]
    if ref[0] == alt[0]:
        r, a = ref[1:], alt[1:]
        if r and not a:
            return pos + 1, pos + len(r), f"{r}/-", list(range(pos + 1, pos + len(r) + 1))
        if a and not r:
            return pos + 1, pos, f"-/{a}", [pos, pos + 1]
        return pos + 1, pos + len(r), f"{r}/{a}", list(range(pos + 1, pos + len(r) + 1))
    return pos, pos + len(ref) - 1, f"{ref}/{alt}", list(range(pos, pos + len(ref)))


def worst(ps, utr=False):
    cl = sorted((gclass(p) for p in ps), key=SEVERITY.index)[0]
    if utr and cl in ("mid_exon", "exon_edge"):
        return "other"
    return cl


def prior_two_of_three():
    keys = set()
    for f in ("evans_set.csv", "agez_set.csv"):
        for r in csv.DictReader(open("/home/claude/nf1/twoofthree/" + f)):
            a, b = r["alleles"].split("/")[:2]
            keys.add((int(r["start"]), int(r["end"]), r["alleles"]))
    return keys


def check_route(out):
    n = agree = 0
    bad = []
    for f in ("evans_set.csv", "agez_set.csv"):
        for r in csv.DictReader(open("/home/claude/nf1/twoofthree/" + f)):
            a, b = r["alleles"].split("/")[:2]
            if len(a) == 1 and len(b) == 1 and a != "-" and b != "-" and r["position"] not in ("other",):
                n += 1
                g = gclass(int(r["start"]))
                agree += g == r["position"]
                if g != r["position"]:
                    bad.append((r["name"], r["position"], g))
    out.write(f"genomic route vs c.-name route on Evans/AGEZ single-letter changes: {agree}/{n} agree; differ: {bad}\n")


def main():
    log = open("build_check.txt", "w")
    check_route(log)
    T2 = prior_two_of_three()
    # ---- SpliceVarDB
    rows = []
    for r in csv.DictReader(open("svdb.tsv"), delimiter="\t"):
        ch, pos, ref, alt = r["hg38"].strip('"').split("-")
        pos = int(pos)
        st, en, al, ps = vcf_to_ens(pos, ref, alt)
        ok = REF.get(pos, pos + len(ref) - 1) == ref
        hg = r["hgvs"].strip('"')
        utr = ":c.*" in hg or ":c.-" in hg
        key = f"17:g.{pos}{ref}>{alt}" if len(ref) == len(alt) == 1 else ""
        truth = {"Splice-altering": "changed", "Normal": "unchanged"}.get(r["classification"].strip('"'), r["classification"].strip('"').lower())
        if not ok:
            status = "excluded: reference mismatch"
        elif key and key in EXCL_G:
            status = "excluded: in earlier answer key or panel"
        elif (st, en, al) in T2:
            status = "excluded: in Evans/AGEZ two-of-three set"
        elif key and key in CV_G:
            status = "in ClinVar test (secondary only)"
        else:
            status = "fresh"
        rows.append(dict(name=hg.split(":")[1], hgvs_mane=hg, svdb_id=r["variant_id"], truth=truth, method=r["method"].strip('"'),
                         doi=r["doi"].strip('"'), chrom="17", start=st, end=en, alleles=al, vcf=f"{pos}-{ref}-{alt}",
                         position=worst(ps, utr), ref_ok=int(ok), status=status))
    cols = list(rows[0])
    with open("svdb_set.csv", "w", newline="") as f:
        w = csv.DictWriter(f, cols); w.writeheader(); w.writerows(rows)
    with open("svdb_to_score.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["variant", "chrom", "start", "end", "alleles"])
        for r in rows:
            if r["ref_ok"]:
                w.writerow([r["name"], 17, r["start"], r["end"], r["alleles"]])
    c = collections.Counter((r["status"], r["truth"], r["position"]) for r in rows)
    log.write("SpliceVarDB:\n" + "\n".join(f"  {k}: {v}" for k, v in sorted(c.items())) + "\n")
    # ---- gnomAD: single-letter changes at exon edges + all for context counts
    g = []
    for r in csv.DictReader(open("gnomad.csv")):
        ref, alt, pos = r["Reference"], r["Alternate"], int(r["Position"])
        if not (len(ref) == len(alt) == 1):
            continue
        utr = "UTR" in r["VEP Annotation"]
        cl = worst([pos], utr)
        if cl != "exon_edge":
            continue
        passed = "PASS" in (r["Filters - exomes"], r["Filters - genomes"])
        cv = r["ClinVar Germline Classification"]
        plp = cv in ("Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic")
        ok = REF.get(pos, pos) == ref
        af, ac = float(r["Allele Frequency"] or 0), int(r["Allele Count"] or 0)
        key = f"17:g.{pos}{ref}>{alt}"
        if not ok:
            status = "excluded: reference mismatch"
        elif not passed:
            status = "excluded: filters"
        elif plp:
            status = "excluded: ClinVar P/LP"
        elif key in EXCL_G:
            status = "excluded: in earlier answer key or panel"
        else:
            status = "eligible"
        tier = "af_1e-4" if af >= 1e-4 else ("ac_2plus" if ac >= 2 else "singleton")
        g.append(dict(name=key, gnomad_id=r["gnomAD ID"], hgvs=r["HGVS Consequence"], vep=r["VEP Annotation"], clinvar=cv,
                      ac=ac, af=af, tier=tier, in_clinvar_test=int(key in CV_G), chrom="17", start=pos, end=pos,
                      alleles=f"{ref}/{alt}", position=cl, truth="unchanged", status=status))
    cols = list(g[0])
    with open("gnomad_set.csv", "w", newline="") as f:
        w = csv.DictWriter(f, cols); w.writeheader(); w.writerows(g)
    with open("gnomad_to_score.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["variant", "chrom", "start", "end", "alleles"])
        for r in g:
            if r["status"] == "eligible" and r["tier"] != "singleton":
                w.writerow([r["name"], 17, r["start"], r["end"], r["alleles"]])
    c = collections.Counter((r["status"], r["tier"]) for r in g)
    log.write("gnomAD exon-edge single-letter changes:\n" + "\n".join(f"  {k}: {v}" for k, v in sorted(c.items())) + "\n")
    log.close()
    print(open("build_check.txt").read())


if __name__ == "__main__":
    main()

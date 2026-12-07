"""Turn extracted RNA rows into a scored-ready table: normalised name, GRCh38 position, reference check,
position class, exclusion status (plan: PLAN_TWO_OF_THREE.md)."""
import csv, json, re, sys
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))
from cmap import Classic, edges, position_class, SEVERITY
import pyfaidx
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]

C = Classic(31095310); E, S = edges(C)
REF = pyfaidx.Fasta(str(ROOT / "data" / "reference" / "chr17.fa"))["chr17"]   # gunzip -k chr17.fa.gz first
X = json.load(open(ROOT / "data" / "unseen" / "exclusions_for_two_of_three.json"))
EXCL_DNA, EXCL_G = set(X["dna"]), set(X["genomic"])
CV_DNA, CV_G = set(X["clinvar_test_dna"]), set(X["clinvar_test_genomic"])
POS = r"-?\d+(?:[+-]\d+)?"

def seq(a, b):
    return str(REF[a - 1:b]).upper()

def norm(printed):
    s = printed.replace("–", "-").replace(" ", "")
    s = re.split(r"p\.|\(p|,NF1", s)[0]
    s = re.sub(r"^c\.(\d+-\d+)-(\d+-\d+)del$", r"c.\1_\2del", s)     # 'c.2851-6-2851-3del' as printed
    return s

def covered(a, b):
    """All c. positions from a to b (same intron or exon stretch)."""
    ma, mb = re.fullmatch(r"(-?\d+)([+-]\d+)?", a), re.fullmatch(r"(-?\d+)([+-]\d+)?", b)
    if ma.group(1) == mb.group(1):
        o1, o2 = int(ma.group(2) or 0), int(mb.group(2) or 0)
        return [f"{ma.group(1)}{o:+d}" if o else ma.group(1) for o in range(o1, o2 + 1)]
    return [a, b]

def parse(name):
    m = re.fullmatch(rf"c\.({POS})([ACGT])>([ACGT])", name)
    if m:
        g = C.g(m.group(1)); ref = seq(g, g)
        return dict(start=g, end=g, alleles=f"{m.group(2)}/{m.group(3)}", ref_ok=int(ref == m.group(2)),
                    position=position_class(m.group(1), E, S), genomic=f"17:g.{g}{m.group(2)}>{m.group(3)}")
    m = re.fullmatch(rf"c\.({POS})del([ACGT]?)", name)            # single-base deletion
    if m:
        a = C.g(m.group(1)); d = seq(a, a)
        return dict(start=a, end=a, alleles=f"{d}/-", ref_ok=int(not m.group(2) or m.group(2) == d),
                    position=position_class(m.group(1), E, S), genomic="")
    m = re.fullmatch(rf"c\.({POS})_({POS})ins([ACGT]+)", name)       # insertion between two adjacent positions
    if m:
        a, b = C.g(m.group(1)), C.g(m.group(2))
        pos = sorted((position_class(p, E, S) for p in (m.group(1), m.group(2))), key=SEVERITY.index)[0]
        return dict(start=b, end=a, alleles=f"-/{m.group(3)}", ref_ok=int(b == a + 1), position=pos, genomic="")
    m = re.fullmatch(rf"c\.({POS})_({POS})del([ACGT]+)ins([ACGT]+)", name)   # deletion-insertion, deleted bases printed
    if m:
        a, b = C.g(m.group(1)), C.g(m.group(2)); d = seq(a, b)
        pos = sorted((position_class(p, E, S) for p in covered(m.group(1), m.group(2))), key=SEVERITY.index)[0]
        return dict(start=a, end=b, alleles=f"{d}/{m.group(4)}", ref_ok=int(d == m.group(3)), position=pos, genomic="")
    m = re.fullmatch(rf"c\.({POS})_({POS})delins([ACGT]+)", name)
    if m:                                           # deleted bases not printed; inserted bases printed
        m = re.fullmatch(rf"c\.({POS})_({POS})()delins([ACGT]+)", name.replace("delins", "delins", 1))
    else:
        m = re.fullmatch(rf"c\.({POS})_({POS})del([ACGT]*|\d*)()", name)
    if m:
        a, b = C.g(m.group(1)), C.g(m.group(2))
        dseq = seq(a, b)
        printed = m.group(3)
        ok = (printed == dseq) if printed and not printed.isdigit() else ((int(printed) == len(dseq)) if printed else True)
        ins = m.group(4) or ""
        pos = sorted((position_class(p, E, S) for p in covered(m.group(1), m.group(2))), key=SEVERITY.index)[0]
        return dict(start=a, end=b, alleles=f"{dseq}/{ins or '-'}", ref_ok=int(ok), position=pos, genomic="")
    return None

def build(path, out):
    rows = list(csv.DictReader(open(path)))
    res, seen = [], {}
    for r in rows:
        name = norm(r["dna_change_printed"])
        p = parse(name)
        rec = dict(source=r["source_pmid"], table=r["table"], row_order=r["row_order"], printed=r["dna_change_printed"],
                   name=name, truth=r["truth"], note=r["note"])
        if p is None:
            rec.update(start="", end="", alleles="", ref_ok="", position="", genomic="", status="name not read")
        else:
            rec.update(p)
            if not p["ref_ok"]:
                rec["status"] = "printed bases do not match the genome"
            elif name in EXCL_DNA or (p["genomic"] and p["genomic"] in EXCL_G):
                rec["status"] = "excluded: already in an answer key, lab table or panel"
            elif name in seen:
                rec["status"] = "duplicate of row " + seen[name]
            else:
                rec["status"] = "in ClinVar test (secondary only)" if (name in CV_DNA or p["genomic"] in CV_G) else "fresh"
        seen.setdefault(name, r["row_order"])
        res.append(rec)
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(res[0])); w.writeheader(); w.writerows(res)
    return res

if __name__ == "__main__":
    res = build(sys.argv[1], sys.argv[2])
    import collections
    print(collections.Counter((r["status"], r["truth"]) for r in res))
    print("positions (fresh + ClinVar):", collections.Counter((r["position"], r["truth"]) for r in res if r["status"] in ("fresh", "in ClinVar test (secondary only)")))
    for r in res:
        if r["status"] not in ("fresh", "in ClinVar test (secondary only)") and not r["status"].startswith("excluded") and not r["status"].startswith("duplicate"):
            print("  CHECK:", r["printed"], "->", r["name"], r["status"], r.get("alleles"))

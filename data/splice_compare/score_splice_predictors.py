"""Score the splicing answer-key variants with SpliceAI (direct), Pangolin and MaxEntScan.

Plan: PLAN_SPLICE_PREDICTORS.md (written before any score was seen).
Input : variants_for_predictors.csv (export_splice_compare.py), chr17 FASTA (GRCh38, UCSC).
Output: predictor_scores.csv, one line per variant. No yes/no calls are made here.

SpliceAI runs in its own Python environment (TensorFlow); Pangolin and MaxEntScan in another
(PyTorch). Run with --tool spliceai | pangolin | maxentscan; each writes its own column file.
"""
import argparse, csv, re, sys
from pathlib import Path

DIST = 50


def read(p):
    with open(p, newline="") as f:
        return list(csv.DictReader(f))


class Ref:
    """chr17 sequence, 1-based positions."""
    def __init__(self, fasta):
        import pyfaidx
        fa = pyfaidx.Fasta(fasta)
        self.seq = fa["chr17"] if "chr17" in fa else fa["17"]

    def get(self, start, end):  # inclusive, 1-based
        return str(self.seq[start - 1:end]).upper()


def to_vcf(row, ref):
    """Ensembl allele string -> (pos, REF, ALT), anchored on the base before for anything not a
    single-letter change. Returns (None, reason) if the stored reference letters disagree."""
    a, b = row["alleles"].split("/")[:2]
    s, e = int(row["start"]), int(row["end"])
    a, b = a.replace("-", ""), b.replace("-", "")
    if len(a) == 1 and len(b) == 1:
        if ref.get(s, s) != a:
            return None, f"reference letter {ref.get(s, s)} not {a}"
        return (s, a, b), ""
    anchor = ref.get(s - 1, s - 1)
    if a and ref.get(s, e) != a:
        return None, f"reference letters {ref.get(s, e)} not {a}"
    return (s - 1, anchor + a, anchor + b), ""


# ---------------- MaxEntScan
def nf1_exons():
    """Exon starts/ends of NF1 from SpliceAI's GRCh38 annotation (plus strand)."""
    import spliceai
    p = Path(spliceai.__file__).parent / "annotations" / "grch38.txt"
    for line in open(p):
        f = line.rstrip("\n").split("\t")
        if f[0] == "NF1":
            st = [int(x) for x in f[5].strip(",").split(",")]
            en = [int(x) for x in f[6].strip(",").split(",")]
            return st, en
    raise SystemExit("NF1 not in annotation")


def maxentscan(row, ref, starts, ends):
    """Percent fall in strength of the native site whose scored window contains the change.
    SpliceAI's table gives exon starts 0-based? It lists TX_START as 31094926 for NF1; positions
    are treated as 1-based inclusive ends and (start+1) exon first base, checked against GT/AG."""
    from maxentpy import maxent
    if not (len(row["alleles"].split("/")[0]) == 1 and len(row["alleles"].split("/")[1]) == 1 and "-" not in row["alleles"]):
        return "", "not a single-letter change"
    pos = int(row["start"]); alt = row["alleles"].split("/")[1]
    for i in range(len(starts)):
        # donor: last 3 exon bases + first 6 intron bases; exon end = ends[i] (last exon base)
        if i < len(starts) - 1:
            d0 = ends[i] - 2
            if d0 <= pos <= d0 + 8:
                w = ref.get(d0, d0 + 8)
                if w[3:5] != "GT":
                    return "", f"donor window at {ends[i]} is not GT ({w})"
                m = w[:pos - d0] + alt + w[pos - d0 + 1:]
                r, v = maxent.score5(w), maxent.score5(m)
                return round(100 * (r - v) / abs(r), 1) if r else "", f"donor after exon {i + 1}: {r:.2f} -> {v:.2f}"
        if i > 0:
            fb = starts[i] + 1  # first exon base (annotation start is 0-based)
            a0 = fb - 20
            if a0 <= pos <= a0 + 22:
                w = ref.get(a0, a0 + 22)
                if w[18:20] != "AG":
                    return "", f"acceptor window before {fb} is not AG ({w})"
                m = w[:pos - a0] + alt + w[pos - a0 + 1:]
                r, v = maxent.score3(w), maxent.score3(m)
                return round(100 * (r - v) / abs(r), 1) if r else "", f"acceptor before exon {i + 1}: {r:.2f} -> {v:.2f}"
    return "", "outside the native site windows"


# ---------------- SpliceAI
class Rec:
    def __init__(self, pos, r, a):
        self.chrom, self.pos, self.ref, self.alts = "17", pos, r, [a]


def spliceai_scores(rows, fasta, ref):
    import numpy as np
    import spliceai.utils as su
    # NumPy 2 removed the binary mode of fromstring, which SpliceAI 1.3 uses to one-hot encode.
    # Same bytes, same result: decode the string as int8 through frombuffer.
    su.np = type("np_shim", (), {k: getattr(np, k) for k in dir(np) if not k.startswith("__")})
    su.np.fromstring = staticmethod(lambda s, dt: np.frombuffer(s.encode() if isinstance(s, str) else s, dt))
    from spliceai.utils import Annotator, get_delta_scores
    ann = Annotator(fasta, "grch38")
    out = {}
    for row in rows:
        v, why = to_vcf(row, ref)
        if v is None:
            out[row["variant"]] = ("", why); continue
        res = get_delta_scores(Rec(*v), ann, DIST, 0)
        hit = [x for x in res if x.split("|")[1] == "NF1"]
        if not hit:
            out[row["variant"]] = ("", "no score returned"); continue
        f = hit[0].split("|")
        if any(x == "." for x in f[2:6]):          # SpliceAI does not score this kind of change
            out[row["variant"]] = ("", "SpliceAI gave no score (" + "|".join(f[2:]) + ")"); continue
        out[row["variant"]] = (max(float(x) for x in f[2:6]), "|".join(f[2:]))
    return out


# ---------------- Pangolin
def pangolin_scores(rows, ref):
    import numpy as np, torch
    from pkg_resources import resource_filename
    from pangolin.model import Pangolin, L, W, AR
    from pangolin.pangolin import compute_score
    models = []
    for i in [0, 2, 4, 6]:
        for j in range(1, 4):
            m = Pangolin(L, W, AR)
            m.load_state_dict(torch.load(resource_filename("pangolin", f"models/final.{j}.{i}.3.v2"), map_location="cpu"))
            m.eval(); models.append(m)
    out = {}
    for row in rows:
        v, why = to_vcf(row, ref)
        if v is None:
            out[row["variant"]] = ("", why); continue
        pos, r, a = v
        if len(r) != 1 and len(a) != 1 and len(r) != len(a):
            out[row["variant"]] = ("", "deletion-insertion not supported by Pangolin"); continue
        if len(r) > 2 * DIST:
            out[row["variant"]] = ("", "deletion too large for Pangolin"); continue
        seq = ref.get(pos - 5000 - DIST, pos + len(r) - 1 + 5000 + DIST)
        alt_seq = seq[:5000 + DIST] + a + seq[5000 + DIST + len(r):]
        loss, gain = compute_score(seq, alt_seq, "+", DIST, models)
        out[row["variant"]] = (round(float(max(np.max(gain), -np.min(loss))), 4),
                               f"gain {np.max(gain):.3f} at {int(np.argmax(gain)) - DIST}; loss {np.min(loss):.3f} at {int(np.argmin(loss)) - DIST}")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tool", required=True, choices=["spliceai", "pangolin", "maxentscan"])
    ap.add_argument("--variants", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    rows = read(a.variants)
    ref = Ref(a.fasta)
    if a.tool == "spliceai":
        res = spliceai_scores(rows, a.fasta, ref)
    elif a.tool == "pangolin":
        res = pangolin_scores(rows, ref)
    else:
        st, en = nf1_exons()
        res = {r["variant"]: maxentscan(r, ref, st, en) for r in rows}
    with open(a.out, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["variant", a.tool, a.tool + "_detail"])
        for r in rows:
            s, d = res.get(r["variant"], ("", "missing"))
            w.writerow([r["variant"], s, d])
    print(a.tool, "scored", sum(1 for v in res.values() if v[0] != ""), "of", len(rows))


if __name__ == "__main__":
    main()

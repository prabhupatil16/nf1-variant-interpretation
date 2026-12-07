"""Classic NF1 c. names (NM_000267.3) -> GRCh38 positions, built from SpliceAI's GRCh38 NF1 exon table
(MANE structure) with the 63-base alternative exon (classic c.4110/4111 boundary, MANE exon 31) removed.
Checked against Ensembl's own answers before use."""
import re
from pathlib import Path
import spliceai

def exons():
    for line in open(Path(spliceai.__file__).parent / "annotations" / "grch38.txt"):
        f = line.rstrip("\n").split("\t")
        if f[0] == "NF1":
            st = [int(x) + 1 for x in f[5].strip(",").split(",")]   # 1-based first base
            en = [int(x) for x in f[6].strip(",").split(",")]       # 1-based last base
            return list(zip(st, en))

class Classic:
    def __init__(self, cds_start_genomic):
        ex = exons()
        self.mane = ex
        self.cds0 = cds_start_genomic
        # transcript index of each base (MANE)
        self._build(ex)
        # find the 63-base exon whose MANE c. range is 4111..4173 and drop it
        drop = [i for i, (s, e) in enumerate(ex) if e - s + 1 == 63 and self.c_of_mane(s) == 4111]
        assert len(drop) <= 1, drop
        self.dropped = len(drop)          # 0: the table already follows the classic 57-exon structure
        self.classic = [x for i, x in enumerate(ex) if not drop or i != drop[0]]
        self._build(self.classic)

    def _build(self, ex):
        self.ex = ex
        self.offsets = []
        t = 0
        for s, e in ex:
            self.offsets.append(t); t += e - s + 1
        # transcript position of c.1
        self.t_cds = self._tpos(self.cds0)

    def _tpos(self, g):
        for (s, e), o in zip(self.ex, self.offsets):
            if s <= g <= e:
                return o + (g - s) + 1
        return None

    def c_of_mane(self, g):
        return self._tpos(g) - self.t_cds + 1

    def g_of_c(self, c):
        """c (int, nonzero; negative = 5' UTR) -> genomic, exonic positions only."""
        t = self.t_cds + (c - 1 if c > 0 else c)
        for (s, e), o in zip(self.ex, self.offsets):
            if o < t <= o + (e - s + 1):
                return s + (t - o - 1)
        raise ValueError(c)

    def g(self, pos):
        """'1185+5', '587-12', '-272', '4986' -> genomic (plus strand)."""
        m = re.fullmatch(r"(-?\d+)([+-]\d+)?", pos)
        base, off = int(m.group(1)), int(m.group(2) or 0)
        return self.g_of_c(base) + off

    def boundaries(self):
        """Genomic first/last base of each classic exon, with c. labels."""
        return self.ex


def edges(C):
    """c. positions of internal exon ends (donor side) and starts (acceptor side), classic numbering."""
    ends, starts = set(), set()
    for i, (s, e) in enumerate(C.ex):
        if i < len(C.ex) - 1:
            ends.add(C.c_of_mane(e))
        if i > 0:
            starts.add(C.c_of_mane(s))
    return ends, starts


def position_class(cpos, ends, starts):
    """Ensembl-style class of one position: canonical / exon_edge / deep_intron / mid_exon / other.
    exon_edge = Ensembl's splice-region terms: exon 1-3 bases from an internal boundary, intron +3..+8
    on the donor side, -3..-17 on the acceptor side (splice region and polypyrimidine tract)."""
    m = re.fullmatch(r"(-?\d+)([+-]\d+)?", cpos)
    base, off = int(m.group(1)), int(m.group(2) or 0)
    if off:
        if abs(off) <= 2:
            return "canonical"
        if (off > 0 and off <= 8) or (off < 0 and -off <= 17):
            return "exon_edge"
        return "deep_intron"
    if base < 0:
        return "other"
    if any(0 <= e - base <= 2 for e in ends) or any(0 <= base - s <= 2 for s in starts):
        return "exon_edge"
    return "mid_exon"


SEVERITY = ["canonical", "exon_edge", "deep_intron", "mid_exon", "other"]

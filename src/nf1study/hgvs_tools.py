"""NF1 numbering helpers.

Two NF1 transcripts are used in the literature and they number positions differently:

  NM_000267.3     = ENST00000356175 (MANE Plus Clinical, 2818 aa)  -> LOVD and most NF papers ("clinical" numbering)
  NM_001042492.3  = ENST00000358273 (MANE Select, 2839 aa)         -> ClinVar and some recent papers ("MANE" numbering)

They differ by one 63-nucleotide exon (21 amino acids). Everything downstream of it is shifted:
p.Arg1809Cys (clinical) and p.Arg1830Cys (MANE) are the same variant.

The live pipeline never relies on these functions for scoring: Ensembl returns both notations for
every variant. They exist to read papers written in one numbering or the other, and they are
checked against the live lookups in tests/test_transcripts.py.
"""
import re

C_SHIFT_START = 4111   # first coding nucleotide, clinical numbering, that is shifted in MANE
C_SHIFT = 63
P_SHIFT_START = 1371   # first amino acid, clinical numbering, that is shifted in MANE
P_SHIFT = 21


_AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H",
        "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
        "Tyr": "Y", "Val": "V", "Ter": "*", "Sec": "U"}


def protein_parts(hgvs_p):
    """A protein change in one comparable form, whatever style it was written in. None if it cannot be read.

    'p.(His1720Ilefs*17)', 'p.His1720IlefsTer17' and 'H1720Ifs*17' all give
    {'ref': 'H', 'pos': 1720, 'kind': 'fs', 'alt': 'I', 'length': 17, 'rest': ...}.
    kind is 'fs', 'stop', 'missense', 'same' or 'other' (deletions, duplications, insertions: compared by 'rest').
    """
    s = re.sub(r"[\s()\[\]]", "", hgvs_p or "")
    s = re.sub(r"^p\.", "", s)
    for three, one in _AA3.items():
        s = s.replace(three, one)
    m = re.match(r"^([A-Z*])(\d+)(.*)$", s)
    if not m:
        return None
    ref, pos, rest = m.group(1), int(m.group(2)), m.group(3)
    out = {"ref": ref, "pos": pos, "kind": "other", "alt": "", "length": None, "rest": rest.replace("X", "*")}
    f = re.match(r"^([A-Z]?)fs(?:[*X]?(\d+|\?))?", rest)
    if f:
        out.update(kind="fs", alt=f.group(1), length=int(f.group(2)) if (f.group(2) or "").isdigit() else None)
    elif rest in ("*", "X"):
        out["kind"] = "stop"
    elif rest == "=":
        out["kind"] = "same"
    elif re.fullmatch(r"[A-WYZ]", rest):
        out.update(kind="missense", alt=rest)
    return out


def protein_same(a, b):
    """Do two written protein changes describe the same change? Where one of them leaves a detail out
    (the new residue or the length of a frameshift) that detail is not held against it."""
    x, y = protein_parts(a), protein_parts(b)
    if not x or not y or (x["ref"], x["pos"], x["kind"]) != (y["ref"], y["pos"], y["kind"]):
        return False
    if x["kind"] == "fs":
        return (not x["alt"] or not y["alt"] or x["alt"] == y["alt"]) and \
               (x["length"] is None or y["length"] is None or x["length"] == y["length"])
    return x["rest"] == y["rest"]


def first_c_position(hgvs_c):
    """First coding position in a c. notation: 'c.5749+332A>G' -> 5749. None if not parseable."""
    m = re.search(r"c\.\s*(\d+)", hgvs_c or "")
    return int(m.group(1)) if m else None


def first_p_position(hgvs_p):
    """First residue number in a p. notation: 'p.(Arg1809Cys)' -> 1809. None if not parseable."""
    m = re.search(r"p\.\(?[A-Za-z]{1,3}(\d+)", hgvs_p or "")
    return int(m.group(1)) if m else None


def clin_to_mane_c(pos):
    return pos + C_SHIFT if pos >= C_SHIFT_START else pos


def mane_to_clin_c(pos):
    if pos < C_SHIFT_START:
        return pos
    if pos < C_SHIFT_START + C_SHIFT:
        return None  # inside the exon that only the MANE Select transcript contains
    return pos - C_SHIFT


def clin_to_mane_p(pos):
    return pos + P_SHIFT if pos >= P_SHIFT_START else pos


def mane_to_clin_p(pos):
    if pos < P_SHIFT_START:
        return pos
    if pos < P_SHIFT_START + P_SHIFT:
        return None
    return pos - P_SHIFT


# ---------------------------------------------------------------------------------------------
# Exon boundaries (tool version 0.2.1). An intron position is only a real position when it counts from
# the edge of an exon: 'c.204+2' needs an exon that ends at 204, 'c.205-3' one that starts at 205.
# The lookup service does not check this: asked for 'c.589-2A>G' it silently answers for c.587A>G.
# ---------------------------------------------------------------------------------------------
_TOKEN = re.compile(r"^([-*]?)(\d+)(?:([+-])(\d+))?$")
_SPLIT = re.compile(r"^c\.([-*]?\d+(?:[+-]\d+)?)(?:_([-*]?\d+(?:[+-]\d+)?))?(.*)$")


def boundaries(numbering="clinical"):
    """(last bases of exons, first bases of exons) in the stated numbering, as two sets."""
    from . import exon_boundaries
    last, first = set(exon_boundaries.LAST_BASES), set(exon_boundaries.FIRST_BASES)
    if numbering == "mane":
        # the longer transcript has one extra exon of C_SHIFT bases that starts at C_SHIFT_START
        last = {clin_to_mane_c(x) for x in last} | {C_SHIFT_START + C_SHIFT - 1}
        first = {clin_to_mane_c(x) for x in first} | {C_SHIFT_START}
    return last, first


def _tokens(notation):
    """'c.61-5185_204+1599del' -> ([('', 61, '-', 5185), ('', 204, '+', 1599)], 'del'). None if not that shape."""
    m = _SPLIT.match(notation or "")
    if not m:
        return None
    toks = []
    for t in (m.group(1), m.group(2)):
        if t:
            pre, base, sign, off = _TOKEN.match(t).groups()
            toks.append((pre, int(base), sign or "", int(off or 0)))
    return toks, m.group(3)


def _write(tok):
    pre, base, sign, off = tok
    return f"{pre}{base}{sign}{off}" if sign else f"{pre}{base}"


def anchor_problems(notation, numbering="clinical"):
    """Intron positions in a name that do not count from an exon edge. [] when the name is sound.

    Positions before the start codon ('c.-5') or after the stop codon ('c.*5') are not checked.
    """
    if numbering == "genomic":
        return []
    parsed = _tokens(notation)
    if not parsed:
        return []
    last, first = boundaries(numbering)
    bad = []
    for tok in parsed[0]:
        pre, base, sign, off = tok
        if pre or not sign:
            continue
        if base not in (last if sign == "+" else first):
            bad.append(_write(tok))
    return bad


def alternative_readings(notation, numbering="clinical"):
    """Other ways to read a name whose intron position does not count from an exon edge.

    Returns [(numbering, notation, reason, kind)]; kind is 'range', 'numbering' or 'boundary'.
    The lookup service then decides which of them fits the gene.
    """
    parsed = _tokens(notation)
    if not parsed or not anchor_problems(notation, numbering):
        return []
    toks, rest = parsed
    out = []
    last, first = boundaries(numbering)
    # 1. 'c.7892-7893delAA': a hyphen written where an underscore was meant
    if len(toks) == 1 and toks[0][2] == "-" and not toks[0][0] and re.match(r"(delins|del|dup|ins)", rest):
        a, b = toks[0][1], toks[0][3]
        if b > a and (b == a + 1 or not rest.startswith("ins")):
            out.append((numbering, f"c.{a}_{b}{rest}", f"'-' between {a} and {b} read as a range", "range"))
    # 2. the same name in the other numbering
    other = "mane" if numbering == "clinical" else "clinical"
    if not anchor_problems(notation, other):
        out.append((other, notation, "the same name in the other numbering", "numbering"))
    # 3. the nearest exon edge, at most two positions away
    moved, reasons = [], []
    for tok in toks:
        pre, base, sign, off = tok
        if pre or not sign or base in (last if sign == "+" else first):
            moved.append(tok); continue
        near = sorted((abs(x - base), x) for x in (last if sign == "+" else first) if abs(x - base) <= 2)
        if len(near) != 1:
            moved = None; break
        moved.append((pre, near[0][1], sign, off))
        reasons.append(f"counted from the exon edge at {near[0][1]} instead of {base}")
    if moved and reasons:
        out.append((numbering, "c." + "_".join(_write(t) for t in moved) + rest, "; ".join(reasons), "boundary"))
    return out


def spans_whole_exon(notation, numbering="clinical"):
    """True for a range that covers one or more whole exons and nothing less.

    Each end must lie in an intron, or sit exactly on an exon edge: the left end on the first base of an
    exon, the right end on the last base of an exon. 'c.6999+164_7126+180dup' (breakpoints known) and
    'c.205_288del' (an exon deletion found by MLPA, written with the exon's own first and last base)
    are the same kind of event as "deletion of exon 3" written in words.
    """
    parsed = _tokens(notation)
    if not parsed or len(parsed[0]) != 2 or anchor_problems(notation, numbering):
        return False
    (pa, a, sa, _), (pb, b, sb, _) = parsed[0]
    if pa or pb:
        return False
    last, first = boundaries(numbering)
    # 'left' = last base of the exon just before the range; 'right' = last base of the last exon inside it
    if sa == "+":
        left = a
    elif sa == "-":
        left = a - 1
    elif a in first:
        left = a - 1
    else:
        return False
    if sb == "+":
        right = b
    elif sb == "-":
        right = b - 1
    elif b in last:
        right = b
    else:
        return False
    return right > left


def range_length(notation, numbering="clinical"):
    """Number of bases a range names, where that can be told without the gene sequence. None otherwise."""
    parsed = _tokens(notation)
    if not parsed:
        return None
    toks = parsed[0]
    if len(toks) == 1:
        return 1
    (pa, a, sa, oa), (pb, b, sb, ob) = toks
    if pa or pb:
        return None
    last, first = boundaries(numbering)
    inside = lambda x, y: not any(x <= e < y for e in last)      # noqa: E731  no exon ends between x and y
    if not sa and not sb:
        return b - a + 1 if b >= a and inside(a, b) else None
    if sa == sb and a == b and sa:
        n = (ob - oa) if sa == "+" else (oa - ob)
        return n + 1 if n >= 0 else None
    if sa == "-" and not sb and a in first and b >= a and inside(a, b):
        return oa + (b - a + 1)
    if not sa and sb == "+" and b in last and b >= a and inside(a, b):
        return (b - a + 1) + ob
    return None


def is_structural(hgvs_c, type_reported=""):
    """Large deletions / duplications with unknown breakpoints: handled by rule, never sent to VEP."""
    s = (hgvs_c or "").replace(" ", "")
    t = (type_reported or "").upper()
    dna = re.split(r"\(?p\.", s)[0]          # 'c.2409+1G>A p.?' is a point change with an unknown protein result
    return ("?" in dna) or s.startswith("c.(") or t.startswith("LD") or "whole" in s.lower() or s in ("", "/")


def normalize_hgvs_c(hgvs_c):
    """Tidy the notations found in published tables so that a variant annotator accepts them.

    'c.204 + 2T > G'       -> 'c.204+2T>G'
    'c.2970_2972delAAT'    -> 'c.2970_2972del'
    'c.945_946delGCinsAA'  -> 'c.945_946delinsAA'
    'c.2033_2034dupC'      -> 'c.2033_2034dup'   (the annotator's protein result is then compared
                                                  with the protein change the paper reports)
    Returns None for structural variants.
    """
    if is_structural(hgvs_c):
        return None
    s = re.sub(r"\s+", "", hgvs_c)
    s = re.sub(r"del[ACGT]+ins", "delins", s)
    s = re.sub(r"del[ACGT]+$", "del", s)
    s = re.sub(r"dup[ACGT]+$", "dup", s)
    return s


# ---------------------------------------------------------------------------------------------
# Reader, version 3 (tool version 0.2.1). Reads what a person types or what a published table holds.
# Every repair it makes is written down in 'repairs', so nothing is changed silently.
# ---------------------------------------------------------------------------------------------
NO_VARIANT_WORDS = {"", "/", "-", "negative", "neg", "none", "no", "nomutation", "novariant", "notfound",
                    "notdetected", "wt", "wildtype", "normal", "nd", "na", "n/a"}
TRANSCRIPT_NUMBERING = {"NM_000267": "clinical", "ENST00000356175": "clinical",
                        "NM_001042492": "mane", "ENST00000358273": "mane"}
_POS = r"[-*]?\d+(?:[+-]\d+)?"
MAX_HYPHEN_RANGE = 60        # 'c.3502-3519del' is taken for a range; a longer stretch is left for the lookup to settle
_C_OK = re.compile(rf"^c\.(?:{_POS}[ACGT]>[ACGT]|{_POS}(?:_{_POS})?(?:del|dup|inv)"
                   rf"|{_POS}_{_POS}ins[ACGT]+|{_POS}(?:_{_POS})?delins[ACGT]+)$")
_G_OK = re.compile(r"^17:g\.\d+(?:_\d+)?(?:[ACGT]>[ACGT]|del|dup|inv|ins[ACGT]+|delins[ACGT]+)$")


def _next_position(tok, numbering="clinical"):
    """The position right after tok, written the standard way: 204 -> 204+1 at the end of an exon, 205-1 -> 205."""
    pre, base, sign, off = tok
    if not sign:
        if pre == "-":                       # before the start codon the numbers count down: -2, -1, then 1
            return ("-", base - 1, "", 0) if base > 1 else ("", 1, "", 0)
        if not pre and numbering != "genomic" and base in boundaries(numbering)[0]:
            return (pre, base, "+", 1)
        return (pre, base + 1, "", 0)
    if sign == "+":
        return (pre, base, "+", off + 1)
    return (pre, base, "-", off - 1) if off > 1 else (pre, base, "", 0)


def _positions(a, b, numbering="clinical", limit=40):
    """Every position from token a to token b, or None when that cannot be listed (too long, or it crosses
    the middle of an intron)."""
    out, cur = [a], a
    while cur != b:
        if len(out) >= limit:
            return None
        cur = _next_position(cur, numbering)
        out.append(cur)
    return out


def _tidy_one(part, numbering="clinical"):
    """One 'c.' notation -> (tidy notation, list of repairs, printed bases or None).

    'printed' is {'kind': 'del'|'dup'|'delins', 'bases': 'AA', 'within': (a, b) or None}: the bases the
    source wrote out. They are dropped from the name but kept so that they can be compared with the gene.
    Raises ValueError with a plain message.
    """
    notes, printed = [], None
    p = re.sub(r"\s+", "", part)
    p = re.split(r"\(?p\.", p)[0]            # a protein name written after the DNA name
    head, *rest_of_cell = re.split(r"[;,]", p)
    dropped = "".join(rest_of_cell)
    if re.search(r"\d", dropped):
        notes.append(f"not read: the text after ';' or ',' ({dropped[:40]})")
    p = head.rstrip("/|&+")
    if re.search(r"[()\[\]]", p):
        p = re.sub(r"[()\[\]]", "", p)
        notes.append("removed brackets")
    body = p[2:].upper()
    for kw in ("DELINS", "DEL", "INS", "DUP", "INV"):
        body = body.replace(kw, kw.lower())
    # 'c.4316_17insCA': the second position written short
    m = re.match(r"^(\d+)_(\d+)(?=[a-z])", body)
    if m and len(m.group(2)) < len(m.group(1)) and int(m.group(2)) < int(m.group(1)):
        a, b = m.group(1), m.group(2)
        full = a[:len(a) - len(b)] + b
        if int(full) > int(a):
            body = f"{a}_{full}" + body[m.end():]
            notes.append(f"short second position {b} read as {full}")
    # 'c.7892-7893delAA': a hyphen written where an underscore was meant. Only when c.7892 is not the first
    # base of an exon, so that 'c.7892-7893' cannot be a position inside an intron.
    or_range = None
    m = re.fullmatch(r"(\d+)-(\d+)((?:delins|del|dup|ins).*)", body)
    if m and numbering != "genomic":
        a, b, rest = int(m.group(1)), int(m.group(2)), m.group(3)
        first_here = boundaries(numbering)[1]
        first_either = boundaries("clinical")[1] | boundaries("mane")[1]
        short = b > a and b - a < MAX_HYPHEN_RANGE and (b == a + 1 or not rest.startswith("ins"))
        if short and a not in first_either:
            # c.{a} starts no exon in either numbering, so 'c.a-b' cannot be an intron position at all
            body = f"{a}_{b}{rest}"
            notes.append(f"'-' between {a} and {b} read as a range (c.{a} is not the first base of an exon)")
        elif short and a in first_either:
            # c.{a} is the first base of an exon (in this numbering or the other): 'c.a-b' may be a place in the
            # intron before it, or a range written with the wrong sign. Printed bases of the right length let
            # the gene decide (resolve.py); without them the name goes to a person.
            mb = re.fullmatch(r"(del|dup)([ACGT]+)", rest)
            if a in first_here and mb and len(mb.group(2)) == b - a + 1:
                or_range = f"c.{a}_{b}{mb.group(1)}"
            else:
                raise ValueError(f"'{part.strip()}' can be read two ways: the range c.{a}_{b}, or a place {b} bases into "
                                 f"the intron before c.{a}. Please write a range with '_'.")
        elif b > a and a in first_here:
            notes.append(f"read as written: a place {b} bases into the intron before c.{a}. "
                         f"If the range c.{a}_{b} was meant, please write it with '_'")
    # 'c.1722-14_1722-5del10': a count of bases after del or dup
    m = re.fullmatch(rf"({_POS}(?:_{_POS})?)(del|dup)(\d+)", body)
    if m:
        count, bare = int(m.group(3)), m.group(1) + m.group(2)
        length = range_length("c." + bare, numbering)
        if "_" not in m.group(1) and 1 < count <= 60:
            # 'c.123del10': old style, ten bases starting at 123
            t = _TOKEN.match(m.group(1)).groups()
            places = [(t[0], int(t[1]), t[2] or "", int(t[3] or 0))]
            for _ in range(count - 1):
                places.append(_next_position(places[-1], numbering))
            body = f"{_write(places[0])}_{_write(places[-1])}{m.group(2)}"
            notes.append(f"old-style name: read as {m.group(2)} of {count} bases starting at {m.group(1)}")
        elif length is not None and length != count:
            raise ValueError(f"'{part.strip()}' names {count} bases for {length} positions.")
        else:
            body = bare
            notes.append(f"dropped the base count {count}" + (" (it matches the range)" if length == count else " (not checked against the range)"))
    # 'c.6403insGA': old-style insertion named by one position
    m = re.fullmatch(rf"({_POS})ins([ACGT]+)", body)
    if m:
        tok = _TOKEN.match(m.group(1)).groups()
        tok = (tok[0], int(tok[1]), tok[2] or "", int(tok[3] or 0))
        body = f"{_write(tok)}_{_write(_next_position(tok, numbering))}ins{m.group(2)}"
        notes.append(f"old-style insertion named by one position: read as inserted right after {m.group(1)}")
    m = re.fullmatch(rf"({_POS})([ACGT])([ACGT])", body)
    if m:
        body = f"{m.group(1)}{m.group(2)}>{m.group(3)}"
        notes.append("added the missing '>'")
    m = re.fullmatch(rf"({_POS})(?:_({_POS}))?(del|dup)([ACGT]+)", body)
    if m:
        a, b, kind, bases = m.groups()
        printed = {"kind": kind, "bases": bases, "within": None}
        tok = lambda t: (lambda g: (g[0], int(g[1]), g[2] or "", int(g[3] or 0)))(_TOKEN.match(t).groups())   # noqa: E731
        name = lambda ps: _write(ps[0]) + (f"_{_write(ps[-1])}" if len(ps) > 1 else "")                      # noqa: E731
        if b:
            places = _positions(tok(a), tok(b), numbering) if numbering != "genomic" else None
            if places is None:
                body = f"{a}_{b}{kind}"                      # length cannot be told: used as written
            elif len(bases) > len(places):
                raise ValueError(f"'{part.strip()}' names {len(bases)} bases for {len(places)} positions.")
            elif len(bases) < len(places):
                # Old style, for example c.932_933delG: one G somewhere in 932-933 is lost. The copy nearest
                # the 3' end is tried first; the printed base is then compared with the gene (see resolve.py).
                body = name(places[len(places) - len(bases):]) + kind
                printed["within"] = [name(places[i:i + len(bases)]) for i in range(len(places) - len(bases), -1, -1)]
                notes.append(f"old-style name: read as {kind} of {len(bases)} base(s) at the 3' end of {a}_{b}")
            else:
                body = f"{a}_{b}{kind}"
        elif len(bases) > 1:
            places = [tok(a)]
            for _ in range(len(bases) - 1):
                places.append(_next_position(places[-1], numbering))
            body = name(places) + kind
            notes.append(f"old-style name: read as {kind} of {len(bases)} bases starting at {a}")
        else:
            body = a + kind
    m = re.search(r"del([ACGT]+)ins", body)
    if m:
        printed = {"kind": "delins", "bases": m.group(1), "within": None}
    if or_range and printed:
        printed["or_range"] = or_range
    body = re.sub(r"del[ACGT]+ins", "delins", body)
    out = "c." + body
    if not _C_OK.match(out):
        raise ValueError(f"'{part.strip()}' is not a DNA change this tool can read.")
    return out, notes, printed


def read_variant_name(text, default_numbering="clinical"):
    """Turn a typed or published variant name into notations a lookup service accepts.

    Returns a dict with
      status     'ok' | 'no_variant' | 'structural' | 'protein_only' | 'unreadable'
      numbering  'clinical' (NM_000267, most NF papers), 'mane' (NM_001042492, ClinVar) or 'genomic' (GRCh38)
      notations  tidy notations; two when two variants were written in one cell
      repairs    what was changed, in plain words
      message    plain explanation when status is not 'ok'
    """
    import unicodedata
    out = {"typed": text or "", "status": "unreadable", "numbering": default_numbering,
           "notations": [], "repairs": [], "message": "", "printed": []}
    s = unicodedata.normalize("NFKC", text or "").strip().strip("\"'")
    for a, b in (("→", ">"), ("->", ">"), ("−", "-"), ("–", "-"), ("—", "-"), (" ", " ")):
        s = s.replace(a, b)
    if re.sub(r"[\s_.]+", "", s).lower() in NO_VARIANT_WORDS:
        out.update(status="no_variant", message="No variant is given here.")
        return out

    # genomic coordinates, GRCh38: '17-31229155-C-T' or '17:g.31229155C>T'
    g = re.match(r"^(?:chr)?17[-:\s]+(\d+)[-:\s]+([ACGT]+)[-:>/\s]+([ACGT]+)$", s, re.I)
    if g:
        ref, alt = g.group(2).upper(), g.group(3).upper()
        if len(ref) != 1 or len(alt) != 1:
            out["message"] = "For insertions and deletions please give the c. name, for example c.2970_2972del."
            return out
        out.update(status="ok", numbering="genomic", notations=[f"17:g.{g.group(1)}{ref}>{alt}"], printed=[None])
        return out
    g = re.match(r"^(?:chr17|17|NC_000017\.\d+)\s*:\s*(g\..*)$", s, re.I)
    if g:
        note = "17:" + re.sub(r"\s+", "", g.group(1))
        if _G_OK.match(note):
            out.update(status="ok", numbering="genomic", notations=[note], printed=[None])
        else:
            out["message"] = f"'{s}' is not a genomic name this tool can read."
        return out

    m = re.match(r"^((?:NM_|ENST)\d+)(?:\.\d+)?\s*(?:\(\s*NF1\s*\))?\s*:\s*(.*)$", s, re.I)
    if m:
        key = m.group(1).upper()
        if key not in TRANSCRIPT_NUMBERING:
            out["message"] = ("This tool reads NF1 variants named on NM_000267 (classic numbering) "
                              "or NM_001042492 (ClinVar numbering).")
            return out
        out["numbering"], s = TRANSCRIPT_NUMBERING[key], m.group(2)
    s = re.sub(r"^NF1\s*[:\s]\s*", "", s, flags=re.I)

    if re.search(r"exon|whole|entire|microdel|type\s*[123]\b|\bMb\b", s, re.I) or is_structural(s):
        out.update(status="structural", notations=[s])
        return out
    if re.search(r"IVS", s, re.I):
        out["message"] = "Old intron numbering (IVS) is not read. Please give the c. name, for example c.1260+1G>C."
        return out
    if re.match(r"^\(?p\.", s, re.I) or re.match(r"^[A-Z][a-z]{2}\d+", s):
        out.update(status="protein_only",
                   message="A protein name can come from more than one DNA change. "
                           "Please give the DNA name, for example c.5425C>T.")
        return out

    s = re.sub(r"^C\.", "c.", s)
    alleles = re.fullmatch(r"c\.\[(.+)\]", re.sub(r"\s+", "", s))
    if alleles:
        # 'c.[1466A>G];[5425C>T]' and 'c.[1466A>G;5425C>T]': two variants in one name
        pieces = [x for x in re.split(r"\];\[|;", alleles.group(1)) if x not in ("", "=", "?", "0")]
        if len(pieces) > 1 or re.search(r"\];\[", alleles.group(1)):
            s = "".join("c." + x for x in pieces)
            out["repairs"].append("bracketed alleles are read one by one")
    parts = [p for p in re.split(r"(?=c\.)", s) if p.strip()]
    if not any(p.startswith("c.") for p in parts):
        if re.match(r"^[-*]?\d", s):
            parts = ["c." + s]
            out["repairs"].append("added the missing 'c.'")
        else:
            out["message"] = f"'{s}' is not a DNA change this tool can read. Example: c.5425C>T."
            return out
    parts = [p for p in parts if p.startswith("c.")]
    if len(parts) > 1:
        out["repairs"].append(f"{len(parts)} variants were written together and are read one by one")
    try:
        for p in parts:
            note, notes, printed = _tidy_one(p, out["numbering"])
            out["notations"].append(note)
            out["repairs"].extend(notes)
            out["printed"].append(printed)
    except ValueError as e:
        out.update(notations=[], printed=[], message=str(e))
        return out
    whole = [n for n in out["notations"] if spans_whole_exon(n, out["numbering"])]
    if whole and len(out["notations"]) == 1:
        # both ends lie in introns and one or more whole exons lie between them: the same event as an
        # exon deletion or duplication named in words, and classified by the same rule
        out.update(status="structural", printed=[])
        out["repairs"].append("covers one or more whole exons: handled as an exon-level deletion or duplication")
        return out
    if whole:
        out.update(notations=[], printed=[],
                   message="An exon-level deletion or duplication written together with a second variant: please give them one at a time.")
        return out
    out["status"] = "ok"
    return out


def verify_printed(printed, alleles):
    """Do the bases a source printed agree with the gene? alleles is the service's 'REF/ALT' string.

    True, False, or None when it cannot be told. A rotation counts as agreement, because the same
    deletion or duplication inside a repeat can be written starting at any of its letters.
    """
    if not printed or not alleles or "/" not in alleles:
        return None
    ref, _, alt = alleles.partition("/")
    seq = alt if printed["kind"] == "dup" else ref
    bases = printed["bases"]
    if seq in ("", "-"):
        return None
    if printed["kind"] == "dup" and len(seq) != len(bases):
        return False
    if len(seq) != len(bases):
        return False
    return any(seq == bases[i:] + bases[:i] for i in range(len(bases)))


def printed_exactly(printed, alleles):
    """True only when the gene has exactly the printed bases, letter for letter, at the looked-up place."""
    if not printed or not alleles or "/" not in alleles:
        return False
    ref, _, alt = alleles.partition("/")
    return (alt if printed["kind"] == "dup" else ref) == printed["bases"]


def printed_alternatives(notation, printed):
    """Neighbouring names to try when the printed bases are not what the gene has at the stated place.

    Returns [(notation, reason)]. For an old-style name such as c.932_933delG only positions inside the
    stated range are tried; otherwise the range is moved by one or two positions.
    """
    if not printed or printed["kind"] not in ("del", "dup"):
        return []
    kind = printed["kind"]
    if printed.get("within"):
        return [(f"c.{w}{kind}", f"the printed base(s) {printed['bases']} are looked for at {w}, inside the stated range")
                for w in printed["within"] if f"c.{w}{kind}" != notation]
    m = re.fullmatch(r"c\.(\d+)(?:_(\d+))?(del|dup)", notation or "")
    if not m:
        return []
    a, n = int(m.group(1)), len(printed["bases"])
    name = lambda s: f"c.{s}{kind}" if n == 1 else f"c.{s}_{s + n - 1}{kind}"      # noqa: E731
    return [(name(a + d), f"position moved by {d:+d}") for d in (-1, 1, -2, 2) if a + d >= 1]


def candidate_repairs(notation, numbering="clinical"):
    """Names to try when the gene does not have the stated reference base at the stated position.

    Typical causes are a one-position slip in a published table, or a name given in the other numbering.
    Returns [(numbering, notation, reason)]. The lookup service decides which of them is real.
    """
    m = re.fullmatch(r"c\.(\d+)([+-]\d+)?([ACGT])>([ACGT])", notation or "")
    if not m:
        return []
    pos, off, ref, alt = int(m.group(1)), m.group(2), m.group(3), m.group(4)
    out = [("mane" if numbering == "clinical" else "clinical", notation, "the same name in the other numbering")]
    for d in (-1, 1, -2, 2):
        if off:
            k = int(off) + d
            if k == 0 or (k > 0) != (int(off) > 0):
                continue
            out.append((numbering, f"c.{pos}{k:+d}{ref}>{alt}", f"position moved by {d:+d}"))
        elif pos + d >= 1:
            out.append((numbering, f"c.{pos + d}{ref}>{alt}", f"position moved by {d:+d}"))
    return out

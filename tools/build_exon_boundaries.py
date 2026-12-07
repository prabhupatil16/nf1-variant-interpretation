"""Writes src/nf1study/exon_boundaries.py from the lookup service's own answers.

Every answer of the service names intron positions the standard way: 'c.204+2' counts from the last
base of an exon, 'c.205-3' from the first base of the next one. Collecting those anchor positions over
all stored answers gives the exon boundaries of the transcript, without typing a single number.

Run on a machine that holds the stored answers:  python tools/build_exon_boundaries.py
   --check   compare with the module already on disk and exit 1 if they differ
"""
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from nf1study import vep_client  # noqa: E402

CACHE = ROOT / "data" / "cache" / "vep"
OUT = ROOT / "src" / "nf1study" / "exon_boundaries.py"
ANCHOR = re.compile(r"(?<![\d*+-])(\d+)([+-])(\d+)")


def harvest(cache_dir=CACHE, transcript=vep_client.CLIN_TX):
    """-> (sorted last-bases-of-exons, sorted first-bases-of-exons, number of answers read)."""
    last, first, n = set(), set(), 0
    for f in sorted(Path(cache_dir).glob("*.json")):
        try:
            rec = json.loads(f.read_text())
        except ValueError:
            continue
        if not isinstance(rec, dict) or "error" in rec:
            continue
        n += 1
        for t in rec.get("transcript_consequences", []):
            if t.get("transcript_id", "").split(".")[0] != transcript or ":" not in (t.get("hgvsc") or ""):
                continue
            for a, sign, _ in ANCHOR.findall(t["hgvsc"].split(":", 1)[1]):
                (last if sign == "+" else first).add(int(a))
    return sorted(last), sorted(first), n


def render(last, first, n):
    return f'''"""Exon boundaries of NF1 on the classic transcript (NM_000267.3 = {vep_client.CLIN_TX}).

GENERATED FILE: do not edit by hand. Written by tools/build_exon_boundaries.py from the standard
intron names in {n} stored answers of the Ensembl lookup service. tests/test_exon_boundaries.py checks
that every intron has both of its edges, and rebuilds the lists wherever the stored answers are present.

LAST_BASES   last coding position of each exon that is followed by an intron ('c.204+2' counts from 204)
FIRST_BASES  first coding position of each exon that follows an intron      ('c.205-3' counts from 205)
"""
LAST_BASES = {tuple(last)!r}
FIRST_BASES = {tuple(first)!r}
'''


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    last, first, n = harvest()
    text = render(last, first, n)
    if "--check" in argv:
        same = OUT.exists() and OUT.read_text().split('"""', 2)[2] == text.split('"""', 2)[2]
        print("exon boundaries match the stored answers" if same else "exon boundaries DIFFER from the stored answers")
        return 0 if same else 1
    OUT.write_text(text)
    print(f"wrote {OUT.name}: {len(last)} introns from {n} stored answers")
    return 0


if __name__ == "__main__":
    sys.exit(main())

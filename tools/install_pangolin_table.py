"""Install the Pangolin exon-edge table into the tool, after checking it, and rebuild the web page.

    python tools/install_pangolin_table.py data/pangolin_table/exon_edge_pangolin.csv

The input is the output of data/splice_compare/score_splice_predictors.py --tool pangolin run on
data/pangolin_table/exon_edge_snvs_to_score.csv (columns variant, pangolin, pangolin_detail; 'variant' is
the key '17-<GRCh38 position>-<ref>-<alt>'). The check stops the install if any row is missing, repeated,
malformed or unscored. Writes src/nf1study/resources/pangolin_exon_edge.csv (key, pangolin).
"""
import csv
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "src" / "nf1study" / "resources" / "pangolin_exon_edge.csv"
EXPECTED = 4536
KEY = re.compile(r"^17-\d+-[ACGT]-[ACGT]$")


def main(path):
    rows = list(csv.DictReader(open(path, newline="")))
    problems = []
    keys = [r.get("variant", "") for r in rows]
    if len(rows) != EXPECTED:
        problems.append(f"{len(rows)} rows, expected {EXPECTED}")
    if len(set(keys)) != len(keys):
        problems.append(f"{len(keys) - len(set(keys))} repeated keys")
    bad = [k for k in keys if not KEY.match(k)]
    if bad:
        problems.append(f"{len(bad)} malformed keys, e.g. {bad[:3]}")
    out = []
    for r in rows:
        try:
            s = float(r["pangolin"])
        except (KeyError, TypeError, ValueError):
            problems.append(f"no score for {r.get('variant')}")
            continue
        if not 0.0 <= s <= 1.0:
            problems.append(f"score out of range for {r['variant']}: {s}")
        out.append((r["variant"], s))
    if problems:
        print("NOT INSTALLED:\n  " + "\n  ".join(problems[:20]))
        return 1
    out.sort(key=lambda x: (int(x[0].split("-")[1]), x[0]))
    with open(OUT, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["key", "pangolin"])
        for k, s in out:
            w.writerow([k, f"{s:.4f}"])
    flagged = sum(1 for _, s in out if s >= 0.2)
    print(f"installed {len(out)} rows into {OUT.relative_to(ROOT)}; {flagged} have Pangolin 0.2 or more")
    return subprocess.call([sys.executable, str(ROOT / "tools" / "build_web.py")])


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else ROOT / "data" / "pangolin_table" / "exon_edge_pangolin.csv"))

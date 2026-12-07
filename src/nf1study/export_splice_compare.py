"""Export the splicing answer-key variants with genome positions, for the splice-predictor comparison.

Training set: the first set (Paterra 2022 tables, patient RNA), used earlier to write the exon-edge rule.
Test sets: Padova, Madrid, Seoul, Rotterdam (Douben) as in analyze_splicing_sets (fresh, pooled rows).
Genome positions come from the stored Ensembl answers in variants_scored.csv (GRCh38). No scoring here.
"""
import csv, re
from pathlib import Path
from nf1study import analyze_splicing_sets as A, analyze_stage2 as S

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "splice_compare" / "variants_for_predictors.csv"
COLS = ["split", "set", "variant", "truth", "position", "spliceai_stored", "chrom", "start", "end", "alleles", "notation_used"]

def main():
    scored, review = A.load_scored()
    rows = []
    # first set (training)
    seen = set()
    for t in ("paterra2022_table3_families", "paterra2022_table4_snf", "paterra2022_table5_classical"):
        for r in S.read(f"data/extracted/{t}.csv"):
            k = S.norm(r["dna_change"]); v = r["rna_change_reported"]
            if not k or k == "/" or not v or k in seen or "?" in v or v == "/" or not re.search(r"[ACGT]>[ACGT]$", k):
                continue
            seen.add(k)
            s = scored.get(k)
            truth = "yes" if re.search(r"del|ins|dup|spl", v) else "no"
            rows.append(dict(split="train", set="first_set", variant=k, truth=truth,
                             position=A.position_type(s) if s else "not_scored", spliceai_stored=S.max_ds(s) if s else "",
                             **{c: (s or {}).get(c, "") for c in ("chrom", "start", "end", "alleles", "notation_used")}))
    # fresh sets (test)
    variants = A.build(return_variants=True)
    variants = variants[1] if isinstance(variants, tuple) else variants
    for v in variants:
        if v.get("status") != "fresh" or v.get("pooled") != "yes" or v["truth"] not in ("yes", "no"):
            continue
        s = scored.get(v["variant"]) if v.get("lookup") == "scored" else None
        rows.append(dict(split="test", set=v["set"], variant=v["variant"], truth=v["truth"], position=v["position"],
                         spliceai_stored="" if v.get("score") is None else v["score"],
                         **{c: (s or {}).get(c, "") for c in ("chrom", "start", "end", "alleles", "notation_used")}))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLS); w.writeheader(); w.writerows(rows)
    import collections
    print(collections.Counter((r["split"], r["set"], r["truth"]) for r in rows))
    print("no genome position:", sum(not r["start"] for r in rows))

if __name__ == "__main__":
    main()

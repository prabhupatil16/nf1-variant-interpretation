"""Every possible single-nucleotide change at NF1 exon-edge positions (GRCh38), with the study's own
position classes (build_edge.gclass, classic 57-exon structure). Output in the score_splice_predictors
input format (variant,chrom,start,end,alleles); 'variant' is a genomic key."""
import csv, sys
sys.path.insert(0, "/home/claude/nf1/edgefa")
import build_edge as B
pos = sorted({g for s, e in B.EX for g in range(s - 25, e + 26) if B.gclass(g) == "exon_edge"})
w = csv.writer(open("exon_edge_snvs_to_score.csv", "w", newline=""))
w.writerow(["variant", "chrom", "start", "end", "alleles"])
n = 0
for g in pos:
    ref = B.REF.get(g, g)
    for alt in "ACGT":
        if alt != ref:
            w.writerow([f"17-{g}-{ref}-{alt}", 17, g, g, f"{ref}/{alt}"]); n += 1
print(len(pos), "positions,", n, "variants")

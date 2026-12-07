# Plan: four splice predictors against the NF1 answer key

Written 2026-12-06, before any new predictor score was seen. Changes after this date go in the change log at the end, dated, with the reason.

## Why
A reviewer will ask how the tool compares with other splice predictors, and whether more than one predictor helps. Dr Patil's design (6 Dec 2026): if other predictors do better, the tool uses several, and in each region of the gene it trusts most the predictor that is strongest there (for example, the one strongest at exon edges is weighted first at exon edges).

## Predictors
1. SpliceAI, run directly on the sequence (not the stored Ensembl scores), so deletions and insertions also get a score. Window 50 bases either side, unmasked; score = largest of the four changes.
2. Pangolin (Zeng and Li 2022), window 50 bases; score = largest absolute change in splice-site usage.
3. MaxEntScan (Yeo and Burge 2004, via maxentpy): only for single-letter changes that fall inside a known donor (3 exon + 6 intron bases) or acceptor (20 intron + 3 exon bases) of the NF1 transcript in SpliceAI's GRCh38 annotation; score = percent fall in the site's strength. Outside those windows: no score.
4. AlphaGenome splice outputs: run only once Dr Patil has his own access key; Claude does not handle the key.

Reference: GRCh38 chromosome 17 from UCSC (downloaded by Dr Patil with get_chr17.command).

## Yes/no cuts, fixed now
- SpliceAI: 0.2 and 0.5 (as already used).
- Pangolin: 0.2.
- MaxEntScan: a fall of 15% or more.
- Changes at the two letters next to an exon count as yes for every predictor, as now.

## Sets
- Training: the first set (Paterra 2022 tables; 34 changed, 39 unchanged). This set already shaped the exon-edge rule.
- Test: Padova, Madrid, Seoul, Rotterdam (fresh, pooled rows): 103 changed, 212 unchanged. The 212 includes 16 variants without a stored SpliceAI score, which the earlier tables left out.

## Comparison
For each predictor alone: sensitivity and specificity on the test set, overall and by region (canonical, exon edge, deep intron, inside exon), with exact 95% intervals; paired comparison with McNemar's test against SpliceAI at 0.5.

## The combined rule (Dr Patil's design), fixed before scoring
- In each region, the predictor with the highest (sensitivity + specificity - 1) on the training set at its cut above is used. A tie goes to SpliceAI.
- A second, simpler rule is reported beside it: yes if any two of the available predictors say yes.
- Both rules are written down from the training set, then run once on the test set. The test set is not used to choose.

## Limits stated in advance
- The training set has 34 changed variants; by region the counts are very small, so the choice of predictor per region may be unstable.
- Seoul's published SpliceAI scores were visible before; their data is in the test set.
- SpliceAI scores are free for academic and not-for-profit use only; Pangolin is GPL-3; maxentpy is MIT. Score tables stay out of the public repository until the licences are checked.

## Change log
- 2026-12-06, before any SpliceAI-direct or Pangolin score was seen (only MaxEntScan's count of scorable variants, 117 of 388, was seen; no MaxEntScan value was looked at):
  1. Rotation added at Dr Patil's request ("we can test all of it"): the region-by-region choice is also fitted on four of the five groups (first set, Padova, Madrid, Seoul, Rotterdam) and tested on the fifth, rotating so every variant is a test case once. The single first-set fit stays the primary result.
  2. Clarifications, not changes: (a) "any two" uses SpliceAI at 0.5, the tool's current rule; (b) when the chosen predictor has no score for a variant (for example MaxEntScan outside a native site), that variant falls back to SpliceAI at 0.5; (c) "best" among SpliceAI's two cuts in a tie goes to 0.5; (d) a region with no changed or no unchanged training variant keeps SpliceAI at 0.5.
  3. FoldX (stability) arrived on the drive; it is a Mac program, run later from a double-click file, not part of this plan.
- 2026-12-06, evening, before any AlphaGenome score was seen: AlphaGenome is now version 2 (package alphagenome 2.1.0; Gayoso et al., bioRxiv 2026). Fixed now: primary score = largest raw score of the SPLICE_SITES gene-mask scorer for NF1 (change in donor/acceptor probability), 1 Mb context centred on the variant, condition blood CD14-positive monocytes (UBERON:0000178_CL:0001054; blood because the answer-key RNA tests used blood cells). Cuts 0.2 and 0.5, the same as SpliceAI, because both scores are changes in a splice-site probability; no AlphaGenome-specific cut was found in its documentation. SPLICE_SITE_USAGE and SPLICE_JUNCTIONS scores are reported without a cut. AlphaGenome joins the region-by-region choice and the rotation like the other predictors. Variant positions (published variants only) are sent to Google's servers.

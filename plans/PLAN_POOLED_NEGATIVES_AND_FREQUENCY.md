# Plan: pooled RNA-normal exon-edge variants, and the gnomAD frequency gradient (post hoc, descriptive)

Written 2026-12-06, after the exon-edge false-alarm results (RESULTS_EDGE_FALSE_ALARMS.md) were seen, and before either analysis below was run. Both are post hoc and labelled descriptive in the paper. No rule or threshold is changed.

## 1. Pooled RNA-normal exon-edge variants
Why: each RNA source alone has too few exon-edge variants with normal splicing to measure false alarms.
- Pool every exon-edge variant with an RNA or minigene result of "normal" from: the first RNA answer key (first set, and the Seoul, Madrid, Douben and Padova test sources), Evans 2016, AGEZ 2020 and SpliceVarDB. Each variant counted once (matched by classic c. name after converting MANE names; first listing kept).
- The same pooling for exon-edge variants with an abnormal RNA result, so that catches and false alarms come from the same sources.
- Rules (unchanged): SpliceAI 0.5; ClinGen NF1 panel PP3 (gain and loss ≥ 0.4, or any ≥ 0.6); Pangolin 0.2; two of three agree.
- Read-outs: false alarms among the normal variants and catches among the abnormal ones, with exact 95% intervals, by rule; the same by source; and the same with the first set (where the Pangolin threshold was chosen) left out.
- Scores: existing per-variant outputs only (no rescoring).

## 2. gnomAD frequency gradient
Why: if some flags among gnomAD exon-edge variants are real splicing defects rather than false alarms, they should concentrate in the rarest variants, because selection keeps disease alleles rare.
- Set: the gnomAD v4.1 exon-edge single-letter changes eligible in PLAN_EDGE_FALSE_ALARMS.md Part B, now including singletons (allele count 1), which are scored for this analysis with the same code.
- Groups by allele count: 1; 2; 3 to 9; 10 or more.
- Read-out: share flagged by each rule in each group; Cochran-Armitage test for trend across the four ordered groups (two-sided).
- Said in advance: a falling trend (more flags in rarer groups) is consistent with some flags being real defects; it does not show which ones.

## Change log
- 2026-12-06, during the run: deletion names were normalised before de-duplication (c.4111-8_4111-6delGTT and c.4111-8_4111-6del are one variant). The frequency analysis follows the plan-literal gnomAD set (no answer-key exclusion, as in Part B); the 4 answer-key variants were scored for it, and the version without them is kept as a sensitivity file.

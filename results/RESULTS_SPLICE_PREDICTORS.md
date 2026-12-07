# Four splice predictors against the NF1 answer key: results (2026-12-06)

Plan: PLAN_SPLICE_PREDICTORS.md (fixed before scoring; change log dated). Exploratory comparison, not yet a tool change.
Reference: GRCh38 chr17 (UCSC). Scripts: data/splice_compare/score_splice_predictors.py, compare_splice_predictors.py.
Variants: training = first set (34 changed, 39 unchanged); test = Padova, Madrid, Seoul, Rotterdam (103 changed, 212 unchanged).
AlphaGenome 2 run on Dr Patil's Mac with his key (alphagenome 2.1.0), all 388 variants scored; section at the end.

## Scored
SpliceAI direct 388/388; Pangolin 388/388; MaxEntScan 117/388 (only single-letter changes inside a natural cut site).
Check: our direct SpliceAI agrees with the stored Ensembl scores within 0.05 for 364 of 372 variants that have both; the gaps are small deletions/duplications.

## Test set, each predictor alone (cut fixed in the plan)
| Rule | Changed caught | Unchanged called unchanged |
|---|---|---|
| SpliceAI 0.5 (tool now) | 93/103 (90%) | 207/212 (98%) |
| SpliceAI 0.2 | 99/103 (96%) | 197/212 (93%) |
| Pangolin 0.2 | 99/103 (96%) | 194/212 (92%) |
| MaxEntScan 15% fall | 82/84 | 6/6 (only 90 test variants scorable) |
| Region rule (Dr Patil's design) | 97/103 (94%) | 207/212 (98%) |
| Any two agree | 96/103 (93%) | 207/212 (98%) |

Region rule, chosen on the first set only: Pangolin leads at exon edges; SpliceAI 0.5 deep in introns and inside exons.
Against SpliceAI 0.5 on the same variants: right where SpliceAI was wrong 4 times, wrong where SpliceAI was right 0 times (exact McNemar p = 0.125).

## By region (test)
- Canonical (two letters next to an exon): 49/49 for every rule.
- Exon edge: SpliceAI 0.5 33/37 and 8/10; Pangolin 37/37 and 8/10; MaxEntScan 33/34 and 6/6. The region rule's whole gain is here.
- Deep intron: 6/6 and 7/7 for SpliceAI and Pangolin.
- Inside the exon: the weak spot for every tool. SpliceAI 0.5 5/11 and 192/195; Pangolin 7/11 and 179/195.
All six changed variants the region rule still misses sit inside exons (c.4538_4540delGAC, c.5224C>T, c.6801A>G, c.1658A>C, c.2076C>G, c.6841C>T). Its five false alarms: three inside exons (SpliceAI 0.5 to 0.77) and two exon-edge deletions scored high by both deep-learning tools (c.3708del, c.4361_4367del).

## Rotation (fit on four groups, test on the fifth, every variant tested once)
Region rule: 132/137 changed (96%), 233/251 unchanged (93%). SpliceAI 0.5 on the same rows: 123/137 (90%), 246/251 (98%).
The choice was unstable across folds: MaxEntScan or Pangolin led at exon edges, and SpliceAI 0.2 was picked inside exons in every fold, which costs false alarms. Small training counts per region (as the plan warned).

## Reading
- A second predictor helps at exon edges (+4 changed variants caught, no extra false alarms); this matches the exon-edge rule found earlier with SpliceAI alone (97/103).
- No predictor solves splicing changes inside exons; that is the open problem.
- The gain is not statistically significant on these numbers (p = 0.125).
- Licences: SpliceAI scores academic/not-for-profit only; Pangolin GPL-3; maxentpy MIT. Score tables stay out of the public repository.

## AlphaGenome 2 (added the same evening; scoring rule fixed in the plan's change log before any score was seen)
Score: largest SPLICE_SITES change for NF1, 1 Mb context, blood monocyte condition. Read-out check: median 0.96 for canonical-site changes, about 0.01 for unchanged variants; correlation with SpliceAI 0.95.

| Rule | Changed caught | Unchanged called unchanged |
|---|---|---|
| AlphaGenome 0.5 | 88/103 (85%) | 209/212 (99%) |
| AlphaGenome 0.2 | 90/103 (87%) | 209/212 (99%) |

By region (test): exon edge 30/37 and 32/37 (SpliceAI 0.5: 33/37; Pangolin: 37/37); deep intron 6/6 and 7/7; inside exons 3/11 and 194/195.
Against SpliceAI 0.5 (McNemar): at 0.5, 4 right where SpliceAI was wrong, 7 the reverse (p = 0.55); at 0.2, 4 and 5 (p = 1.0).
AlphaGenome gives the fewest false alarms of any tool (3 of 212) but misses more changes. It was not chosen in any region by the first-set fit, so the region rule is unchanged (97/103, 207/212). The rotation result is unchanged.

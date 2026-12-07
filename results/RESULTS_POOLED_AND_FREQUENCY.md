# Results: pooled RNA-normal exon-edge variants and the gnomAD frequency gradient (post hoc, descriptive)
Plan: PLAN_POOLED_NEGATIVES_AND_FREQUENCY.md. Run 2026-12-06. Files: data/pooled_negatives/, data/edge_false_alarms/frequency/.

## 1. Pooled exon-edge variants with an RNA or minigene result
12 RNA-normal and 136-138 RNA-abnormal exon-edge variants after de-duplication across the answer keys (first set, Seoul, Madrid, Douben, Padova), Evans 2016, AGEZ 2020 and SpliceVarDB.

| Rule | RNA-abnormal caught | RNA-normal flagged (false alarms) |
|---|---|---|
| Pangolin 0.2 | 135 / 138 | 2 / 12 |
| Two of three | 126 / 136 | 2 / 12 |
| SpliceAI 0.5 | 109 / 136 | 2 / 12 |
| ClinGen NF1 panel PP3 | 95 / 136 | 2 / 12 |

The 2 false alarms are the same for every rule: c.3708del and c.4361_4367del (Seoul), frameshift deletions. Without the first set (where the Pangolin threshold was chosen): Pangolin 128/131, two of three 119/129, SpliceAI 106/129, panel 92/129; false alarms 2/10 for every rule. 95% interval for 2/12: 0.02 to 0.48.

## 2. gnomAD frequency gradient (plan-literal set, n = 698, singletons included)
| Allele count | n | SpliceAI 0.5 | Panel PP3 | Two of three | Pangolin 0.2 |
|---|---|---|---|---|---|
| 1 | 350 | 24 | 20 | 46 | 61 |
| 2 | 90 | 3 | 3 | 7 | 11 |
| 3-9 | 160 | 4 | 4 | 12 | 21 |
| >= 10 | 98 | 0 | 0 | 2 | 2 |
| Cochran-Armitage p | | 0.001 | 0.005 | 0.0006 | 0.0004 |

Groups 2 to >= 10 together reproduce the Part B secondary tier exactly (348 variants; 7, 7, 21, 34 flagged), matching Grok's independent counts. Excluding the 4 answer-key variants gives the same pattern (frequency_gradient_excluding-answer-keys.json).

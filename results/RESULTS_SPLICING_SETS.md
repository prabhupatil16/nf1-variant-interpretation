# Splicing answer keys: four more sets, three rules

Written by code (`python -m nf1study.analyze_splicing_sets`). Do not edit by hand: it is rewritten on every run.
Bulk table used: 1095 rows, fingerprint ba917514809b.

## How to read this

- Each set is a published list of NF1 variants where a laboratory looked at the RNA.
- "Fresh" means the variant was in none of the sets used before it. Only fresh variants are counted.
- Three rules are compared. Nothing was tuned on these sets.
  - 0.5 everywhere: the tool's rule today.
  - Exon-edge rule: 0.5 everywhere, but 0.2 at positions Ensembl marks as an exon edge. Candidate, not yet the tool's rule.
  - 0.2 everywhere.
- A variant at a canonical site (the two letters next to an exon) is called positive whatever its score.
- "Caught" = splicing changes the rule called. "False alarm" = called, but the laboratory saw no change.
- Intervals are exact 95% intervals. The sets are small, so the intervals are wide.
- Position words. Exon edge = Ensembl gives the variant one of its four splice-region labels (the letters around the exon-intron boundary, other than the canonical two). Deep intron = in an intron, further out than those labels reach; this can still be a few dozen letters from the exon. Mid-exon = in an exon, further in than those labels reach.

## Still waiting for a lookup

- Nothing. Every fresh variant has been looked up.

## In one look

Without canonical sites. This is the part that tests SpliceAI:

| Set | Fresh | With a call | 0.5: caught | 0.5: false alarms | Exon-edge: caught | Exon-edge: false alarms | 0.2: caught | 0.2: false alarms |
|---|---|---|---|---|---|---|---|---|
| Padova (Morbidoni 2021) | 27 | 26 | 7 of 9 | 0 of 12 | 8 of 9 | 0 of 12 | 8 of 9 | 0 of 12 |
| Madrid (Valero 2011) | 33 | 33 | 5 of 7 | 1 of 19 | 5 of 7 | 1 of 19 | 5 of 7 | 1 of 19 |
| Seoul (Ha, Kim, Jang 2021) | 231 | 216 | 16 of 21 | 3 of 158 | 18 of 21 | 3 of 158 | 19 of 21 | 12 of 158 |
| Rotterdam (Douben 2023) | 26 | 26 | 18 of 19 | 0 of 7 | 19 of 19 | 0 of 7 | 19 of 19 | 0 of 7 |
| All four, each variant once (POST HOC) | 315 | 299 | 44 of 54 | 4 of 196 | 48 of 54 | 4 of 196 | 49 of 54 | 13 of 196 |

All fresh variants with a call, canonical sites included:

| Set | Fresh | With a call | 0.5: caught | 0.5: false alarms | Exon-edge: caught | Exon-edge: false alarms | 0.2: caught | 0.2: false alarms |
|---|---|---|---|---|---|---|---|---|
| Padova (Morbidoni 2021) | 27 | 26 | 12 of 14 | 0 of 12 | 13 of 14 | 0 of 12 | 13 of 14 | 0 of 12 |
| Madrid (Valero 2011) | 33 | 33 | 12 of 14 | 1 of 19 | 12 of 14 | 1 of 19 | 12 of 14 | 1 of 19 |
| Seoul (Ha, Kim, Jang 2021) | 231 | 216 | 53 of 58 | 3 of 158 | 55 of 58 | 3 of 158 | 56 of 58 | 12 of 158 |
| Rotterdam (Douben 2023) | 26 | 26 | 18 of 19 | 0 of 7 | 19 of 19 | 0 of 7 | 19 of 19 | 0 of 7 |
| All four, each variant once (POST HOC) | 315 | 299 | 93 of 103 | 4 of 196 | 97 of 103 | 4 of 196 | 98 of 103 | 13 of 196 |

What the numbers say (all four sets, each variant once, without canonical sites; post hoc):
- From 0.5 to the exon-edge rule: 4 more real splicing changes caught, 0 more false alarms.
- From the exon-edge rule to 0.2 everywhere: 1 more real splicing change caught, 9 more false alarms.
- Scores in the middle range (0.2 to 0.5): at exon edges 4 of 4 were real splicing changes; inside exons 1 of 10; deep in introns none to count.
- How hard the exon-edge rule was tested: it can only add a false alarm where a variant WITHOUT a splicing change sits at an exon edge. There are 9 such scored variants. 0 of them scored 0.2 to 0.5 and 1 scored 0.5 or above. The false-alarm side of the rule rests on these 9 variants.
- Still missed even at 0.2 everywhere: 5 splicing changes (5 mid exon).

## Padova (Morbidoni 2021)

- Truth: minigene assay. Plan: `REPORT_COHORT2.md`. Test set: all variants in the table.
- Fresh variants: 27 (14 with a splicing change, 13 without). Left out because seen before: 2.
- With a call: 26; no SpliceAI score, left out of the rates: 1, of which 0 changed splicing in the laboratory (c.289-75_289-74insTG).

All fresh variants with a call:

| Rule | Splicing changes caught (95% interval) | Correctly left alone (95% interval) | False alarms |
|---|---|---|---|
| 0.5 everywhere (the tool's rule) | 12 of 14 (86%, 57 to 98) | 12 of 12 (100%, 74 to 100) | 0 of 12 |
| Exon-edge rule (candidate) | 13 of 14 (93%, 66 to 100) | 12 of 12 (100%, 74 to 100) | 0 of 12 |
| 0.2 everywhere | 13 of 14 (93%, 66 to 100) | 12 of 12 (100%, 74 to 100) | 0 of 12 |

Without canonical sites:

| Rule | Splicing changes caught (95% interval) | Correctly left alone (95% interval) | False alarms |
|---|---|---|---|
| 0.5 everywhere (the tool's rule) | 7 of 9 (78%, 40 to 97) | 12 of 12 (100%, 74 to 100) | 0 of 12 |
| Exon-edge rule (candidate) | 8 of 9 (89%, 52 to 100) | 12 of 12 (100%, 74 to 100) | 0 of 12 |
| 0.2 everywhere | 8 of 9 (89%, 52 to 100) | 12 of 12 (100%, 74 to 100) | 0 of 12 |

Where each read-out stands in this set's plan:
- 0.5 everywhere (the tool's rule): pre-specified, primary.
- Exon-edge rule (candidate): not in this set's plan as a yes/no rule (the plan fixed the exon-edge counts, item 3); shown for comparison, post hoc for this set.
- 0.2 everywhere: pre-specified, secondary.

Missed at 0.5 (the tool's rule):
- c.3113+5G>A: score 0.25, exon edge, splice donor 5th base + intron
- c.4538_4540delGAC: score 0.00, mid exon, inframe deletion

Still missed by the exon-edge rule:
- c.4538_4540delGAC: score 0.00, mid exon, inframe deletion

False alarms at 0.5:
- none

False alarms the exon-edge rule adds to those:
- none

False alarms that 0.2 everywhere adds on top:
- none

Scores in the middle range, 0.2 to 0.5, by position:
- exon edge: 1 of 1 truly changed splicing (c.3113+5G>A (changed, 0.25))

Named at a canonical site, but the standard spelling of the same change is not (or the reverse): c.1527+1_1527+4delGTAA. The lookup decides.

Plan item 3. At exon-edge positions: 1 of 1 variants scoring 0.2 to 0.5 changed splicing; 0 of 3 scoring below 0.2 did.

Plan item 4. By the authors' own groups, at 0.5:
- Benign variants: caught none to count; false alarms 0 of 9.
- Canonical sites: caught 4 of 4; false alarms none to count.
- Other sites: caught 8 of 10; false alarms 0 of 3.
- Single-letter changes: caught 9 of 10; false alarms 0 of 9; without a score 0.
- Small insertions and deletions: caught 3 of 4; false alarms 0 of 3; without a score 1.

## Madrid (Valero 2011)

- Truth: patient RNA. Plan: `REPORT_COHORT3.md`. Test set: single-letter substitutions.
- Fresh variants: 33 (14 with a splicing change, 19 without). Left out because seen before: 10.
- With a call: 33.

All fresh variants with a call:

| Rule | Splicing changes caught (95% interval) | Correctly left alone (95% interval) | False alarms |
|---|---|---|---|
| 0.5 everywhere (the tool's rule) | 12 of 14 (86%, 57 to 98) | 18 of 19 (95%, 74 to 100) | 1 of 19 |
| Exon-edge rule (candidate) | 12 of 14 (86%, 57 to 98) | 18 of 19 (95%, 74 to 100) | 1 of 19 |
| 0.2 everywhere | 12 of 14 (86%, 57 to 98) | 18 of 19 (95%, 74 to 100) | 1 of 19 |

Without canonical sites:

| Rule | Splicing changes caught (95% interval) | Correctly left alone (95% interval) | False alarms |
|---|---|---|---|
| 0.5 everywhere (the tool's rule) | 5 of 7 (71%, 29 to 96) | 18 of 19 (95%, 74 to 100) | 1 of 19 |
| Exon-edge rule (candidate) | 5 of 7 (71%, 29 to 96) | 18 of 19 (95%, 74 to 100) | 1 of 19 |
| 0.2 everywhere | 5 of 7 (71%, 29 to 96) | 18 of 19 (95%, 74 to 100) | 1 of 19 |

Where each read-out stands in this set's plan:
- 0.5 everywhere (the tool's rule): pre-specified, primary.
- Exon-edge rule (candidate): pre-specified, second.
- 0.2 everywhere: pre-specified, third.

Missed at 0.5 (the tool's rule):
- c.5224C>T: score 0.02, mid exon, stop gained
- c.6801A>G: score 0.11, mid exon, synonymous

Still missed by the exon-edge rule:
- c.5224C>T: score 0.02, mid exon, stop gained
- c.6801A>G: score 0.11, mid exon, synonymous

False alarms at 0.5:
- c.4306A>G: score 0.77, mid exon, missense

False alarms the exon-edge rule adds to those:
- none

False alarms that 0.2 everywhere adds on top:
- none

Scores in the middle range, 0.2 to 0.5, by position:
- none

Small insertions and deletions, reported separately as the plan says. 27 variants. The plan gives no truth coding for them. The one used here was chosen when this code was written, so this part is post hoc (the paper's type says splicing = changed; the RNA name copies the DNA change = unchanged).
- With a splicing change in the laboratory:
  - c.6364+1delG: scored, score 0.82, canonical, lab r.6085_6364del
  - c.7000-1_7000dupG: scored, score 1.00, canonical, lab r.7000_7126del
- At 0.5, among those with a call: caught 2 of 2; false alarms 0 of 19.

Rows in the paper's table outside this set's test (8):
- ? exon 1 deletion: exon-level or whole-gene change, classified by rule
- ? exon 23-1 deletion: exon-level or whole-gene change, classified by rule
- ?: exon-level or whole-gene change, classified by rule
- c.1443_1444insAluYb8: the name needs a person
- c.4773-43151_8315-5891del: exon-level or whole-gene change, classified by rule
- c.61-5185_204+1599del: exon-level or whole-gene change, classified by rule
- c.6999+164_7126+180dup: exon-level or whole-gene change, classified by rule
- whole gene deletion: exon-level or whole-gene change, classified by rule

## Seoul (Ha, Kim, Jang 2021)

- Truth: patient RNA. Plan: `REPORT_SPLICEAI2021.md section 5`. Test set: all variants in the table.
- Fresh variants: 231 (58 with a splicing change, 173 without). Left out because seen before: 54.
- With a call: 216; no SpliceAI score, left out of the rates: 15, of which 0 changed splicing in the laboratory (c.1477_1481del, c.2148_2155dup, c.2170_2173dup, c.3329_3332dup, c.3969_3970dup, c.4190_4198del, c.4297_4298insACACATGT, c.4361_4367del, c.5461_5468del, c.6384_6390dup, c.6863_6869del, c.7096_7101del, c.7266_7267dup, c.7407_7408dup, c.7933_7937del).

All fresh variants with a call:

| Rule | Splicing changes caught (95% interval) | Correctly left alone (95% interval) | False alarms |
|---|---|---|---|
| 0.5 everywhere (the tool's rule) | 53 of 58 (91%, 81 to 97) | 155 of 158 (98%, 95 to 100) | 3 of 158 |
| Exon-edge rule (candidate) | 55 of 58 (95%, 86 to 99) | 155 of 158 (98%, 95 to 100) | 3 of 158 |
| 0.2 everywhere | 56 of 58 (97%, 88 to 100) | 146 of 158 (92%, 87 to 96) | 12 of 158 |
| Above 0.22 (Seoul authors) | 56 of 58 (97%, 88 to 100) | 147 of 158 (93%, 88 to 96) | 11 of 158 |

Without canonical sites:

| Rule | Splicing changes caught (95% interval) | Correctly left alone (95% interval) | False alarms |
|---|---|---|---|
| 0.5 everywhere (the tool's rule) | 16 of 21 (76%, 53 to 92) | 155 of 158 (98%, 95 to 100) | 3 of 158 |
| Exon-edge rule (candidate) | 18 of 21 (86%, 64 to 97) | 155 of 158 (98%, 95 to 100) | 3 of 158 |
| 0.2 everywhere | 19 of 21 (90%, 70 to 99) | 146 of 158 (92%, 87 to 96) | 12 of 158 |
| Above 0.22 (Seoul authors) | 19 of 21 (90%, 70 to 99) | 147 of 158 (93%, 88 to 96) | 11 of 158 |

Where each read-out stands in this set's plan:
- 0.5 everywhere (the tool's rule): pre-specified (a), open label.
- Exon-edge rule (candidate): pre-specified (b), open label.
- 0.2 everywhere: pre-specified (c), open label.
- Above 0.22 (Seoul authors): pre-specified (d), open label.

Missed at 0.5 (the tool's rule):
- c.1658A>C: score 0.13, mid exon, missense
- c.2076C>G: score 0.00, mid exon, stop gained
- c.2851-6_2851-3del: score 0.23, exon edge, splice region + splice polypyrimidine tract + intron
- c.2990+5G>A: score 0.28, exon edge, splice donor 5th base + intron
- c.6841C>T: score 0.29, mid exon, stop gained

Still missed by the exon-edge rule:
- c.1658A>C: score 0.13, mid exon, missense
- c.2076C>G: score 0.00, mid exon, stop gained
- c.6841C>T: score 0.29, mid exon, stop gained

False alarms at 0.5:
- c.1884C>A: score 0.53, mid exon, stop gained
- c.3708del: score 1.00, exon edge, frameshift + splice region
- c.6942C>G: score 0.54, mid exon, synonymous

False alarms the exon-edge rule adds to those:
- none

False alarms that 0.2 everywhere adds on top:
- c.1039C>T: score 0.34, mid exon, stop gained
- c.1750A>T: score 0.43, mid exon, stop gained
- c.217G>T: score 0.49, mid exon, stop gained
- c.247C>T: score 0.32, mid exon, stop gained
- c.2875C>T: score 0.38, mid exon, stop gained
- c.3305T>G: score 0.20, mid exon, stop gained
- c.3361del: score 0.25, mid exon, frameshift
- c.6423C>G: score 0.31, mid exon, stop gained
- c.6452C>A: score 0.37, mid exon, stop gained

Scores in the middle range, 0.2 to 0.5, by position:
- exon edge: 2 of 2 truly changed splicing (c.2851-6_2851-3del (changed, 0.23); c.2990+5G>A (changed, 0.28))
- mid exon: 1 of 10 truly changed splicing (c.1039C>T (unchanged, 0.34); c.1750A>T (unchanged, 0.43); c.217G>T (unchanged, 0.49); c.247C>T (unchanged, 0.32); c.2875C>T (unchanged, 0.38); c.3305T>G (unchanged, 0.20); c.3361del (unchanged, 0.25); c.6423C>G (unchanged, 0.31); c.6452C>A (unchanged, 0.37); c.6841C>T (changed, 0.29))

Named at a canonical site, but the standard spelling of the same change is not (or the reverse): c.204+1_204+4del. The lookup decides.

Plan item 1. Our SpliceAI score against the score the authors printed (every variant in their table):
- Compared: 269. Within 0.05: 263. Larger differences: 6 (indel: 2, substitution: 4).
- No score from our lookup: 16. The authors scored theirs with a web lookup (their Methods 4.3); the stored Ensembl scores do not cover every insertion and deletion.
  - c.4537C>T: printed 0.00, ours 0.16 (substitution, lab: unchanged)
  - c.8031C>A: printed 0.00, ours 0.13 (substitution, lab: unchanged)
  - c.247C>T: printed 0.22, ours 0.32 (substitution, lab: unchanged)
  - c.983_984del: printed 0.10, ours 0.00 (indel, lab: unchanged)
  - c.1020dup: printed 0.00, ours 0.10 (indel, lab: unchanged)
  - c.2622G>A: printed 0.00, ours 0.08 (substitution, lab: unchanged)

Plan item 2. Canonical sites, reported apart: 37 variants, 37 with a splicing change. Called by rule although the score is below 0.5 or missing: c.1527+2T>C (0.37), c.5205+2dup (0.31).

Plan item 3. Variants whose call changes between two rules, without canonical sites:
- called only by "Exon-edge rule": 0 with a real splicing change, 0 without; called only by "0.2 everywhere": 1 with a real splicing change, 9 without.
- called only by "Exon-edge rule": 0 with a real splicing change, 0 without; called only by "Above 0.22": 1 with a real splicing change, 8 without.
- called only by "Exon-edge rule": 2 with a real splicing change, 0 without; called only by "0.5 everywhere": 0 with a real splicing change, 0 without.

Plan item 4. Without canonical sites, by kind of variant:
- Single-letter changes: 0.5 everywhere caught 15 of 19, false alarms 2 of 105; Exon-edge rule caught 16 of 19, false alarms 2 of 105; 0.2 everywhere caught 17 of 19, false alarms 10 of 105; Above 0.22 caught 17 of 19, false alarms 9 of 105.
- Insertions and deletions: 0.5 everywhere caught 1 of 2, false alarms 1 of 53; Exon-edge rule caught 2 of 2, false alarms 1 of 53; 0.2 everywhere caught 2 of 2, false alarms 2 of 53; Above 0.22 caught 2 of 2, false alarms 2 of 53.

## Rotterdam (Douben 2023)

- Truth: exon trap and/or patient RNA. Plan: `REPORT_DOUBEN2023FULL.md (c), Madrid plan`. Test set: single-letter substitutions.
- Fresh variants: 26 (19 with a splicing change, 7 without). Left out because seen before: 3.
- With a call: 26.

All fresh variants with a call:

| Rule | Splicing changes caught (95% interval) | Correctly left alone (95% interval) | False alarms |
|---|---|---|---|
| 0.5 everywhere (the tool's rule) | 18 of 19 (95%, 74 to 100) | 7 of 7 (100%, 59 to 100) | 0 of 7 |
| Exon-edge rule (candidate) | 19 of 19 (100%, 82 to 100) | 7 of 7 (100%, 59 to 100) | 0 of 7 |
| 0.2 everywhere | 19 of 19 (100%, 82 to 100) | 7 of 7 (100%, 59 to 100) | 0 of 7 |

Without canonical sites:

| Rule | Splicing changes caught (95% interval) | Correctly left alone (95% interval) | False alarms |
|---|---|---|---|
| 0.5 everywhere (the tool's rule) | 18 of 19 (95%, 74 to 100) | 7 of 7 (100%, 59 to 100) | 0 of 7 |
| Exon-edge rule (candidate) | 19 of 19 (100%, 82 to 100) | 7 of 7 (100%, 59 to 100) | 0 of 7 |
| 0.2 everywhere | 19 of 19 (100%, 82 to 100) | 7 of 7 (100%, 59 to 100) | 0 of 7 |

Where each read-out stands in this set's plan:
- 0.5 everywhere (the tool's rule): pre-specified by reference to the Madrid plan, primary.
- Exon-edge rule (candidate): pre-specified by reference to the Madrid plan, second.
- 0.2 everywhere: pre-specified by reference to the Madrid plan, third.

Missed at 0.5 (the tool's rule):
- c.2251G>A: score 0.41, exon edge, missense + splice region

Still missed by the exon-edge rule:
- none

False alarms at 0.5:
- none

False alarms the exon-edge rule adds to those:
- none

False alarms that 0.2 everywhere adds on top:
- none

Scores in the middle range, 0.2 to 0.5, by position:
- exon edge: 1 of 1 truly changed splicing (c.2251G>A (changed, 0.41))

Rows in the paper's table outside this set's test (9):
- (no name on the classic transcript): not in the bulk table; lab: changed
- c.1722-14_1722-5del10: scored, no SpliceAI score, exon edge; lab: changed
- c.1722-16_1727del22: scored, no SpliceAI score, canonical; lab: changed
- c.2337_2339delTACinsCAA: scored, no SpliceAI score, mid exon; lab: unchanged
- c.3380C>G + c.3503G>A: two variants in one row; lab: unchanged
- c.3871-3T>G + c.3974+5G>C: two variants in one row; lab: changed
- c.4986C>G: scored, score 0.64, mid exon; lab: the two assays disagree
- c.6317_6340del: scored, no SpliceAI score, mid exon; lab: unchanged
- c.889-25_889-21del: scored, no SpliceAI score, deep intron; lab: unchanged

## All four sets together (POST HOC)

- No plan defines this table. It is shown beside the per-set figures, never in their place.
- Each variant is counted once; a variant in two sets is counted in the earlier one. Variants: 315 (103 with a splicing change, 212 without).
- c.288+3A>T is in Seoul and Rotterdam; counted in Seoul. The two laboratories agree.
- c.6365-3C>G is in Seoul and Rotterdam; counted in Seoul. The two laboratories agree.
- A variant that a plan left out of a later set because it had been seen before is not added back here.
- The sets differ: Padova is a minigene assay and includes small insertions and deletions; Madrid and Rotterdam are substitutions only; Seoul is open label. Read the pooled figures with that in mind.

Without canonical sites:

| Rule | Splicing changes caught (95% interval) | Correctly left alone (95% interval) | False alarms |
|---|---|---|---|
| 0.5 everywhere (the tool's rule) | 44 of 54 (82%, 69 to 91) | 192 of 196 (98%, 95 to 99) | 4 of 196 |
| Exon-edge rule (candidate) | 48 of 54 (89%, 77 to 96) | 192 of 196 (98%, 95 to 99) | 4 of 196 |
| 0.2 everywhere | 49 of 54 (91%, 80 to 97) | 183 of 196 (93%, 89 to 96) | 13 of 196 |

Without canonical sites, single-letter changes only:

| Rule | Splicing changes caught (95% interval) | Correctly left alone (95% interval) | False alarms |
|---|---|---|---|
| 0.5 everywhere (the tool's rule) | 42 of 50 (84%, 71 to 93) | 137 of 140 (98%, 94 to 100) | 3 of 140 |
| Exon-edge rule (candidate) | 45 of 50 (90%, 78 to 97) | 137 of 140 (98%, 94 to 100) | 3 of 140 |
| 0.2 everywhere | 46 of 50 (92%, 81 to 98) | 129 of 140 (92%, 86 to 96) | 11 of 140 |

All variants with a call:

| Rule | Splicing changes caught (95% interval) | Correctly left alone (95% interval) | False alarms |
|---|---|---|---|
| 0.5 everywhere (the tool's rule) | 93 of 103 (90%, 83 to 95) | 192 of 196 (98%, 95 to 99) | 4 of 196 |
| Exon-edge rule (candidate) | 97 of 103 (94%, 88 to 98) | 192 of 196 (98%, 95 to 99) | 4 of 196 |
| 0.2 everywhere | 98 of 103 (95%, 89 to 98) | 183 of 196 (93%, 89 to 96) | 13 of 196 |

Where the scores fall (splicing changed / variants), each variant once:

| Position | 0.5 or above | 0.2 to 0.5 | Below 0.2 | No score |
|---|---|---|---|---|
| canonical | 47 / 47 | 2 / 2 | 0 / 0 | 0 / 0 |
| exon edge | 33 / 34 | 4 / 4 | 0 / 8 | 0 / 1 |
| deep intron | 6 / 6 | 0 / 0 | 0 / 6 | 0 / 1 |
| mid exon | 5 / 8 | 1 / 10 | 5 / 174 | 0 / 14 |

Still missed by the exon-edge rule (without canonical sites):
- c.1658A>C: score 0.13, mid exon, missense (Seoul)
- c.2076C>G: score 0.00, mid exon, stop gained (Seoul)
- c.4538_4540delGAC: score 0.00, mid exon, inframe deletion (Padova)
- c.5224C>T: score 0.02, mid exon, stop gained (Madrid)
- c.6801A>G: score 0.11, mid exon, synonymous (Madrid)
- c.6841C>T: score 0.29, mid exon, stop gained (Seoul)

False alarms under the exon-edge rule (without canonical sites):
- c.1884C>A: score 0.53, mid exon, stop gained (Seoul)
- c.3708del: score 1.00, exon edge, frameshift + splice region (Seoul)
- c.4306A>G: score 0.77, mid exon, missense (Madrid)
- c.6942C>G: score 0.54, mid exon, synonymous (Seoul)

First holdout + Padova + Madrid. This is the pooling the Madrid plan names. Only 0.5 and 0.2 are pooled, because the exon-edge rule was written from the first holdout's misses:
- 0.5: caught 54 of 62 (87%, 76 to 94); correctly left alone 69 of 70 (99%, 92 to 100).
- 0.2: caught 58 of 62 (94%, 84 to 98); correctly left alone 67 of 70 (96%, 88 to 99).

## What is pre-specified and what is not

- Pre-specified: which variants are fresh; 0.5 as the primary rule in every set; 0.2; the exon-edge rule in the Madrid, Seoul and Rotterdam plans; the Seoul comparison with the authors' 0.22 and with their printed scores.
- Open label: Seoul. The authors printed a SpliceAI score for every variant and those were seen before our lookups.
- Post hoc: the exon-edge rule as a yes/no rule on the Padova set (its plan fixed counts, not a rule); the truth coding for Madrid's small insertions and deletions; the four-set pooled table and everything under "What the numbers say".
- No threshold or rule was changed for any of this. The exon-edge rule is still a candidate; the tool's rule is 0.5.

## Limits

- Authors chose these variants because they were informative for splicing. Rates here are not rates in an unselected series.
- A minigene (Padova) and an exon trap (Rotterdam) are not patient RNA. Laboratories also disagree on some variants.
- Canonical sites are counted as caught by rule, so the figures without canonical sites are the ones that test SpliceAI.
- The exon-edge rule was written from the first holdout's misses. These four sets are where it is tested. Seoul, the largest, is open label.

# Ha, Kim and Jang 2021: the earlier SpliceAI evaluation on NF1

Source: Ha C, Kim J-W, Jang J-H. Performance Evaluation of SpliceAI for the Prediction of Splicing of
NF1 Variants. Genes 2021;12:1308. doi 10.3390/genes12091308. Samsung Medical Center, Seoul.
Read from the article PDF and the authors' Supplementary Table S1 (downloaded by the user, 2026-12-06).
No PMID is printed in the PDF; the PMCID PMC8472818 comes from the project's earlier search.

## 1. What they did (novelty read)

- 285 distinct NF1 variants from 653 patients tested 2006 to 2020; 73 with a splicing change and 212
  without (Results 2.1, Table 1). Truth: cDNA sequencing from blood leukocytes followed by genomic
  sequencing of the exon involved (Methods 4.2). Numbering: NM_001042492.2, the longer transcript.
- SpliceAI from the Broad web lookup with default settings; only single-base changes and simple
  insertions or deletions could be scored (Methods 4.3).
- ONE threshold, chosen on these same 285 variants by ROC analysis: score above 0.22. Sensitivity
  69/73 = 94.5% (86.6 to 98.5), specificity 200/212 = 94.3% (90.3 to 97.0), area under the curve 0.975
  (Results 2.2, Table 2). They did not report performance at 0.5 or 0.8.
- Comparison: MaxEntScan plus Splice Site Finder gave 83.6% and 82.5%.
- By location, they give only median scores of the 73 splicing variants (Table 1): canonical site 0.99
  (n = 43), other intronic 0.91 (n = 15), exon 0.54 (n = 15); exonic exon-skipping variants ("type V",
  n = 10) had a median of 0.30. Deep intronic and deep exonic examples are named in the Discussion.
- NO position-dependent threshold or rule. The Discussion says only that "the optimal cut-off value
  might differ by genes and/or location of the variants within a gene" and calls for validation.
- Stated limits: single centre; cut-off from ROC on the same data; variants SpliceAI could not score
  were excluded. They state that an evaluation of SpliceAI on NF1 had not been reported before theirs.

Recomputed from their Table S1 (their scores, not ours):

| Cut-off | Splicing changes caught | False alarms |
|---|---|---|
| above 0.22 (theirs) | 69 / 73 | 12 / 212 |
| 0.2 or above | 69 / 73 | 14 / 212 |
| 0.5 or above | 63 / 73 | 4 / 212 |

- The 10 splicing changes scoring below 0.5 are: four mid-exon changes (c.2076C>G 0.00, c.7909C>T 0.08,
  c.1658A>C 0.13, c.6855C>A 0.13), c.6904C>T 0.29 and c.910C>T 0.30 (exonic), c.2851-6_2851-3del 0.23,
  c.2990+5G>A 0.28, c.5268+2dup 0.31 and c.1527+2T>C 0.37 (names as printed, longer transcript).
- The 12 false alarms above 0.22 are nine nonsense changes, two frameshifts, one silent change and one
  missense change (c.5609G>A, classic c.5546G>A, 0.32).

## 2. Verdict on our exon-edge rule

- It is NEW as a stated rule: this paper proposes no position-dependent threshold.
- It is not the first test of SpliceAI on NF1, and their sample is larger than all of ours together.
  Our paper must cite this one and cannot claim priority for evaluating SpliceAI in NF1.
- Their data are consistent with the idea behind the rule (most of their false alarms between 0.2 and
  0.5 are nonsense changes inside exons) but also show its limit: several real splicing changes sit
  inside exons with low scores, where no threshold on SpliceAI helps.
- Whether the rule beats their flat 0.22 on their own variants needs the exon-edge label for each
  variant, which comes from the lookup. That is the analysis below.

## 3. Laboratories disagree on three variants

Among single-base changes scored by both this paper and the Milan cohort (Paterra 2022):

| Variant (classic name) | Seoul (this paper) | Milan (Paterra) | Reported score |
|---|---|---|---|
| c.5546G>A | no splicing change | exon loss (r.5206_5546del) | 0.32 |
| c.910C>T | partial exon loss alongside the normal message | no change | 0.30 |
| c.7846C>T | exon loss (r.7870_7970del) | no change | 0.08 |

All three score in or below the middle range. Truth for such variants depends on the laboratory and
method, which puts a ceiling on any measured accuracy and supports reporting them as "possible, do an
RNA study". c.5546G>A is one of the four misses that motivated the exon-edge rule; c.910C>T was one of
the two false alarms at 0.2 in the first set.

## 4. Counts and overlap

- 285 variants (199 single-base, 86 insertions or deletions); all 285 names read with no repair after
  conversion to the classic numbering; none lies in the exon the classic transcript lacks.
- Overlap, by classic name: 42 with the first cohorts (33 of them with an RNA result in Paterra), 19
  with Valero 2011, 1 with Morbidoni 2021, 10 with the known-answer panel. 54 distinct variants excluded.
- Fresh subset: 231 variants, 58 with a splicing change (38 at canonical sites) and 173 without.
  Among single-base changes: 160, of which 55 with a splicing change.
- No shared authors with Morbidoni 2021 (Padova), Paterra 2022 (Milan) or Valero 2011 (Madrid).
  Patient overlap cannot be checked: the table is per variant.

## 5. Analysis, fixed 2026-12-06

This set is NOT blind. The paper prints a SpliceAI score for every variant, and those scores were
seen during extraction (section 1). What had not been seen: our own lookups, and which variants carry
the exon-edge label. The plan therefore is:

1. Check our lookup against theirs: agreement of our maximum SpliceAI score with their reported score
   (difference within 0.05), every larger difference listed. Their web lookup and the Ensembl stored
   scores can differ, especially for insertions and deletions.
2. On the 231 fresh variants, with OUR scores: sensitivity and specificity with exact intervals for
   (a) 0.5 everywhere, (b) the exon-edge rule, (c) 0.2 everywhere, and (d) their 0.22, as a table.
   Canonical-site variants are reported separately and the main comparison is on the rest.
3. Paired comparison of (b) against (c) and (d): variants that change call, counted by truth.
4. Insertions and deletions reported separately from single-base changes.
5. No rule or threshold changes afterwards. Reported as an open-label test on published data.

Lookups needed: 240 of the 285 names are not in this workspace's stored answers (the Mac's store is
newer). The file sits in data/extracted/, so one run of run_all.command fetches them.

## 6. Not verified

- PMID (not printed); the MedCalc ROC result was not recomputed, only the counts at each cut-off.
- The supplementary PDF "Table S2_S3" holds primer lists only; the main text's pointer to those tables
  for the false-negative and false-positive score ranges appears to be a misreference to Table S1.
- "No position rule" rests on a full read of the main text; Figure 3 was read only through its caption.

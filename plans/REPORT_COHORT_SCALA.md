# Scala 2021 cohort: what it is and the analysis fixed in advance

Source: Scala M, et al. Genotype-Phenotype Correlations in Neurofibromatosis Type 1: A Single-Center
Cohort Study. Cancers 2021;13:1879. PMID 33919865, PMC8070780. Giannina Gaslini Institute, Genoa.
Data: the authors' Supplementary Table S1 (one row per patient) and S2 (one row per variant with the
authors' own ACMG criteria), downloaded by the user on 2026-12-06. Tables S3 to S7 are summaries.

## What the table holds

- 583 patients; 351 carry an NF1 change (232 are "wild type" on testing).
- 268 distinct variant names: 258 read by the tool's reader with no repair, 10 structural.
- Both numberings are given for every variant, which is an independent check of the tool's conversion.
- Phenotype per patient, including plexiform neurofibromas (76 of 583; 68 of the 351 with a variant).
- Spinal neurofibromas are NOT recorded. "Spinal tumors" in this table means astrocytoma (3 patients).
  This cohort therefore cannot replicate the spinal finding.

## What had been seen before this plan was written

The extraction printed plexiform counts by the AUTHORS' variant type (stop gain 29/100, frameshift
15/77, missense 6/85, splicing 10/49, whole-gene deletion 4/12). These are the paper's own labels,
not tool output, and the paper reports the same comparison. No tool score or class for these
variants had been seen when the plan below was fixed: about 250 names still needed a lookup.

## Analyses, fixed 2026-12-06 before any lookup

1. Numbering check: for every variant, the tool's conversion between the two transcripts against the
   authors' two columns. Reported as agree / disagree, each disagreement listed.
2. Primary: plexiform neurofibromas by tool class among the 351, truncating (NULL_TRUNCATING) against
   damaging missense (both MISSENSE_DAMAGING classes). Fisher exact test, odds ratio, and the same
   within the paper's three age bands (0-12, 13-18, 19 and over), because plexiform tumours are
   found more often with age.
3. Secondary, descriptive: plexiform rate for every tool class; how many variants the authors call
   missense, synonymous or nonsense that the tool classes as splicing; whole-gene deletions.
4. Evidence codes: the tool's PVS1, PM2 and PP3 against the authors' criteria in Table S2, as
   agreement counts. The authors used other predictors, so differences in PP3 are expected and are
   listed, not scored as errors.
5. No rule or threshold changes after the scores are seen. Anything added later is labelled post hoc.

## Limits

- A children's hospital cohort: 164 patients were tested from RNA and the rest from DNA, so the
  detection of splicing changes differs by method.
- 232 patients have no variant found; they are described, not analysed.
- One centre. Overlap with other Italian series was not checked patient by patient.

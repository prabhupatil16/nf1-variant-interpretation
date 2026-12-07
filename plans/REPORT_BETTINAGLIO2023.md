# Bettinaglio 2023: what it holds, and what may and may not be claimed from it

Source: Bettinaglio P, Mangano E, et al. New insights into the molecular basis of spinal
neurofibromatosis type 1. Eur J Hum Genet 2023. PMID 37217626, PMC10400572. Milan (Besta, Policlinico,
University of Milan, CNR). Files: the article and nine supplementary files, downloaded by the user
on 2026-12-06 and kept in data/sources/bettinaglio2023/.

## What each supplementary file holds

| File | Content | Patient rows? |
|---|---|---|
| MOESM1 (Word) | Sequencing methods and the gene lists of the two panels | no |
| MOESM2 (Word) | Table S2: primers for the syndecan expression assay | no |
| MOESM3 | Table S3: the 39 NF1 changes in the 3' third of the gene (23 spinal, 16 classic), DNA, RNA, protein, domain | one row per patient, no identifiers |
| MOESM4 | Table S4: variant type by gene third and group, with the authors' tests | counts |
| MOESM5 | Table S5: raw annotation of the six rare syndecan variants | variants |
| MOESM6 | Table S6: the six syndecan variants, with patient label and group | 6 patients |
| MOESM7 | Table S7: three APP variants and one SPRED1 variant, with patient label and group | 4 patients |
| MOESM8, MOESM9 | Tables S8, S9: syndecan expression statistics by group and by gene third | group statistics |

There is no table listing all 181 patients, and no table of every rare variant in the 286 genes.

## Are these new patients? No.

- The paper states that the 75 spinal and 106 classic NF1 variants are the ones "previously identified",
  citing Paterra 2022, the cohort already in this project.
- Check made here: all 39 rows of Table S3 match a Paterra row with the same DNA change in the same group.
- Four of the ten patient labels in Tables S6 and S7 (1214, 1165, 1085, 876) are Paterra patient numbers.
  The other six use a different label style (for example 190NF1sp, N46) and could not be matched by label.

So this is the same cohort with added measurements, not an independent one.

## What the authors found (their numbers, as printed)

1. Position in the gene. NF1 changes in the 3' third: 34.4% of spinal against 16% of classic patients,
   p = 0.006, odds ratio 2.277 (interval 1.31 to 5.7). Middle third lower in spinal: p = 0.038, odds
   ratio 0.49. Pooled with 25 unrelated spinal patients from an earlier report, p = 0.0016.
   (Table S4 lists 23 of 69 spinal and 16 of 98 classic changes in the 3' third; the percentages in the
   text use other denominators. Not reconciled here.)
2. Variant type within thirds (Table S4). In the 5' third: frameshift 21/42 classic against 5/28 spinal
   (p = 0.00619) and missense 2/42 against 9/28 (p = 0.0045). In the 3' third: stop-gain 6/16 classic
   against 1/23 spinal (p = 0.0127); missense 0/16 against 3/23, not tested.
3. Other genes. Six rare variants in the four syndecan genes, in five spinal patients and one classic
   patient; the authors class two as "probably pathogenic" and four as uncertain, by predictor agreement.
   Three APP variants (two classic, one spinal patient with no NF1 change found) and one SPRED1 variant
   (classic). No test of spinal against classic is reported for these: the counts are too small.
4. Expression. In blood cells of 16 spinal, 16 classic and 16 healthy people, SDC2 and SDC3 were higher
   in both patient groups than in controls. Grouped by gene third (39 patients), SDC2, SDC3 and SDC4 were
   higher with 3' changes than in controls, and SDC2 and SDC4 higher than with middle-third changes.

Multiple testing: Benjamini-Hochberg, with critical values printed for false discovery rates of 0.05,
0.025 and 0.01. The article reports results for the syndecans and for interactors of the 5' and middle
thirds; it does not report a gene-by-gene comparison across all 286 panel genes.

Caveats the paper itself carries, or that follow directly from its tables: small numbers for every
other-gene variant; "probably pathogenic" rests on predictors, without functional or segregation data;
expression was measured in blood cells, not in nerve or tumour tissue; thirds of the gene were chosen
by the authors as the unit of analysis.

## Rules fixed on 2026-12-06, before any tool score for these rows was looked at

(a) No replication claim. Nothing from this paper counts as a second test of the spinal missense
    finding, because the patients are the Paterra patients.
(b) What can be looked at here that Paterra alone did not allow, all exploratory and as counts only:
    - the tool's mechanism class for the 39 changes in the 3' third, spinal against classic, using the
      RNA result where the paper gives one (the authors' Table S3 lists RNA changes);
    - for the ten patients with a variant in another gene, the tool's class of their NF1 change beside
      the other-gene variant, as a list. No test: ten patients.
    The other-gene variants are not sent through the tool's lookup, which is specific to NF1.
(c) Multiple testing. Any comparison made on this file is reported with its raw p value and with a
    Benjamini-Hochberg adjustment over all comparisons made on this file, and labelled exploratory.
    No threshold or rule of the tool is changed on the strength of it.

## Reader outcome and lookups

Of the 39 NF1 names in Table S3, 37 were read with no repair and 2 are exon-level deletions classed by
rule. Every one is already among the Paterra variants, so no new lookup is needed for this paper.

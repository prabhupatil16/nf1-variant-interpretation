# Second dataset: a fresh splicing test (plan written before any score was seen)

Written 2026-12-06. No lookup for these variants had been made when this plan was written,
apart from the two variants already present in the first datasets, which are excluded below.

## Source

Morbidoni V, Baschiera E, Forzan M, et al. Hybrid Minigene Assay: An Efficient Tool to Characterize
mRNA Splicing Profiles of NF1 Variants. Cancers 2021;13(5):999. PMID 33673681, PMC7957615,
doi:10.3390/cancers13050999. University of Padova. Open access.

Independent of the first holdout (Paterra 2022, Milan): another centre and another method.
Here the truth is a laboratory minigene assay, not patient blood RNA. For 10 of the 29 variants
the paper also gives a patient RNA result, kept in `rna_change_reported`.

## What was extracted

`data/extracted/morbidoni2021_minigene.csv`, by `src/nf1study/extract_minigene.py`, from Tables 2 and 3.

| | Variants | Splicing changed in the minigene | Unchanged |
|---|---|---|---|
| Benign variants (Table 2) | 10 | 0 | 10 |
| Canonical splice sites (Table 3) | 5 | 5 | 0 |
| Other sites (Table 3) | 14 | 11 | 3 |
| Total | 29 | 16 | 13 |

The totals match the paper: 29 variants; 19 tested as disease variants, of which 14 intronic
(5 canonical) and 5 exonic. All 29 names were read by the reader with no repair.

## Overlap with earlier data, and what is excluded

- c.1466A>G is in the first 73-variant holdout and in the known-answer panel.
- c.3496+1G>A is in the first cohorts.

Both are excluded. The fresh test set is 27 variants: 14 with a splicing change, 13 without.
None of the 27 was used to write the exon-edge flag.

## Lookups

2 of the 29 are already answered (the two excluded ones). 27 need one run with internet on the Mac
(`run_all.command`). The same run also covers 9 names from the first datasets that the improved
reader repaired.

## Analysis, fixed now

Truth: `minigene_splice_change` (yes or no), exactly as extracted.

1. Primary: SpliceAI highest delta score at 0.5. Sensitivity and specificity with exact 95% intervals,
   on the 27 variants. Canonical-site variants count as positive calls whatever their score.
2. Secondary: the same at 0.2.
3. Exon-edge flag: among variants that Ensembl places in a splice region (not canonical), how many of
   those scoring 0.2 to 0.5 truly change splicing, and how many scoring below 0.2 do.
4. Sub-table by group (benign, canonical, other) and by variant kind (substitution, small deletion or
   duplication). SpliceAI gives no score for some insertions and deletions; those are reported as
   "no score" and left out of the rates, with their number stated.
5. No threshold is changed after the scores are seen. Any further analysis is labelled post hoc.

## Limits known in advance

- 27 variants is small; intervals will be wide.
- The variants were chosen by the authors as informative for a splicing assay, so they are enriched
  for positions near exon edges. Sensitivity here is not the sensitivity in an unselected series.
- A minigene shows what a variant does in a short artificial construct in cultured cells. The paper
  reports agreement with patient RNA where both exist, but they are not the same measurement.
- The paper names positions in classic numbering (NM_000267) with coordinates on the older genome
  build (GRCh37); only the c. names are used for lookups.

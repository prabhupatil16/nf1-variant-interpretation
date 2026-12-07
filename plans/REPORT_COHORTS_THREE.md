# Three more cohort papers: Veres 2025, Gjorgjievska 2023, Idrissova 2025

Read on 2026-12-06 from the PDFs the user supplied. Nothing here has been scored.

## What each paper holds

| Paper | Population (as the paper states) | Row per patient with a DNA change? | Extracted |
|---|---|---|---|
| Veres 2025, Biomedicines 13:146 | Hungary, 204 clinical, 45 variants analysed | No. Counts by variant type only; data "available on request" | nothing |
| Gjorgjievska 2023, Balkan Med J 40:252 | North Macedonia | Yes. Table 2: 30 variant-positive cases; Table 1: findings per case | `cohort_gjorgjievska2023.csv` |
| Idrissova 2025, Genes 16:1390 | Kazakhstan, 60 patients studied | No. Supplement lists variants with carrier counts and shared features | `cohort_idrissova2025_variants.csv` (variant-level) |

## Gjorgjievska 2023

- 30 cases in Table 2: 27 small variants and 3 large deletions (one multi-exon, two of 1.4 Mb).
- 28 have a usable name. Two are unreadable as printed and were NOT repaired: `c.208delAl` (case 1)
  and `c.5609G>` with no new base (case 33). Both are marked in the `doubtful` column.
- Names are printed on NM_001042492.3. The classic name is derived by the project's numbering rule
  and tested on a known pair (c.5609G>A = c.5546G>A). The lookup will confirm each one.
- Phenotypes in Table 1: cafe-au-lait, freckling, "neurofibromas > 2 / plexiform neurofibroma" as ONE
  column, optic glioma, Lisch nodules, bone lesion, first-degree relative. They were read by character
  position from rotated headings, so the whole block is marked `phenotype_read_by_position`.
  Six cases were checked by eye against the page; the rest were not.
- Spinal neurofibromas: not recorded. Plexiform neurofibromas: not recorded separately.
- Protein names that wrap over two lines (4 rows) are left empty.

## Idrissova 2025

- 36 variant names captured from Tables S1 and S2; 5 more in the text are split across lines
  (for example `c.6704+`, `c.479+2`, `c.2252-`) and are not captured, including all of Table S3.
- Every row is marked `check_against_pdf`. No phenotype is attached: the features cell covers all
  carriers of a variant together, and the paper's own text says plexiform neurofibromas were
  recorded, but not per patient in a way this extraction can use.
- Use: more variant names for the reader and the lookup, from a population not otherwise covered.

## Reader outcomes

| File | Distinct names | Read | Structural | Repaired | Unreadable |
|---|---|---|---|---|---|
| Gjorgjievska | 26 | 24 | 2 | 0 | 0 (2 printed names withheld as doubtful) |
| Idrissova | 35 | 35 | 0 | 0 | 0 (5 wrapped names not captured) |

Old-style single-position insertions (such as c.6403insGA): none in these two files.
Lookups still needed, counted against this workspace's older store: 20 of 26 and 26 of 35.

## Analysis fixed before any score

- Neither new file can join the plexiform analysis defined in REPORT_COHORT_SCALA.md. Gjorgjievska
  merges plexiform with "more than two neurofibromas", and Idrissova has no patient rows. Pooling them
  with Scala's plexiform column would mix definitions, so they are kept out.
- Gjorgjievska, descriptive only (n = 28): the merged neurofibroma column by tool class, reported as
  counts with ages, no test.
- Both files: reader and numbering checks, and the count of printed-missense or silent variants that
  the tool classes as splicing.
- The spinal finding cannot be tested on any of the three.

## Running total of patients with a usable variant and clinical features

| Cohort | Patients with a usable variant |
|---|---|
| Paterra 2022 (three tables) | 181 |
| Napolitano 2022 | 85 |
| Scala 2021 | 351 |
| Fei 2025 | 28 |
| Gjorgjievska 2023 | 28 |
| Alkindy 2012 | 8 |
| **Total** | **681** |

Counted from the files in `data/extracted/` as rows with a non-empty variant. Not included: Valero
2011 (93 patients, variant and RNA only), and the Bettinaglio file being prepared by another job,
which comes from the same group as Paterra and may hold the same people.

## One thing the scorer needs

`score_variants.py` looks every name up on the classic transcript. That is why these files carry a
converted classic name. A name given with its transcript prefix would be safer; the reader already
understands the prefix, but the scorer does not yet use the numbering the reader returns.

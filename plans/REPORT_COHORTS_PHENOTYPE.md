# More cohorts with patient-level genotype and phenotype

Written 2026-12-06, before any score for these patients was looked at. Sources were read through the
PubMed full-text connector. Nothing here is typed from memory.

## What was usable

| Source | Patients | Population | Why it qualifies |
|---|---|---|---|
| Fei 2025, Orphanet J Rare Dis, PMID 40410838, doi 10.1186/s13023-025-03807-z | 28 from 22 families | China | Table 2 has one row per patient; Table 1 gives each family's variant |
| Alkindy 2012, Hum Genomics, PMID 23244495, doi 10.1186/1479-7364-6-12 | 18 | United Kingdom | Table 2 has patient rows, but only for the patients without neurofibromas |

## What was not usable, and why

| Source | Reason |
|---|---|
| Scala 2021 (PMC8070780) | Main text is counts per variant type; patient rows are not in it |
| Well 2021 (PMC8376946) | Whole-body MRI cohort with spinal findings, but tables are group counts; patient rows only in supplements |
| Veres 2025 (PMC11762399) | Counts by age group and variant type only |
| Idrissova 2025 (PMC12652172) | Counts only; patient rows in supplementary tables |
| Gjorgjievska 2023 (PMC10339848) | Tables 1 and 2 hold patient rows, but the connector returned only their titles |
| Bettinaglio 2023 (PMC10400572) | Publisher does not release the full text through PubMed Central |
| Corsello 2018 (PMC5885309) | Lists new mutations only, no phenotype per patient |
| Pacot 2025 (PMC12703300), Koczkowska 2020 (PMC6973139), Forde 2022 (PMC8904810) | Variant-selected series reported as counts per group, not per patient |

Gjorgjievska 2023 (30 patients, North Macedonia), Idrissova 2025 (58 children, Kazakhstan, plexiform
neurofibromas recorded) and Well 2021 (spinal MRI) are worth a manual download of their tables.

## Running total of extracted individuals

| Set | Individuals | Phenotype per patient |
|---|---|---|
| Paterra 2022 | 207 | yes, spinal status |
| Napolitano 2022 | 85 | yes, severity group |
| Fei 2025 | 28 | yes |
| Alkindy 2012 | 18 | yes, selected subgroup |
| **With genotype and phenotype** | **338** | |
| Valero 2011 | 93 | no (variant and RNA only) |
| **All patient-level rows** | **431** | |

The Padova minigene set is variant-level and is not counted here.

## What each new source records

**Fei 2025.** Sex, age, height, cafe-au-lait macules, neurofibromas, myopia, bone lesions (mostly
scoliosis), intellectual disability, brain MRI findings, malignancy. The neurofibroma column mixes
plexiform and cutaneous tumours in one field ("Neurofibromas represents a combination of both").
Spinal neurofibromas are not recorded. Plexiform neurofibromas are not recorded separately.

**Alkindy 2012.** Sex, age, NIH criteria, cutaneous/subcutaneous neurofibromas, plexiform
neurofibromas (PNF), spinal neurofibromas (SpNF), cafe-au-lait macules, freckling, other
complications. All 18 were chosen for having no cutaneous or subcutaneous neurofibromas; 3 have a
plexiform neurofibroma and none has a spinal neurofibroma.

## Can they replicate the spinal finding?

No. The spinal finding (damaging missense enriched, truncating depleted in spinal NF) needs a cohort
that records spinal status in patients not selected on it. Fei 2025 does not record it. Alkindy 2012
records it, but all 18 are negative and the group was selected on a related feature, so there is no
comparison to make. No test of the spinal finding will be run on either set.

## Analyses fixed in advance

Classes come from classify.classify with the rules as they stand on 2026-12-06. No rule or threshold
changes after scores are seen. Related patients share a variant, so every test is run once on all
patients and once on one patient per family (the first row of each family).

Fei 2025 (n = 28, 22 families):
1. Descriptive: mechanism class per patient, against the paper's variant type. Any missense or silent
   name that the tool calls a splicing change is listed (c.1466A>G is expected from earlier sets and
   is not a new finding).
2. Exploratory, age-stratified because the paper shows neurofibromas and bone lesions rise with age:
   neurofibromas present versus class group (truncating + splice + structural, against missense), in
   patients aged 18 or more. Fisher's exact test, two-sided. With about 15 adults and few missense
   carriers this cannot be more than descriptive, and it will be reported as such whatever it shows.
3. The p.Arg1809Cys family (two adults) is checked against the published mild phenotype: no
   neurofibromas expected. This is a consistency check on two people, not a test.

Alkindy 2012 (n = 18): descriptive only. Share of each class among patients without neurofibromas.
Six missense and four nonsense changes are named by protein only and cannot be scored until a DNA
name is found; they are counted by the paper's own type.

## Reader outcomes

| Source | Distinct names | Read | Repaired | Structural | Unreadable | No DNA name |
|---|---|---|---|---|---|---|
| Fei 2025 | 19 | 18 | 0 | 1 | 0 | 0 |
| Alkindy 2012 | 8 with a c. name | 3 | 1 | 0 | 4 | 10 patients (protein name only) |

The four unreadable Alkindy names are old-style insertions written at a single position
(c.6403insGA, c.5406insT, c.6791insA, c.3721-3722 ins A). The reader does not guess where the inserted
bases go. This is a gap in the reader worth closing: an insertion "at N" conventionally means between
N and N+1.

Lookups needed with internet: 13 for Fei 2025 and 4 for Alkindy 2012, counted against the stored
answers in this workspace, which are older than the Mac's; the true number on the Mac will be lower.

## Possible patient overlap

- Fei 2025 also analyses 235 patients taken from four earlier papers (its Supplementary Table 2).
  Only its own 28 patients are extracted here, so there is no double counting from that.
- Alkindy 2012 is a UK-wide referral series from Cardiff. No other extracted set is from the UK.
- Bettinaglio 2023, if obtained later, comes from the same Milan group as Paterra 2022 and must be
  de-duplicated against it.
- Overlap was checked by centre and by reading the methods, not patient by patient.

## Not verified

- The two source tables were copied by hand from the connector's output into data/sources/, because
  the connector did not save them as files. Totals are checked by test against the numbers the papers
  print; individual cells were not re-checked against the journal PDF.
- Alkindy 2012 prints "M11491" for one missense change, almost certainly a misprint of M1149 with a
  following letter. It is kept exactly as printed and not interpreted.
- Fei 2025 gives no variant type per row; type_reported is left empty.

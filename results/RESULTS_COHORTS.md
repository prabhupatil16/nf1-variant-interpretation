# Patient cohorts: results of the analyses fixed in advance

Written by `python -m nf1study.analyze_cohorts`. Do not edit by hand: run the module again and this file is rewritten.
Scored table used: 1095 rows, fingerprint `ba917514809b`. If the scored table is regenerated, the numbers below change with it.

Plans: REPORT_COHORT_SCALA.md, REPORT_COHORTS_PHENOTYPE.md, REPORT_COHORTS_THREE.md, REPORT_BETTINAGLIO2023.md. No rule or threshold of the tool was changed. Anything not in a plan is marked POST HOC.

## What to take from this, in six lines

1. Scala, primary test: plexiform neurofibromas in 44/176 (25%) patients with a truncating variant and in 4/63 (6%) with a damaging missense variant. Odds ratio 4.917, exact 95% interval 1.666 to 19.6, Fisher p = 0.0009. The paper's own labels give 44/177 (25%) against 6/85 (7%), so this is the paper's finding seen through the tool's classes. It weakens in adults (see 1b).
2. Scala, numbering check: the tool's conversion agrees with the authors' two columns for 256 of 258 variants by rule and 255 of 256 by lookup. Each disagreement is listed below.
3. Scala, evidence codes against the authors' own (256 variants): PVS1 agrees in 243/256 (95%), PM2 in 251/256 (98%), PP3 in 68/256 (27%). Most PP3 differences (156) are one rule: the tool does not add PP3 once PVS1 applies.
4. POST HOC, Scala: in the authors' own annotation table, 61 of 265 variants are annotated at another place: the annotation carries the same number in the longer numbering (63 coding positions away), as if the classic name had been read in the longer numbering. For 6 of them the kind of change comes out different there (for example a splice-site change annotated as missense).
5. The small cohorts are descriptive. None of them can test the spinal finding, and Scala does not record spinal neurofibromas.
6. Patients with a variant entry and clinical features: 682 people (682 with a tool class in this run). The earlier count of 681 counted rows; see the last section.

## 1. Scala 2021 (Genoa): 583 patients, 351 with an NF1 change

Seen before the plan was fixed: the extraction printed plexiform counts by the AUTHORS' variant type (stop gain 29/100, frameshift 15/77, missense 6/85, splicing 10/49, whole-gene deletion 4/12). Those are the paper's own labels, not tool output, and the paper reports the same comparison. No tool score or class for these variants had been seen when the plan was fixed: about 250 names still needed a lookup.
The analysis code was written from the plan before any plexiform count by tool class was looked at.

Checks on the file: 583 patients, 351 with a variant, 268 distinct names; plexiform neurofibromas in 76/583 (13%) of all and 68/351 (19%) of those with a variant.
Patients whose variant has no tool class: 0.
Scored, but flagged for a person to look at: c.7846C>T (paper says residue 2625, annotator says 2616).

### 1a. Numbering check (plan item 1)

- By rule (classic name, plus 63 from c.4111 on, against the authors' second column): 256 of 258 agree.
  - `c.4276_4282delCAGAGTAinsAG` is printed as `c.4276_4282delCAGAGTAinsAG` in the second column; the tool's rule gives `c.4339_4345delinsAG`.
  - `c.7089_7094delTAACTT` is printed as `c.7159_7164delAACTTT` in the second column; the tool's rule gives `c.7152_7157del`.
- By lookup (the name the lookup service returns in the longer numbering): 255 of 256 agree (253 letter for letter, 2 the same change with the insertion or deletion named at its standard position).
  - `c.4276_4282delCAGAGTAinsAG`: authors print `c.4276_4282delCAGAGTAinsAG`, the lookup gives `c.4339_4345delinsAG`.
  - Not checked by lookup (no single looked-up row; exon-level changes are classed by rule without a lookup): c.61_288del, c.205_288del.
- Across every looked-up variant in the project, the lookup service's own two names differ exactly as the rule says in 1062 of 1062 rows.

### 1b. Primary: plexiform neurofibromas, truncating against damaging missense (plan item 2)

| Patients | Truncating: with plexiform | Damaging missense: with plexiform | Odds ratio | Exact 95% interval | Fisher p |
|---|---|---|---|---|---|
| All 351 with a variant | 44/176 (25%) | 4/63 (6%) | 4.917 | 1.666 to 19.6 | 0.0009 |
| Age 0-12 (n = 145) | 15/73 (20%) | 1/28 (4%) | 6.983 | 0.9619 to 304.7 | 0.0374 |
| Age 13-18 (n = 87) | 12/41 (29%) | 1/18 (6%) | 7.034 | 0.8679 to 318.1 | 0.0489 |
| Age 19 and over (n = 119) | 17/62 (27%) | 2/17 (12%) | 2.833 | 0.5541 to 27.84 | 0.2192 |

An odds ratio above 1 means plexiform neurofibromas are more frequent with truncating variants. One overall test and three age-band tests were planned; no correction for the four was planned and none is applied. The table has no family number, so relatives are counted as separate patients (123 patients carry a variant that another patient in the table also carries).
POST HOC sensitivity check (first-listed patient for each distinct variant): truncating 26/126 (21%), damaging missense 4/57 (7%), odds ratio 3.445, Fisher p = 0.0295.
POST HOC, descriptive: variants carried by three or more patients (with plexiform / patients). Damaging missense: `c.5425C>T` 0/5. Truncating: `c.574C>T` 4/7, `c.6792C>A` 3/7, `c.3721C>T` 2/5, `c.2041C>T` 1/4, `c.6709C>T` 1/4, `c.910C>T` 1/4, `c.1246C>T` 1/3, `c.1381C>T` 1/3, `c.3457_3460delCTCA` 0/3, `c.4537C>T` 0/3, `c.496_497delGT` 0/3, `c.499_502delTGTT` 1/3, `c.5839C>T` 0/3.
Context, not a new test: with the authors' own labels the same contrast is 44/177 (25%) for stop gain or frameshift against 6/85 (7%) for missense (odds ratio 4.356, Fisher p = 0.0004). Those counts had been seen before the plan and the paper reports this comparison itself. So the primary result is the paper's finding seen through the tool's classes, not an independent discovery. What the tool changes: of the patients the authors label missense, by tool class (with plexiform / patients): MISSENSE_DAMAGING_NONGRD 3/52, MISSENSE_DAMAGING_GRD 1/11, MISSENSE_TOLERATED 0/9, SPLICE_PREDICTED 2/9, BENIGN_BY_FREQUENCY 0/2, MISSENSE_AMBIGUOUS 0/2.

### 1c. Secondary, descriptive (plan item 3)

| Tool class | Patients | With plexiform | Exact 95% interval |
|---|---|---|---|
| NULL_TRUNCATING | 176 | 44/176 (25%) | 0.188 to 0.321 |
| MISSENSE_DAMAGING_NONGRD | 52 | 3/52 (6%) | 0.012 to 0.159 |
| SPLICE_CANONICAL | 36 | 6/36 (17%) | 0.064 to 0.328 |
| SPLICE_PREDICTED | 23 | 6/23 (26%) | 0.102 to 0.484 |
| INFRAME_INDEL | 13 | 2/13 (15%) | 0.019 to 0.454 |
| MULTI_EXON_CNV | 13 | 2/13 (15%) | 0.019 to 0.454 |
| WHOLE_GENE_DELETION | 12 | 4/12 (33%) | 0.099 to 0.651 |
| MISSENSE_DAMAGING_GRD | 11 | 1/11 (9%) | 0.002 to 0.413 |
| MISSENSE_TOLERATED | 9 | 0/9 (0%) | 0.0 to 0.336 |
| BENIGN_BY_FREQUENCY | 2 | 0/2 (0%) | 0.0 to 0.842 |
| MISSENSE_AMBIGUOUS | 2 | 0/2 (0%) | 0.0 to 0.842 |
| NO_PREDICTED_EFFECT | 1 | 0/1 (0%) | 0.0 to 0.975 |
| START_LOSS | 1 | 0/1 (0%) | 0.0 to 0.975 |

- Authors' label "Missense": 74 distinct variants; the tool classes 6 as splicing: `c.1466A>G` (predicted, SpliceAI 0.99, 1 patient), `c.1885G>A` (predicted, SpliceAI 0.99, 2 patients), `c.4306A>G` (predicted, SpliceAI 0.77, 2 patients), `c.479G>T` (predicted, SpliceAI 0.87, 1 patient), `c.6858G>C` (predicted, SpliceAI 0.99, 1 patient), `c.7126G>A` (predicted, SpliceAI 0.5, 2 patients).
- Authors' label "Synonymous (exon skipping)": 1 distinct variant; the tool classes 1 as splicing: `c.2709G>A` (predicted, SpliceAI 0.62, 1 patient).
- Authors' label "Stop gain": 60 distinct variants; the tool classes 0 as splicing.
  - Class unchanged (a stop or frameshift comes first in the rules) but a splicing change is also predicted: `c.5722G>T` (SpliceAI 0.57).
- Whole-gene deletions: 12 patients, plexiform in 4/12 (33%); ages 6, 7, 9, 10, 10, 11, 13, 15, 16, 20, 37, 44.

### 1d. Evidence codes against the authors' criteria (plan item 4)

256 variants are in both the patient table and the authors' Table S2 and have one scored row. Not in Table S2: `c.1260+1_1260+2insT`, `c.4368-9T>G`. In Table S2 but with no patient under that name: 9.

| Code | Both | Tool only | Authors only | Neither | Agree |
|---|---|---|---|---|---|
| PVS1 | 155 | 5 | 8 | 88 | 243/256 (95%) |
| PM2 | 247 | 0 | 5 | 4 | 251/256 (98%) |
| PP3 | 60 | 13 | 175 | 8 | 68/256 (27%) |

In 53 of these 256 variants the authors' annotation row is for another position (section 1e). Agreement where the authors' row is for the variant itself: PVS1 194/203 (96%), PM2 198/203 (98%), PP3 59/203 (29%).

- PVS1. Where both give it, the tool's strength is: review 31, very strong 124 ('review' means the decision tree needs a person: canonical splice sites, start loss, last-exon stops, exon-level changes).
  - Tool only: `c.204+1_204+2insT` (tool class SPLICE_CANONICAL; authors: PM2, PP3).
  - Tool only: `c.4154delG` (tool class NULL_TRUNCATING; authors: PM2, PP3). The authors' annotation row is for another position (see 1e).
  - Tool only: `c.5205+1G>C` (tool class SPLICE_CANONICAL; authors: PM1, PM2, PP2, PP3). The authors' annotation row is for another position (see 1e).
  - Tool only: `c.5242C>T` (tool class NULL_TRUNCATING; authors: PM1, PM2, PP2, PP3). The authors' annotation row is for another position (see 1e).
  - Tool only: `c.6580-1G>A` (tool class SPLICE_CANONICAL; authors: PM2, BP7). The authors' annotation row is for another position (see 1e).
  - Authors only: `c.2851-5_2851-2dupTTTA` (tool class NO_PREDICTED_EFFECT; authors: PVS1, PM2, PP3).
  - Authors only: `c.479G>T` (tool class SPLICE_PREDICTED; authors: PVS1, PM2, PM5, PP2, PP3).
  - Authors only: `c.5546G>A` (tool class MISSENSE_DAMAGING_NONGRD; authors: PVS1, PM2, PP2, PP3, PP5).
  - Authors only: `c.5791T>C` (tool class MISSENSE_DAMAGING_NONGRD; authors: PVS1, PM2, PP2, PP3, PP5).
  - Authors only: `c.60G>C` (tool class MISSENSE_DAMAGING_NONGRD; authors: PVS1, PM2, PP2, PP3).
  - Authors only: `c.61_288del` (tool class MULTI_EXON_CNV; authors: PVS1, PM2, PP3).
  - Authors only: `c.7126G>A` (tool class SPLICE_PREDICTED; authors: PVS1, PM2, PP2, PP3, PP5).
  - Authors only: `c.730G>A` (tool class MISSENSE_AMBIGUOUS; authors: PVS1, PM2, PP2).
- PM2. Authors only, by reason: gnomAD frequency between the tool's PM2 limit and its too-common limit: no code: 3; no frequency lookup (structural): 2.
  - `c.1541_1542delAG`: highest gnomAD frequency 1.318e-05; tool codes: PVS1 (very strong).
  - `c.2041C>T`: highest gnomAD frequency 1.315e-05; tool codes: PVS1 (very strong).
  - `c.205_288del`: highest gnomAD frequency None; tool codes: none.
  - `c.574C>T`: highest gnomAD frequency 1.316e-05; tool codes: PVS1 (very strong).
  - `c.61_288del`: highest gnomAD frequency None; tool codes: none.
- PP3. Authors only: 175, of which 156 because the tool already gives PVS1 and by the ClinGen rule does not add PP3. Where neither side uses PVS1 (88 variants), PP3 agrees in 59/88 (67%). The authors used other predictors, so these are differences, not errors:
  - Authors only: `c.1858_1884dupAGTTCCTGTCACTTTCTCCTTTTTTAC` (tool class INFRAME_INDEL, AlphaMissense None, SpliceAI None).
  - Authors only: `c.205_288del` (tool class MULTI_EXON_CNV, AlphaMissense None, SpliceAI None).
  - Authors only: `c.2252G>C` (tool class MISSENSE_DAMAGING_NONGRD, AlphaMissense 0.7317, SpliceAI 0.17).
  - Authors only: `c.2338_2343delACACAT` (tool class INFRAME_INDEL, AlphaMissense None, SpliceAI None).
  - Authors only: `c.2851-5_2851-2dupTTTA` (tool class NO_PREDICTED_EFFECT, AlphaMissense None, SpliceAI None).
  - Authors only: `c.2970_2972delAAT` (tool class INFRAME_INDEL, AlphaMissense None, SpliceAI 0.0).
  - Authors only: `c.3460A>G` (tool class MISSENSE_AMBIGUOUS, AlphaMissense 0.4828, SpliceAI 0.09).
  - Authors only: `c.374G>T` (tool class MISSENSE_DAMAGING_NONGRD, AlphaMissense 0.6431, SpliceAI 0.04).
  - Authors only: `c.4019_4021delTTC` (tool class INFRAME_INDEL, AlphaMissense None, SpliceAI 0.0).
  - Authors only: `c.4097A>G` (tool class MISSENSE_DAMAGING_GRD, AlphaMissense 0.7428, SpliceAI 0.0).
  - Authors only: `c.4510A>T` (tool class MISSENSE_TOLERATED, AlphaMissense 0.3028, SpliceAI 0.0).
  - Authors only: `c.61_288del` (tool class MULTI_EXON_CNV, AlphaMissense None, SpliceAI None).
  - Authors only: `c.660_665delTTGGAA` (tool class INFRAME_INDEL, AlphaMissense None, SpliceAI None).
  - Authors only: `c.6782C>T` (tool class MISSENSE_TOLERATED, AlphaMissense 0.1292, SpliceAI 0.01).
  - Authors only: `c.7089_7094delTAACTT` (tool class INFRAME_INDEL, AlphaMissense None, SpliceAI None). The authors' annotation row is for another position (see 1e).
  - Authors only: `c.7096_7101delAACTTT` (tool class INFRAME_INDEL, AlphaMissense None, SpliceAI None). The authors' annotation row is for another position (see 1e).
  - Authors only: `c.7186_7188delCTA` (tool class INFRAME_INDEL, AlphaMissense None, SpliceAI 0.0). The authors' annotation row is for another position (see 1e).
  - Authors only: `c.7199A>G` (tool class MISSENSE_TOLERATED, AlphaMissense 0.0503, SpliceAI 0.01). The authors' annotation row is for another position (see 1e).
  - Authors only: `c.8431C>T` (tool class MISSENSE_DAMAGING_NONGRD, AlphaMissense 0.5832, SpliceAI 0.01).
  - Tool only: `c.1721+3A>G` (tool class SPLICE_PREDICTED, AlphaMissense None, SpliceAI 0.55; authors: PM2, PP1, PP2,PP5).
  - Tool only: `c.2709G>A` (tool class SPLICE_PREDICTED, AlphaMissense None, SpliceAI 0.62; authors: PS3 (exon skipping), PM2, BP7).
  - Tool only: `c.288+5G>A` (tool class SPLICE_PREDICTED, AlphaMissense None, SpliceAI 0.97; authors: PM2, PP5, BP4).
  - Tool only: `c.4515-3T>G` (tool class SPLICE_PREDICTED, AlphaMissense None, SpliceAI 0.65; authors: PM2, PP4, PP5).
  - Tool only: `c.479+5G>A` (tool class SPLICE_PREDICTED, AlphaMissense None, SpliceAI 0.55; authors: PM2, PP5).
  - Tool only: `c.479+5G>T` (tool class SPLICE_PREDICTED, AlphaMissense None, SpliceAI 0.51; authors: PM2).
  - Tool only: `c.5125A>C` (tool class MISSENSE_DAMAGING_NONGRD, AlphaMissense 0.9598, SpliceAI 0.05; authors: PM1, PM2, PP2). The authors' annotation row is for another position (see 1e).
  - Tool only: `c.5205+5G>A` (tool class SPLICE_PREDICTED, AlphaMissense None, SpliceAI 0.81; authors: PM2, PP5).
  - Tool only: `c.587-3C>G` (tool class SPLICE_PREDICTED, AlphaMissense None, SpliceAI 0.66; authors: PM2, BP4).
  - Tool only: `c.6579G>A` (tool class SPLICE_PREDICTED, AlphaMissense None, SpliceAI 0.89; authors: PM2, BP7). The authors' annotation row is for another position (see 1e).
  - Tool only: `c.6756+3A>G` (tool class SPLICE_PREDICTED, AlphaMissense None, SpliceAI 0.8; authors: PM2, PP5).
  - Tool only: `c.730G>A` (tool class MISSENSE_AMBIGUOUS, AlphaMissense 0.3473, SpliceAI 0.45; authors: PVS1, PM2, PP2).
  - Tool only: `c.7907+5G>A` (tool class SPLICE_PREDICTED, AlphaMissense None, SpliceAI 0.92; authors: PM2, PP4).
- The authors' table has two rows per variant. In 7 variants the two rows differ (for example PP5 on one row and PP6 on the other); the NM_000267.3 row is used: `c.2338_2343delACACAT`, `c.2252G>C`, `c.4154delG`, `c.4281T>A`, `c.4306A>C`, `c.4306A>G`, `c.4510A>T`.
- Remarks the authors left in their table, kept as printed: `c.496_497delGT` "sbagliata c.495_496delTG"; `c.528T>A` "infatti non refertata".

### 1e. POST HOC: the authors' annotation table reads some names in the wrong numbering

This was not in the plan. It was found while comparing evidence codes, and it is counted from the authors' own columns, not from memory.
Table S2 files each of its 265 variants under the classic name and prints beside it what the authors' annotation program made of it. For 204 variants the annotation is for the variant itself. For 61 it is for the position that carries the same number in the longer transcript (63 coding positions earlier, or inside the exon only that transcript has). All of these names lie at c.4111 or beyond (yes); the table holds 117 names from c.4111 on, so about half of them are affected. 65 patients in Table S1 carry one of them.
From c.4111 on, 40 of 41 deletions, duplications and insertions are affected, and 21 of 76 substitutions. That is the pattern expected if the program can notice the mistake only when the reference letter does not fit at the wrong place, which is about one time in four by chance; this explanation is ours and was not tested.

For 6 of them the kind of change is different at the wrong place:

| Filed under | Authors' annotation is for | Authors' consequence | Our lookup of the filed name |
|---|---|---|---|
| `c.4154delG` | `c.4110+3865del` | intron_variant | frameshift_variant (NULL_TRUNCATING) |
| `c.5205+1G>C` | `c.5143G>C` | missense_variant | splice_donor_variant (SPLICE_CANONICAL) |
| `c.5242C>T` | `c.5179C>T` | missense_variant | stop_gained (NULL_TRUNCATING) |
| `c.6641+1G>T` | `c.6579G>T` | missense_variant, splice_region_variant | splice_donor_variant (SPLICE_CANONICAL) |
| `c.6999+1G>C` | `c.6937G>C` | missense_variant | splice_donor_variant (SPLICE_CANONICAL) |
| `c.7694C>G` | `c.7631C>G` | missense_variant | stop_gained (NULL_TRUNCATING) |

Not compared, because the authors typed their own word instead of a program term: `c.6579G>A`, `c.6580-1G>A`.

What this does and does not mean. The patients' variants in Table S1 are not in question: our lookups use the classic names and the lookup service confirms the reference letter of every substitution. What is affected is the authors' computed evidence for these rows (consequence, predictor scores, population frequency), and through it some of their criteria. It is one table in one paper; we have not asked the authors. It is the mistake the tool's numbering check exists to catch.

POST HOC lookup check (not an accuracy test): the highest SpliceAI score from our lookup is within 0.05 of the value printed in the authors' table for 210 of 235 variants: 183/188 where the authors' row is for the variant itself, 27/47 where it is for another position. Larger differences among rows that are for the variant itself: `c.1658A>G` (ours 0.06, theirs 0.0), `c.3460A>G` (ours 0.09, theirs 0.0), `c.4537C>T` (ours 0.16, theirs 0.0), `c.5594T>C` (ours 0.08, theirs 0.0), `c.6950T>C` (ours 0.12, theirs 0.05).

Limits (from the plan): a children's hospital; 164 patients were tested from RNA and the rest from DNA, so splicing changes are found unevenly; 232 patients with no variant are described, not analysed; one centre; overlap with other Italian series was not checked patient by patient. Spinal neurofibromas are not recorded, so this cohort cannot test the spinal finding.

## 2. Fei 2025 (China): 28 patients, 22 families

Tool class per patient: MISSENSE_DAMAGING_NONGRD 3, MULTI_EXON_CNV 2, NULL_TRUNCATING 17, SPLICE_CANONICAL 6. Fei 2025 has no type column; the kind is read from the printed protein name, or from the DNA name when there is none.

| Kind of change the paper prints | Tool class | Patients |
|---|---|---|
| deletion_or_duplication | MULTI_EXON_CNV | 2 |
| frameshift | NULL_TRUNCATING | 12 |
| missense | MISSENSE_DAMAGING_NONGRD | 3 |
| nonsense | NULL_TRUNCATING | 5 |
| splice | SPLICE_CANONICAL | 6 |

Missense or silent changes that the tool calls splicing: none.

Exploratory, adults only (18 or older): neurofibromas present, loss-type classes (truncating, splicing, structural) against missense.

| Patients | Loss-type: with neurofibromas | Missense: with neurofibromas | Odds ratio | Exact 95% interval | Fisher p |
|---|---|---|---|---|---|
| All adults (n = 15) | 12/13 (92%) | 0/2 (0%) | not defined | 0.9205 to no upper limit | 0.0286 |
| One per family (n = 9) | 8/8 (100%) | 0/1 (0%) | not defined | 0.2051 to no upper limit | 0.1111 |

This is descriptive whatever it shows (plan): few adults, and the only missense adults are one family. The paper's neurofibroma column mixes cutaneous and plexiform tumours.
p.Arg1809Cys family (consistency check on two people, not a test): F25-1, age 34, neurofibromas printed as '-', tool class MISSENSE_DAMAGING_NONGRD; F25-2, age 61, neurofibromas printed as '-', tool class MISSENSE_DAMAGING_NONGRD. Both without neurofibromas, as the published mild phenotype expects.

## 3. Alkindy 2012 (UK): 18 patients chosen for having no cutaneous neurofibromas

Descriptive only (plan). By the paper's own type: Frameshift 7, Missense 6, Nonsense 4, Splice-site 1. 10 are named by protein only and cannot be scored; 8 have a DNA name, of which 8 have a tool class in this run and 0 have none yet (not read, or read and waiting for a lookup).

| Patient | As printed | Tool class or state |
|---|---|---|
| S149 | Missense K1423E | no DNA name (protein name only) |
| S174 | Missense W1931R | no DNA name (protein name only) |
| 462 | Missense F1193C | no DNA name (protein name only) |
| 482 | Missense W837R | no DNA name (protein name only) |
| 2198 | Missense M11491 | no DNA name (protein name only) |
| 2444 | Missense L1812P | no DNA name (protein name only) |
| 2483 | Nonsense R1748X | no DNA name (protein name only) |
| 2512 | Nonsense R416X | no DNA name (protein name only) |
| 2070 | Nonsense R461X | no DNA name (protein name only) |
| 2133 | Nonsense K1517X | no DNA name (protein name only) |
| 2199 | Frameshift c.6403insGA | NULL_TRUNCATING |
| 2277 | Frameshift c.3721-3722 ins A | NULL_TRUNCATING |
| 2278 | Frameshift c.7892-7893delAA | NULL_TRUNCATING |
| 1663 | Frameshift c.495delTGTT | NULL_TRUNCATING |
| 26445 | Frameshift c.5406insT | NULL_TRUNCATING |
| 870 | Frameshift c.6219 delT | NULL_TRUNCATING |
| 2276 | Frameshift c.6791insA | NULL_TRUNCATING |
| 2023 | Splice-site c.589-2 A > G | SPLICE_CANONICAL |

Plexiform neurofibroma printed in 3 of 18; spinal neurofibroma in 0 of 18. No test is possible or planned.

## 4. Gjorgjievska 2023 (North Macedonia): 30 cases, 28 with a usable name

Withheld as printed (not repaired): `c.208delAl` (#1), `c.5609G>` (#33). Tool class per patient: INFRAME_INDEL 2, MISSENSE_DAMAGING_NONGRD 1, MULTI_EXON_CNV 1, NULL_TRUNCATING 17, SPLICE_CANONICAL 4, SPLICE_PREDICTED 1, WHOLE_GENE_DELETION 2.

| Tool class | With "more than two neurofibromas or a plexiform" (ages) | Without (ages) | Not recorded |
|---|---|---|---|
| INFRAME_INDEL | 1 (3) | 1 (10) | 0 |
| MISSENSE_DAMAGING_NONGRD | 1 (12) | 0 (-) | 0 |
| MULTI_EXON_CNV | 0 (-) | 1 (8) | 0 |
| NULL_TRUNCATING | 11 (5, 7, 8, 8, 11, 12, 14, 16, 16, 22, 29) | 6 (3, 3, 7, 7, 11, 14) | 0 |
| SPLICE_CANONICAL | 2 (11, 11) | 2 (1, 15) | 0 |
| SPLICE_PREDICTED | 0 (-) | 1 (7) | 0 |
| WHOLE_GENE_DELETION | 0 (-) | 1 (9) | 1 |

Counts with ages, no test (plan). The paper merges plexiform with "more than two neurofibromas", so this is not pooled with Scala. Phenotypes were read by character position from rotated headings; six cases were checked by eye.
Reader: 26 distinct names; read_no_repair 24, structural 2. Numbering, by lookup: 24 of 24 agree with the printed longer-numbering name. Missense or silent changes that the tool calls splicing: none.

## 5. Idrissova 2025 (Kazakhstan): variant level only

35 distinct names, no patient rows, so no phenotype analysis (plan). Tool class per variant: MISSENSE_AMBIGUOUS 1, MISSENSE_DAMAGING_GRD 2, MISSENSE_DAMAGING_NONGRD 2, NOT_SCORED 1, NULL_TRUNCATING 27, SPLICE_PREDICTED 2. Reader: read_no_repair 35. Numbering, by lookup: 34 of 34 agree. Not scored: `c.6338A>C` (the lookup service refused the name as written). Of 8 variants the authors list as missense, the tool calls `c.1466A>G`, `c.1721G>A` splicing.

## 6. Bettinaglio 2023 (Milan): the Paterra patients again

No replication claim: these are the Paterra 2022 patients. Nothing here is a second test of the spinal finding.
Check: 39 of 39 rows of their Table S3 match a Paterra row with the same change in the same group.

Exploratory counts (rule b): tool class of the 39 changes in the 3' third of the gene, using the RNA result where the paper gives one.

| Class (with RNA) | Spinal (n = 23) | Classic (n = 16) |
|---|---|---|
| MISSENSE_DAMAGING_NONGRD | 2 | 0 |
| MULTI_EXON_CNV | 2 | 0 |
| NO_PREDICTED_EFFECT | 1 | 0 |
| NULL_TRUNCATING | 10 | 13 |
| SPLICE_CANONICAL | 6 | 3 |
| SPLICE_PREDICTED | 2 | 0 |

| Mechanism | Spinal | Classic | Fisher p, raw | Benjamini-Hochberg |
|---|---|---|---|---|
| truncating | 10/23 | 13/16 | 0.0242 | 0.0966 |
| splicing (predicted, canonical or measured in RNA) | 8/23 | 3/16 | 0.4707 | 0.5034 |
| damaging missense | 2/23 | 0/16 | 0.5034 | 0.5034 |
| exon-level or whole-gene deletion | 2/23 | 0/16 | 0.5034 | 0.5034 |

Exploratory, reported with raw and adjusted p as rule (c) requires. 39 patients from one third of the gene, already part of the first cohort: no claim is made from this table.

Patients with a variant in another gene (a list, no test):

| Patient | Group | Other gene | Authors' call | NF1 change | Tool class of the NF1 change |
|---|---|---|---|---|---|
| 190NF1sp | SNF | SDC1 | likely pathogenic | label not matched to a Paterra patient | - |
| 34NF1c | CLASSIC NF1 | SDC1 | uncertain | label not matched to a Paterra patient | - |
| N46 | SNF | SDC2 | likely pathogenic | label not matched to a Paterra patient | - |
| 157NF1sp | SNF | SDC3 | uncertain | label not matched to a Paterra patient | - |
| N33 | SNF | SDC3 | uncertain | label not matched to a Paterra patient | - |
| N1 | SNF | SDC4 | uncertain | label not matched to a Paterra patient | - |
| 1214 | CLASSIC NF1 | APP | Likely pathogenic | c.5546G > A | MISSENSE_DAMAGING_NONGRD |
| 1165 | CLASSIC NF1 | APP | Likely pathogenic | c.2991-2A > G | SPLICE_CANONICAL |
| 1085 | SNF | APP | Likely pathogenic | NEGATIVE | no NF1 change found |
| 876 | CLASSIC NF1 | SPRED1 | Likely pathogenic | c.3785delC | NULL_TRUNCATING |

## 7. Where the paper's type and the tool's class do not fit

A generic check across every cohort. It does not say who is right: a misread name, a slip in the paper and a loose label all land here.

| Cohort | As printed | Paper type | Looked up as | What does not fit |
|---|---|---|---|---|
| Napolitano 2022 | `c.1A>G` | Missense | `c.1A>G` | the paper calls it missense; the tool's class is START_LOSS |
| Scala 2021 | `c.1858_1884dupAGTTCCTGTCACTTTCTCCTTTTTTAC` | Frameshift | `c.1858_1884dup` | the paper calls it frameshift; the tool's class is INFRAME_INDEL |
| Scala 2021 | `c.2851-5_2851-2dupTTTA` | Splicing | `c.2851-5_2851-2dup` | the printed name points at a canonical splice site; the tool's class is NO_PREDICTED_EFFECT |

History: on 2026-12-06 three names were found misread in the scored table (`c.7892-7893delAA` and `c.589-2 A > G` in Alkindy, `c.3502-3519del` in Napolitano: a hyphen used for a range, and an intron position that is not at an exon edge), and four old-style insertions in Alkindy were not read. The reader was changed that night. This module does not treat those names specially: whether they have a class in this run is shown in the table above and in section 8.

## 8. How many patients

| Cohort | People in the file | With a variant entry | With a tool class in this run |
|---|---|---|---|
| Paterra 2022 (three tables) | 207 | 182 | 182 |
| Napolitano 2022 | 85 | 85 | 85 |
| Scala 2021 | 583 | 351 | 351 |
| Fei 2025 | 28 | 28 | 28 |
| Gjorgjievska 2023 | 30 | 28 | 28 |
| Alkindy 2012 | 18 | 8 | 8 |
| **Total** | **951** | **682** | **682** |

The earlier figure, recomputed by its own rule (rows with a printed variant name (not empty, not '/', not NEGATIVE), as in REPORT_COHORTS_THREE.md): 181 (Paterra 2022) + 85 (Napolitano 2022) + 351 (Scala 2021) + 28 (Fei 2025) + 28 (Gjorgjievska 2023) + 8 (Alkindy 2012) = 681.
Paterra Table 3 lists five people on two rows each (two variants), and eight whole-gene deletions in Tables 4 and 5 are printed as a type with no name. The earlier rule counted rows and skipped those eight; the patient columns here count people and include them.
Not counted: Valero 2011 (variant and RNA only, no clinical features), Idrissova 2025 (no patient rows), Bettinaglio 2023 (the Paterra patients again), relatives in Paterra Table 3 who are listed without their own variant entry (21 such relatives; they carry the family's variant and could be added).

## What was not verified

- Two-variant cells: the plans do not say which variant stands for the patient. The more severe category was used (PATHOGENIC_NULL > PATHOGENIC_SPLICE > PATHOGENIC_MISSENSE > NOT_ASSESSED > UNCERTAIN > BENIGN); the first three places were given for this job, the order of the last three is this module's choice.
- The Scala Table S2 extraction (authors' criteria) is new and was checked by counts only, not cell by cell against the spreadsheet.
- Phenotype cells of Gjorgjievska were read by position; Fei and Alkindy tables were copied through the PubMed connector (see the plans).
- Nothing here was compared with the numbers printed in the papers' own result sections beyond the totals the tests pin.

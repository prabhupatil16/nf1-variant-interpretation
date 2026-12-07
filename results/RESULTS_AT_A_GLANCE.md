# Results at a glance

Tool version 0.2.1. Written by `python -m nf1study.results_at_a_glance` on 2026-12-06; rewritten on every run. Every figure is copied from the summary file of its own analysis. The plans (`REPORT_*.md`) were fixed before the scores were seen; anything marked POST HOC was not in a plan.

## Where the scoring stands

- Variant entries with a class: 1095.
- Waiting for a lookup (one run of `run_all.command` with internet): 0.
- Names the tool cannot read: 2 (c.1260ins[1260+1617_c.1260+1646]; c.1443_1444insAluYb8).
- Left for a person for another reason: 5 (c.1020dupT; c.3502-3519del; c.6338A>C; c.7648A>T; c.7846C>T).

## Splicing: does the tool find the variants that change RNA?

- First set (Milan, patient RNA, 73 variants; the rule was fixed before it): caught 30 of 34 (88%, 72 to 97), correctly left alone 39 of 39 (100%, 91 to 100).

Fresh variants only, canonical sites included. "Caught" = splicing changes found; "false alarms" = called, but the laboratory saw no change.

| Set | Fresh, with a call | Waiting for a lookup | 0.5 everywhere (the tool's rule): caught | false alarms | Exon-edge rule (candidate): caught | false alarms | 0.2 everywhere: caught | false alarms |
|---|---|---|---|---|---|---|---|---|
| Padova (Morbidoni 2021) | 26 | 0 | 12 of 14 | 0 of 12 | 13 of 14 | 0 of 12 | 13 of 14 | 0 of 12 |
| Madrid (Valero 2011) | 33 | 0 | 12 of 14 | 1 of 19 | 12 of 14 | 1 of 19 | 12 of 14 | 1 of 19 |
| Seoul (Ha, Kim, Jang 2021) | 216 | 0 | 53 of 58 | 3 of 158 | 55 of 58 | 3 of 158 | 56 of 58 | 12 of 158 |
| Rotterdam (Douben 2023) | 26 | 0 | 18 of 19 | 0 of 7 | 19 of 19 | 0 of 7 | 19 of 19 | 0 of 7 |
| All four, each variant once (POST HOC) | 299 | 0 | 93 of 103 | 4 of 196 | 97 of 103 | 4 of 196 | 98 of 103 | 13 of 196 |
- Pooled, 0.5 everywhere: caught 93 of 103 (90%, 83 to 95); correctly left alone 192 of 196 (98%, 95 to 99).
- Pooled, exon-edge rule: caught 97 of 103 (94%, 88 to 98); correctly left alone 192 of 196 (98%, 95 to 99).
- Pooled, 0.2 everywhere: caught 98 of 103 (95%, 89 to 98); correctly left alone 183 of 196 (93%, 89 to 96).
- What the exon-edge rule adds over 0.5 everywhere (pooled): 4 more real changes (c.2251G>A (0.41, exon_edge), c.2851-6_2851-3del (0.23, exon_edge), c.2990+5G>A (0.28, exon_edge), c.3113+5G>A (0.25, exon_edge)) and 0 more false alarms.
- Our SpliceAI score against the score the Seoul authors printed: within 0.05 for 263 of 269.
- Detail, every miss and every false alarm by name: `RESULTS_SPLICING_SETS.md`.

## Protein: does the score agree with laboratory function tests?

- Missense variants with a laboratory result, after the planned exclusions: 68 (47 lost function, 21 kept it).
- AlphaMissense at the tool's cut (0.564): flagged 43 of 47 (91%) of those that lost function and left alone 10 of 21 (48%) of those that kept it.
- POST HOC, inside the GAP domain: 30 of 34 (88%) and 6 of 7 (86%); outside it: 13 of 13 (100%) and 4 of 14 (29%). The assays measure RAS and SPRED1 function, so "kept" outside the GAP domain does not mean harmless.
- Contact layer, RAS (exploratory): GAP activity lost in 16 of 17 variants at residues that touch RAS and in 11 of 22 elsewhere (Fisher p = 0.0045).
- Contact layer, SPRED1 (exploratory): SPRED1 binding lost in 3 of 3 variants at residues that touch SPRED1 and in 6 of 18 elsewhere (Fisher p = 0.0632).
- Detail: `RESULTS_FUNCTION.md`.

## False alarms on variants believed harmless

- NF1, variants ClinVar lists as benign or likely benign (3059): protein score false alarms 9 of 42 (21.4%) of the missense ones; splicing false alarms 18 of 3059 (0.6%) at 0.5, 29 of 3059 (0.9%) under the exon-edge rule, 77 of 3059 (2.5%) at 0.2 everywhere.
- SPRED1, variants ClinVar lists as benign or likely benign (193): protein score false alarms 3 of 12 (25.0%) of the missense ones; splicing false alarms 0 of 193 (0.0%) at 0.5, 2 of 193 (1.0%) under the exon-edge rule, 3 of 193 (1.6%) at 0.2 everywhere.
- ClinVar's benign labels partly rest on the same predictors, so these rates are a floor, not an independent test. Detail: `RESULTS_BENIGN_CONTROLS.md`.

## Patients

- First cohort (Milan), spinal against classical NF1: damaging missense 15/70 against 10/105 (p = 0.0454); truncating 28/70 against 66/105 (p = 0.0034). No second cohort records spinal neurofibromas, so this has not been tested again.
- Genoa cohort (Scala 2021, 351 patients with a variant), planned primary test: plexiform neurofibromas in 44 of 176 (25%) with a truncating variant and 4 of 63 (6%) with a damaging missense variant (odds ratio 4.917, Fisher p = 0.00091). The paper reports the same contrast with its own labels.
- Patients with a variant and clinical features across all cohorts: 682 (682 with a tool class now).
- Detail: `RESULTS_COHORTS.md`.

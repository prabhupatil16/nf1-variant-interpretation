# Benign-control test: results

Plan: REPORT_BENIGN_CONTROLS.md, fixed before the run. The run itself needs internet and was done on the Mac
(`run_benign_controls.command`). This file is written by `python -m nf1study.results_benign_controls`, which
recomputes every number below from the two result tables. No number here was typed by hand, and no
threshold or rule was changed.

## What was run

| Gene | Letter changes screened | Answered | Controls | ClinVar benign group | Common group | In both groups | ClinVar controls absent from gnomAD |
|---|---|---|---|---|---|---|---|
| NF1 | 20,549 | 20,549 | 3,069 | 3,059 | 43 | 33 | 1,515 |
| SPRED1 | 853 | 853 | 194 | 193 | 7 | 6 | 52 |

Known variants at these positions that are not single-letter changes were left out (NF1: 4,430, SPRED1: 156).

A control is a known single-letter variant in a coding exon or within 20 bases of one that is either
common in gnomAD (1 in 1,000 or more) or listed in ClinVar as benign or likely benign for exactly that
letter change and nothing else.

## Check of the run's summary against its rows

- Recount from the raw columns against `benign_controls_summary.json`: every count, share and interval agrees.
- Ready-made alarm and class columns against the raw columns of the same row: all agree.
- NF1: 3,069 rows rebuilt from the stored lookup answers; all columns identical.
- SPRED1: 194 rows rebuilt from the stored lookup answers; all columns identical.

## Primary read-outs (tools only, before the frequency gate)

False alarms of all controls tested, with the share and its exact 95% interval in brackets.

| Gene | Control group | Controls | 1. Missense: AlphaMissense 0.564 or above | 2. SpliceAI 0.5 or above (canonical sites set aside) | 3. Exon-edge rule (0.5, or 0.2 at an exon edge) |
|---|---|---|---|---|---|
| NF1 | common (frequency 1 in 1,000 or more) | 43 | 3 of 7 (42.9%; 9.90% to 81.6%) | 0 of 42 (0.0%; 0.0% to 8.41%) | 1 of 42 (2.38%; 0.06% to 12.6%) |
| NF1 | ClinVar benign or likely benign | 3,059 | 9 of 42 (21.4%; 10.3% to 36.8%) | 18 of 3,059 (0.59%; 0.35% to 0.93%) | 29 of 3,059 (0.95%; 0.64% to 1.36%) |
| NF1 | ClinVar benign, rarer than the tool's frequency gate | 2,989 | 6 of 35 (17.1%; 6.56% to 33.6%) | 17 of 2,989 (0.57%; 0.33% to 0.91%) | 28 of 2,989 (0.94%; 0.62% to 1.35%) |
| SPRED1 | common (frequency 1 in 1,000 or more) | 7 | 0 of 1 (0.0%; 0.0% to 97.5%) | 0 of 7 (0.0%; 0.0% to 41.0%) | 0 of 7 (0.0%; 0.0% to 41.0%) |
| SPRED1 | ClinVar benign or likely benign | 193 | 3 of 12 (25.0%; 5.49% to 57.2%) | 0 of 193 (0.0%; 0.0% to 1.89%) | 2 of 193 (1.04%; 0.13% to 3.69%) |
| SPRED1 | ClinVar benign, rarer than the tool's frequency gate | 174 | 3 of 7 (42.9%; 9.90% to 81.6%) | 0 of 174 (0.0%; 0.0% to 2.10%) | 2 of 174 (1.15%; 0.14% to 4.09%) |

## Secondary read-outs

| Gene | Control group | SpliceAI 0.2 or above everywhere | Any damaging class, tools alone | Which classes | Any damaging class after the frequency gate |
|---|---|---|---|---|---|
| NF1 | common (frequency 1 in 1,000 or more) | 2 of 42 (4.76%; 0.58% to 16.2%) | 4 of 43 (9.30%; 2.59% to 22.1%) | MISSENSE_DAMAGING_NONGRD 3, SPLICE_CANONICAL 1 | 0 of 43 (0.0%; 0.0% to 8.22%) |
| NF1 | ClinVar benign or likely benign | 77 of 3,059 (2.52%; 1.99% to 3.14%) | 27 of 3,059 (0.88%; 0.58% to 1.28%) | MISSENSE_DAMAGING_GRD 1, MISSENSE_DAMAGING_NONGRD 8, SPLICE_PREDICTED 18 | 23 of 3,059 (0.75%; 0.48% to 1.13%) |
| NF1 | ClinVar benign, rarer than the tool's frequency gate | 75 of 2,989 (2.51%; 1.98% to 3.14%) | 23 of 2,989 (0.77%; 0.49% to 1.15%) | MISSENSE_DAMAGING_GRD 1, MISSENSE_DAMAGING_NONGRD 5, SPLICE_PREDICTED 17 | 23 of 2,989 (0.77%; 0.49% to 1.15%) |
| SPRED1 | common (frequency 1 in 1,000 or more) | 0 of 7 (0.0%; 0.0% to 41.0%) | 0 of 7 (0.0%; 0.0% to 41.0%) | none | 0 of 7 (0.0%; 0.0% to 41.0%) |
| SPRED1 | ClinVar benign or likely benign | 3 of 193 (1.55%; 0.32% to 4.48%) | 3 of 193 (1.55%; 0.32% to 4.48%) | MISSENSE_DAMAGING_NONGRD 3 | 3 of 193 (1.55%; 0.32% to 4.48%) |
| SPRED1 | ClinVar benign, rarer than the tool's frequency gate | 3 of 174 (1.72%; 0.36% to 4.96%) | 3 of 174 (1.72%; 0.36% to 4.96%) | MISSENSE_DAMAGING_NONGRD 3 | 3 of 174 (1.72%; 0.36% to 4.96%) |

| Gene | Control group | Missense | Synonymous | Intronic | Nonsense | Canonical site | Other |
|---|---|---|---|---|---|---|---|
| NF1 | common (frequency 1 in 1,000 or more) | 7 | 20 | 14 | 0 | 1 | 1 |
| NF1 | ClinVar benign or likely benign | 42 | 2016 | 998 | 0 | 0 | 3 |
| NF1 | ClinVar benign, rarer than the tool's frequency gate | 35 | 1977 | 975 | 0 | 0 | 2 |
| SPRED1 | common (frequency 1 in 1,000 or more) | 1 | 3 | 3 | 0 | 0 | 0 |
| SPRED1 | ClinVar benign or likely benign | 12 | 128 | 53 | 0 | 0 | 0 |
| SPRED1 | ClinVar benign, rarer than the tool's frequency gate | 7 | 123 | 44 | 0 | 0 | 0 |

The full rule set gives 0 false alarms on the common group by construction (the gate calls anything above
1 in 10,000 benign), so that zero proves nothing; the plan says so in advance.

### Post hoc, descriptive (not in the plan): the splicing alarms split by position

ClinVar-benign controls only. The exon-edge rule lowers the cut from 0.5 to 0.2 at exon-edge positions and nowhere
else, so its cost in false alarms is the difference between the two columns in the exon-edge rows.

| Gene | Position | Controls | SpliceAI 0.5 or above | SpliceAI 0.2 or above |
|---|---|---|---|---|
| NF1 | exon-edge positions | 579 | 5 of 579 (0.86%; 0.28% to 2.00%) | 16 of 579 (2.76%; 1.59% to 4.45%) |
| NF1 | all other positions | 2,480 | 13 of 2,480 (0.52%; 0.28% to 0.89%) | 61 of 2,480 (2.46%; 1.89% to 3.15%) |
| SPRED1 | exon-edge positions | 26 | 0 of 26 (0.0%; 0.0% to 13.2%) | 2 of 26 (7.69%; 0.95% to 25.1%) |
| SPRED1 | all other positions | 167 | 0 of 167 (0.0%; 0.0% to 2.18%) | 1 of 167 (0.60%; 0.02% to 3.29%) |

## False alarms by name

Frequency is the higher of the gnomAD exome and genome values for that letter change. "ClinVar" is the
entry for that exact letter change. Names are on the classic transcript (NM_000267.3; SPRED1: NM_152594.3).

### NF1: missense controls with AlphaMissense 0.564 or above: 11 (9 in the ClinVar-benign group, 2 common only)

| DNA change | Protein | AlphaMissense | SpliceAI | Where | Frequency | ClinVar | Group | Final class |
|---|---|---|---|---|---|---|---|---|
| c.199A>G | p.Asn67Asp | 0.6013 | 0.0 | exon, base 139 of its exon; 5 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | MISSENSE_DAMAGING_NONGRD |
| c.528T>A | p.Asp176Glu | 0.9435 | 0.01 | exon, base 49 of its exon; 58 bases before the exon's last base | 0.0042 | benign, conflicting_classifications_of_pathogenicity, likely_benign | common | BENIGN_BY_FREQUENCY |
| c.1440A>C | p.Lys480Asn | 0.8501 | 0.0 | exon, base 48 of its exon; 87 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | MISSENSE_DAMAGING_NONGRD |
| c.3032T>A | p.Ile1011Lys | 0.9739 | 0.0 | exon, base 42 of its exon; 81 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | MISSENSE_DAMAGING_NONGRD |
| c.3199G>T | p.Asp1067Tyr | 0.9316 | 0.06 | exon, base 2 of its exon; exon-edge position | 0.00099 | likely_benign | clinvar_benign | BENIGN_BY_FREQUENCY |
| c.3200A>T | p.Asp1067Val | 0.9305 | 0.05 | exon, base 3 of its exon; exon-edge position | 0.0104 | likely_benign | common + clinvar_benign | BENIGN_BY_FREQUENCY |
| c.3204G>T | p.Leu1068Phe | 0.9853 | 0.03 | exon, base 7 of its exon | 0.00078 | likely_benign | clinvar_benign | BENIGN_BY_FREQUENCY |
| c.3665C>T | p.Pro1222Leu | 0.9933 | 0.0 | exon, base 169 of its exon; 43 bases before the exon's last base | 1.4e-05 | benign, likely_benign | clinvar_benign | MISSENSE_DAMAGING_GRD |
| c.6952G>A | p.Glu2318Lys | 0.9909 | 0.35 | exon, base 94 of its exon; 47 bases before the exon's last base | not in gnomAD | benign | clinvar_benign | MISSENSE_DAMAGING_NONGRD |
| c.7233T>G | p.Asn2411Lys | 0.9288 | 0.0 | exon, base 107 of its exon; 25 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | MISSENSE_DAMAGING_NONGRD |
| c.8070G>T | p.Leu2690Phe | 0.8038 | 0.03 | exon, base 20 of its exon; 27 bases before the exon's last base | 0.0022 | no entry | common | BENIGN_BY_FREQUENCY |

### NF1: SpliceAI 0.5 or above (canonical sites set aside): 18 (18 in the ClinVar-benign group)

| DNA change | Protein | SpliceAI | Where | Frequency | ClinVar | Group | What SpliceAI predicts | Predicted site | Exon's own site? |
|---|---|---|---|---|---|---|---|---|---|
| c.42C>A | p.Val14= | 0.64 | exon, 18 bases before the exon's last base | 0 | likely_benign | clinvar_benign | new donor site (0.64) | c.39 | no |
| c.102C>A | p.Val34= | 0.94 | exon, base 42 of its exon; 102 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | new donor site (0.94) | c.99 | no |
| c.1260+13G>A | none | 0.91 | intron, 13 bases after the exon end | not in gnomAD | likely_benign | clinvar_benign | donor site lost (0.91) | c.1260+13 | no |
| c.1260+13G>C | none | 0.91 | intron, 13 bases after the exon end | 6.6e-06 | likely_benign | clinvar_benign | donor site lost (0.91) | c.1260+13 | no |
| c.1260+14G>A | none | 0.91 | intron, 14 bases after the exon end | 6.9e-07 | likely_benign | clinvar_benign | donor site lost (0.91) | c.1260+13 | no |
| c.1260+14G>T | none | 0.91 | intron, 14 bases after the exon end | 2.8e-06 | likely_benign | clinvar_benign | donor site lost (0.91) | c.1260+13 | no |
| c.1260+15T>C | none | 0.91 | intron, 15 bases after the exon end | 6.6e-06 | likely_benign | clinvar_benign | donor site lost (0.91) | c.1260+13 | no |
| c.1260+16A>T | none | 0.88 | intron, 16 bases after the exon end | 2.1e-06 | likely_benign | clinvar_benign | donor site lost (0.88) | c.1260+13 | no |
| c.1722-16C>G | none | 0.58 | intron, 16 bases before the exon start; exon-edge position | not in gnomAD | likely_benign | clinvar_benign | acceptor site lost (0.58) | c.1722 | yes |
| c.1722-6C>G | none | 0.75 | intron, 6 bases before the exon start; exon-edge position | not in gnomAD | likely_benign | clinvar_benign | acceptor site lost (0.75) | c.1722 | yes |
| c.1890A>G | p.Val630= | 0.6 | exon, base 45 of its exon; 111 bases before the exon's last base | 6.8e-07 | likely_benign | clinvar_benign | acceptor site lost (0.6) | c.1892 | no |
| c.4434A>T | p.Ile1478= | 0.69 | exon, base 67 of its exon; 80 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | new acceptor site (0.69) | c.4437 | no |
| c.4515-16A>G | none | 0.89 | intron, 16 bases before the exon start; exon-edge position | not in gnomAD | likely_benign | clinvar_benign | acceptor site lost (0.89) | c.4515-14 | no |
| c.4515-15G>A | none | 0.89 | intron, 15 bases before the exon start; exon-edge position | not in gnomAD | likely_benign | clinvar_benign | acceptor site lost (0.89) | c.4515-14 | no |
| c.4575G>A | p.Leu1525= | 0.58 | exon, base 61 of its exon; 86 bases before the exon's last base | 6.8e-07 | likely_benign | clinvar_benign | new acceptor site (0.58) | c.4577 | no |
| c.6642-6T>C | none | 0.53 | intron, 6 bases before the exon start; exon-edge position | not in gnomAD | likely_benign | clinvar_benign | acceptor site lost (0.53) | c.6642 | yes |
| c.6942C>G | p.Thr2314= | 0.54 | exon, base 84 of its exon; 57 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | new donor site (0.54) | c.6937 | no |
| c.7532C>T | p.Ala2511Val | 0.66 | exon, base 138 of its exon; 20 bases before the exon's last base | 0.00064 | benign, likely_benign | clinvar_benign | new donor site (0.66) | c.7530 | no |

### NF1: added by the exon-edge rule (0.2 to 0.5 at an exon-edge position): 12 (11 in the ClinVar-benign group, 1 common only)

| DNA change | Protein | SpliceAI | Where | Frequency | ClinVar | Group | What SpliceAI predicts | Predicted site | Exon's own site? |
|---|---|---|---|---|---|---|---|---|---|
| c.889-16T>C | none | 0.24 | intron, 16 bases before the exon start; exon-edge position | 6.8e-07 | likely_benign | clinvar_benign | acceptor site lost (0.24) | c.889 | yes |
| c.1722-13T>C | none | 0.4 | intron, 13 bases before the exon start; exon-edge position | 2.1e-06 | likely_benign | clinvar_benign | acceptor site lost (0.4) | c.1722 | yes |
| c.3198-3C>A | none | 0.26 | intron, 3 bases before the exon start; exon-edge position | 0.0905 | likely_benign, uncertain_significance | common | new acceptor site (0.26) | c.3200 | no |
| c.3495A>C | p.Ile1165= | 0.26 | exon, base 181 of its exon; 1 base before the exon's last base; exon-edge position | not in gnomAD | likely_benign | clinvar_benign | donor site lost (0.26) | c.3496 | yes |
| c.3495A>T | p.Ile1165= | 0.39 | exon, base 181 of its exon; 1 base before the exon's last base; exon-edge position | not in gnomAD | likely_benign | clinvar_benign | donor site lost (0.39) | c.3496 | yes |
| c.4113G>A | p.Val1371= | 0.39 | exon, base 3 of its exon; 156 bases before the exon's last base; exon-edge position | not in gnomAD | likely_benign | clinvar_benign | new acceptor site (0.39) | c.4115 | no |
| c.4368-6T>C | none | 0.32 | intron, 6 bases before the exon start; exon-edge position | not in gnomAD | likely_benign | clinvar_benign | new acceptor site (0.32) | c.4385 | no |
| c.4515-8G>A | none | 0.25 | intron, 8 bases before the exon start; exon-edge position | not in gnomAD | likely_benign | clinvar_benign | acceptor site lost (0.25) | c.4515-17 | no |
| c.6085-9T>G | none | 0.23 | intron, 9 bases before the exon start; exon-edge position | not in gnomAD | likely_benign | clinvar_benign | acceptor site lost (0.23) | c.6085 | yes |
| c.6365-4A>T | none | 0.21 | intron, 4 bases before the exon start; exon-edge position | not in gnomAD | likely_benign | clinvar_benign | new acceptor site (0.21) | c.6368 | no |
| c.6642-11T>G | none | 0.49 | intron, 11 bases before the exon start; exon-edge position | not in gnomAD | likely_benign | clinvar_benign | acceptor site lost (0.49) | c.6642 | yes |
| c.6757-12T>G | none | 0.24 | intron, 12 bases before the exon start; exon-edge position | not in gnomAD | likely_benign | clinvar_benign | acceptor site lost (0.24) | c.6757 | yes |

### NF1: added by a flat 0.2 (0.2 to 0.5, not at an exon edge): 48 (48 in the ClinVar-benign group)

| DNA change | Protein | SpliceAI | Where | Frequency | ClinVar | Group | What SpliceAI predicts | Predicted site | Exon's own site? |
|---|---|---|---|---|---|---|---|---|---|
| c.60+9C>T | none | 0.2 | intron, 9 bases after the exon end | 6.6e-06 | likely_benign | clinvar_benign | new donor site (0.2) | c.60+7 | no |
| c.261G>A | p.Leu87= | 0.41 | exon, base 57 of its exon; 27 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | donor site lost (0.41) | c.288 | yes |
| c.1030C>T | p.Leu344= | 0.25 | exon, base 142 of its exon; 32 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | donor site lost (0.25) | c.1062 | yes |
| c.1740C>T | p.Tyr580= | 0.31 | exon, base 19 of its exon; 105 bases before the exon's last base | 1.4e-06 | likely_benign | clinvar_benign | acceptor site lost (0.31) | c.1722 | yes |
| c.1743C>T | p.Ile581= | 0.49 | exon, base 22 of its exon; 102 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | acceptor site lost (0.49) | c.1722 | yes |
| c.1749G>A | p.Lys583= | 0.43 | exon, base 28 of its exon; 96 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | acceptor site lost (0.43) | c.1722 | yes |
| c.1801C>A | p.Arg601= | 0.29 | exon, base 80 of its exon; 44 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | donor site lost (0.29) | c.1845 | yes |
| c.1889T>A | p.Val630Glu | 0.48 | exon, base 44 of its exon; 112 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | acceptor site lost (0.48) | c.1892 | no |
| c.2001+12C>T | none | 0.26 | intron, 12 bases after the exon end | not in gnomAD | likely_benign | clinvar_benign | donor site lost (0.26) | c.2001+24 | no |
| c.2158C>A | p.Arg720= | 0.22 | exon, base 157 of its exon; 93 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | new donor site (0.22) | c.2159 | no |
| c.2862T>A | p.Thr954= | 0.25 | exon, base 12 of its exon; 128 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | acceptor site lost (0.25) | c.2885 | no |
| c.2871T>C | p.Asn957= | 0.22 | exon, base 21 of its exon; 119 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | acceptor site lost (0.22) | c.2885 | no |
| c.2874T>A | p.Thr958= | 0.29 | exon, base 24 of its exon; 116 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | acceptor site lost (0.29) | c.2885 | no |
| c.2880T>C | p.Phe960= | 0.2 | exon, base 30 of its exon; 110 bases before the exon's last base | 6.6e-06 | likely_benign | clinvar_benign | acceptor site lost (0.2) | c.2885 | no |
| c.2883A>G | p.Val961= | 0.31 | exon, base 33 of its exon; 107 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | acceptor site lost (0.31) | c.2885 | no |
| c.2916A>G | p.Leu972= | 0.22 | exon, base 66 of its exon; 74 bases before the exon's last base | 6.9e-07 | likely_benign | clinvar_benign | new acceptor site (0.22) | c.2885 | no |
| c.3468C>T | p.Asn1156= | 0.25 | exon, base 154 of its exon; 28 bases before the exon's last base | 0.0013 | benign, likely_benign | common + clinvar_benign | donor site lost (0.25) | c.3496 | yes |
| c.4269+14A>G | none | 0.31 | intron, 14 bases after the exon end | 6.8e-07 | likely_benign | clinvar_benign | new donor site (0.31) | c.4269+13 | no |
| c.4377T>A | p.Leu1459= | 0.26 | exon, base 10 of its exon; 137 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | new acceptor site (0.26) | c.4379 | no |
| c.4428C>T | p.Ser1476= | 0.4 | exon, base 61 of its exon; 86 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | new acceptor site (0.4) | c.4437 | no |
| c.4536A>G | p.Arg1512= | 0.22 | exon, base 22 of its exon; 125 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | acceptor site lost (0.22) | c.4515 | yes |
| c.5151G>A | p.Lys1717= | 0.27 | exon, base 379 of its exon; 54 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | donor site lost (0.27) | c.5151 | no |
| c.5154A>G | p.Val1718= | 0.27 | exon, base 382 of its exon; 51 bases before the exon's last base | 2.1e-06 | likely_benign | clinvar_benign | donor site lost (0.27) | c.5151 | no |
| c.5190C>A | p.Thr1730= | 0.21 | exon, base 418 of its exon; 15 bases before the exon's last base | 1.4e-06 | likely_benign | clinvar_benign | new donor site (0.21) | c.5151 | no |
| c.5566C>T | p.Leu1856= | 0.28 | exon, base 20 of its exon; 183 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | acceptor site lost (0.28) | c.5547 | yes |
| c.5652C>T | p.Thr1884= | 0.22 | exon, base 106 of its exon; 97 bases before the exon's last base | 6.6e-06 | likely_benign | clinvar_benign | new acceptor site (0.22) | c.5673 | no |
| c.5661T>C | p.Ile1887= | 0.21 | exon, base 115 of its exon; 88 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | acceptor site lost (0.21) | c.5673 | no |
| c.5709A>G | p.Leu1903= | 0.3 | exon, base 163 of its exon; 40 bases before the exon's last base | 6.6e-06 | likely_benign | clinvar_benign | new acceptor site (0.3) | c.5673 | no |
| c.5904C>T | p.Tyr1968= | 0.3 | exon, base 155 of its exon; 39 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | new donor site (0.3) | c.5900 | no |
| c.5967A>T | p.Val1989= | 0.31 | exon, base 24 of its exon; 117 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | new acceptor site (0.31) | c.5972 | no |
| c.6027G>A | p.Val2009= | 0.28 | exon, base 84 of its exon; 57 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | new donor site (0.28) | c.6024 | no |
| c.6369G>A | p.Glu2123= | 0.2 | exon, base 5 of its exon; 210 bases before the exon's last base | 2.1e-06 | likely_benign | clinvar_benign | new acceptor site (0.2) | c.6368 | no |
| c.6447C>T | p.Val2149= | 0.28 | exon, base 83 of its exon; 132 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | new acceptor site (0.28) | c.6480 | no |
| c.6450G>A | p.Lys2150= | 0.2 | exon, base 86 of its exon; 129 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | new acceptor site (0.2) | c.6480 | no |
| c.6459T>A | p.Ala2153= | 0.22 | exon, base 95 of its exon; 120 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | acceptor site lost (0.22) | c.6480 | no |
| c.6465T>C | p.Ile2155= | 0.26 | exon, base 101 of its exon; 114 bases before the exon's last base | 5.3e-05 | likely_benign | clinvar_benign | acceptor site lost (0.26) | c.6480 | no |
| c.6468C>T | p.Ala2156= | 0.33 | exon, base 104 of its exon; 111 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | new acceptor site (0.33) | c.6480 | no |
| c.6474T>C | p.Arg2158= | 0.3 | exon, base 110 of its exon; 105 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | acceptor site lost (0.3) | c.6480 | no |
| c.6687T>A | p.Val2229= | 0.28 | exon, base 46 of its exon; 69 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | acceptor site lost (0.28) | c.6642 | yes |
| c.6952G>A | p.Glu2318Lys | 0.35 | exon, base 94 of its exon; 47 bases before the exon's last base | not in gnomAD | benign | clinvar_benign | new donor site (0.35) | c.6937 | no |
| c.6961C>T | p.Leu2321= | 0.33 | exon, base 103 of its exon; 38 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | new donor site (0.33) | c.6937 | no |
| c.6982C>G | p.Arg2328Gly | 0.24 | exon, base 124 of its exon; 17 bases before the exon's last base | not in gnomAD | likely_benign | clinvar_benign | new donor site (0.24) | c.6937 | no |
| c.7675+10A>G | none | 0.2 | intron, 10 bases after the exon end | 1.4e-06 | likely_benign | clinvar_benign | new donor site (0.2) | c.7675+39 | no |
| c.8050+11G>A | none | 0.28 | intron, 11 bases after the exon end | 6.8e-06 | likely_benign | clinvar_benign | donor site lost (0.28) | c.8050+10 | no |
| c.8050+13A>G | none | 0.27 | intron, 13 bases after the exon end | 1.2e-05 | likely_benign | clinvar_benign | donor site lost (0.27) | c.8050+10 | no |
| c.8050+13A>T | none | 0.28 | intron, 13 bases after the exon end | not in gnomAD | likely_benign | clinvar_benign | donor site lost (0.28) | c.8050+10 | no |
| c.8050+14T>A | none | 0.3 | intron, 14 bases after the exon end | not in gnomAD | likely_benign | clinvar_benign | new donor site (0.3) | c.8050+10 | no |
| c.8051-18A>G | none | 0.22 | intron, 18 bases before the exon start | 5.5e-06 | likely_benign | clinvar_benign | new acceptor site (0.22) | c.8051-17 | no |

### SPRED1: missense controls with AlphaMissense 0.564 or above: 3 (3 in the ClinVar-benign group)

| DNA change | Protein | AlphaMissense | SpliceAI | Where | Frequency | ClinVar | Group | Final class |
|---|---|---|---|---|---|---|---|---|
| c.986A>G | p.Asp329Gly | 0.5644 | 0.0 | exon, base 302 of its exon | 6.6e-06 | likely_benign | clinvar_benign | MISSENSE_DAMAGING_NONGRD |
| c.1046G>C | p.Arg349Thr | 0.8982 | 0.0 | exon, base 362 of its exon | 6.6e-06 | benign | clinvar_benign | MISSENSE_DAMAGING_NONGRD |
| c.1285T>C | p.Cys429Arg | 0.9853 | 0.0 | exon, base 601 of its exon | not in gnomAD | likely_benign | clinvar_benign | MISSENSE_DAMAGING_NONGRD |

### SPRED1: SpliceAI 0.5 or above (canonical sites set aside): none


### SPRED1: added by the exon-edge rule (0.2 to 0.5 at an exon-edge position): 2 (2 in the ClinVar-benign group)

| DNA change | Protein | SpliceAI | Where | Frequency | ClinVar | Group | What SpliceAI predicts | Predicted site | Exon's own site? |
|---|---|---|---|---|---|---|---|---|---|
| c.424-16G>A | none | 0.35 | intron, 16 bases before the exon start; exon-edge position | 6.6e-06 | likely_benign | clinvar_benign | new acceptor site (0.35) | c.424-14 | no |
| c.424-15G>A | none | 0.2 | intron, 15 bases before the exon start; exon-edge position | 6.6e-06 | likely_benign | clinvar_benign | new acceptor site (0.2) | c.424-13 | no |

### SPRED1: added by a flat 0.2 (0.2 to 0.5, not at an exon edge): 1 (1 in the ClinVar-benign group)

| DNA change | Protein | SpliceAI | Where | Frequency | ClinVar | Group | What SpliceAI predicts | Predicted site | Exon's own site? |
|---|---|---|---|---|---|---|---|---|---|
| c.228T>A | p.Leu76= | 0.39 | exon, base 21 of its exon; 148 bases before the exon's last base | 6.8e-07 | likely_benign | clinvar_benign | new acceptor site (0.39) | c.253 | no |

## The NF1 splicing alarms at 0.5, summed up

- 18 ClinVar-benign controls: 11 intronic, 6 synonymous, 1 missense.
- 5 sit at an exon-edge position (as the lookup service labels it); 13 do not.
- Intronic ones, distance from the exon: c.1260+13G>A, c.1260+13G>C, c.1260+14G>A, c.1260+14G>T, c.1260+15T>C, c.1260+16A>T, c.1722-16C>G, c.1722-6C>G, c.4515-16A>G, c.4515-15G>A, c.6642-6T>C.
- Exonic ones: c.42C>A (18 bases before the exon's last base); c.102C>A (base 42 of its exon; 102 bases before the exon's last base); c.1890A>G (base 45 of its exon; 111 bases before the exon's last base); c.4434A>T (base 67 of its exon; 80 bases before the exon's last base); c.4575G>A (base 61 of its exon; 86 bases before the exon's last base); c.6942C>G (base 84 of its exon; 57 bases before the exon's last base); c.7532C>T (base 138 of its exon; 20 bases before the exon's last base).
- What SpliceAI predicts (from the stored answers, 18 of 18 available): in 3 the predicted change is at
  the exon's own splice site; in 15 it is a site somewhere else (a new site, or the loss of a site that is
  not the exon's own boundary).
- The 18 alarms come down to 11 distinct predicted sites: 6 at c.1260+13, 2 at c.1722, 2 at c.4515-14, the rest one each.
- Clusters: 6 of the alarms lie within 4 bases of each other (c.1260+13G>A to c.1260+16A>T).

## What the frequency gate removes

- NF1, ClinVar benign or likely benign: 27 damaging calls by the tools alone, 23 after the gate. Removed: c.3199G>T (MISSENSE_DAMAGING_NONGRD, frequency 0.00099); c.3200A>T (MISSENSE_DAMAGING_NONGRD, frequency 0.0104); c.3204G>T (MISSENSE_DAMAGING_NONGRD, frequency 0.00078); c.7532C>T (SPLICE_PREDICTED, frequency 0.00064).
- NF1, common (frequency 1 in 1,000 or more): 4 damaging calls by the tools alone, 0 after the gate. Removed: c.528T>A (MISSENSE_DAMAGING_NONGRD, frequency 0.0042); c.3198-1G>T (SPLICE_CANONICAL, frequency 0.0016); c.3200A>T (MISSENSE_DAMAGING_NONGRD, frequency 0.0104); c.8070G>T (MISSENSE_DAMAGING_NONGRD, frequency 0.0022).
- SPRED1: nothing. No control with a damaging class by the tools is above 1 in 10,000.
- In the group rarer than the gate the gate cannot act, so tools-only and final counts are the same there.

## Things that look odd

- A canonical splice-site change is among the NF1 controls (common group): c.3198-1G>T, gnomAD frequency 0.0016, ClinVar entry for this letter change "likely_pathogenic, pathogenic". The tools call it SPLICE_CANONICAL (SpliceAI 0.97); the frequency gate turns it into BENIGN_BY_FREQUENCY. So "common" does not guarantee benign, and here the gate overrules a canonical change that ClinVar lists as disease-causing.
- 7 NF1 controls with a frequency above the gate lie within 11 bases of each other: c.3198-4T>C at 0.0036 (exomes 0.00038, genomes 0.0036), c.3198-3C>A at 0.0905 (exomes 0.0905, genomes 0.0032), c.3198-3C>T at 0.0476 (exomes 0.0194, genomes 0.0476), c.3198-1G>T at 0.0016 (exomes 0.0016, genomes 0.00011), c.3199G>T at 0.00099 (exomes 0.00099, genomes 3.6e-05), c.3200A>T at 0.0104 (exomes 0.0104, genomes 0.00085), c.3204G>T at 0.00078 (exomes 0.00078, genomes 5.8e-05). 4 of them are called damaging by the tools alone. Out of 80 such controls in the whole gene, this many in one spot, next to a splice site, in a gene where such changes cause disease, is hard to believe: a technical artefact in the frequency data at this spot is a likely explanation (where the exome figure is many times the genome figure, that points the same way; one possible cause, not checked, is sequence from the partial copies of NF1 elsewhere in the genome being placed here). Not verified.
- 10 of the NF1 common controls are not in the ClinVar-benign group, because ClinVar has no entry or a mixed one: c.528T>A (benign, conflicting_classifications_of_pathogenicity, likely_benign); c.563C>A (uncertain_significance); c.1994C>T (benign, conflicting_classifications_of_pathogenicity, likely_benign); c.3198-4T>C (benign, conflicting_classifications_of_pathogenicity, likely_benign); c.3198-3C>A (likely_benign, uncertain_significance); c.3198-3C>T (benign, likely_benign, uncertain_significance); c.3198-1G>T (likely_pathogenic, pathogenic); c.3498C>T (benign, conflicting_classifications_of_pathogenicity); c.3867C>T (benign, likely_benign, uncertain_significance); c.8070G>T (no entry).
- 1 of the SPRED1 common controls is not in the ClinVar-benign group, because ClinVar has no entry or a mixed one: c.926T>C (benign, conflicting_classifications_of_pathogenicity, likely_benign).
- 6 of the NF1 splicing alarms at 0.5 are at neighbouring positions (c.1260+13G>A to c.1260+16A>T), all scoring 0.88 or more. SpliceAI predicts the same thing for each: donor site lost at c.1260+13, which is not the exon's own splice site. One feature of the model, not several independent errors, accounts for these. Whether that site is used in normal RNA was not checked.
- NF1 c.199A>G (p.Asn67Asp) scores 0.6013 on AlphaMissense, just above the 0.564 cut: a borderline alarm.
- SPRED1 c.986A>G (p.Asp329Gly) scores 0.5644 on AlphaMissense, just above the 0.564 cut: a borderline alarm.
- SPRED1: no splicing alarm at 0.5 among 193 ClinVar-benign controls, but with so few the true rate could still be as high as 1.89%.

## How to read these numbers: the circularity, stated plainly

From the plan, unchanged:
- The common group is ten times above the tool's own frequency gate. Its zero after the gate is by
  construction. Only the tools-only columns say anything for that group.
- ClinVar benign labels lean on frequency themselves. The group rarer than the gate is the only one where
  neither the label's cut-off nor the tool's gate does the work.
- "Two submitters, no conflict" could not be applied: the lookup service gives no review status. The
  stand-in is "benign or likely benign only, for this exact letter change". In NF1, 2,960 of the
  3,059 ClinVar controls carry "likely benign" alone, so most rest on a weak label.

Added by the main session for this write-up (general points, not re-read from a source tonight):
- AlphaMissense and ClinVar are not independent. The score's cut-offs were tuned against ClinVar labels,
  and laboratories that submit to ClinVar use such scores. Agreement between the two is partly built in.
- ClinVar "benign" calls for intronic and synonymous variants partly rest on splice predictors and on the
  absence of evidence, not on RNA studies. A control that is labelled benign and still scores high on
  SpliceAI is therefore either a false alarm of the tool or a wrong label; this test cannot tell which.
  The same dependence makes the splicing false-alarm rates here more likely too low than too high.

## Limits

- Single-letter changes only; no deletions, insertions or deep-intronic variants (20 bases either side of exons).
- Few missense controls: the missense intervals are wide, above all for SPRED1.
- For SPRED1 the 1 in 10,000 gate is the NF1 value, not one derived for Legius syndrome, and there is no domain split.
- Benign controls give the false-alarm side only. Sensitivity comes from the patient RNA sets, not from here.
- This file lists SpliceAI and AlphaMissense scores for individual variants; check the licence terms before
  it goes into a public repository.

Inputs fingerprint: `7123038cc5794833` (the two result tables and the run's summary).
Full list of alarms: `data/panel/benign_controls_alarms.csv`. Recount: `data/panel/benign_controls_recount.json`.

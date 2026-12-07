# Protein check against lab-measured function: results

Rebuilt by `python -m nf1study.analyze_function` from `data/scored/variants_scored.csv`. Do not edit by hand;
the numbers are also in `data/scored/function_summary.json`. The plans were fixed before any score was seen:
REPORT_FUNCTION.md, REPORT_DOUBEN2023FULL.md and REPORT_COMPLEX_CONTACTS.md. Nothing below changes a rule or a cut-off.

## In plain words

- The tool's protein score (AlphaMissense, cut 0.564) flagged 43 of 47 (91%, 95% interval 80% to 98%) of the variants that a laboratory found to have lost function.
- It left alone 10 of 21 (48%, 95% interval 26% to 70%) of the variants that the laboratory found to work normally. The other 11 were flagged although the lab saw no loss.
- So a high score is common among lab-tested variants whether or not the lab saw a loss. In this set a high score alone does not separate the two groups well; a low score is the more informative result.
- These are hand-picked, mostly uncertain variants at conserved positions, tested in cell assays. "Kept" means no significant loss in the assays that were run. It does not mean benign.
- Contact layer, RAS: GAP activity was lost in 16 of 17 variants at residues that touch RAS and in 11 of 22 elsewhere. Odds ratio 16.0; Fisher exact p = 0.0045.
- Contact layer, SPRED1: SPRED1 binding was lost in 3 of 3 variants at residues that touch SPRED1 and in 6 of 18 elsewhere. Odds ratio has no finite value (a zero cell); Fisher exact p = 0.0632.
- Both contact tests are exploratory. They show a direction at most.

## What went in

| Study | Rows | Single missense rows |
|---|---|---|
| Thomas 2012 | 17 | 17 |
| Long 2022 | 29 | 19 |
| Douben 2023 | 73 | 66 |

`function_douben2023.csv` (the main-text subset of Douben 2023) is not read; the full supplement replaces it.
All three tables name the classic transcript (NM_000267, NM_000267.3), so residue numbers are the classic ones.

| Step | Variants |
|---|---|
| Distinct single missense variants with a DNA name | 94 |
| Set aside: in the 22-variant known-answer panel | 8 |
| Set aside: two studies disagree (lost against kept) | 0 |
| Set aside: intermediate call | 15 |
| Not scored (no lookup yet) | 0 |
| Not a missense change at DNA level, or no AlphaMissense value | 0 |
| Set aside: the tool itself calls a splicing change at DNA level | 3 |
| **Left for the test** | **68: 47 lost, 21 kept** |

Thomas 2012's two positive controls (p.Arg1391Ser, p.Lys1423Glu) are counted as lost, as in the plan's own counts; p.Lys1423Glu is in the known-answer panel.
Tested in two or more studies: 7 (c.3445A>G, c.3827G>A, c.3980A>G, c.4007A>G, c.4267A>G, c.4868A>G, c.5425C>T). Each counts once.
Every single-variant row has a score.

## Primary (pre-specified): AlphaMissense at 0.564 against the lab call

| | Score 0.564 or above | Score below 0.564 |
|---|---|---|
| Lab: function lost | 43 | 4 |
| Lab: function kept | 11 | 10 |

- Sensitivity: 43 of 47 (91%, 95% interval 80% to 98%).
- Specificity: 10 of 21 (48%, 95% interval 26% to 70%).

## Secondary (pre-specified): ClinGen strength bands

| Band (Bergquist 2025) | Lab: lost | Lab: kept |
|---|---|---|
| PP3 strong (0.990 or above) | 34 | 6 |
| PP3 moderate (0.906 to 0.989) | 9 | 4 |
| PP3 supporting (0.792 to 0.905) | 0 | 0 |
| no code (0.170 to 0.791) | 4 | 6 |
| BP4 supporting (0.100 to 0.169) | 0 | 4 |
| BP4 moderate (0.099 or below) | 0 | 1 |

## Where the lab and the score disagree

Lab says lost, score below the cut (4):

| Variant | Protein | AlphaMissense | Where | Lab | ClinVar, this exact change (from the lookup) |
|---|---|---|---|---|---|
| c.4388C>T | p.Ser1463Phe | 0.563 | GAP-related domain (1198-1530) | Thomas 2012: lost | not provided |
| c.3651T>A | p.(Asp1217Glu) | 0.408 | GAP-related domain (1198-1530) | Douben 2023: lost | no entry |
| c.3971C>A | p.Thr1324Asn | 0.229 | GAP-related domain (1198-1530) | Thomas 2012: lost | no entry |
| c.4067A>G | p.Glu1356Gly | 0.186 | GAP-related domain (1198-1530) | Thomas 2012: lost | no entry |

Lab says kept, score at or above the cut (11):

| Variant | Protein | AlphaMissense | Where | Lab | Protein level in the same paper | ClinVar, this exact change (from the lookup) |
|---|---|---|---|---|---|---|
| c.1586T>C | p.(Leu529Pro) | 1.000 | outside the GAP-related domain | Douben 2023: kept | partly reduced | no entry |
| c.3112A>G | p.Arg1038Gly | 0.999 | outside the GAP-related domain | Long 2022: kept | not reported | likely pathogenic |
| c.5804T>G | p.(Leu1935Arg) | 0.999 | outside the GAP-related domain | Douben 2023: kept | strongly reduced | conflicting classifications of pathogenicity, uncertain significance |
| c.3297A>C | p.(Lys1099Asn) | 0.998 | outside the GAP-related domain | Douben 2023: kept | normal | no entry |
| c.3587T>G | p.(Leu1196Arg) | 0.996 | outside the GAP-related domain | Douben 2023: kept | normal | likely pathogenic, pathogenic |
| c.581T>G | p.(Leu194Arg) | 0.994 | outside the GAP-related domain | Douben 2023: kept | strongly reduced | not provided, pathogenic |
| c.3586C>T | p.(Leu1196Phe) | 0.988 | outside the GAP-related domain | Douben 2023: kept | normal | likely pathogenic, pathogenic |
| c.5482G>T | p.(Asp1828Tyr) | 0.968 | outside the GAP-related domain | Douben 2023: kept | normal | pathogenic |
| c.2252G>T | p.(Gly751Val) | 0.934 | outside the GAP-related domain | Douben 2023: kept | normal | likely pathogenic |
| c.5461C>G | p.(His1821Asp) | 0.925 | outside the GAP-related domain | Douben 2023: kept | normal | uncertain significance |
| c.4225A>G | p.Lys1409Glu | 0.724 | GAP-related domain (1198-1530) | Thomas 2012: kept | not reported | no entry |

The protein-level and ClinVar columns are context added after the scores were seen (POST HOC). They are not part of the test.
"Where": the GAP-related domain is taken as classic residues 1198 to 1530, the crystal construct, as in the plan.

## Descriptive (pre-specified, no test): structure flags from 7PGR

| Flag | Lost (n = 47) | Kept (n = 21) |
|---|---|---|
| arginine_finger | 1 | 0 |
| buried | 18 | 2 |
| buried_charge | 6 | 0 |
| buried_size_change | 14 | 2 |
| exposed | 10 | 6 |
| glycine_backbone | 1 | 0 |
| near_arginine_finger | 4 | 0 |
| not_resolved | 0 | 3 |
| proline_breaks_helix | 10 | 1 |

## Reported separately, not pooled (pre-specified)

In the known-answer panel (8):

| Variant | Protein | AlphaMissense | Where | Lab |
|---|---|---|---|---|
| c.4267A>G | p.Lys1423Glu | 1.000 | GAP-related domain (1198-1530) | Douben 2023: lost; Long 2022: lost; Thomas 2012: lost |
| c.2540T>C | p.Leu847Pro | 0.999 | outside the GAP-related domain | Long 2022: lost |
| c.3827G>A | p.Arg1276Gln | 0.997 | GAP-related domain (1198-1530) | Long 2022: lost; Thomas 2012: lost |
| c.3610C>T | p.Arg1204Trp | 0.997 | GAP-related domain (1198-1530) | Thomas 2012: lost |
| c.5425C>T | p.Arg1809Cys | 0.940 | PH-like domain | Douben 2023: lost; Long 2022: kept |
| c.3445A>G | p.Met1149Val | 0.782 | outside the GAP-related domain | Douben 2023: intermediate; Long 2022: lost |
| c.1885G>A | p.Gly629Arg | 0.268 | outside the GAP-related domain | Long 2022: kept |
| c.1466A>G | p.Tyr489Cys | 0.119 | outside the GAP-related domain | Long 2022: kept |

Intermediate lab call (15):

| Variant | Protein | AlphaMissense | Where | Lab |
|---|---|---|---|---|
| c.173T>C | p.(Leu58Pro) | 1.000 | outside the GAP-related domain | Douben 2023: intermediate |
| c.2350T>C | p.Trp784Arg | 1.000 | outside the GAP-related domain | Long 2022: intermediate |
| c.5804T>C | p.Leu1935Pro | 1.000 | outside the GAP-related domain | Long 2022: intermediate |
| c.2542G>C | p.Gly848Arg | 0.999 | outside the GAP-related domain | Long 2022: intermediate |
| c.269T>G | p.(Leu90Arg) | 0.998 | outside the GAP-related domain | Douben 2023: intermediate |
| c.3569G>T | p.(Gly1190Val) | 0.994 | outside the GAP-related domain | Douben 2023: intermediate |
| c.5483A>T | p.(Asp1828Val) | 0.992 | outside the GAP-related domain | Douben 2023: intermediate |
| c.556G>T | p.(Asp186Tyr) | 0.987 | outside the GAP-related domain | Douben 2023: intermediate |
| c.3596C>T | p.(Thr1199Ile) | 0.987 | GAP-related domain (1198-1530) | Douben 2023: intermediate |
| c.548T>A | p.(Ile183Asn) | 0.986 | outside the GAP-related domain | Douben 2023: intermediate |
| c.5470A>T | p.(Ile1824Phe) | 0.954 | outside the GAP-related domain | Douben 2023: intermediate |
| c.5482G>A | p.(Asp1828Asn) | 0.908 | outside the GAP-related domain | Douben 2023: intermediate |
| c.2710T>A | p.(Cys904Ser) | 0.756 | outside the GAP-related domain | Douben 2023: intermediate |
| c.5441A>G | p.(Gln1814Arg) | 0.560 | PH-like domain | Douben 2023: intermediate |
| c.3686A>G | p.(Asn1229Ser) | 0.062 | GAP-related domain (1198-1530) | Douben 2023: intermediate |

Two studies disagree (0):

None.

Splicing change at DNA level by the tool's own rule (3):

| Variant | Protein | AlphaMissense | Where | Lab |
|---|---|---|---|---|
| c.4986C>G | p.(Asn1662Lys) | 0.998 | Sec14-like domain; Sec14 glycerophospholipid cage | Douben 2023: lost |
| c.2750T>G | p.(Val917Gly) | 0.877 | outside the GAP-related domain | Douben 2023: lost |
| c.6085G>T | p.(Val2029Phe) | 0.818 | outside the GAP-related domain | Douben 2023: lost |

Rows that are not single missense variants (17): lab call beside the tool's class.

| Variant | Protein | Type | Study | Lab | Tool class | Note |
|---|---|---|---|---|---|---|
| c.2970_2972delAAT | p.Met992del | In-frame deletion | Long 2022 | lost | INFRAME_INDEL |  |
| c.574C>T | p.Arg192Ter | Nonsense | Long 2022 | lost | NULL_TRUNCATING |  |
| c.1381C>T | p.Arg461Ter | Nonsense | Long 2022 | lost | NULL_TRUNCATING |  |
| c.2041C>T | p.Arg681Ter | Nonsense | Long 2022 | lost | NULL_TRUNCATING |  |
| c.2446C>T | p.Arg816Ter | Nonsense | Long 2022 | lost | NULL_TRUNCATING |  |
| c.3826C>T | p.Arg1276Ter | Nonsense | Long 2022 | lost | NULL_TRUNCATING |  |
| c.3916C>T | p.Arg1306Ter | Nonsense | Long 2022 | lost | NULL_TRUNCATING |  |
| c.5242C>T | p.Arg1748Ter | Nonsense | Long 2022 | intermediate | NULL_TRUNCATING |  |
| c.5839C>T | p.Arg1947Ter | Nonsense | Long 2022 | intermediate | NULL_TRUNCATING |  |
| c.7648A>T | p.Arg2250Ter | Nonsense | Long 2022 | kept | NULL_TRUNCATING | DNA and protein names disagree in the paper |
| c.205_288del | p.(Arg69_Gly96del) | Insertion/deletion | Douben 2023 | intermediate | MULTI_EXON_CNV |  |
| c.1260ins[1260+1617_c.1260+1646] | p.(Ser420insSerThrPheLysHisGlyLeuGlyThrAla) | Two variants in cis | Douben 2023 | kept | two variants on one construct: not scored as one |  |
| c.2337_2339delinsCAA | p.(Thr780Lys) | Insertion/deletion | Douben 2023 | lost | OTHER |  |
| c.2707_2850del | p.(Cys904_Val951del) | Insertion/deletion | Douben 2023 | lost | INFRAME_INDEL |  |
| c.2970_2972del | p.(Met992del) | Insertion/deletion | Douben 2023 | lost | INFRAME_INDEL |  |
| c.3380C>G + c.3503G>A | p.(Thr1127Arg) + p.(Gly1168Asp) | Two variants in cis | Douben 2023 | lost | two variants on one construct: not scored as one |  |
| c.5396T>C + c.5425C>T | p.(Ile1799Thr) + p.(Arg1809Cys) | Two variants in cis | Douben 2023 | lost | two variants on one construct: not scored as one |  |

## Choices the plans left open, and how each was made

These were settled while writing the code, with the scores already in the table. Each is shown both ways where it can matter.

1. "A splicing change at DNA level" was read as the tool's own splicing call: a canonical site, or SpliceAI 0.5 or above.
2. A variant tested in two studies counts once. Lost against kept is a disagreement and sets the variant aside. A clear call beside an intermediate one keeps the clear call; this is the rule of the code written with the plan.
3. Contact test: a residue that is not seen in any of the four crystals has no contact value, so its variants are left out of the table. The other reading, counting them as not in contact, is printed beside it.
4. Contact test, SPRED1: the plan wrote the RAS test in full and said the SPRED1 test would wait for Douben's Table S2. The RAS form is used unchanged.
5. Per-assay calls from Douben's table are the grades computed from the printed numbers, as REPORT_DOUBEN2023FULL.md fixed.

### Read-outs for these choices (labelled; none replaces the primary)

| Choice | Sensitivity | Specificity |
|---|---|---|
| Primary as run | 43 of 47 (91%, 95% interval 80% to 98%) | 10 of 21 (48%, 95% interval 26% to 70%) |
| Splicing variants kept in | 46 of 50 (92%, 95% interval 81% to 98%) | 10 of 21 (48%, 95% interval 26% to 70%) |
| Also set aside SpliceAI 0.2 to 0.5 (c.2252G>T) | 43 of 47 (91%, 95% interval 80% to 98%) | 10 of 20 (50%, 95% interval 27% to 73%) |
| Any difference between studies sets a variant aside | 43 of 47 (91%, 95% interval 80% to 98%) | 10 of 21 (48%, 95% interval 26% to 70%) |

## POST HOC (added after the scores were seen; descriptive only)

| Subset | Sensitivity | Specificity |
|---|---|---|
| Thomas 2012 | 6 of 9 (67%, 95% interval 30% to 92%) | 4 of 5 (80%, 95% interval 28% to 100%) |
| Long 2022 | 5 of 5 (100%, 95% interval 48% to 100%) | 3 of 4 (75%, 95% interval 19% to 99%) |
| Douben 2023 | 33 of 34 (97%, 95% interval 85% to 100%) | 5 of 14 (36%, 95% interval 13% to 65%) |
| Inside the GAP-related domain | 30 of 34 (88%, 95% interval 72% to 97%) | 6 of 7 (86%, 95% interval 42% to 100%) |
| Outside it | 13 of 13 (100%, 95% interval 75% to 100%) | 4 of 14 (29%, 95% interval 8% to 58%) |

- Fisher exact test on the primary table: p = 0.0006, odds ratio 9.77. The plan did not ask for it.
- Of the 11 variants the lab called kept but the score flagged, 2 had a strongly reduced protein level in the same paper and 3 had any reduction. Protein level was not part of the pre-specified label.
- Of the same 11, 6 carry a pathogenic or likely pathogenic ClinVar entry for the exact change. ClinVar entries are not independent of prediction tools, so this is context, not a second answer key.

## Contact layer (pre-specified in REPORT_COMPLEX_CONTACTS.md; exploratory)

Contact table: 301 residues seen in the four crystal structures; 38 touch RAS and 20 touch SPRED1 (4.5 angstrom or less);
81 and 42 are near (8 angstrom or less). Variants are GAP-domain missense, classic residues 1198 to 1530.

### RAS: GAP activity

| Study | Lost | Kept | Intermediate | Not tested |
|---|---|---|---|---|
| Thomas 2012 | 12 | 5 | 0 | 0 |
| Long 2022 | 3 | 2 | 0 | 0 |
| Douben 2023 | 19 | 8 | 2 | 0 |

Distinct variants tested: 41 (28 lost, 13 kept), at 36 residues.
Listed, not tested: known-answer panel: c.3610C>T p.Arg1204Trp, c.3827G>A p.Arg1276Gln, c.4267A>G p.Lys1423Glu. Intermediate: c.3686A>G p.(Asn1229Ser), c.4574T>C p.(Leu1525Pro). Studies disagree: none.

Contact (4.5 angstrom). GAP activity was lost in 16 of 17 variants at residues that touch RAS and in 11 of 22 elsewhere. Odds ratio 16.0; Fisher exact p = 0.0045.
Left out of that table because the residue is not seen in any of the four crystals: c.3596C>T, c.3610C>G. Counting them as not in contact: GAP activity was lost in 16 of 17 variants at residues that touch RAS and in 12 of 24 elsewhere. Odds ratio 16.0; Fisher exact p = 0.0052.

| AlphaMissense | In contact: lost / kept | Elsewhere: lost / kept |
|---|---|---|
| below 0.564 | 1 / 0 | 2 / 7 |
| 0.564 to 0.99 | 2 / 1 | 4 / 2 |
| 0.99 and above | 13 / 0 | 5 / 2 |

Near (8 angstrom), the pre-specified sensitivity read-out. GAP activity was lost in 17 of 20 variants at residues near RAS and in 10 of 19 elsewhere. Odds ratio 5.1; Fisher exact p = 0.0407.
Left out of that table because the residue is not seen in any of the four crystals: c.3596C>T, c.3610C>G. Counting them as not near: GAP activity was lost in 17 of 20 variants at residues near RAS and in 11 of 21 elsewhere. Odds ratio 5.15; Fisher exact p = 0.0431.

| AlphaMissense | Near: lost / kept | Elsewhere: lost / kept |
|---|---|---|
| below 0.564 | 1 / 2 | 2 / 5 |
| 0.564 to 0.99 | 2 / 1 | 4 / 2 |
| 0.99 and above | 14 / 0 | 4 / 2 |

POST HOC, one count per residue (variants at one residue share its contact value, so they are not independent).
- GAP activity was lost at 13 of 14 residues that touch RAS and at 10 of 19 other residues. Odds ratio 11.7; Fisher exact p = 0.0209. Set aside, both calls at one residue: 1490.
- GAP activity was lost at 14 of 17 residues near RAS and at 9 of 16 other residues. Odds ratio 3.63; Fisher exact p = 0.1411. Set aside, both calls at one residue: 1490.

Numbering check: the residue named in the paper is the residue seen in the crystal for 43 variants and differs for 0; position differs from the lookup for 0.

| Variant | Protein | Lab | Nearest distance (angstrom) | Contact | Near | AlphaMissense |
|---|---|---|---|---|---|---|
| c.3596C>T | p.(Thr1199Ile) | kept | not seen | not seen | not seen | 0.987 |
| c.3610C>G | p.Arg1204Gly | lost | not seen | not seen | not seen | 0.993 |
| c.3649G>T | p.(Asp1217Tyr) | kept | 27.8 | no | no | 0.929 |
| c.3651T>A | p.(Asp1217Glu) | kept | 27.8 | no | no | 0.408 |
| c.3655G>C | p.(Gly1219Arg) | lost | 24.6 | no | no | 0.980 |
| c.3662T>G | p.(Leu1221Arg) | lost | 20.0 | no | no | 0.998 |
| c.3694C>T | p.(Pro1232Ser) | kept | 6.0 | no | yes | 0.190 |
| c.3737T>C | p.(Leu1246Pro) | lost | 18.5 | no | no | 1.000 |
| c.3824T>C | p.(Phe1275Ser) | lost | 4.4 | yes | yes | 1.000 |
| c.3826C>G | p.(Arg1276Gly) | lost | 2.6 | yes | yes | 0.999 |
| c.3829G>C | p.(Gly1277Arg) | lost | 2.6 | yes | yes | 0.997 |
| c.3902T>G | p.Leu1301Arg | lost | 10.9 | no | no | 0.994 |
| c.3919A>G | p.Ile1307Val | kept | 19.1 | no | no | 0.056 |
| c.3971C>A | p.Thr1324Asn | lost | 3.3 | yes | yes | 0.229 |
| c.3980A>G | p.Glu1327Gly | kept | 9.6 | no | no | 0.187 |
| c.4007A>G | p.Gln1336Arg | kept | 13.5 | no | no | 0.174 |
| c.4067A>G | p.Glu1356Gly | lost | 19.8 | no | no | 0.186 |
| c.4168C>G | p.(Leu1390Val) | lost | 2.5 | yes | yes | 0.999 |
| c.4169T>C | p.(Leu1390Pro) | lost | 2.5 | yes | yes | 1.000 |
| c.4171A>G | p.Arg1391Gly | lost | 3.0 | yes | yes | 0.999 |
| c.4173A>T | p.Arg1391Ser | lost | 3.0 | yes | yes | 1.000 |
| c.4182T>G | p.(Asn1394Lys) | lost | 3.2 | yes | yes | 1.000 |
| c.4193T>A | p.Val1398Asp | lost | 3.5 | yes | yes | 1.000 |
| c.4225A>G | p.Lys1409Glu | kept | 3.6 | yes | yes | 0.724 |
| c.4235C>G | p.Pro1412Arg | kept | 6.2 | no | yes | 0.421 |
| c.4255A>C | p.(Lys1419Gln) | lost | 2.6 | yes | yes | 0.940 |
| c.4265C>T | p.(Ser1422Leu) | lost | 3.5 | yes | yes | 0.985 |
| c.4274T>C | p.(Leu1425Pro) | lost | 6.8 | no | yes | 1.000 |
| c.4278G>C | p.(Gln1426His) | lost | 3.2 | yes | yes | 1.000 |
| c.4285G>A | p.(Ala1429Thr) | lost | 8.1 | no | no | 0.983 |
| c.4306A>C | p.Lys1436Gln | lost | 2.9 | yes | yes | 0.995 |
| c.4310A>G | p.(Glu1437Gly) | lost | 2.7 | yes | yes | 0.996 |
| c.4311A>T | p.(Glu1437Asp) | lost | 2.7 | yes | yes | 0.996 |
| c.4327T>G | p.(Phe1443Val) | lost | 11.2 | no | no | 0.955 |
| c.4369T>G | p.(Phe1457Val) | lost | 14.5 | no | no | 0.965 |
| c.4388C>T | p.Ser1463Phe | lost | 18.8 | no | no | 0.563 |
| c.4432A>G | p.(Ile1478Val) | kept | 19.1 | no | no | 0.146 |
| c.4468C>T | p.(Leu1490Phe) | kept | 18.1 | no | no | 0.973 |
| c.4469T>C | p.Leu1490Pro | lost | 18.1 | no | no | 1.000 |
| c.4544T>C | p.(Phe1515Ser) | kept | 25.2 | no | no | 0.995 |
| c.4565T>C | p.(Leu1522Pro) | kept | 24.4 | no | no | 1.000 |

### SPRED1: SPRED1 binding

| Study | Lost | Kept | Intermediate | Not tested |
|---|---|---|---|---|
| Douben 2023 | 9 | 12 | 2 | 6 |

Distinct variants tested: 21 (9 lost, 12 kept), at 18 residues.
Listed, not tested: known-answer panel: none. Intermediate: c.3596C>T p.(Thr1199Ile), c.4327T>G p.(Phe1443Val). Studies disagree: none.

Contact (4.5 angstrom). SPRED1 binding was lost in 3 of 3 variants at residues that touch SPRED1 and in 6 of 18 elsewhere. Odds ratio has no finite value (a zero cell); Fisher exact p = 0.0632.

| AlphaMissense | In contact: lost / kept | Elsewhere: lost / kept |
|---|---|---|
| below 0.564 | 1 / 0 | 0 / 3 |
| 0.564 to 0.99 | 2 / 0 | 1 / 2 |
| 0.99 and above | 0 / 0 | 5 / 7 |

Near (8 angstrom), the pre-specified sensitivity read-out. SPRED1 binding was lost in 5 of 5 variants at residues near SPRED1 and in 4 of 16 elsewhere. Odds ratio has no finite value (a zero cell); Fisher exact p = 0.0062.

| AlphaMissense | Near: lost / kept | Elsewhere: lost / kept |
|---|---|---|
| below 0.564 | 1 / 0 | 0 / 3 |
| 0.564 to 0.99 | 2 / 0 | 1 / 2 |
| 0.99 and above | 2 / 0 | 3 / 7 |

POST HOC, one count per residue (variants at one residue share its contact value, so they are not independent).
- SPRED1 binding was lost at 2 of 2 residues that touch SPRED1 and at 5 of 15 other residues. Odds ratio has no finite value (a zero cell); Fisher exact p = 0.1544. Set aside, both calls at one residue: 1390.
- SPRED1 binding was lost at 4 of 4 residues near SPRED1 and at 3 of 13 other residues. Odds ratio has no finite value (a zero cell); Fisher exact p = 0.0147. Set aside, both calls at one residue: 1390.

Numbering check: the residue named in the paper is the residue seen in the crystal for 22 variants and differs for 0; position differs from the lookup for 0.

| Variant | Protein | Lab | Nearest distance (angstrom) | Contact | Near | AlphaMissense |
|---|---|---|---|---|---|---|
| c.3649G>T | p.(Asp1217Tyr) | lost | 2.7 | yes | yes | 0.929 |
| c.3651T>A | p.(Asp1217Glu) | lost | 2.7 | yes | yes | 0.408 |
| c.3655G>C | p.(Gly1219Arg) | lost | 2.9 | yes | yes | 0.980 |
| c.3662T>G | p.(Leu1221Arg) | lost | 7.5 | no | yes | 0.998 |
| c.3686A>G | p.(Asn1229Ser) | kept | 17.7 | no | no | 0.062 |
| c.3694C>T | p.(Pro1232Ser) | kept | 22.9 | no | no | 0.190 |
| c.3737T>C | p.(Leu1246Pro) | kept | 9.0 | no | no | 1.000 |
| c.3824T>C | p.(Phe1275Ser) | kept | 14.7 | no | no | 1.000 |
| c.3829G>C | p.(Gly1277Arg) | kept | 23.8 | no | no | 0.997 |
| c.4168C>G | p.(Leu1390Val) | kept | 23.4 | no | no | 0.999 |
| c.4169T>C | p.(Leu1390Pro) | lost | 23.4 | no | no | 1.000 |
| c.4255A>C | p.(Lys1419Gln) | kept | 35.0 | no | no | 0.940 |
| c.4278G>C | p.(Gln1426His) | kept | 25.2 | no | no | 1.000 |
| c.4285G>A | p.(Ala1429Thr) | kept | 23.2 | no | no | 0.983 |
| c.4310A>G | p.(Glu1437Gly) | kept | 38.2 | no | no | 0.996 |
| c.4311A>T | p.(Glu1437Asp) | kept | 38.2 | no | no | 0.996 |
| c.4432A>G | p.(Ile1478Val) | kept | 9.3 | no | no | 0.146 |
| c.4468C>T | p.(Leu1490Phe) | lost | 12.7 | no | no | 0.973 |
| c.4544T>C | p.(Phe1515Ser) | lost | 6.3 | no | yes | 0.995 |
| c.4565T>C | p.(Leu1522Pro) | lost | 12.9 | no | no | 1.000 |
| c.4574T>C | p.(Leu1525Pro) | lost | 14.2 | no | no | 0.999 |

POST HOC sensitivity: 1 tested variant(s) (c.3737T>C) are printed red by the authors although P is 0.05 or more. Counted as lost instead: contact p = 0.0902, near p = 0.0124.

## Limits

- Small and selected. The variants were chosen by the laboratories, mostly uncertain variants at conserved positions, which is where AlphaMissense scores highest.
- "Kept" means no significant loss in the assays run. Several such variants had a reduced protein level in the same paper, and none is thereby shown to be benign.
- Three different constructs (a GAP-domain fragment, a mouse full-length cDNA, human constructs). One variant can pass one and fail another.
- Lab assays use cDNA, so they cannot see a splicing effect. Variants the tool calls a splicing change are therefore listed apart.
- The contact layer is geometry on wild-type crystals. It says where a change sits, not what it does. With about 20 to 40 variants it can show a direction only.
- Multiple read-outs are shown. Only the primary and the two contact tests at 4.5 angstrom were the pre-specified tests; no correction for multiple testing was planned or applied.

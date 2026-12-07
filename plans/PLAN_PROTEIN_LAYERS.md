# Plan: stability and structure layers for the protein score, in series

Written 2026-12-06 evening, before any ThermoMPNN or FoldX score for these variants was seen. Exploratory. Changes go in the change log, dated.

## Variants
The 68 lab-tested single missense variants already used (function_summary.json, protein_check.used): 47 lost function, 21 kept it (Thomas 2012, Long 2022, Douben 2023).
Honest status: these 68 have already been looked at with AlphaMissense and four structure flags (RESULTS_PROTEIN_VOTES.md). The stability numbers below are new and their cuts are fixed here; the two added structure flags were proposed after seeing that the earlier structure test missed helix prolines and the arginine finger, so they are post hoc.

## Tools and cuts (fixed now)
1. ThermoMPNN (Dieckhaus et al. 2024), default model, on 7PGR chain N alone (cryo-EM, isoform 2 numbering = classic numbering, +21 from residue 1371). Destabilising if predicted change >= 1.0 kcal/mol (positive = less stable). Residues not seen in 7PGR: no score.
2. FoldX (to run next, on the Mac): BuildModel on the repaired chain, 3 runs; destabilising if >= 1.6 kcal/mol. Binding change on 6OB2 (GAP domain with KRAS) and 6V65 (with SPRED1 and KRAS): weakened if interface change >= 1.0 kcal/mol.
3. Structure flags (the position has a job): buried; touches RAS; touches SPRED1; lipid landmark (as before); plus, post hoc, proline placed in a helix, and the arginine finger (R1276) or its neighbours.

## Series rule (agreed with Dr Patil, 6 Dec)
- AlphaMissense >= 0.564 and (stability says destabilising OR a structure flag): damaging.
- AlphaMissense >= 0.564 and neither: uncertain.
- AlphaMissense below 0.564: unchanged from the current bands.

## Reported
Each tool alone; the series rule; AlphaMissense alone; lost/kept counts with exact 95% intervals; the variants each layer moves. The real test is on variants not used here (saturation set and ClinVar), later.

## Change log
- 2026-12-06, before any FoldX score and before any ThermoMPNN score for these variants was seen: (a) FoldX on the whole 7PGR chain uses 1 run per variant, not 3, because of run time on a 2,423-residue chain; the complexes keep 3 runs. (b) FoldX structures carry protein atoms only: the GTP analogue, magnesium and other bound small molecules are removed, because FoldX cannot parametrise the GTP analogue. (c) 6V65 binding is scored as two pairs: SPRED1 with the GAP domain (chains A,B) and the GAP domain with KRAS (chains B,C). (d) 65 of the 68 variants sit in residues resolved in 7PGR (wild-type residue checked for each); p.Leu658Pro, p.Thr1127Arg and p.Pro2782Leu fall in unresolved stretches and get no stability score. 31 variants lie in 6OB2's GAP domain and 40 in 6V65's.

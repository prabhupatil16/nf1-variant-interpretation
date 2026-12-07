# Stability + structure layers in series: first results (2026-12-06)

Plan: PLAN_PROTEIN_LAYERS.md (cuts fixed before scoring; change log dated). Exploratory: these 68 variants were already used to look at AlphaMissense and the structure flags.
ThermoMPNN: default model, 7PGR chain N alone, 2,423 resolved residues, all 48,460 single swaps scored (wild-type residue checked for every row). 65 of 68 variants scored; 3 lie in unresolved stretches. FoldX Pro (2025) run on the Mac the same afternoon; results in the section at the end.

## The 68 lab-tested variants (47 lost function, 21 kept it)
| Rule | Lost called damaging | Kept not called damaging |
|---|---|---|
| AlphaMissense alone (>= 0.564) | 43/47 | 10/21 |
| ThermoMPNN alone (>= 1.0 kcal/mol) | 25/47 | 13/18 |
| AlphaMissense + earlier 4 structure flags | 32/47 | 18/21 |
| AlphaMissense + (stability OR earlier 4 flags) | 42/47 | 15/21 |
| same, with 2 post hoc flags (helix proline, arginine finger) | 42/47 | 15/21 |

ThermoMPNN on its own separates lost from kept only weakly: median 1.32 against 0.53 kcal/mol, area under the curve 0.64 (one-sided Mann-Whitney p = 0.045).

## Reading
- In series with AlphaMissense, the stability layer does what it was meant to: the false alarms fall from 11 to 6 of 21 kept variants, at the cost of 1 of 47 lost variants (43 to 42).
- Adding stability to the structure flags recovers 10 lost variants that the flags alone missed (32 to 42).
- The two post hoc flags change nothing here.
- Of the 6 kept variants still called damaging, 3 had reduced protein in the lab although their GAP activity per molecule was kept: p.Leu194Arg and p.Leu1935Arg (strong loss of protein) and p.Leu529Pro (partial loss), with ThermoMPNN 2.5, 2.2 and 2.7. The stability score may be right about these; "kept" in the GAP assay does not mean the protein is stable in cells.
- Still missed (lost in the lab, not called damaging): p.Asp1217Glu and p.Thr1324Asn (both at a partner contact, low AlphaMissense), p.Glu1356Gly and p.Ser1463Phe (below the AlphaMissense cut), p.Leu1490Phe (high AlphaMissense, no stability or structure support).

## Limits
68 variants, already seen; the gain needs testing on variants not used here. ThermoMPNN and FoldX used one chain of the pair; binding was scored only where a solved complex exists (GAP domain with KRAS, with SPRED1).

## FoldX (added the same day; cuts fixed in the plan before any FoldX score was seen)
Run check: the whole-chain job was split into 10 parallel batches on the Mac and merged; every one of the 65 whole-chain models and 333 complex models was opened and carries exactly the intended amino-acid swap, in the original order.

| Rule | Lost called damaging | Kept not called damaging |
|---|---|---|
| FoldX whole chain alone (>= 1.6 kcal/mol) | 24/47 | 12/18 |
| ThermoMPNN or FoldX | 26/47 | 11/18 |
| AlphaMissense + (ThermoMPNN or FoldX) only | 26/47 | 16/21 |
| AlphaMissense + (either stability OR earlier 4 flags) | 42/47 | 15/21 |
| same + weakened binding to KRAS or SPRED1 | 42/47 | 15/21 |

FoldX separates lost from kept a little better than ThermoMPNN (median 1.76 against 0.62 kcal/mol; area under the curve 0.68 against 0.64).
Binding alone, among the 40 variants that sit in a solved complex: weakened binding (>= 1.0) in 13 of 33 lost variants and in none of 7 kept variants.

Reading
- A second stability tool adds almost nothing on top of ThermoMPNN and the structure flags; the series rule is unchanged at 42/47 and 15/21.
- The 6 kept variants still called damaging are the same six. FoldX agrees with ThermoMPNN on the three with reduced protein in cells: p.Leu529Pro 5.6, p.Leu1935Arg 3.2, p.Leu194Arg 2.7 kcal/mol.
- Binding scores never fired on a kept variant here, which makes them a candidate for evidence that does not need a high AlphaMissense score. Example: p.Asp1217Glu lost SPRED1 binding in the lab; FoldX predicts weaker SPRED1 binding (1.06), but AlphaMissense is 0.41, so the series rule cannot call it. This is a post hoc observation, to be tested on new variants, not a rule change.

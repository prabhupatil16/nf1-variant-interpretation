# Unseen test: the frozen rules on ClinVar NF1 variants (2026-12-06)

Plan: PLAN_UNSEEN_TEST.md, written before the pathogenic arm was pulled (change log notes one code test that displayed benign-arm counts first; nothing was changed after it). Truth = ClinVar classification for exactly this allele, via Ensembl; weaker than an RNA or protein result (see Limits).

## The set
- NF1 single-letter variants in the MANE coding exons and 20 bases either side. Pathogenic arm: 1,587 variants (pathogenic/likely pathogenic only), of which 264 were already in our answer keys, lab tables or panel and were excluded. Benign arm: the existing ClinVar benign/likely benign controls, 24 excluded.
- Splicing test: 96 pathogenic against 2,992 benign (exon edge 89 against 575; deep intron 5 against 467; inside exons 2 against 1,950).
- Protein test: 217 pathogenic against 38 benign missense.
- Scoring checks: Pangolin 664 of 664 exon-edge variants; AlphaGenome 3,088 of 3,088; FoldX 317 runs, no errors, the intended swap confirmed in every mutant model; ThermoMPNN and FoldX for 244 of 255 missense (11 in stretches the structure does not show). The primary splicing numbers were recounted independently and match.

## Splicing: the region rule holds up (criterion fixed in advance: more pathogenic caught, false-alarm rate up by no more than 1 percentage point)
| Rule | Pathogenic caught | Benign false alarms |
|---|---|---|
| SpliceAI 0.5 (tool now) | 83/96 (86%; 95% CI 78-93) | 16/2,992 (0.53%) |
| Region rule (Pangolin 0.2 at exon edges) | 95/96 (99%; 94-100) | 30/2,992 (1.00%) |
| SpliceAI 0.2 | 91/96 | 72/2,992 |
| AlphaGenome 0.5 | 73/96 | 4/2,992 |
| AlphaGenome 0.2 | 83/96 | 8/2,992 |

- Criterion met: 12 more pathogenic caught; false alarms up 0.47 percentage points.
- The pre-specified McNemar test over all variants is not significant (12 against 14, p = 0.85): the rule trades 12 extra pathogenic catches for 14 extra benign false alarms. Split by arm (post hoc), both shifts are clear (exact p = 0.0005 and 0.0001).
- Every gain and every cost is at exon edges: SpliceAI 77/89 with 5/575 false alarms; Pangolin 89/89 with 19/575.
- Extra catches sit at +3, +5, +6 of donors and -3 to -11 of acceptors (Pangolin 0.21-0.59, SpliceAI 0.07-0.46). Extra false alarms are mostly T>C or T>G at -5 to -15 of acceptors (Pangolin 0.20-0.42).
- Restricting benign to variants rarer than the frequency gate gives the same picture (83 against 95 caught; 16 against 30 false alarms of 2,938).
- Exon edges, secondary: MaxEntScan 87/89 with 32/487 false alarms; "any two of SpliceAI 0.5, Pangolin 0.2, MaxEntScan 15%" 88/89 with 7/575.
- Post hoc, not pre-specified: "any two" at exon edges with SpliceAI 0.5 elsewhere catches 94/96 with 18/2,992 false alarms, nearly all of the gain for 2 extra false alarms. On the answer keys "any two" also matched SpliceAI's false alarms. A candidate to freeze and test next.
- Only one pathogenic splicing variant escapes the region rule: c.6795C>T, synonymous, inside an exon, low on every tool. Inside-exon splicing cannot be judged here (2 pathogenic variants).

## Protein: the series rule does not hold up (criterion fixed in advance: fewer benign false alarms while keeping at least 90% of AlphaMissense's pathogenic catches)
| Rule | Pathogenic caught | Benign passed |
|---|---|---|
| AlphaMissense 0.564 (tool now) | 207/217 (95%; 92-98) | 31/38 |
| Series rule (AlphaMissense, then stability or structure) | 181/217 (83%; 78-88) | 33/38 |
| ThermoMPNN 1.0 alone | 129/215 | 24/29 |
| FoldX 1.6 alone | 137/215 | 24/29 |

- Criterion failed: the series rule removes 2 benign false alarms but loses 26 pathogenic variants that AlphaMissense catches (keeps 87.4%, below 90%). McNemar: 2 against 26, p < 0.001.
- The 26 lost are mostly in resolved, unburied, not-destabilising positions at known functional spots the four flags do not cover: residues 1175-1204 just before the solved part of the GAP domain (8 variants), Asp1987 (4 different changes), Arg1809 (2), Arg1204Leu, Arg1590Leu and others.
- Of the 2 benign removed, one (Lys480Asn) was removed only because the structure does not show that residue. The 5 benign false alarms left are buried and/or scored as destabilising.
- Area under the curve: AlphaMissense 0.95, ThermoMPNN 0.80, FoldX 0.80 (on the 68 lab-tested variants: 0.64 and 0.68). The stability tools carry real signal on these variants, but less than AlphaMissense, and as a gate they cost more than they save.
- Weakened binding on its own: 13 of 38 pathogenic variants in a solved complex, 0 of 3 benign; too few benign variants to judge.

## What this means for the tool
- Splicing: a second predictor at exon edges is supported on unseen variants. Pangolin catches the most; "any two" nearly matches it with far fewer false alarms. Freeze one, then test it on an RNA-confirmed set not yet used.
- Protein: keep AlphaMissense alone as the rule. Report stability and structure as context, not as a gate. The improvement seen on the 68 lab-tested variants did not carry over; it was a small-sample effect.

## Limits
- ClinVar submitters often use SpliceAI (splicing) and REVEL-type scores (missense) as evidence; this favours SpliceAI and AlphaMissense, not Pangolin, ThermoMPNN or FoldX. Pangolin's gain came despite that bias; some of its extra benign false alarms may be variants called benign partly because SpliceAI scored them low.
- No review status (stars) from this route; only 38 benign missense; inside-exon splicing essentially untested.

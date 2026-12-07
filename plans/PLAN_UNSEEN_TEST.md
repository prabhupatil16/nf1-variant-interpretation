# Plan: testing the frozen rules on NF1 variants none of the tools was tuned on

Written 2026-12-06 (evening, Atlanta), before any variant of the pathogenic arm was pulled and before any new score was computed. Changes after this go in the change log, dated, with the reason.

## Question
Do the multi-tool rules built on the answer keys hold up on NF1 variants that played no part in building or tuning them?

## Truth source, and why it is weaker than an RNA or protein result
ClinVar's classification for exactly this allele, as returned by Ensembl's lookup service (the route already used for the benign controls).
- Positive arm: the allele carries only "pathogenic" and/or "likely pathogenic".
- Negative arm: the existing benign controls, ClinVar "benign" and/or "likely benign" only (data/panel/benign_controls_NF1.csv, source clinvar_benign).
- Review status (stars) is not given by this route, so it cannot be applied.
- ClinVar submitters often use computer predictions as evidence (ACMG PP3/BP4; for splicing usually SpliceAI-type tools, for missense often REVEL). Agreement with ClinVar is therefore partly circular and favours tools like the ones submitters used. ThermoMPNN, FoldX and the 7PGR structure flags are not, as far as known, used by submitters.

## The set
- NF1 single-letter variants in the coding exons of the MANE transcript and 20 bases either side (the benign-control windows).
- Excluded from both tests: every variant in the splicing answer keys (first set, Padova, Madrid, Seoul, Rotterdam, all rows, pooled or not), the lab-tested function tables (Thomas 2012, Long 2022, Douben 2023 including intermediate and splicing rows) and the known-answer panel; matched by DNA name and, for the splicing sets, by genome position. For the protein test, also any variant giving the same amino-acid change as one of those.
- Splicing test: intronic variants other than the two letters next to an exon, and synonymous variants. For these a pathogenic effect can only act through the RNA.
- Protein test: missense variants, excluding those at exon-edge positions (Ensembl splice-region terms) and those with a stored SpliceAI score of 0.5 or more (they may act through splicing).
- Canonical sites, nonsense, start/stop and untranslated-region variants: counted, not tested.

## Rules, frozen as they stand on 6 Dec 2026
Splicing (position classes from Ensembl's terms, exactly as in the predictor comparison; canonical sites excluded here):
1. SpliceAI at 0.5, the tool now. Score: Ensembl's stored SpliceAI (matched a direct run within 0.05 for 364 of 372 variants; all gaps were insertions or deletions).
2. Region rule: Pangolin at 0.2 at exon edges; SpliceAI at 0.5 deep in introns and inside exons.
3. Secondary: SpliceAI at 0.2; AlphaGenome at 0.5 and 0.2 (all variants); Pangolin at 0.2, MaxEntScan (fall of 15% or more) and "any two of SpliceAI 0.5, Pangolin 0.2, MaxEntScan 15%" at exon edges only. Pangolin is run only at exon edges, where the region rule uses it, because of run time.
Primary read-out: pathogenic caught and benign passed, rule 2 against rule 1, exact 95% intervals, exact McNemar test.
Holds up if: rule 2 catches more pathogenic variants than rule 1 and its benign false-alarm rate is no more than 1 percentage point higher.

Protein:
1. AlphaMissense at 0.564, the tool now.
2. Series rule: AlphaMissense at 0.564 or more AND (ThermoMPNN 1.0 kcal/mol or more OR FoldX whole-chain 1.6 or more OR buried OR touches RAS OR touches SPRED1 OR lipid landmark) = damaging; anything else = not damaging.
3. Secondary: ThermoMPNN alone and FoldX alone (cuts above, plus area under the curve); weakened binding (FoldX interface change of 1.0 kcal/mol or more in 6OB2 or 6V65) as evidence on its own, the idea noticed on the 68 and tested here for the first time; the series rule with the two post hoc flags (helix proline, arginine finger) added.
Primary read-out: false alarms among benign missense under rule 2 against rule 1, and pathogenic missense caught under each.
Holds up if: rule 2 lowers the benign false-alarm rate and keeps at least 90% of the pathogenic variants that rule 1 catches (on the 68 it kept 42 of 43).

## Known before starting
Benign arm before exclusions: 2,016 synonymous, 998 intronic, 42 missense. With about 40 benign missense, the protein specificity estimate will be imprecise; said here in advance. The benign arm was looked at before with SpliceAI and AlphaMissense alone (benign-control report), not with the region rule, the series rule, Pangolin, AlphaGenome, ThermoMPNN or FoldX.

## Runs
Mac (internet): pathogenic arm from Ensembl with the tool's normal lookups; AlphaGenome; FoldX on the existing repaired structures (1 run whole chain, 3 runs complexes, binding for both 6V65 pairs from the same models). Cloud: Pangolin, MaxEntScan. Either: ThermoMPNN from the existing full-chain scan, structure flags from the tool's own code, the tables.

## Change log
- 2026-12-06, before the pathogenic arm was pulled: exclusions widened to every variant in all other non-cohort tables extracted for this study (Valero 2011, Morbidoni 2021 minigene, Napolitano 2022, the SpliceAI 2021 variant table, function_douben2023), not only the named answer keys, to be safe. Genotype-phenotype cohort tables (Scala 2021 and the other cohort_* files, Bettinaglio 2023) are not excluded: they were never used to set or tune a predictor rule.
- 2026-12-06, before the pathogenic arm was pulled: a code test of the analysis script on the benign arm alone displayed benign counts for the region rule, the series rule and ThermoMPNN (for example, benign missense flagged by AlphaMissense 7 of 38, by the series rule 5 of 38). No rule, cut or exclusion was changed after this; it is recorded so the reader knows these counts were seen first.

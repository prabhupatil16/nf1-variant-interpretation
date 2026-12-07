# Results: false alarms at exon edges (plan: PLAN_EDGE_FALSE_ALARMS.md)

Run 2026-12-06. Scores computed here (SpliceAI, Pangolin direct on GRCh38 chr17; MaxEntScan); gnomAD's own score columns were used only as a check afterwards (SpliceAI: same call at 0.5 for 345 of 345; Pangolin: same call at 0.2 for 338 of 345). Position classes from the genomic route, which agreed with the earlier c.-name route for 142 of 142 Evans/AGEZ variants. Files: data/edge_false_alarms/.

## Reconciliation with Grok's independent run (2026-12-06)
Grok re-scored the gnomAD set independently: SpliceAI and Pangolin scores identical for all 345 shared variants. Grok had 15 and 348 variants (false alarms SpliceAI 0.5 = 7, panel PP3 = 7, Pangolin 0.2 = 34, two-of-three = 21; 0 in the 1-in-10,000 tier) against 14 and 345 here. The difference is exactly three variants that this build excluded because they are already in an earlier RNA answer key. Part B of the plan does not list that exclusion (Part A does), so Grok's counts follow the plan text and are the primary numbers; the counts below are a labelled sensitivity analysis. The three:
- c.6085G>T p.Val2029Phe (17:g.31336635G>T), allele count 2: RNA-proven splice-altering in the first answer key, flagged by every rule. It is a real splicing defect present in gnomAD, so it is a true catch, not a false alarm, and shows that "seen in two people" negatives include some real defects.
- c.3315-3C>T (allele count 14) and c.7259-17C>T (allele frequency 0.0019, the one extra primary-tier variant): RNA-normal in the earlier answer keys; no rule flags either.
Read with the 3 included: primary tier 0 false alarms in 15 for every rule; secondary tier SpliceAI 0.5 7, panel PP3 7, two-of-three 21, Pangolin 34 of 348, of which 1 (c.6085G>T) is a known true defect.

## Part B — gnomAD v4.1 (stand-in negatives; sensitivity counts excluding the 3 answer-key variants)
Exon-edge single-letter changes, quality-passing, not Pathogenic/Likely pathogenic in ClinVar.

| Rule | Primary tier: AF >= 1 in 10,000 (n = 14), false alarms | Secondary tier: seen in >= 2 people (n = 345), false alarms |
|---|---|---|
| SpliceAI 0.5 (tool now) | 0 | 6 (1.7%) |
| ClinGen NF1 panel PP3 | 0 | 6 (1.7%) |
| Two of three agree | 0 | 20 (5.8%); 14 more than SpliceAI, exact McNemar p = 0.0001 |
| Region rule (Pangolin 0.2 at exon edges) | 0 | 33 (9.6%); 27 more than SpliceAI, p < 0.0001 |

- Primary tier: every rule holds up on the pre-set pass mark (0 false alarms in 14; 95% interval for passing 0.77 to 1.00). Too small to exclude a modest false-alarm rate.
- Secondary tier (no pass mark, by plan): the extra catches of Pangolin and two-of-three at exon edges come with a measurable false-alarm cost among variants seen in healthy people; the panel rule adds none over SpliceAI 0.5.
- A variant seen in two people can still alter splicing partly, or come from a mosaic or mildly affected carrier, so these are upper bounds.

## Part A — SpliceVarDB (lab truth) — corrected 2026-12-06 after Grok's independent run
This build's exclusion step matched earlier answer keys only by genomic position of single-letter changes, so deletions listed in the answer keys by name slipped through (for example c.4174-8_4174-6del = classic c.4111-8_4111-6del, RNA-normal in the Padova key, and c.2851-6_2851-3del in the Seoul key). The earlier two-of-three build checked names too and is not affected. Grok's run matched by name and coordinates and is the primary Part A result:
- 189 variants; 187 not Conflicting; 130 excluded as already used; 57 left (50 primary, 7 only in the ClinVar test, secondary).
- Exon edge, primary: Normal 0, splice-altering 1 (c.288G>A, last base of exon 3: SpliceAI 0.23, Pangolin 0.195, MaxEntScan fall 11.2%), missed by every rule. Secondary: splice-altering 3, every rule catches 2.
- No fresh exon-edge Normal variant: the false-alarm question cannot be answered from SpliceVarDB; gnomAD carries it, as said in advance.
- Non-edge Normal (3 fresh): no rule raises a false alarm.
- "Low-frequency" exon-edge variants, primary (6): Pangolin, region rule and two-of-three flag 6; SpliceAI 0.5 flags 3; panel PP3 2.
- Descriptive only, all 187 including variants already used (not independent): exon-edge splice-altering, 84 scorable: Pangolin and region rule 82, two-of-three 75, SpliceAI 0.5 66, panel PP3 59 (60 in this build; one variant differs, to resolve). Against SpliceAI 0.5: region rule right 16 times where SpliceAI was wrong, never the reverse (p < 0.0001); two-of-three 9 vs 0 (p = 0.004); panel PP3 0 vs 7 (p = 0.016, worse). Exon-edge Normal 3 of 3 passed by every rule.

## What it means for the tool
Pangolin at exon edges catches most splicing defects that SpliceAI and the panel rule miss, but would raise false alarms in about 1 in 10 exon-edge variants seen in two or more healthy people. It belongs as a flag that sends a variant for RNA testing, not as an evidence code. Two of three sits between the two.

## Exact McNemar on the plan-literal secondary tier (348 variants), added 2026-12-06
Pangolin 0.2 flagged 27 variants that SpliceAI 0.5 did not; SpliceAI 0.5 flagged none that Pangolin did not. Exact two-sided McNemar p = 1.5e-08. (Computed from data/edge_false_alarms/all_*.csv and frequency/excl4_*.csv; the 3 extra variants add one flag shared by both rules.) Panel PP3 against SpliceAI 0.5: no discordant variants.

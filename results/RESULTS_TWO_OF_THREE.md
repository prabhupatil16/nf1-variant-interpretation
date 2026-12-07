# "Two of three agree" on an RNA-confirmed set not used before: first results (2026-12-06)

Plan: PLAN_TWO_OF_THREE.md (rule frozen before the search; change log dated). Source so far: Evans et al. 2016, EBioMedicine, PMID 27322474, doi 10.1016/j.ebiom.2016.04.005 (blood RNA, Manchester diagnostic laboratory), Tables 3 and 4, copied cell by cell. The second eligible source (the "AG-exclusion zone" study, PMID 32126153) waits on its supplementary spreadsheet being downloaded on the Mac.

## The set
78 rows (43 splicing changed in blood RNA, 35 RNA normal). 28 were already in our answer keys, lab tables or panel (excluded); 14 had been in the ClinVar test where the rule was noticed (secondary analysis only). Primary, fully fresh: 24 changed (17 at exon edges, 6 deep in introns, 1 inside an exon) and 12 unchanged (8 inside exons, 4 in the 5' untranslated region). Every printed reference base and every printed deleted sequence matches the genome. Genome positions were computed from the classic transcript structure, checked against 4,645 Ensembl answers with no mismatch.

## Result (primary, fresh only)
| Rule | Changed caught | Unchanged passed |
|---|---|---|
| SpliceAI 0.5 (tool now) | 18/22 | 12/12 |
| Two of three agree | 20/22 | 12/12 |
| Region rule (Pangolin at exon edges) | 22/24 | 12/12 |

- Pass mark (fixed in advance): more changed variants caught than SpliceAI 0.5 with no more than 1 percentage point more false alarms. Met: 20 against 18, no false alarms.
- Paired test against SpliceAI: 2 against 0, p = 0.5. The set is too small to show a difference on its own.
- Two deletion-insertions (c.586+3_586+4delinsGG, c.587-12_587-10delinsGGG) cannot be scored by SpliceAI or MaxEntScan, so neither SpliceAI nor two-of-three gives a call; Pangolin catches the first.
- Two-of-three's one miss at exon edges: c.6757-14T>G (SpliceAI 0.21, Pangolin 0.29, MaxEntScan 11%; only Pangolin votes yes). The region rule catches it. No rule catches the deep intronic c.5206-38A>G.
- Secondary (adding the 14 ClinVar-test variants): SpliceAI 22/27, two of three 25/27, region rule 27/29; unchanged 21/21 for all.

## What this can and cannot show
- It confirms the catch-rate side: at exon edges, a second tool finds splicing changes that SpliceAI alone misses, in blood RNA from a different laboratory.
- It cannot test false alarms at exon edges: every RNA-normal variant here lies away from exon edges, where all three rules are identical. The false-alarm advantage of two-of-three over Pangolin alone rests so far on the ClinVar test only (7 against 19 of 575 benign exon-edge variants).
- Next: the acceptor-site study (91 RNA- or minigene-tested intronic variants) would add many exon-edge changes; an exon-edge set with RNA-normal variants is still needed for the false-alarm side.

## Update: the acceptor-site study added (PMID 32126153, supplementary Table S1, read from the spreadsheet itself)
91 variants, all with an RNA or minigene splicing change; 10 already used, 2 also in Evans (kept once, with Evans's result), 33 fresh, 46 also in the ClinVar test. Every printed base matches the genome.
Combined primary (fresh only): 58 changed (44 exon edge, 13 deep intron, 1 inside an exon), 12 unchanged (none at an exon edge).
| Rule | Changed caught | Unchanged passed |
|---|---|---|
| SpliceAI 0.5 (tool now) | 36/53 | 12/12 |
| Two of three agree | 42/53 | 12/12 |
| Region rule (Pangolin at exon edges) | 50/55 | 12/12 |
- Two of three against SpliceAI: 6 against 0, exact p = 0.031. Pass mark met.
- Region rule against two of three: the region rule is right 7 times where two of three is wrong, never the reverse (p = 0.016).
- Secondary (adding ClinVar-test variants): SpliceAI 82/103, two of three 92/103 (p = 0.002 against SpliceAI), region rule 100/105.
- On RNA truth, Pangolin at exon edges catches the most. Two of three's only possible advantage is fewer false alarms, still shown only on ClinVar (7 against 19 of 575 benign exon-edge variants). An exon-edge set with RNA-normal results is the missing test.

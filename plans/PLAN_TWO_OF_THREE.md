# Plan: the "two of three agree" splicing rule, tested on an RNA-confirmed NF1 set not yet used

Written 2026-12-06, late evening, before any candidate set was searched for or read. Changes go in the change log, dated, with the reason.

## Why
On the ClinVar unseen test, a rule noticed after the results (not pre-specified) caught 94 of 96 pathogenic splicing variants with 18 of 2,992 benign false alarms, close to Pangolin's catch rate with close to SpliceAI's false-alarm rate. A rule noticed after seeing results must be tested on data it has not seen. ClinVar is also a weaker truth than RNA.

## The rule, frozen
- Canonical (Ensembl splice donor or acceptor terms, the two letters next to an exon): splicing change.
- Exon edge (Ensembl splice-region terms, not canonical): splicing change if at least two of these agree: SpliceAI 0.5 or more; Pangolin 0.2 or more; MaxEntScan fall of 15% or more in the native site. If MaxEntScan cannot score the variant (outside a native site window, or not a single-letter change), both SpliceAI and Pangolin must agree.
- Everywhere else (deeper in introns, inside exons): SpliceAI 0.5 or more.
- Scores: SpliceAI and Pangolin run directly on GRCh38 chromosome 17 (window 50 bases), so insertions and deletions are scored too; MaxEntScan via maxentpy as before. Position classes from Ensembl's consequence terms, as in all earlier tests.

## Comparators
SpliceAI 0.5 alone (the tool now); the region rule (Pangolin 0.2 at exon edges, SpliceAI 0.5 elsewhere); Pangolin 0.2 and MaxEntScan 15% alone at exon edges.

## Truth and the set
- Truth: the authors' RNA result per variant (patient RNA by RT-PCR or RNA sequencing, or a minigene assay): an abnormal splicing product reported = changed; a normal product only = unchanged. Partial or leaky effects count as changed when the authors report an aberrant transcript. Each variant's truth is copied from the paper's own table text, never typed from memory.
- Eligible sources: published NF1 studies that report an RNA or minigene result per variant, readable in full here (open access), and not already used (Paterra 2022, Morbidoni 2021, Valero 2011, Ha 2021, Douben 2023).
- Excluded variants: any variant in an answer key, the lab-tested function tables or the known-answer panel (primary and secondary analyses), and, for the primary analysis only, any variant in the ClinVar unseen test, where the rule was first noticed. The secondary analysis keeps those.
- Canonical-site variants are counted but not tested (every rule calls them changed).

## Read-outs
Primary: changed caught and unchanged passed, two-of-three against SpliceAI 0.5, exact 95% intervals, exact McNemar test; the same against the region rule.
Holds up if: two-of-three catches more changed variants than SpliceAI 0.5 and its false-alarm rate among unchanged variants is no more than 1 percentage point above SpliceAI 0.5's. Against the region rule: reported, no pass mark.

## Said in advance
Published RNA studies mostly report variants that do change splicing; unchanged variants will be few, so the false-alarm side may be too small to judge. The answer would then rest mainly on the catch rate.

## Change log
- 2026-12-06, after the search and before any variant was scored: eligible sources found. (1) Evans et al. 2016, EBioMedicine (PMID 27322474, PMC4909377): Table 3, variants outside the canonical sites with an abnormal blood-RNA product (changed); Table 4, missense and 5' untranslated-region variants whose RNA was normal (unchanged; the text says these "did not affect the splicing at RNA level"). (2) The 'AG-exclusion zone' study, Human Mutation 2020 (PMID 32126153, PMC7317903): intronic 3' splice-site variants with RNA or minigene results; the per-variant list is in its supplementary spreadsheet, to be read only if downloaded on the Mac. Not used: the NF1 exon 7 minigene study (PMID 17295913; four variants, all inside the exon, where every rule is the same) and single-case reports. A variant reported in both sources is counted once, with Evans's blood-RNA result.
- 2026-12-06, before any score of the new sets was seen: (a) if fewer than two of the three tools can score an exon-edge variant (for example, Pangolin cannot score some deletion-insertions), the rule falls back to SpliceAI 0.5, as the region rule already did; (b) genome positions for the new names are computed from the classic 57-exon NF1 structure in SpliceAI's GRCh38 table (c.1 at chr17:31,095,310), checked first against Ensembl's own answers for 4,645 variants with no mismatch, and position classes follow Ensembl's definitions (4,643 of 4,645 agree; the two that differ lie in the alternative exon 23a, which no test variant touches). Printed reference bases are checked against the genome for every variant.


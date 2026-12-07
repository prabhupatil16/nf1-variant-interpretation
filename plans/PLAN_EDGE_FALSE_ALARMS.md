# Plan: false alarms at exon edges, tested on lab-normal (SpliceVarDB) and population (gnomAD) NF1 variants

Written 2026-12-06, after both files were downloaded and their column names read, and before any variant in them was scored or any score column in them was looked at. Changes go in the change log, dated, with the reason.

## Why
The region rule (Pangolin 0.2 at exon edges, SpliceAI 0.5 elsewhere) and the two-of-three rule both catch more RNA-confirmed splicing changes at exon edges than SpliceAI 0.5. Neither has been tested on exon-edge variants known to leave splicing normal: the RNA sets used so far had no unchanged variant at an exon edge. A rule that catches more could also raise more false alarms exactly where it differs from SpliceAI. This test measures that.

## Rules, unchanged from earlier plans
- SpliceAI 0.5 (the tool now).
- Region rule: canonical = change; exon edge = Pangolin 0.2 or more (SpliceAI 0.5 if Pangolin cannot score); elsewhere SpliceAI 0.5.
- Two of three: canonical = change; exon edge = at least two of SpliceAI 0.5, Pangolin 0.2, MaxEntScan fall of 15% or more (both SpliceAI and Pangolin if MaxEntScan cannot score; SpliceAI 0.5 if fewer than two tools score); elsewhere SpliceAI 0.5.
- Scores computed here, as before: SpliceAI and Pangolin run directly on GRCh38 chr17 (window 50 bases), MaxEntScan via maxentpy. Score columns already present in the gnomAD file are not used for any call; they are compared with ours afterwards only as a check on our runs.
- Position classes from the genomic position, on the classic 57-exon NF1 structure in SpliceAI's GRCh38 table (the same structure as every earlier test): canonical = intron ±1 or ±2; exon edge = first or last 3 bases of an internal exon, intron +3 to +8 (donor side), −3 to −17 (acceptor side); deep intron and mid exon otherwise; untranslated regions = other. The genomic route is checked first against the earlier c.-name route on the Evans and AGEZ sets.

## Part A — SpliceVarDB (lab truth; the main test)
- Source: SpliceVarDB NF1 download, 2026-12-06, 189 variants, licence CC BY-NC (academic use, attribution).
- Truth: "Splice-altering" = changed; "Normal" = unchanged. "Low-frequency" and "Conflicting" are left out of the primary analysis; "Low-frequency" is reported separately with no pass mark.
- Variant: the hg38 column; the reference letter is checked against chr17 for every variant.
- Excluded from primary and secondary: any variant in an answer key, the lab-tested function tables, the known-answer panel, or the Evans/AGEZ two-of-three sets (matched by genomic position and letters). Excluded from primary only: variants in the ClinVar unseen test (the secondary analysis keeps them). Canonical variants are counted but not tested.
- Primary read-out: at exon edges, unchanged passed (false alarms) and changed caught for each rule, exact 95% intervals; exact McNemar tests, region rule against SpliceAI 0.5 and two-of-three against SpliceAI 0.5, on unchanged variants and on all variants. All position classes are also reported.
- Pass mark, fixed now: a rule "holds up on false alarms" if, among exon-edge Normal variants, it raises no more than 10 percentage points more false alarms than SpliceAI 0.5 and the excess is not significant (exact McNemar on unchanged variants, p 0.05 or more).

## Part B — gnomAD v4.1 (population stand-in negatives; supporting)
- Source: gnomAD v4.1 NF1 export (exomes and genomes), 2026-12-06.
- Eligible: single-letter changes at exon edges (non-canonical) by the position rule above; passing quality filters in at least one of exomes or genomes; not classified Pathogenic or Likely pathogenic in ClinVar (as printed in the export).
- Stand-in negative, primary tier: allele frequency of 1 in 10,000 or more. Reason: NF1 is dominant and fully penetrant, so a single variant this frequent in the general population cannot be a disease-causing splicing defect; the combined frequency of all NF1 disease alleles is to be cited from a source, not typed here. Secondary tier: seen in at least two people (allele count 2 or more), a weaker stand-in, reported with no pass mark.
- Read-out: false alarms per rule with exact 95% intervals; exact McNemar region rule against SpliceAI 0.5 and two-of-three against SpliceAI 0.5. Same pass mark as Part A.
- Limits said in advance: a population variant can still alter splicing slightly without causing disease, so a "false alarm" here is an upper bound on real false alarms; the tier counts may be small.

## Said in advance
SpliceVarDB's NF1 entries come mostly from a few studies, some already used (for example AGEZ 2020); after exclusions the exon-edge Normal group may be small. If it has fewer than 10 variants, the false-alarm answer will rest mainly on gnomAD and the paper will say so.

## Change log
- 2026-12-06, before any SpliceAI or Pangolin score of either set was seen (MaxEntScan had run; its output was not opened): (a) added read-outs at the ClinGen NF1 expert-panel splicing cut-offs (CSpec GN109, NF1 v1.0): SpliceAI PP3 when donor or acceptor gain and loss are both 0.4 or more, or any one score is 0.6 or more; BP4 cut-off to be copied from the CSpec text before analysis, not typed from memory. Reported beside the frozen rules, with the same pass mark against SpliceAI 0.5. (b) Part B rationale: the CSpec sets a maximum credible allele frequency for NF1 of 0.00002, so the primary tier (1 in 10,000 or more) sits five times above it. "Fully penetrant" is softened: a genotype-first biobank study (Safonov et al. 2025 (first author; Kallish is a co-author), Nat Commun, PMID 40169570) found many carriers of pathogenic NF1 variants without syndromic NF1, often mosaic. (c) SpliceVarDB has 1 fresh exon-edge Normal variant after exclusions, below the 10 stated in advance, so the false-alarm answer rests on gnomAD, as planned.
- 2026-12-06, after scoring: results in RESULTS_EDGE_FALSE_ALARMS.md. The panel PP3 rule was computed from SpliceAI's four scores (order acceptor gain, acceptor loss, donor gain, donor loss); the panel's BP4 read-outs are in data/secondary_calibration_20261206/.
- 2026-12-06, after scoring and reconciliation with Grok's independent run: the build excluded three gnomAD variants already in an earlier RNA answer key, an exclusion Part B does not state. Primary Part B counts therefore follow the plan text (Grok's run: 15 and 348 variants); the version without the three is reported as a sensitivity analysis. One of the three (c.6085G>T) is RNA-proven splice-altering and counts as a true catch.
- 2026-12-06, after Grok's independent Part A run: this build's answer-key exclusion missed deletions listed by name; the single "fresh exon-edge Normal" counted in item (c) above (c.4174-8_4174-6del) is in the Padova RNA answer key. Corrected count: 0 fresh exon-edge Normal. Grok's Part A counts are primary.

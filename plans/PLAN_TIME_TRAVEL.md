# Plan: "time travel" test on real NF1 VUS (ClinVar Jan 2022 / Jan 2024 → current)

Written 2026-12-06, after the three ClinVar files were downloaded and their row counts reported, and before any variant in them was scored or any class change was tabulated. Changes go in the change log, dated, with the reason.

## Why
Every earlier test used variants already known to be pathogenic, benign, changed or unchanged. Clinicians face VUS. This test asks: for NF1 variants that were VUS in ClinVar and have since been resolved, would the evidence codes and the RNA-triage flag, applied as they stand today, have pointed the right way?

## Sets
- Window 1 (primary): GRCh38 NF1 single-letter changes whose aggregate ClinVar class was "Uncertain significance" in the January 2022 file, matched by VariationID to the current file (2026-11-30).
- Window 2 (secondary): the same from the January 2024 file.
- Outcome from the current file: resolved pathogenic = Pathogenic, Likely pathogenic or Pathogenic/Likely pathogenic; resolved benign = Benign, Likely benign or Benign/Likely benign; everything else (still VUS, conflicting, other) = unresolved, counted and reported, not scored as truth.
- Excluded: variants in any answer key, lab-tested function table or known-answer panel used to choose a rule (matched by genomic position and letters and by name). Variants that are also in the unseen ClinVar test are kept (that test chose no rule) and counted.
- Germline/somatic: rows as extracted (GeneSymbol NF1); the somatic-only rows of the current file are not used for the outcome.

## Evidence applied (all frozen before this plan)
- Splicing, ClinGen NF1 panel (CSpec GN109 v1.0): PP3 if SpliceAI gain ≥ 0.4 and loss ≥ 0.4, or any score ≥ 0.6; BP4 if no score ≥ 0.18; canonical ±1/±2 = PVS1 (not scored).
- Missense, panel: REVEL PP3 ≥ 0.641, BP4 ≤ 0.248 (REVEL v1.3 extract).
- Research context: AlphaMissense 0.564 (pre-registered) and Bergquist 2025 bands as copied from Table 1 (pilot_20261206/bergquist2025_alphamissense_thresholds.md); Pangolin 0.2 at exon edges as an RNA-triage flag.
- Position classes and scoring code as in the edge false-alarm test (SpliceAI, Pangolin direct on GRCh38 chr17, window 50).

## Read-outs
For each window, among resolved pathogenic and resolved benign separately: share given a pathogenic-direction code (PP3), a benign-direction code (BP4), or no code, with exact 95% intervals; the same for the Pangolin flag among variants without splicing PP3. Main numbers: (a) resolved-pathogenic variants that today's codes would have pushed the wrong way (BP4); (b) resolved-benign variants given PP3; (c) resolved-pathogenic splicing-region variants with no splicing code that Pangolin flags. No pass mark: this is a descriptive validation.

## Said in advance
- Circularity: later classifications may themselves have used REVEL or SpliceAI, which would inflate agreement. Reported by review status; a secondary read-out keeps only outcomes with two or more stars or expert-panel review.
- Resolutions are biased toward variants that were easy to resolve; unresolved VUS are reported but cannot be scored.
- AlphaMissense scores are available only where already in the study files; missing scores are counted, never filled.

## Change log
(none yet)

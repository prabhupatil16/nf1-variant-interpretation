# Benign-control test: plan fixed before any result

Written 2026-12-06, before the run. Nothing below was chosen after seeing a score.

## Question

How often do the tools raise a false alarm on NF1 and SPRED1 variants that are benign?
The earlier tests had few benign controls (2 scored for SPRED1), so the false-alarm rate is the weakest number so far.

## Controls

| Group | Definition | What it can test |
|---|---|---|
| common | single-letter variant, gnomAD allele frequency >= 1e-3 (exomes or genomes, the higher) | tools-only class only |
| clinvar_benign | ClinVar lists exactly this allele as benign or likely benign, and nothing else | tools-only class and full rule set |
| clinvar_benign_rarer_than_gate | the clinvar_benign controls with frequency <= 1e-4 or not in gnomAD | the full rule set without help from its frequency gate |

Search space: coding exons of NF1 (longer transcript, ENST00000358273, so the 63-letter exon is included)
and SPRED1 (ENST00000299084), plus 20 bases either side of each exon.

## Circularity, stated plainly

- The tool calls every variant above 1e-4 benign by rule. A "common" control is ten times above that,
  so the full rule set scores 0 false alarms on this group by construction. That number is reported
  but proves nothing. The informative read-out for this group is the tools-only class.
- ClinVar benign labels are partly based on frequency themselves. The subset rarer than the gate is the
  only group where neither the label's cut-off nor the tool's gate does the work. It will be small.
- The planned criterion "at least two submitters, no conflict" cannot be applied: the lookup service gives
  ClinVar classifications per allele but not the review status. The stand-in is "benign or likely benign
  only, for this exact allele". Applying the review-status rule needs ClinVar's own file.

## Read-outs

Primary (tools only, before the frequency gate):
1. Missense controls: share with AlphaMissense >= 0.564.
2. All controls with a SpliceAI score, canonical sites set aside: share with SpliceAI >= 0.5.
3. The same under the exon-edge rule (>= 0.5, or >= 0.2 at an exon edge).

Secondary: SpliceAI >= 0.2 everywhere; any pathogenic-category class by tools alone, by class;
any pathogenic-category class after the frequency gate; counts by kind (missense, synonymous, intronic, nonsense, canonical site).

Each share is given with an exact 95% interval, per gene and per control group. No threshold changes afterwards.
For SPRED1 the GAP-domain split is off and the 1e-4 gate is the NF1 value, not one derived for Legius syndrome.

## How to run

Double-click `run_benign_controls.command` (needs internet). Output:
`data/panel/benign_controls_NF1.csv`, `benign_controls_SPRED1.csv`, `benign_controls_summary.json`, `benign_controls_console.txt`.

## Not verified before the run

- Two Ensembl addresses (transcript lookup with exons; variant overlap by region) could not be checked
  against the service documentation from the build workspace. The code checks the shape of each answer and
  stops with a clear message if it differs.
- The variant overlap is assumed to list alleles on the forward strand with the reference first; features
  that do not fit are skipped and counted. A wrong reference letter makes the lookup refuse that name, which
  drops the variant and does not mis-score it.
- The number of variants to screen is unknown until the run (estimate: 10,000 to 25,000 alleles for NF1).

## Results

(empty until the run)

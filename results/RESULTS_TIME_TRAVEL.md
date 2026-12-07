# Results: "time travel" test on real NF1 VUS (plan: PLAN_TIME_TRAVEL.md)

Run 2026-12-06. ClinVar variant_summary files of January 2022, January 2024 and 2026-11-30 (downloaded by Grok, MD5 verified). NF1 GRCh38 single-letter changes that were "Uncertain significance" at the start of each window, matched by VariationID to the current file. Scores computed here (SpliceAI, Pangolin direct on GRCh38 chr17); REVEL v1.3 extract. Files: data/time_travel/.

## How many VUS were resolved
- January 2022: 3,012 VUS single-letter changes. By now 72 became pathogenic or likely pathogenic, 70 benign or likely benign, and 2,870 (95%) are still unresolved (VUS, conflicting or other). After excluding variants in the sets used to choose rules: 58 resolved pathogenic, 67 resolved benign.
- January 2024: 4,394 VUS; 24 resolved pathogenic, 88 resolved benign, 4,282 (97%) unresolved; after exclusions 21 and 87.

## Would today's ClinGen NF1 panel codes have pointed the right way?
"Panel direction": PP3 if splicing PP3 (SpliceAI gain and loss ≥ 0.4, or any ≥ 0.6) or missense PP3 (REVEL ≥ 0.641); BP4 only if every applicable code is BP4; canonical = PVS1.

| Window | Later pathogenic: PP3 or PVS1 / no code / BP4 (wrong way) | Later benign: BP4 / no code / PP3 (wrong way) |
|---|---|---|
| Jan 2022 (58 P, 67 B) | 45 / 12 / 1 | 59 / 8 / 0 |
| Jan 2024 (21 P, 87 B) | 19 / 1 / 1 | 80 / 6 / 1 |

Wrong-way codes: Jan 2022, c.3436G>C p.Val1146Leu (now Likely pathogenic; REVEL and SpliceAI both benign-direction). Jan 2024, c.-273A>G in the 5' untranslated region (now Pathogenic; SpliceAI below 0.18), and c.1260+13G>C (now Benign/Likely benign; SpliceAI PP3). Names on NM_001042492.3 as printed by ClinVar.

Only outcomes reviewed by an expert panel or multiple submitters: Jan 2022 later pathogenic 21 / 10 / 0, later benign 33 / 4 / 0; Jan 2024 later pathogenic 6 / 1 / 0, later benign 16 / 2 / 1.

## Missense (REVEL alone)
Jan 2022: later pathogenic PP3 32, no code 13, BP4 3 of 48; later benign BP4 18, no code 3 of 21. Jan 2024: later pathogenic PP3 13, no code 1, BP4 1 of 15; later benign BP4 45, no code 2 of 47.

## RNA-triage flag (Pangolin 0.2 at exon edges)
Exon-edge variants that later became pathogenic but had no splicing PP3: Pangolin flags 5 of 5 (Jan 2022) and 1 of 1 (Jan 2024). Exon-edge variants that later became benign without splicing PP3: flagged 1 of 22 and 0 of 17.

## Cautions said in advance
- Circularity: later classifications may themselves have used REVEL or SpliceAI, which favours agreement; the strong-review subset gives similar directions.
- Resolved VUS are the easier ones; 95% of January 2022 VUS remain unresolved and cannot be scored.
- AlphaMissense was available for only 45 of 69 (2022) and 12 of 62 (2024) missense variants in the study files; not used for any call here.

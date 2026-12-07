# Solved patient variants against ThermoMPNN: first results (2026-12-06)

Plan: `PLAN_SOLVED_VARIANTS.md` (written before the scores were seen). Exploratory.
Method: ThermoMPNN default model on 7PGR chain N, residues 1581-1837 (classic 1560-1816). 4,883 substitutions scored; median 0.41, top quarter above 1.06. Higher is read as less stable (most substitutions score above zero).

| Variant (classic) | Lab, Welti 2011 | ThermoMPNN | Rank in module |
|---|---|---|---|
| p.I1584V | soluble, melting as wild type; crystal 3P7Z "virtually identical" | 0.24 | 38th percentile |
| p.V1621R | soluble, melting as wild type | 2.66 | 98th percentile |
| p.A1764S | soluble, melting as wild type | 0.61 | 61st percentile |
| position 1812 to Pro | melting as wild type | 0.73 | 65th percentile |

Notes
- p.V1621R is the disagreement: scored among the most destabilising 2%, measured as stable.
- Position 1812: the paper prints p.R1812P with c.5435T>C. The structure has leucine at this position, and T>C fits Leu to Pro. Scored as Leu to Pro; the table is not corrected.
- p.K1750del and the linker duplication (both measured less stable, about 325 K against 335 K) cannot be scored: the method takes single substitutions only.
- Post hoc, not in the plan: p.D1623G (protein 22% of wild type in Long 2022; expression 0.39 in Douben 2023) scores 2.02, 93rd percentile.
- Structure comparison (2D4Q/2E2X against 3P7Z, 3PEG, 3PG7) waits for the crystal files.

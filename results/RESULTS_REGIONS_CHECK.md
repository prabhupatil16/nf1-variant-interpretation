# Lipid module and SPRED1 route: the pre-specified check (counts only)

Plan: REPORT_REGIONS.md, "One pre-specified check with data already in hand". Written by
`python -m nf1study.regions_check`; every number is computed, none typed. Region boundaries come from
`data/annotations/neurofibromin_regions.csv` (classic numbering).

## What was counted

Distinct missense and in-frame variants in the extracted patient and laboratory tables that have a lookup: 269 (249 missense, 20 in-frame).
A variant is missense or in-frame by the consequence the lookup service gives its DNA name; its residues are
read from the protein name on the classic transcript. No prediction score was read. The same variant printed
in several papers counts once.

## The four groups named in the plan

| Group | Rows of the regions file | Variants | Missense | In-frame |
|---|---|---|---|---|
| (a) Sec14-like domain (the lipid cage) | Sec14-like domain (1560-1698) | 13 | 12 | 1 |
| (b) PH-like domain | PH-like domain (1715-1816) | 8 | 8 | 0 |
| (c) lid and lock residues named in the file | Lid basic residue R1666 (1666-1666); Lid basic residue K1670 (1670-1670); Lid basic residue R1674 (1674-1674); Lock residue R1748 (1748-1748); Lock residue K1750 (1750-1750) | 0 | 0 | 0 |
| (d) GAPex, the SPRED1-binding parts (Nex and Cex) | GAPex N-terminal part (Nex) (1176-1247); GAPex C-terminal part (Cex) (1478-1573) | 35 | 33 | 2 |

**(a) Sec14-like domain (the lipid cage): 13.** c.4693G>T (p.Ala1565Ser); c.4723G>C (p.Ala1575Pro); c.4733C>A (p.Ser1578Tyr); c.4768C>T (p.Arg1590Trp); c.4817T>A (p.Val1606Asp); c.4868A>C (p.Asp1623Ala); c.4868A>G (p.Asp1623Gly); c.4871T>C (p.Leu1624Pro); c.4879A>G (p.Thr1627Ala); c.4973_4978del (p.Ile1658_Tyr1659del); c.4981T>C (p.Cys1661Arg); c.4986C>G (p.Asn1662Lys); c.5083G>C (p.Ala1695Pro).

**(b) PH-like domain: 8.** c.5221G>A (p.Val1741Ile); c.5255T>C (p.Leu1752Pro); c.5396T>C (p.Ile1799Thr); c.5425C>T (p.Arg1809Cys); c.5426G>C (p.Arg1809Pro); c.5426G>T (p.Arg1809Leu); c.5441A>G (p.Gln1814Arg); c.5446G>A (p.Asp1816Asn).

**(c) lid and lock residues named in the file: 0.** none.

**(d) GAPex, the SPRED1-binding parts (Nex and Cex): 35.** c.3526A>G (p.Arg1176Gly); c.3544G>T (p.Val1182Phe); c.3560T>G (p.Leu1187Arg); c.3569G>T (p.Gly1190Val); c.3572C>A (p.Thr1191Lys); c.3586C>T (p.Leu1196Phe); c.3587T>G (p.Leu1196Arg); c.3590C>T (p.Ala1197Val); c.3596C>T (p.Thr1199Ile); c.3610C>G (p.Arg1204Gly); c.3610C>T (p.Arg1204Trp); c.3641T>G (p.Met1214Arg); c.3644T>G (p.Met1215Arg); c.3649G>T (p.Asp1217Tyr); c.3651T>A (p.Asp1217Glu); c.3655G>A (p.Gly1219Arg); c.3655G>C (p.Gly1219Arg); c.3656_3658del (p.Gly1219del); c.3662T>G (p.Leu1221Arg); c.3667A>G (p.Ile1223Val); c.3686A>G (p.Asn1229Ser); c.3694C>T (p.Pro1232Ser); c.3728T>C (p.Leu1243Pro); c.3737T>C (p.Leu1246Pro); c.4432A>G (p.Ile1478Val); c.4435A>G (p.Ser1479Gly); c.4468C>T (p.Leu1490Phe); c.4469T>C (p.Leu1490Pro); c.4510A>T (p.Asn1504Tyr); c.4538_4540del (p.Arg1513del); c.4544T>C (p.Phe1515Ser); c.4565T>C (p.Leu1522Pro); c.4568C>A (p.Ala1523Glu); c.4574T>C (p.Leu1525Pro); c.4693G>T (p.Ala1565Ser).

Groups (a) and (d) share 14 residues in the file (the end of GAPex Cex runs into the start of the
Sec14-like domain), so a variant there is in both. Variants counted in both: 1.

## Names still waiting for a lookup

Not in the counts above. Placed by the protein name the paper prints (numbering as printed, not checked).

- None falls in the four groups.

## Lab-function variants in GAPex with a SPRED1-binding result

By the plan's file set (`function_*.csv`, where the assay names SPRED1): **7**.

| DNA change | Protein | Part of GAPex | Assay | Function lost (paper's call) | File |
|---|---|---|---|---|---|
|  | p.Asp1217Tyr | GAPex N-terminal part (Nex) | NF-SPRED1 co-immunoprecipitation | yes | function_douben2023.csv |
|  | p.Gly1219Arg | GAPex N-terminal part (Nex) | RAS GAP and NF-SPRED1 co-immunoprecipitation | yes | function_douben2023.csv |
|  | p.Leu1221Arg | GAPex N-terminal part (Nex) | RAS GAP and NF-SPRED1 co-immunoprecipitation | yes | function_douben2023.csv |
|  | p.Leu1246Pro | GAPex N-terminal part (Nex) | RAS GAP and NF-SPRED1 co-immunoprecipitation | yes | function_douben2023.csv |
|  | p.Phe1515Ser | GAPex C-terminal part (Cex) | NF-SPRED1 co-immunoprecipitation | yes | function_douben2023.csv |
|  | p.Leu1522Pro | GAPex C-terminal part (Cex) | NF-SPRED1 co-immunoprecipitation | yes | function_douben2023.csv |
|  | p.Leu1525Pro | GAPex C-terminal part (Cex) | NF-SPRED1 co-immunoprecipitation | yes | function_douben2023.csv |

Rows of those files in GAPex whose assay does not name SPRED1 (not counted): 8.

By the full Douben 2023 table, which replaces `function_douben2023.csv` (single variants with a SPRED1 co-precipitation result): **17** (6 kept, 2 lost partial, 9 lost strong).

| DNA change | Protein | Part of GAPex | SPRED1 binding | Printed value (P) | RAS GAP activity |
|---|---|---|---|---|---|
| c.3526A>G | p.(Arg1176Gly) | GAPex N-terminal part (Nex) | lost strong | 0.386 (0.004) | lost partial |
| c.3569G>T | p.(Gly1190Val) | GAPex N-terminal part (Nex) | lost partial | 0.504 (0.012) | lost partial |
| c.3586C>T | p.(Leu1196Phe) | GAPex N-terminal part (Nex) | kept | 0.908 (0.840) | kept |
| c.3587T>G | p.(Leu1196Arg) | GAPex N-terminal part (Nex) | kept | 0.902 (0.715) | kept |
| c.3596C>T | p.(Thr1199Ile) | GAPex N-terminal part (Nex) | lost partial | 0.504 (5.16 x 10-5) | kept |
| c.3649G>T | p.(Asp1217Tyr) | GAPex N-terminal part (Nex) | lost strong | 0.178 (1.4 x 10-14) | kept |
| c.3651T>A | p.(Asp1217Glu) | GAPex N-terminal part (Nex) | lost strong | 0.211 (1.13 x 10-12) | kept |
| c.3655G>C | p.(Gly1219Arg) | GAPex N-terminal part (Nex) | lost strong | 0.059 (9.86 x 10-5) | lost strong |
| c.3662T>G | p.(Leu1221Arg) | GAPex N-terminal part (Nex) | lost strong | 0.208 (0.026) | lost strong |
| c.3686A>G | p.(Asn1229Ser) | GAPex N-terminal part (Nex) | kept | 0.956 (0.632) | lost partial |
| c.3694C>T | p.(Pro1232Ser) | GAPex N-terminal part (Nex) | kept | 0.719 (0.235) | kept |
| c.3737T>C | p.(Leu1246Pro) | GAPex N-terminal part (Nex) | kept | 0.267 (0.163) | lost strong |
| c.4432A>G | p.(Ile1478Val) | GAPex C-terminal part (Cex) | kept | 0.983 (0.906) | kept |
| c.4468C>T | p.(Leu1490Phe) | GAPex C-terminal part (Cex) | lost strong | 0.328 (0.0004) | kept |
| c.4544T>C | p.(Phe1515Ser) | GAPex C-terminal part (Cex) | lost strong | 0.240 (0.0003) | kept |
| c.4565T>C | p.(Leu1522Pro) | GAPex C-terminal part (Cex) | lost strong | 0.211 (0.001) | kept |
| c.4574T>C | p.(Leu1525Pro) | GAPex C-terminal part (Cex) | lost strong | 0.311 (0.010) | lost partial |

Grade and the authors' text colour differ for: c.3737T>C p.(Leu1246Pro) (printed 0.267 (0.163), coloured red, graded kept because P is 0.05 or more). The grade computed from the printed numbers is the one used, as in REPORT_DOUBEN2023FULL.md.

Rows with two variants on one construct were left out (2).

## Every row of the regions file

| Region | Residues (classic) | Variants | Missense | In-frame |
|---|---|---|---|---|
| Sec14-like domain | 1560-1698 | 13 | 12 | 1 |
| Sec14-PH linker | 1699-1714 | 2 | 2 | 0 |
| PH-like domain | 1715-1816 | 8 | 8 | 0 |
| Lid helix | 1663-1682 | 0 | 0 | 0 |
| Lid basic residue R1666 | 1666-1666 | 0 | 0 | 0 |
| Lid basic residue K1670 | 1670-1670 | 0 | 0 | 0 |
| Lid basic residue R1674 | 1674-1674 | 0 | 0 | 0 |
| Lock residue R1748 | 1748-1748 | 0 | 0 | 0 |
| Lock residue K1750 | 1750-1750 | 0 | 0 | 0 |
| Sec14 glycerophospholipid cage | 1560-1698 | 13 | 12 | 1 |
| GAPex N-terminal part (Nex) | 1176-1247 | 24 | 23 | 1 |
| GAPex C-terminal part (Cex) | 1478-1573 | 11 | 10 | 1 |
| SPRED1 route residue M1215 | 1215-1215 | 1 | 1 | 0 |
| SPRED1-dependent membrane recruitment (whole construct) | 1176-1573 | 80 | 75 | 5 |

## Extra, not in the plan: the published module variants among the extracted tables

Of the 10 Sec14-PH patient variants listed from Welti 2011 (`sec14ph_patient_variants.csv`), 2 appear by the same DNA name in the extracted tables: c.4768C>T (p.R1590W; melting: no entry; in 35885913:Table 1); c.4973_4978delTCTATA (p.I1658_Y1659del; melting: no entry; in 36612057:Table 4, 36612057:Table 5, PMC8472818:Supplementary Table S1).
Same protein change but no DNA name to compare (so not necessarily the same DNA change): p.N1662K (in our tables as c.4986C>G; 40225167:Supplementary Table S1, 40225167:Supplementary Table S2).
Of these, the ones with a melting temperature in the published table: 0.

## What this does and does not show

- It shows only that the annotation would fire on real patients, and how often. It is not a test of association.
- Lying in a region is not evidence that lipid binding, membrane recruitment or SPRED1 binding is lost.
  REPORT_REGIONS.md records the opposite for most patient variants in the lipid module: the 2011 study found
  the cage lipid content unchanged in the mutants it could purify.
- The GAPex ranges are derived from construct boundaries, not printed as ranges in the source.
- A report may say "this position lies in the Sec14-like lipid cage" or "in the region SPRED1 needs to bind".
  It may not say the function is lost, except for the three variants with a published measurement
  (p.K1750del, the linker duplication, delM1215).
- Counts change when more names are looked up; re-run this module after any new scoring run.

Inputs fingerprint: `83a314024c6d4f00`. Full lists: `data/annotations/regions_check.json`.

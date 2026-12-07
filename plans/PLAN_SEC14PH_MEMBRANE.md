# PLAN — Sec14-PH membrane-recruitment flag (research plan, written BEFORE any data pull)

Date: 6 December 2026 (America/New_York)
Status: PLAN ONLY. No structure or table had been downloaded when this file was written. Research and file gathering only; no pipeline step, no scoring, no ThermoMPNN, no FoldX.
Scope: this is for a LATER paper, not the current Genome Medicine manuscript.

Numbering rule: classic NM_000267.3 / NP_000258.1 numbering (isoform I, 2,818 aa, no exon 23a) is used first. The MANE NM_001042492.3 number (isoform II, 2,839 aa, includes exon 23a) is given beside it in square brackets: MANE = classic + 21 for every residue after classic 1370. All residues in this plan are after 1370, so +21 applies throughout.

## 1. Background (why)

- Protein stability and structure are CONTEXT, not evidence codes (finding of the current Genome Medicine paper). Nothing in this plan creates an ACMG/AMP code.
- Some mild-phenotype NF1 variants may act through membrane recruitment together with SPRED1, rather than through loss of GAP activity.
- Douben et al. 2023 (Hum Mutat 2023;2023:9628049, PMID 40225167; doi 10.1155/2023/9628049) reports reduced NF1-SPRED1 co-IP for p.Asp1623Gly, p.Leu1624Pro, p.Ile1799Thr and p.Arg1809Cys, although these lie outside the SPRED1-binding domain. (Owner's statement; to be checked against the paper's table when it is downloaded. Residue identity at these positions in NP_000258.1 was checked today: D1623, L1624, I1799, R1809 all match.)
- All three lab-tested Sec14-PH variants in the study lost function, so there are NO function-kept controls yet and the membrane flag cannot be tested on our own data yet.

## 2. Region (classic numbering, MANE beside it)

| Segment | Classic NM_000267.3 | MANE NM_001042492.3 (+21) | Source |
|---|---|---|---|
| Sec14 homology (NF1-Sec) | 1560-1698 | 1581-1719 | D'Angelo et al. 2006 EMBO Rep 7:174-179, PMID 16397625 (text of PMC1369252: "NF1-Sec, residues 1,560-1,698") |
| Linker | 1699-1714 | 1720-1735 | D'Angelo 2006 ("linker peptide (residues 1,699-1,714)") |
| PH-like (NF1-PH) | 1715-1816 | 1736-1837 | D'Angelo 2006 ("NF1-PH, residues 1,715-1,816") |

Alternative boundaries, kept for reference only (not used for counting): Welti et al. 2011 Hum Mutat 32:191-197, PMID 21089070, abstract: Sec14-like 1560-1699, PH-like 1713-1818. Related papers: Welti et al. 2007 J Mol Biol 366:551-562, PMID 17187824 (2E2X, Sec14 with phosphatidylethanolamine).
PMIDs verified today against PubMed (esummary) for 16397625, 17187824, 21089070 and 40225167. D'Angelo 2006 states its numbering is isoform I (UniProt P21359-2), i.e. classic.
Lid-helix: D'Angelo 2006 gives residues 1,663-1,682 (classic) [MANE 1684-1703].

## 3. Hypothesis

Missense variants that sit in the lipid pocket or on the membrane-facing surface reduce membrane recruitment and NF1-SPRED1 co-IP while keeping GAP activity.

## 4. Planned flag (flag only, NEVER an ACMG code)

A variant is flagged if its residue is in any one of three sets:

1. Buried in the lipid pocket: defined from the crystal structures 2D4Q (2.3 A, Sec-PH with Triton X-100) and 2E2X (2.5 A, Sec14 module with phosphatidylethanolamine). Entry titles, methods and resolutions confirmed from the RCSB data API before download.
2. On the membrane face: defined by PPM 3.0 (Lomize et al., Protein Sci 2022;31:209-220, PMID 34716622) on the open-state cryo-EM structure 7PGT (isoform 2, MANE numbering, 4.8 A) or 7R04 (isoform I, classic numbering, 3.7 A; Chaker-Margot et al. 2022 Mol Cell, PMID 35353986). Both entries checked as NF1 cryo-EM open-conformation entries from RCSB titles. The numbering of each file must be converted to classic before use.
3. At the lid-lock / PIP patch, classic numbering, checked today against NP_000258.1 (the RefSeq protein of NM_000267.3, length 2,818):
   - K1670 [MANE 1691] - residue 1670 in NP_000258.1 is K (confirmed)
   - R1674 [MANE 1695] - residue 1674 in NP_000258.1 is R (confirmed)
   - R1748 [MANE 1769] - residue 1748 in NP_000258.1 is R (confirmed)
   - K1750 [MANE 1771] - residue 1750 in NP_000258.1 is K (confirmed)
   Source: D'Angelo 2006 (basic-residue mutants R1666/K1670, K1670/R1674, R1748/K1750 and the four-residue mutant bound phospholipid more weakly; K1750 deletion reduced binding); lid-lock term from Welti 2011.

The flag is a hypothesis-generating annotation. It is not evidence for or against pathogenicity and gets no points.

## 5. Truth sets (planned sources)

- Douben 2023 supplementary Table S2 (per-variant GAP result and NF1-SPRED1 co-IP result). If S2 is not that table, the correct table will be found and the file named accordingly.
- Any other study with per-variant lipid, membrane or SPRED1 results, for example Welti 2011 (lipid-binding assays on engineered Sec14-PH variants) and Yan et al. 2020 Cell Rep, PMID 32697994 (SPRED1-NF1-KRAS). Each added source is logged in the change log before use.

## 6. Pass mark (written now, before any data)

The flag must separate reduced-co-IP variants from normal-co-IP variants better than ThermoMPNN alone, judged by an exact test (Fisher's exact test on the 2x2 table), with at least 5 variants in each group (reduced co-IP, normal co-IP). If either group has fewer than 5 variants, results are reported as DESCRIPTIVE ONLY, with no p-value claim. The ThermoMPNN-alone cut-off, and the wording used to assign "reduced" and "normal" co-IP, must be fixed from the paper's own wording before any labels are matched to scores.

## 7. Out of scope for this step

No scoring, no ThermoMPNN, no FoldX, no PPM run, no pocket calculation. Task 2 is download and simple counts only. Nothing here touches the reproduce folder, nothing is uploaded, and LOVD is not scraped.

## 8. Change log

| Date | Change |
|---|---|
| 2026-12-06 | v1 written before any data download: region, hypothesis, flag, truth sets, pass mark. Residues K1670/R1674/R1748/K1750 checked against NP_000258.1 (efetch). PMIDs 16397625, 17187824, 21089070, 40225167, 34716622, 34707296, 35353986 checked against PubMed. |

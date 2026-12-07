# Douben 2023, full supplement: what it adds

Source: Douben H, et al. Hum Mutat 2023:9628049. PMID 40225167, PMC11918873, doi 10.1155/2023/9628049.
Supplement (Word file, downloaded by the user 2026-12-06): Tables S1, S2, S3. Erasmus MC, Rotterdam.
The analysis plans this file feeds were fixed earlier, in REPORT_FUNCTION.md and
REPORT_COMPLEX_CONTACTS.md, before this supplement was read. They are not changed here. Only the
counts available to them are updated. No tool score for these variants had been seen.

## What was extracted

| Table | Content | Rows | File |
|---|---|---|---|
| S2 | NF1 variants: RAS GAP activity, NF-SPRED1 binding, expression | 73 | data/extracted/douben2023full_nf1.csv |
| S1 | NF1 variants: exon-trap splicing assay and patient RNA | 38 | data/extracted/douben2023full_nf1_splicing.csv |
| S3 | SPRED1 variants: binding to neurofibromin, expression | 5 | data/extracted/douben2023full_spred1.csv |

The main text says "We tested 114 NF1 and SPRED1 variants" in all. The three tables hold 116 rows,
which include combined rows (two variants in cis) and variants that appear in both S1 and S2.
The figure of 76 quoted in an earlier note of this project could not be found in the paper.

## Labels

The captions give the criterion: a reduction with P < 0.05 is significant; more than 50% is the
strong grade (red text), less than 50% the partial grade (orange). Grades here are computed from the
printed numbers. They agree with the authors' text colour in 215 of 219 cells of Table S2. The four
that differ are cells the authors coloured although the printed P is 0.05 or more:
c.3503G>A (GAP), c.3380C>G + c.3503G>A (GAP), c.4986C>G (GAP) and c.3737T>C (SPRED1 binding,
0.267, P = 0.163, printed red). The computed grade is the one used; the colour is kept beside it.

## Counts for the plans fixed earlier

(a) Protein check (REPORT_FUNCTION.md). Table S2 has 66 single missense variants.
"Function lost" = strong loss of GAP activity or of SPRED1 binding; "kept" = neither reduced;
"intermediate" = partial only.

| | lost | intermediate | kept |
|---|---|---|---|
| All 66 | 39 | 13 | 14 |
| Without the 3 known-answer variants (c.3445A>G, c.4267A>G, c.5425C>T) | 37 | 12 | 14 |

This replaces the 3 rows with a DNA name that the main text gave. All 26 variants that were known
only by protein name now have their DNA name (data/panel/douben2023full_nf1_dna_names.csv).

(b) Contact tests (REPORT_COMPLEX_CONTACTS.md). 29 single missense variants lie in the GAP domain
(residues 1198-1530, classic numbering).

| GAP-domain missense, n = 29 | strong loss | partial loss | kept | not tested |
|---|---|---|---|---|
| RAS GAP activity | 19 | 2 | 8 | 0 |
| SPRED1 binding | 9 | 2 | 12 | 6 |

So the SPRED1-contact test is now possible: 12 GAP-domain variants KEPT SPRED1 binding
(Asn1229Ser, Pro1232Ser, Leu1246Pro, Phe1275Ser, Gly1277Arg, Leu1390Val, Lys1419Gln, Gln1426His,
Ala1429Thr, Glu1437Gly, Glu1437Asp, Ile1478Val) against 9 with strong loss (Asp1217Tyr, Asp1217Glu,
Gly1219Arg, Leu1221Arg, Leu1390Pro, Leu1490Phe, Phe1515Ser, Leu1522Pro, Leu1525Pro). The main-text
subset used before had 7 lost and 0 kept. It stays exploratory: 21 variants.
Note the dissociation the table shows: several variants lose GAP activity but keep SPRED1 binding
(for example Gly1277Arg, Lys1419Gln), and others the reverse (Asp1217Tyr, Asp1217Glu).

(c) Splicing (Table S1), not asked for but present. 26 variants changed splicing, 11 did not, and
for 1 (c.4986C>G) the exon trap and patient RNA disagree. Among single-letter substitutions with a
result there are 29; 3 were already seen in earlier sets (c.1260+1604A>G, c.2252G>T, c.6085G>T),
leaving 26 fresh: 19 changed, 7 unchanged. If used, it should follow the plan already fixed for
the Madrid set (0.5, then the exon-edge rule, then 0.2), with nothing changed afterwards.

## SPRED1 names

Table S3 prints DNA names for 5 SPRED1 variants (data/panel/douben2023full_spred1_dna_names.csv):
p.Val42Asp c.125T>A, p.Val44Asp c.131T>A, p.Thr102Met c.305C>T, p.Ser105Ala c.313_314delinsGC,
p.Phe112Ser c.335T>C. The six names the lookup refused (p.Trp31Cys, p.Gly30Arg, p.Gly62Arg,
p.Trp92Arg, p.Cys368Ser, p.Asn10Lys) are NOT in this supplement; they come from other papers and
remain unresolved. p.Thr102Met and p.Ser105Ala did not reduce binding in this assay, although the
authors class p.Thr102Met as likely pathogenic on other grounds, so neither is a clean answer-key item.

## Reader outcomes

- Table S2: 72 of 73 names read (2 are two-variant rows, read as two names each). Unreadable:
  c.1260ins[1260+1617_c.1260+1646], a benign validation insert.
- Table S1: 35 of 38 read. Unreadable: c.1722-14_1722-5del10 and c.1722-16_1727del22 (old-style
  "del" plus a count). One variant is named on the longer transcript (c.4170_4173del, inside the
  63-letter exon) and has no name on the classic transcript, so the bulk scorer cannot take it.
- Table S3: 5 of 5 read.

## Lookups needed on the Mac

- NF1: 95 distinct names in S1 and S2; 9 are in this workspace's stored answers, 86 are not (the
  Mac's store is newer). The files are in data/extracted, so run_all.command fetches them.
- SPRED1: goes through spred1_panel.py, which reads its own panel file. To score the 4 new SPRED1
  variants, rows with lookup names ENST00000299084:c.125T>A, c.305C>T, c.313_314delinsGC and
  c.335T>C would have to be added to that panel. Not done here.

## Not verified

- Values were read from the Word tables by code; three rows are checked by test, the rest were not
  compared one by one with the PDF.
- Exponents in P values are printed as "10-6"; they are read as 10 to the minus 6.
- "Kept" means no significant reduction in this assay, not proof of normal function. Variants on the
  GAP-domain-only construct were mostly not tested for SPRED1 binding.
- The earlier file function_douben2023.csv (main-text subset) is left in place. Analyses should use
  this file in its place, not both, or variants would be counted twice.

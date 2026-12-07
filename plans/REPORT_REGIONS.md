# Lipid and membrane regions of neurofibromin: what is known, from retrieved sources

Scope: the lipid layer only. The dendritic-spine part was dropped at the user's request and is not in
the files. Written 2026-12-06. Every statement below comes from a page or passage retrieved that day;
nothing is from memory.

## In plain words

Neurofibromin has a two-part module just after the GAP domain. The first part (Sec14-like) is a cage
that holds one membrane lipid. The second part (PH-like) sends out a loop, the "lock", that sits on
the helix covering the cage entrance, the "lid". Separately, neurofibromin is carried to the cell
membrane by SPRED1, which grips the outer part of the GAP domain, not the lipid module.

## Sources

| What | Source |
|---|---|
| Module structure, lid and lock, PtdInsP overlay, basic-residue mutants | D'Angelo et al. 2006, EMBO Rep 7:174. PMID 16397625, doi 10.1038/sj.embor.7400602. PDB 2D4Q, 2.30 A |
| Lipids in the cage by mass spectrometry; structure with a cellular lipid | Welti et al. 2007, J Mol Biol 366:551. PMID 17187824, doi 10.1016/j.jmb.2006.11.055. PDB 2E2X, 2.50 A, phosphatidylethanolamine bound |
| Patient variants in the module: solubility, melting, structures | Welti et al. 2011, Hum Mutat 32:191. PMID 21089070, doi 10.1002/humu.21405. PDB 3P7Z, 3PEG, 3PG7 |
| SPRED1 brings neurofibromin to the membrane | Stowe et al. 2012, Genes Dev 26:1421. PMID 22751498, doi 10.1101/gad.190876.112 |
| SPRED1 binds the outer part of the GAP domain (GAPex) | Dunzendorfer-Matt et al. 2016, PNAS 113:7497. PMID 27313208, doi 10.1073/pnas.1607298113 |

## Solid versus tentative

| Statement | Standing |
|---|---|
| Sec14-like domain 1560-1698, linker 1699-1714, PH-like 1715-1816 (classic numbering) | Solid: crystal structure. The 2011 paper prints 1560-1699 and 1713-1818, a difference of one to two residues at the edges |
| The cage holds PtdGro, PtdEtn and PtdCho, with minor PtdSer and PtdIns | Solid: mass spectrometry, and a crystal structure with phosphatidylethanolamine |
| Phosphoinositide head groups bind at the lid-lock interface, through R1666, K1670, R1674, R1748, K1750 | Moderate: lipid overlay assays with mutants. They were not found inside the cage by mass spectrometry |
| Which residues line the cage | Not retrieved from any paper. To be computed from the 2E2X file (below) |
| p.K1750del: melting about 10 K lower, lock rearranged, weaker PtdInsP binding, normal protein level in patient cells | Solid for one variant |
| Linker duplication: melting about 10 K lower, linker flexible, lipid binding as wild type | Solid for one variant |
| p.I1584V, p.V1621R, p.A1764S, p.R1812P: soluble, folded, melting as wild type | Solid; so these act by some route other than loss of stability |
| Patient missense variants in this module change lipid binding | Not supported: the 2011 paper found cage lipid content unchanged in the mutants it could purify |
| SPRED1 recruits neurofibromin to the membrane through GAPex | Solid for the recruitment and for the need for both outer parts; the residue ranges in the file are derived from construct boundaries, not printed as a range |
| delM1215 loses SPRED1 binding and membrane localisation but keeps GAP activity | Solid for one variant |
| The lipid module itself anchors neurofibromin to the membrane in cells | Not shown in the sources retrieved |

## Numbering rule

All five papers number the classic protein (2818 amino acids, NP_000258). The structure 7PGR and
ClinVar use the longer protein. Rule used: MANE = classic + 21 for residues 1371 and above; unchanged
below. So classic K1750 is MANE 1771, and classic M1215 stays 1215. The test file checks every row
against hgvs_tools.

## What a variant report may and may not say

May say: "This position lies in the Sec14-like lipid cage (structure 2E2X)" or "lies in the region
SPRED1 needs to bind".
May not say: that lipid binding, membrane recruitment or SPRED1 binding is lost. Lying in a region is
not evidence of loss. The 2011 data show the opposite for most patient variants in the lipid module:
binding was kept. Only p.K1750del, the linker duplication and delM1215 have a measured effect, and the
report may state those three as published findings for those exact variants.

## How to compute pocket-lining and membrane-facing residues on the Mac

Same style as the complex-contact job, with different file names so the two do not collide
(suggested: src/nf1study/lipid_pocket.py, resources/lipid_pocket.csv, run_lipid_pocket.command).

1. Download 2E2X (and 3PG7 as a second copy with a lipid) from the Protein Data Bank.
2. Read all heavy atoms. Take the bound lipid by its residue code as RCSB lists it (PEV in 2E2X, PTY
   in 3PG7). Stop with a plain message if that code is absent.
3. For every protein residue, take the smallest heavy-atom distance to the lipid. Flag "pocket
   lining" at 4.5 angstrom or less and "near pocket" at 8 or less. Split the lipid into head group
   (phosphate and ethanolamine atoms) and tails, and record which part each residue touches: head-group
   contacts mark the cage mouth, tail contacts the hydrophobic floor.
4. Numbering: check anchors before trusting the file's numbers. K1750, R1748 and R1666 must be LYS,
   ARG and ARG at those numbers (classic numbering expected in these entries; add 21 for MANE). Stop
   if an anchor fails.
5. "Membrane-facing" cannot be read from a crystal of the isolated module. An honest proxy: residues
   of the lid helix (1663-1682) and the lock loop that are solvent-exposed and basic, listed as
   "candidate membrane-facing, not measured". For the full-length protein, repeat the exposure
   calculation on 7PGR to see whether the cage mouth is open to solvent or covered by other domains.
6. Check against the two wild-type copies in each file (chains A and B) and against 2D4Q, where a
   detergent sits in the cage: residues flagged in all of them are the robust set.

## One pre-specified check with data already in hand (counts only)

Before any score is looked at: count how many distinct missense and in-frame variants in
data/extracted fall in (a) the Sec14-like domain, (b) the PH-like domain, (c) the lid-lock residues,
(d) GAPex Nex and Cex, and how many of the lab-function variants (function_*.csv) fall in GAPex with
a SPRED1-binding result. Report counts and the variants by name. No test of association: the numbers
will be small, and this only shows whether the annotation would ever fire on real patients.

## Not verified

- Residue ranges of the crystallised constructs: RCSB pages give lengths (257 and 277 residues) but
  not ranges; D'Angelo's results and methods differ (1560-1816 against 1545-1816).
- The residues lining the cage, and the individual Sec14-PH variants that were insoluble: not in the
  passages retrieved (the 2011 table has blank cells for four variants).
- Supplementary figures S1, S5 and S6 of the 2011 paper (lipid content, melting curves, overlays)
  were not seen; the melting values are from the main text.
- Two DNA/protein name pairs in the 2011 table look inconsistent as printed (p.T1787M, p.R1812P);
  they are kept as printed and flagged.
- Whether the numbering in the PDB files themselves is classic: assumed from the papers, to be
  confirmed by the anchor check on the Mac.
- The 2011 passages came through the Wiley Scholar Gateway; publisher text is not stored in the project.

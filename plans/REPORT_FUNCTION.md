# Protein check against lab-measured function: plan fixed before any score

Written 2026-12-06, before any AlphaMissense value for these variants was looked at for this purpose.
This is the first outside test of the tool's protein check.

## Sources (retrieved through PubMed and the Wiley Scholar Gateway; nothing typed from memory)

| Study | What was measured | Rows | Taken from |
|---|---|---|---|
| Thomas 2012, Hum Mutat, PMID 22807134, doi 10.1002/humu.22162 | Activated Ras by ELISA, GAP-domain construct | 17: 15 patient missense variants + 2 positive controls | Table 1 |
| Long 2022, Hum Mutat, PMID 34694046, doi 10.1002/humu.24290 | Neurofibromin level and GTP-Ras, full-length mouse Nf1 cDNA in NF1-null cells | 29: 19 missense, 9 nonsense, 1 in-frame deletion | Table 1 |
| Douben 2023, Hum Mutat, PMID 40225167, doi 10.1155/2023/9628049 | RAS GAP activity and NF-SPRED1 binding, human constructs | 29 named in the main text, of 76 tested | sentences quoted from the PMC full text |

Wallis 2018 (PMID 29522274) describes the mouse cDNA system; its variants are covered by Long 2022.
Files: data/extracted/function_thomas2012.csv, function_long2022.csv, function_douben2023.csv,
made by src/nf1study/extract_function_tables.py. Tests check the totals each paper states.

## What "function lost" means here: each paper's own call

- Thomas: "Pathogenic" in the Ras ELISA column (activated Ras significantly above wild type).
- Long: GTP-Ras significantly worse than wild type (a p value in Table 1). One label is ours:
  "intermediate" when GTP-Ras is not significantly worse but neurofibromin is below 50% of wild type.
- Douben: more than 50% reduction (P < 0.05) in RAS GAP activity or in NF-SPRED1 binding.

Lost function in one assay is not the same as pathogenic, and kept function is not the same as benign.
p.Arg1809Cys kept GTP-Ras control in Long's assay and lost SPRED1 binding in Douben's.

## Numbers before scoring

| | n |
|---|---|
| Rows in the three files | 75 |
| Rows with a DNA name | 49, all read by the name reader with no repair |
| Rows with a protein name only (Douben main text) | 26; they wait for Supplementary Table S2 |
| Distinct missense variants with a DNA name | 35: 21 lost, 11 kept, 3 intermediate |
| Removed: in the 22-variant known-answer panel | 8 |
| Left for the test | 27: 16 lost, 8 kept, 3 intermediate |
| Tested in two studies | 4, and the studies agree on all 4 |

Lookups: 45 distinct DNA names; 17 are in this workspace's stored answers and 28 are not (the Mac's
store is newer, so fewer may be missing there). One run of run_all.command fetches them, because the
files sit in data/extracted/.

## Analysis, fixed now

1. Primary: AlphaMissense at the tool's cut of 0.564 against function lost, missense variants left
   for the test, "intermediate" excluded. Sensitivity and specificity with exact intervals.
2. Secondary: the same variants by ClinGen band (PP3 strong, moderate, supporting; no code; BP4
   supporting, moderate), lost against kept.
3. Descriptive: structure flags from 7PGR counted among lost and kept. No test.
4. Reported separately, not pooled: the 3 intermediate variants; the 8 panel variants; any variant
   the lookup shows to be a splicing change at DNA level; nonsense and in-frame rows.
5. A variant tested in two studies counts once; a disagreement sets it aside and lists it.
6. No cut-off, rule or exclusion changes after the scores are seen.

Code: src/nf1study/analyze_function.py (checked on made-up values). Run after the lookups:
python -m nf1study.analyze_function

## Limits known in advance

- Small: 16 lost and 8 kept. With 8 kept, even 8 of 8 leaves the true specificity anywhere above about 63%.
- Selected: Thomas tested GAP-domain variants only, Long chose by phenotype, and Douben's main text
  names the striking results.
- Well-studied variants at conserved positions, which is what AlphaMissense reads best.
- Three different constructs: a GAP-domain fragment, a mouse full-length cDNA, a human protein cut
  at residue 2069. p.Thr1199Ile passed one and failed another within one paper.
- Long's variants are human names placed into mouse Nf1 isoform 2. Human numbering (NM_000267.3) is
  used throughout; no shift was applied.

## Not verified

- Thomas's p values lost their exponent signs in the retrieved text; only the call word is used.
- Long's table gives c.7648A>T next to R2250X; c.7648 is codon 2550. Nonsense row, flagged, not in the test.
- The Douben rows are quoted sentences kept word for word in
  data/sources/function_douben2023_quoted_sentences.tsv; Supplementary Table S2 would replace them.
- The retrieved Wiley passages in data/sources/ are publisher text kept for provenance and should
  stay out of the public repository.

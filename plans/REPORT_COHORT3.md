# Third dataset: Valero 2011 (Madrid), patient RNA

Written 2026-12-06, before any score for these variants was looked at.

## Source

Valero MC, Martín Y, Hernández-Imaz E, Hernández AM, Meleán G, Valero AM, Rodríguez-Álvarez FJ, Tellería D,
Hernández-Chico C. A Highly Sensitive Genetic Protocol to Detect NF1 Mutations. The Journal of Molecular
Diagnostics 2011;13(2). doi:10.1016/j.jmoldx.2010.09.002 (as printed in the PDF). PMC3128626. No PMID is
printed in the file, so none is recorded.

Read from two PDFs the user saved to Google Drive: the article (Table 2) and the supplementary table.
University Hospital Ramón y Cajal, Madrid: a third centre, independent of Milan (first holdout) and Padova.
Every patient was studied at RNA level (cDNA), so each row has an RNA result from patient blood.

## Counts

| | n |
|---|---|
| Patients with a mutation | 93 (Table 2: 53, supplementary table: 40) |
| Distinct DNA names | 79 |
| Read by the tool's name reader | 79 rows ok, 13 structural (whole-gene and exon-level), 1 unreadable (an Alu insertion) |
| Repairs needed | 0 |
| Single-letter substitutions with an RNA result | 44 distinct (15 splicing changed, 28 unchanged, 1 uncertain: c.59A>C, r.0?) |

The paper names NM_000267.2 and uses legacy exon labels (E10b, E23-1). The c. names are on the classic
transcript, the project default; whether every name fits the current reference is only known after lookup.

## Overlap, excluded from the fresh test

Ten substitutions already appear in the first cohorts, the Padova set or the known-answer panel:
c.1318C>T, c.1381C>T, c.1466A>G, c.2041C>T, c.2446C>T, c.2540T>C, c.3826C>T, c.4537C>T, c.5242C>T, c.5839C>T.
The exclusion is deliberately wide: any variant seen in the first cohorts, not only the 73 with RNA.

Fresh set: 33 substitutions, 14 with a splicing change and 19 without.
- Changed (14): c.204+1G>A, c.654+1G>T, c.730+1G>C, c.1063-13G>A, c.1260+1604A>G, c.1748A>G, c.5205+5G>A,
  c.5224C>T, c.5546+2T>C, c.1721+3A>G, c.3113+1G>A, c.6365-2A>T, c.6756+1G>T, c.6801A>G.
  Seven are canonical sites; seven are the informative ones (deep intronic, exon edge, exonic).
- Unchanged (19): c.55G>T, c.147C>G, c.2288T>C, c.2407C>T, c.3089C>G, c.3662T>G, c.3703C>T, c.4306A>G,
  c.6513T>A, c.6907C>T, c.7237C>T, c.2339C>A, c.2752A>T, c.3053T>G, c.3911T>G, c.4217T>G, c.4495C>T,
  c.5613A>C, c.6520G>T. Most are nonsense changes, the type behind both false alarms at 0.2 in the first set.

Truth coding is the one used for the first holdout: an r. name with del, ins or dup is a splicing change;
a plain r. substitution is unchanged; names with "?" are left out.

## Analysis, fixed in advance

On the 33 fresh substitutions, each with exact 95% intervals:
1. Primary: SpliceAI 0.5 or above (canonical sites count as positive).
2. Second, pre-specified: the exon-edge rule, 0.5 everywhere and 0.2 at exon-edge positions.
3. Third: 0.2 everywhere.
A sub-table without the seven canonical sites. Small insertions and deletions with a splicing result
(for example c.6364+1delG, c.7000-1_7000dupG) are reported separately, since stored SpliceAI scores are weak
for them. No threshold or rule changes after the scores are seen. Pooled figures across the three sets are
reported only alongside the per-set figures.

## Lookups needed

About 63 Valero names are not in the stored answers and need one run with internet (run_all.command).
Eleven are already stored. In this workspace the offline trial lists 99 waiting names in all, because its
stored answers are older than those on the Mac.

## Not verified

- Table 2 was read from a text rendering of the PDF. Totals and three rows are checked by test; the other
  rows were not compared one by one against the page image.
- No phenotype columns: this set tests splicing and the name reader, not the spinal finding.
- Patient overlap with other Spanish or Italian series was not checked; overlap was checked by variant only.
- One patient (NF350.1) has an RNA result but no DNA name; two exon deletions have no breakpoints.

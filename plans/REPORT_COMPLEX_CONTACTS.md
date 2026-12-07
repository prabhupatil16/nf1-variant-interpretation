# Contacts with RAS and SPRED1: what this layer is, and the test fixed before any result

Written 2026-12-06, before the contact table exists (it needs one run with internet on the Mac).

## What it is

For every neurofibromin residue seen in a crystal structure of the GAP-related domain bound to a
partner, the smallest heavy-atom distance to RAS and to SPRED1. Contact: 4.5 angstrom or less.
Near: 8 angstrom or less. Geometry on deposited coordinates only.

| Entry | What it holds | Resolution | Source |
|---|---|---|---|
| 6OB2 | wild-type KRAS (GMPPNP) + neurofibromin GAP-related domain; two copies of each | 2.85 | Rabara 2019 |
| 6OB3 | G13D KRAS (GMPPNP) + GAP-related domain; two copies of each | 2.10 | Rabara 2019 |
| 6V65 | KRAS (GMPPNP) + GAP-related domain + SPRED1 EVH1 | 2.76 | Yan 2020 |
| 6V6F | Q61L KRAS (GMPPNP) + GAP-related domain + SPRED1 EVH1 | 2.54 | Yan 2020 |

- Rabara D, et al. KRAS G13D sensitivity to neurofibromin-mediated GTP hydrolysis. Proc Natl Acad Sci
  U S A 2019;116:22122-22131. PMID 31611389. doi:10.1073/pnas.1908353116.
- Yan W, et al. Structural Insights into the SPRED1-Neurofibromin-KRAS Complex and Disruption of
  SPRED1-Neurofibromin Interaction by Oncogenic EGFR. Cell Rep 2020;32:107909. PMID 32697994.
  doi:10.1016/j.celrep.2020.107909.

Entry IDs, titles, resolutions, chains and citations were read from each entry's Protein Data Bank
page on 2026-12-06. Yan 2020 states the constructs: neurofibromin 1198-1530, SPRED1 1-125 (expressed
as 13-125), KRAS 1-169.

No structure of full-length neurofibromin bound to RAS was found in a search (7PGR and its sister
entries, and 7R03 / 7R04, are neurofibromin alone). The search was not exhaustive.

## Numbering

The crystal constructs lack the 63-letter exon, so their residue numbers are expected to be the
classic ones (2818 amino acids): positions from 1371 on are 21 lower than in 7PGR and ClinVar. Yan
2020 names K1423 as a RAS contact, which is the classic number. The code does not rely on this:
it compares each chain with the 7PGR sequence under both readings, uses the one that fits at 95%,
requires residue 1276 to be an arginine, and stops with a message otherwise. The table is keyed by
MANE number, like the structure table.

## What this layer does not do

- It does not model the mutant. A residue being in contact says where a change sits, not what the
  change does.
- It gives no stability score.
- The GAP-related domain is 333 of 2,839 residues. Every other residue has no value here.
- All four structures hold RAS with a GTP analogue, not the transition state, so the arginine finger
  may not be fully inserted.

## Test of whether the layer adds value, fixed in advance

Data: the lab-function files already extracted (data/extracted/function_*.csv). Rows available,
counted from the files before any contact or score was seen (missense, residue 1198-1530 classic):

| Assay | Function lost | Kept | Intermediate |
|---|---|---|---|
| RAS GAP activity: Thomas 2012 | 12 | 5 | 0 |
| RAS GAP activity: Long 2022 | 3 | 2 | 0 |
| RAS GAP activity: Douben 2023 (main-text subset) | 3 | 4 | 1 |
| SPRED1 binding: Douben 2023 (main-text subset) | 7 | 0 | 0 |

These are rows, not distinct variants; four variants were tested in two studies. Distinct variants
are counted at analysis time, and a variant with discordant calls is reported separately.

1. RAS: among distinct GAP-domain missense variants with a GAP-activity call, 'function lost' at
   RAS-contact residues against non-contact residues. Fisher exact test, two-sided, odds ratio.
   Then the same within AlphaMissense bands (below 0.564; 0.564 to 0.99; 0.99 and above), reported
   as counts, to see whether contact adds anything beyond the score.
2. Sensitivity read-out: the same with 'near' (8 angstrom) in place of contact.
3. SPRED1: the main-text subset holds 7 binding-lost variants and no binding-kept variant in the
   GAP domain, so no test is possible. It is reported as a count: how many of the 7 sit at or near
   a SPRED1-contact residue. A test waits for Douben's Supplementary Table S2.
4. Intermediate calls and known-answer panel variants are listed, not tested.

With about 30 rows and fewer distinct variants this is exploratory. It can show a direction; it
cannot establish that contact predicts function. No threshold is changed after the table is seen.

## Stability score: options and what could be verified

None is used here. Licence terms could not be read in full from this workspace, so nothing below is
a recommendation.

| Option | What was verified | Not verified |
|---|---|---|
| FoldX | Its site (foldxsuite.crg.eu) has separate "Academic Licence" and "Licensing and Services" pages | The terms themselves; whether computed scores may be redistributed in a public table |
| Rosetta | A licence document exists at docs.rosettacommons.org and the code is on GitHub under RosettaCommons | The terms for academic and commercial use; redistribution of results |
| Open alternatives (for example ThermoMPNN, or an OpenMM-based estimate) | Nothing | Licence, accuracy on a 4-angstrom cryo-EM model, and whether they run on the Mac |

Before any of these scores goes into the Apache-licensed repository, the licence text has to be read.
A separate limit applies to all of them: 7PGR is a 4.0-angstrom structure, and stability estimates
are sensitive to side-chain placement that such a map does not fix.

# NF1 variant to mechanism to phenotype: analysis plan

Draft 1, 5 December 2026. This plan is frozen before any tool score is joined to any phenotype.
Later changes go in the change log at the end, with a date and a reason.

## 1. Questions

1. **Tool validity.** Do current sequence-based tools (AlphaMissense, SpliceAI, later AlphaGenome)
   reproduce what experiments have shown for NF1 variants: RNA outcome, protein abundance, GAP activity?
2. **Main claim.** Does a mechanism class built from those tools predict phenotype better than the
   usual split into truncating, non-truncating and whole-gene deletion?
3. **Spinal arm.** In adults with spinal MRI, which variant classes separate spinal neurofibromatosis
   from MRI-negative classical NF1?
4. **Modifiers (separate analysis, section 7).** Across the whole exome, which genes or gene sets
   track severity once the NF1 variant itself is accounted for?

## 2. Data

- Published, de-identified, patient-level rows only. Each row keeps PMID, PMCID, table and row order.
- Unit of analysis: one proband per family. Relatives are kept for description, not for tests.
- Three strata, never pooled in the primary test:
  - **A. Unselected series** (patients as they came to a centre): primary analysis.
  - **B. Variant-selected series** (papers built around one variant): validation only. These papers
    are the source of the known correlations, so pooling them would be circular.
  - **C. Spinal case-control** (spinal NF against MRI-negative adults): spinal arm.
- The same patient can appear in several papers from one group. Rows from the same centre with the
  same variant, sex and age are flagged and resolved by hand before any analysis.
- Target: 800 rows collected to keep at least 500 unrelated probands.

## 3. Phenotypes

Only features that most source papers record, each stored with age at assessment:
plexiform neurofibroma; symptomatic spinal neurofibroma, and whether a spine MRI was done;
cutaneous neurofibromas (adults only); optic pathway glioma; skeletal findings; Noonan-like features
and pulmonic stenosis; learning or cognitive impairment; malignancy.
"No spinal tumour" counts only when a spine MRI was done, and for adults.
The primary outcome is the first of plexiform neurofibroma, symptomatic spinal neurofibroma and
adult cutaneous neurofibroma that at least 70% of stratum A records. It is chosen from completeness
alone, before scores are joined.

## 4. Mechanism classes (rules in `src/nf1study/classify.py`)

No language model assigns a class. Rules apply to tool outputs, with the tools' published defaults:
AlphaMissense 0.564 and 0.34; SpliceAI 0.5 (0.2 raises a flag only).

| Class | Rule |
|---|---|
| WHOLE_GENE_DELETION, MULTI_EXON_CNV | from the notation; never sent to a predictor |
| NULL_TRUNCATING | nonsense or frameshift |
| SPLICE_CANONICAL | change at a canonical donor or acceptor site |
| SPLICE_PREDICTED | any other variant with SpliceAI of 0.5 or more; overrules a missense or silent label |
| MISSENSE_DAMAGING_GRD / _NONGRD | AlphaMissense 0.564 or more, inside or outside the RasGAP domain |
| MISSENSE_AMBIGUOUS / MISSENSE_TOLERATED | AlphaMissense 0.34 to 0.564 / below 0.34 |
| INFRAME_INDEL | in-frame insertion or deletion; no tool in the pipeline scores these |
| BENIGN_BY_FREQUENCY | population frequency above 1 in 10,000, applied before any score |

**Frequency gate.** NF1 birth incidence is about 1 in 2,000 to 3,000, dominant and close to fully
penetrant, so all causal alleles together sum to roughly 2 in 10,000. One point variant explains at
most a few percent of cases, which puts its credible ceiling near 5 in a million. The gate at
1 in 10,000 leaves a twenty-fold margin.

**Structure layer (stage 3).** AlphaFold is not built to show what a single amino-acid change does
to a fold, so variants are not refolded. The experimental neurofibromin structures are used as a
fixed scaffold (cryo-EM entries 7PGP to 7PGU, 7R03, 7R04, 7MOC, 7MP5, 7MP6, 8EDL to 8EDO; GAP domain
1NF1; complex 6V65, as listed by Ensembl) to give each residue burial and distance to the RAS,
SPRED1 and dimer interfaces. These features subdivide MISSENSE_DAMAGING and INFRAME_INDEL.
AlphaGenome and AlphaGenome 2 add cell-type-specific regulatory and splicing predictions for
non-coding variants.

## 5. Analyses

- **Splicing layer, locked holdout.** 73 single-nucleotide substitutions from the spinal cohort have
  a patient RNA result (34 changed, 39 unchanged). They are scored once at the fixed 0.5 threshold.
  Report sensitivity and specificity with exact intervals.
- **Protein layer, locked holdout.** Functional-assay variants (Douben 2023 supplement; Thomas 2012).
- **Main claim.** Logistic models of the primary outcome with age, sex and source cohort, comparing
  the three-way split against mechanism classes. Cross-validation keeps every patient who shares a
  codon in the same fold, and leaves each source cohort out once. Success: the bootstrap 95%
  interval of the gain in cross-validated log-loss excludes zero.
- **Negative control.** Shuffle class labels within each source; the gain must vanish.
- **Power gate.** After extraction, count probands per class. A class with fewer than 20 probands is
  merged upward (GRD with non-GRD; predicted with canonical splice) or reported descriptively.
  Roughly one patient in five or six carries a missense or in-frame variant, so this gate decides
  how fine the classes can be.
- **Spinal arm.** Class distribution in spinal NF against MRI-negative classical adults (70 against
  105 unrelated today). Hypothesis-generating; replication in the whole-body MRI cohort (Well 2021)
  and the hotspot series.

## 6. Tests and gates

`pytest` must pass before any stage starts. Each stage adds tests:

1. Numbering: the two NF1 transcripts map onto each other exactly as live lookups show.
2. Known answers: 22 variants with established behaviour receive their expected class.
3. Extraction: rows pulled from each paper reproduce the totals that paper reports.
4. Regression: at each run the 22 known-answer variants are pulled live and must equal the stored
   values; otherwise the run stops.
5. Reproducibility: every web answer is cached on disk; a re-run from cache gives identical output.
6. Review list: any variant whose computed protein change disagrees with the paper is set aside for
   a human decision and never guessed.

## 7. Exome-wide modifier analysis (Synapse / NF Data Portal)

Not limited to RAS-MAPK or mTOR genes; the whole exome is tested.

- **Gene level:** rare-variant burden for every protein-coding gene against severity phenotypes,
  with age, sex, ancestry components and NF1 mechanism class as covariates. Exome-wide threshold
  2.5 in a million.
- **Gene-set level:** every curated pathway set is tested the same way. RAS-MAPK and mTOR are
  declared in advance as expected signals and compete with all other sets.
- **Second variants in NF1 itself** and in SPRED1.
- **Non-coding:** AlphaGenome scoring of rare variants around NF1 and the leading genes.
- **Power.** A few hundred exomes cannot find single genes unless effects are very large, so
  inference rests on gene sets and on replication. Prior genome-wide work in NF1 (PMID 25329635,
  PMID 32869517) is the comparison point.
- **Where it runs.** On the approved machine only. Individual genotypes stay there; only summary
  statistics are read back.

## 8. Known limits (found by the known-answer test)

- AlphaMissense scores the benign, common p.Asp176Glu as likely pathogenic. The frequency gate is
  what catches it.
- Mild p.Arg1809Cys (0.94) and severe p.Leu847Pro (0.999) both score as likely pathogenic.
  A pathogenicity score does not give severity.
- In-frame deletions such as p.Met992del are not scored by any tool in the pipeline.
- SpliceAI misses the exon skipping caused by the nonsense variant p.Tyr2264Ter (0.13).

## Change log

- 2026-12-05: draft 1. Stage 1 results in REPORT.md.
- 2026-12-05: truth coding of the splicing holdout corrected. "r.spl" (splicing affected, product
  not characterised) was first read as unchanged RNA, giving 31 changed and 42 unchanged. Correct
  counts are 34 and 39. Found when three canonical-site variants appeared as false alarms.
  No threshold or class rule was changed.
- 2026-12-05: stage 2 run. One analysis was added after seeing the results and is reported as
  post hoc: in the spinal arm, patient RNA overrules a missense or no-effect call from the tools.
  It was prompted by c.5546G>A, which the tools call missense and patient RNA shows to be splicing.

- 2026-12-06: tool version 0.2. Molecular dynamics and the animation are dropped from paper one
  (the animation is kept as a shared resource). Five additions, none of which changes a class that
  version 0.1 gave, except two start-codon variants that move from OTHER to START_LOSS:
  (1) a name reader that repairs common slips and lists every repair; it found that version 0.1 had
  silently dropped the second variant in two double-variant cells and had misread one old-style name;
  (2) more variant types (start loss, stop loss, last-exon stops, untranslated regions);
  (3) descriptive structure context for every visible residue of 7PGR, not used for the class;
  (4) ACMG/AMP evidence codes with published thresholds (Walker 2023; Bergquist 2025);
  (5) a one-variant report and a web page that runs the same code.
  Post hoc, and reported as such: the splicing holdout read at SpliceAI 0.2, the ClinGen threshold.
  Sensitivity 33/34, specificity 37/39. The primary result stays the one at 0.5 (30/34, 39/39).
  The exon-edge flag was written after the four misses were seen and needs fresh variants to test it.
  Insertions and deletions are now looked up under two spellings and the database matches pooled,
  which can change their frequency and ClinVar fields on the next run with internet.

- 2026-12-06 (night): tool version 0.2.1. No threshold was changed. The changes below are to how a
  name is read and looked up, and each was found by a check, not by looking at a result.
  How they were found. The first bulk run over all datasets stopped on a name too long to be a file
  name. While fixing that, every scored name was checked two ways: every intron position against the
  exon boundaries (taken from the lookup service's own answers, `tools/build_exon_boundaries.py`), and
  every base a paper printed after "del" or "dup" against the gene's base at that place.
  Of 1,064 scored names, three had been read as the wrong variant with no warning, because the lookup
  service accepts an intron position that does not exist: c.7892-7893delAA (a frameshift, read as an
  intron change), c.3502-3519del (an in-frame deletion, read as an intron change) and c.589-2A>G (a
  splice-site change, read as the missense change c.587A>G). One exon duplication written with its
  breakpoints, c.6999+164_7126+180dup, had been called harmless. Of 151 names with printed bases, six
  did not match the gene. The work was then checked the same night by a second agent that had not
  seen it being written; its findings and what was done about each are in `REVIEW_READER_2026-12-06.md`.
  What changed.
  (1) An intron position must count from an exon edge. If it does not, the name is read another way
  only when exactly one other reading fits the gene (a hyphen meant as a range; the other numbering;
  an exon edge at most two positions away); otherwise it goes to a person. `resolve.py`.
  (2) Printed bases are compared with the gene. In an old-style name with two positions and one base
  (c.2033_2034dupC) the position inside that range that holds the printed base is taken. For any other
  name the position stays when the paper's own protein change confirms it (c.5154_5157dup); a
  neighbouring position is taken only when it alone holds the printed bases letter for letter and
  gives the very protein change the paper reports. Otherwise the row is flagged `printed_bases_differ`.
  (3) A deletion or duplication that covers whole exons is classed by the existing rule for exon-level
  changes (MULTI_EXON_CNV) and is not sent to the lookup service. This holds when both ends lie in
  introns (three Madrid names; the paper's own labels are exon deletion, multi-exon deletion and exon
  duplication) and when the name runs from the first base of an exon to the last base of an exon
  (c.61_288del and c.205_288del, which the Genoa paper found by MLPA and labels partial deletions, and
  c.3497_3974del). Before, these six had the classes SPLICE_CANONICAL (three), NO_PREDICTED_EFFECT (one)
  and INFRAME_INDEL (one); one was never answered by the service.
  (4) Refinement of the two-spelling rule for insertions and deletions. If one spelling seems to remove
  the two-letter splice signal and the other leaves it in place, the signal is in place: both
  spellings give the same sequence. Before, the standard spelling always won. Against what version
  0.2.0 gives once every second lookup is stored, two names change class: c.2707_2850del (splice-site
  loss to in-frame change) and c.3708del (splice-site loss to frameshift). For c.3708del the Seoul
  laboratory reports RNA with the one-letter deletion and no splicing change. Two other stored pairs
  (c.1527+1_1527+4del, c.204+1_204+4del) keep the class they had. `vep_client.merge_lookups`.
  (5) More old-style names are read, each with a written note: an insertion named by one position, a
  base count after "del", a second position written short, a hyphen meant as a range, two alleles in
  brackets. A hyphen at the first base of an exon can mean a range or a place in the intron: printed
  bases settle it where they exist, otherwise the name goes to a person. A question mark in an
  appended protein name ("p.?") no longer turns a point change into a structural one.
  (6) A name that only starts before the gene (a duplication of exons 1 to 4) is exon-level, not a
  whole-gene deletion. Same category, corrected label.
  (7) The single report and the bulk table now share one function for reading and checking a name.
  Nothing is decided while a lookup that could change the decision is unanswered: the row is listed
  as waiting. Only an answer or a refusal of the name itself is ever stored; a time-out or an error
  reply of the service is not. A paper without a PubMed number is named by its PMC number in the
  `sources` column. One failing or slow name can no longer hold back a batch of lookups, and a service
  that is down is given up on within a minute. SPRED1 names are kept out of the NF1 table.
  (8) Added to the report, descriptive only and not part of the class: whether the position touches
  RAS or SPRED1 in four crystal structures and whether it lies in the lipid-binding module, each line
  with its source (`partners.py`, `PARTNERS_LAYER.md`).
  Effect on results already reported: the first cohort's splicing result (30/34, 39/39) and the spinal
  comparison are unchanged (checked by `tests/test_stage2.py`). c.3502-3519del and c.3497_3974del are
  Napolitano patients, c.7892-7893delAA and c.589-2A>G are Alkindy patients; none is in a splicing
  answer key.
- 2026-12-06 (night): analyses run on all datasets, each from a plan fixed before its scores were
  seen: four splicing answer keys, protein function with the RAS and SPRED1 contact tests, the patient
  cohorts, benign controls, lipid-module counts. Results: `RESULTS_AT_A_GLANCE.md` and the
  `RESULTS_*.md` files, all written by code. Post hoc items are marked as such in those files.

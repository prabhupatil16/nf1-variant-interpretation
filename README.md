# NF1 variant interpretation

Open code for interpreting variants in the *NF1* gene (neurofibromatosis type 1), and for the study that
tested it against NF1's own RNA, laboratory, population and clinical data.

Author: Prabhumallikarjun Patil, MD. Emory University School of Medicine and Children's Healthcare of Atlanta.

Preprint: Patil P. *Disease-specific variant interpretation for NF1: pre-registered tests of predictors and
ClinGen evidence codes against RNA, laboratory, population and clinical truth.* medRxiv 2026 [link to add when posted].

**Research use only.** This is not a clinical test. Do not use it to make decisions about a patient's care.

## What it does

Type one NF1 change (for example `c.5425C>T`). The tool:

- reads the name in the classic NF1 numbering (NM_000267.3, the numbering used by the ClinGen NF1 panel) and
  converts it to the MANE transcript (NM_001042492.3, which has 63 extra bases after c.4110) and to GRCh38;
- looks up live scores from the Ensembl service (SpliceAI, REVEL, AlphaMissense, gnomAD, ClinVar);
- assigns a mechanism class by written rules and shows where the residue sits in the neurofibromin structure
  (PDB 7PGR) and whether it touches RAS or SPRED1;
- lists the evidence codes that follow from the lookups under the ClinGen NF1 expert panel's rules
  (CSpec GN109 v1.0: SpliceAI and REVEL for PP3/BP4, BA1/BS1/PM2, PM1, PVS1), and the codes that need a person;
- at exon edges, shows Pangolin (scored in advance for all 4,536 possible single-letter changes) and recommends
  an RNA study when Pangolin is 0.2 or more and the panel's splicing rule gives no PP3. The flag never adds points.

Two ways to run it:

1. **Web page.** Open `web/NF1 variant tool.html` in a browser. Nothing to install; it needs internet.
2. **Command line (Mac or Linux).** `bash nf1_report.command`, or
   `PYTHONPATH=src python -m nf1study.report "c.5425C>T"` after `pip install -r requirements.txt`.

Version 0.3.0 builds the preprint's recommendations into the tool. The study analyses themselves were run with
version 0.2.1; its evidence rules are kept unchanged in `src/nf1study/evidence_v02.py` so those analyses reproduce.

## Main findings of the study

- At NF1 exon edges, the ClinGen NF1 panel's splicing rule (CSpec GN109 v1.0) gave no pathogenic code to many
  RNA-confirmed splicing defects. Pangolin at 0.2 caught most of them.
- Pangolin's false-alarm rate among gnomAD exon-edge variants is too high for an evidence code but suits a flag
  that sends a variant for RNA testing.
- REVEL, the panel's missense tool, did better than AlphaMissense on laboratory truth. Protein stability and
  structure added little and are best shown as context.
- 95% of NF1 variants of uncertain significance in ClinVar in January 2022 were still unresolved in November 2026.

Every number is in the `results/` files, each written by its own code.

## What is in this repository

| Folder | Contents |
|---|---|
| `src/nf1study/` | The tool: name reading and numbering, lookups, rules, reports, extraction of published tables |
| `web/` | The tool as one web page, and its template |
| `tests/` | Pass/fail checks (`pytest`). On a fresh copy about 300 pass; about 40 more need the data tables that `run_all.command` builds and fail until then |
| `data/*/` | The analysis scripts for each study analysis, in the folders they expect. The data themselves are not included (see below). The scripts keep the file paths of the machine they ran on; change the paths at the top of a script to re-run it |
| `plans/` | The written plans, saved before each test, with dated change logs |
| `results/` | The results of each analysis |
| `manuscript_figures/` | The code for the four figures in the preprint |
| `run_all.command` | Sets up Python, runs the tests, looks up every variant, then runs every analysis |

## Data not included, and why

The scripts rebuild every table from public sources. Some inputs cannot be redistributed here:

- SpliceAI scores (free for academic and not-for-profit use only, under Illumina's terms), so per-variant
  SpliceAI tables are not shared; the code that regenerates them is.
- SpliceVarDB (CC BY-NC) and published supplementary tables: download them from their sources.
- The GRCh38 chromosome 17 sequence (UCSC), gnomAD v4.1, ClinVar and REVEL v1.3: public, download from source.
- FoldX needs its own licence. ThermoMPNN, Pangolin and MaxEntScan are installed from their own repositories.
- The AlphaGenome step needs a personal API key from Google DeepMind. Keep it in a file outside this repository.

## Rules this project follows

1. No number, citation or variant row is typed from memory; every one comes from a retrieved source or code.
2. A language model may write code and text. It never assigns a variant class.
3. Thresholds change only through a dated entry in a plan's change log, and plans are saved before results.

Code, analyses and draft text were produced with Claude (Anthropic) working under the author's direction, and a
second model, Grok (xAI), re-ran the analyses independently. The author designed the study, set the rules and
reviewed every analysis.

## Licence and citation

Code: Apache License 2.0 (`LICENSE`). Scores and data from other tools and databases keep their own terms.
Please cite the preprint (see `CITATION.cff`) and PDB 7PGR: Naschberger A, Baradaran R, Rupp B, Carroni M.
The structure of neurofibromin isoform 2 reveals different functional states. Nature 2021;599:315-319.

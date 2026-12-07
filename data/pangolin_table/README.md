# Pangolin scores for every possible single-letter change at NF1 exon edges

Used by the tool's RNA-testing flag (version 0.3; `src/nf1study/rna_flag.py`).

- Positions: every GRCh38 position that the study classes as "exon edge" (the three exonic letters at each
  exon boundary, intron +3 to +8 and -3 to -17, Ensembl's splice-region terms) on the classic 57-exon NF1
  structure (NM_000267.3): 1,512 positions, 3 changes each, 4,536 changes. `make_list.py` wrote the list
  `exon_edge_snvs_to_score.csv` (it imports the position classes from `data/edge_false_alarms/build_edge.py`).
- Scoring: Pangolin, through `data/splice_compare/score_splice_predictors.py --tool pangolin` (50-base window,
  GRCh38 chromosome 17), the same settings as the study. The score is the largest absolute change.
- Install: `python tools/install_pangolin_table.py exon_edge_pangolin.csv` checks the table (row count, keys,
  scores) and writes `src/nf1study/resources/pangolin_exon_edge.csv`, then rebuilds the web page.

Pangolin: Zeng T, Li YI. Predicting RNA splicing from DNA sequence using Pangolin. Genome Biol 2022;23:103.

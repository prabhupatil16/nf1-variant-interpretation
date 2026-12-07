# SPRED1 carry-over check: status on 6 December 2026

**Not run yet.** The answer key is built. The scores have not been fetched, so there is no result.

## What is done

- A known-answer panel of 23 SPRED1 variants, each with its published source
  (`data/panel/spred1_known_answer_panel.csv`):
  16 missense changes with loss of function shown in the laboratory, 3 missense changes with normal
  binding that the source labels benign, 2 nonsense changes, 1 start-codon change, 1 splice-site change.
- The transcript, read from Ensembl and not assumed: ENST00000299084 = NM_152594.3 (MANE Select), 444 amino acids.
- The code that fetches the scores and counts agreement (`src/nf1study/spred1_panel.py`) and its test.

## Why it stopped

The lookups from this workspace needed an approval that was not answered. They run without it on the Mac:

    PYTHONPATH=src .venv/bin/python -m nf1study.spred1_panel

## Limits to state with any result

- Small, and chosen after the NF1 work: a first look, not a validation.
- 20 of 23 variants are known only by protein name. Whether the service accepts protein names for
  this gene is untested. If it does, it picks one DNA change, so splicing and frequency values belong to that one.
- Only 3 benign controls, all from one binding assay.
- Several sources call variants "probably pathogenic" from a binding assay alone.

## What the code needs to support a second gene properly

One per-gene settings file holding: transcript IDs and their numbering shift; protein length;
functional-domain rule (the GAP-domain split is NF1 only); the frequency limit, derived per disease;
the structure table and its numbering; and the known-answer panel. Today these sit in four modules
(`vep_client`, `classify`, `report`, `structure_features`).

## Sources (PubMed)

PMID 26635368 doi:10.1074/jbc.M115.703710; PMID 27313208 doi:10.1073/pnas.1607298113;
PMID 32697994 doi:10.1016/j.celrep.2020.107909; PMID 39510187 doi:10.1016/j.jbc.2024.107969;
PMID 40225167 doi:10.1155/2023/9628049; PMID 32575496 doi:10.3390/genes11060671;
PMID 32107864 doi:10.1002/mgg3.1180; PMID 27081556 doi:10.1038/hgv.2015.51.

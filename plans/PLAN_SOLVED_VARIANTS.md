# Plan: solved patient-variant structures against our predictions

Written 2026-12-06, before any stability score was looked at. Exploratory; nothing here changes a threshold.

## Gold standard (from `data/annotations/sec14ph_patient_variants.csv` and `sec14ph_structures.csv`; Welti et al. 2011, PMID 21089070)
- Crystal structures of patient variants: 3P7Z (p.I1584V), 3PEG (linker tandem duplication), 3PG7 (p.K1750del). Wild type: 2D4Q, 2E2X.
- Measured melting temperature, as printed: p.I1584V, p.V1621R, p.A1764S, p.R1812P "as wild type"; tandem duplication and p.K1750del "lower (about 325 K against about 335 K)".

## Our prediction
- ThermoMPNN (default model), run on chain N of 7PGR cut to the Sec14-PH module (classic 1560-1816 = structure numbering 1581-1837).
- Single substitutions only. The deletion and the duplication cannot be scored by this method; that is recorded as a gap, not a result.

## What is compared
1. For each of the four substitutions: predicted ddG, and its rank among all substitutions scored in the module. No cut-off is set in advance; four variants cannot fix one.
2. Once the crystal files are on the drive: wild type against variant, backbone superposed, distance moved per residue. Then the same residues coloured by our prediction, side by side in Blender.

## Limits stated in advance
- Four substitutions, all measured "as wild type": this can show false alarms, not misses.
- p.R1812P: the paper's DNA and protein names may not agree (flagged in the table).
- 7PGR is the whole protein by cryo-EM; the crystals are the isolated module.

# Results: independent re-run by Grok (comparison written 2026-12-06)

The re-run outputs in reproduce/ were produced by a separate run on the author's Mac on 6 December 2026 (reproduce/logs/started.txt 15:29 EST; per-step logs with start and end times). Compared value by value with the original outputs (comparison by Claude, read-only):

| Output | Values compared | Largest difference | Note |
|---|---|---|---|
| SpliceAI, answer keys (data/splice_compare/sai.csv vs reproduce/sai.csv) | 388 | 0 | identical; run log step1_splice.log, 302 s |
| Pangolin, answer keys | 388 | 0 | identical; step1_pangolin.log, 514 s |
| MaxEntScan, answer keys | 117 scorable of 388 | 0 | identical |
| AlphaGenome (3 scores), answer keys | 388 each | 0 | identical; step1_alphagenome.log, 97 s |
| ThermoMPNN, 7PGR full chain | 48,460 | 0.0001 | 1,240 values differ, none by more than 0.0001 |
| FoldX whole chain, single run | 65 | see console line below | single-run variability; motivated the 3-run repeat |

FoldX binding energies (6OB2, 6V65) in reproduce/foldx_results.csv equal the originals, but reproduce/logs/step2_foldx.log ends (exit 143) before the complex runs are shown to finish, so independent reproduction of binding energies is NOT claimed.

FoldX whole chain, original single run vs re-run single run: 65 variants; median absolute difference 0.040 kcal/mol; largest 2.067; 21 differ by more than 0.1; calls changed at 1.6 kcal/mol: 0.

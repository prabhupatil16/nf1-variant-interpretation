# Protein score: bands, second vote, NF1 bar (EXPLORATORY, POST HOC)

Written by `python -m nf1study.analyze_protein_votes`. Plan: `REPORT_PROTEIN_VOTES.md`. Nothing here changes the tool's class.

68 lab-tested missense variants: 47 lost function, 21 kept it.

## 1. Three bands

| Band | Lost | Kept |
|---|---|---|
| likely damaging | 43 | 10 |
| uncertain | 4 | 6 |
| likely tolerated | 0 | 5 |

## 2. Score plus a second vote from structure

| Group | Lost | Kept |
|---|---|---|
| damaging score and structure | 32 | 3 |
| uncertain high score no structure | 11 | 8 |
| uncertain middle score | 2 | 1 |
| tolerated | 2 | 9 |

- Score alone at 0.564: flags 43 of 47 lost and 11 of 21 kept.
- Score and structure: flags 32 of 47 lost and 3 of 21 kept.
- High-score variants at positions the structures do not show: 0.

High score, no structural support:

- p.(Leu414Pro) (0.9994; lost; no support)
- p.(Leu529Pro) (0.9995; kept; no support)
- p.(Gly751Val) (0.9343; kept; no support)
- p.(Phe894Ser) (0.9991; lost; no support)
- p.(Leu1196Phe) (0.9881; kept; no support)
- p.(Leu1196Arg) (0.9962; kept; no support)
- p.Arg1204Gly (0.9927; lost; no support)
- p.Leu1301Arg (0.9944; lost; no support)
- p.(Phe1443Val) (0.9545; lost; no support)
- p.(Phe1457Val) (0.9646; lost; no support)
- p.(Leu1490Phe) (0.9733; lost; no support)
- p.Leu1490Pro (0.9999; lost; no support)
- p.(Leu1522Pro) (0.9998; lost; no support)
- p.(Leu1525Pro) (0.9993; lost; no support)
- p.(Leu1624Pro) (0.9974; lost; no support)
- p.(His1821Asp) (0.9248; kept; no support)
- p.(Asp1828Tyr) (0.9678; kept; no support)
- p.(Leu1935Arg) (0.9989; kept; no support)
- p.(Leu194Arg) (0.9936; kept; no support)

Kept function but called damaging by score and structure:

- p.Arg1038Gly (0.9989; kept; buried)
- p.(Lys1099Asn) (0.9976; kept; buried)
- p.Lys1409Glu (0.7238; kept; touches RAS)

## 3. Stability score

Not run. not run: no stability program installed, licence terms unread.

## 4. A bar set for NF1 (500 random halves; 5th, 50th, 95th percentile)

| | Fitted cut | Sensitivity on the unseen half | Specificity on the unseen half | Fixed 0.564: sensitivity, specificity (medians) |
|---|---|---|---|---|
| score alone | [0.415, 0.973, 0.999] | [0.375, 0.792, 0.958] | [0.333, 0.6, 0.909] | 0.913, 0.464 |
| score with second vote | [0.056, 0.914, 0.934] | [0.546, 0.682, 0.8] | [0.727, 0.857, 1.0] | 0.679, 0.857 |

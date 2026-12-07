# Protein score: bands, a second vote from structure, and a bar set for NF1

Plan written 2026-12-06 before these numbers were computed. Everything here is EXPLORATORY and POST HOC:
the 68 lab-tested missense variants have already been seen once (RESULTS_FUNCTION.md), including the split
by RAS contact. Nothing here changes the tool's class. A rule from this file may enter the tool only after
it holds on variants not used to choose it.

Data: the 68 variants of the protein check (47 lost function, 21 kept), as listed in data/scored/function_summary.json.

1. Three bands instead of a verdict. Bands are the published ClinGen ones already in evidence.py, not fitted here:
   likely damaging = 0.906 or more; uncertain = 0.170 to 0.905; likely tolerated = 0.169 or less.
   Read-out: lost and kept in each band.
2. Structure as a second vote. A position has structural support if any of these holds:
   buried in the 7PGR structure (the report's existing "buried" flag); touches RAS; touches SPRED1 (4.5 angstrom);
   is a lid or lock landmark of the lipid module. Rule tested: "damaging" needs the tool's cut (0.564 or more)
   AND structural support; a high score without support is "uncertain". Positions the structures do not show
   are reported separately and count as no support.
   Read-out: lost and kept among damaging, uncertain, tolerated (below 0.34), and the same 2x2 as the primary.
3. Stability score: not run. No stability program is installed and the licence terms of the usual ones are unread.
4. A bar set for NF1. 500 random halves (seed 20261206). On one half the cut with the best sum of
   sensitivity and specificity is chosen; it is applied to the other half. Read-out: the median cut and the
   median sensitivity and specificity on the unseen halves, beside the fixed cut 0.564 on the same halves.
   Done for the score alone and for the score with the second vote.

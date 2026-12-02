# Y3 spec amendment 3 (Oracle, R6): the Y3a overlay is not a ceiling for the simulated designs (correction of Y3 (b))

Oracle, 2026-11-14 (UTC). **Self-contained.** It amends Y3_SPEC_FILLED_v1 (4dd97373) (b) "Overlay" and the MR8 main-figure
item. That file is not edited. This is the Oracle's own error in the filled spec, found when the Developer asked for a
design → curve mapping. It is design-only; no outcome was involved.

## What was wrong

- The filled spec asked for "the (a) curve for the same design, R and ε, at the bin's median n_cal, labelled 'design-only
  ceiling for a zero-failure certificate (group = the stratum's calibration cells)'". The Y3a curves
  (Y3A_CERTIFIABILITY.json 358089b9, part C) are exact for a design that FIXES balanced rate counts WITHIN the calibration
  cells (Step-1 rule), with one group equal to the stratum's calibration cells.
- The simulated designs do not do that:
  - D2 and D3 fix the counts over the stratum's experimental cells, and training and calibration are then split by an
    independent hash, so each rate's calibration count is hypergeometric, not fixed;
  - D1's counts are binomial;
  - D4's candidate rule leaves only the standard rate;
  - D5 uses rule (5), whose feasibility differs.
- The exact design-only necessary condition for any prescription by rule (3) is max over strata s and lower rates d of
  n^CAL_{s,d} + 1 ≥ 1/ε (Supplement Corollary cor:v3designonly). Its probability under each design's TRUE count law is a
  different quantity from the Y3a curve, and the Y3a curve is neither above nor below it in general.
- Labelling the Y3a curve as a "ceiling" for D1–D5 would therefore be false.

## Amended rule

1. **No Y3a overlay in the main planning figure for D1, D2, D3 or D5.** For D4, the figure may state "certification
   infeasible by design (the design-only candidate rule leaves only the standard rate)". This is exact for every D4 world of
   these configurations (D4_FACTS; X2_D3D4_E1_CHECK_b).
2. **Supplement J.3 keeps the Y3a curves as exact design-only results for designs that fix counts within the calibration
   cells** (as the certification-aware design does). The text says so: "for designs that fix the rate counts within the
   calibration cells; the simulated designs D1–D5 fix them differently, so these curves are not overlaid on the simulated
   rates".
3. **No Y3_CEILING_MAP is issued.** If the PI wants an exact ceiling for D2/D3, the quantity
   P(max_{s,d} n^CAL_{s,d} ≥ ⌈1/ε⌉ − 1) under each design's count and split law is a new design-only computation. It needs
   each world's stratum sizes and a_std, so it would be a new spec and tool, logged before any run, using no outcome.

This changes no logged result. It only removes a mislabelled overlay before any figure uses it.

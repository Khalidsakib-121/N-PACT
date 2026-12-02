# Y4 spec amendment 1 (Oracle, R6): the stand-in margin of the exact fixtures (§9)

Oracle, 2026-11-14 (UTC). **Self-contained.** It amends Y4_SPEC_FILLED_v1 (c258fefe) §9 only; that file is not edited.

**Change.** In §9, the stand-in margin is g = **slope_deg**, replacing g = ndvi_pre_median. The fixture selection skips cells
with a missing elev_m or slope_deg, in hash order.

**Reason.**
- ndvi_pre_median is missing for every henrys_2018 cell in the frozen export H18_COV_R4SET9.csv (113 of 113 rows), so the §9
  fixture could not be built.
- The first run of the logged tool y4_exact_fixtures_b.py (32ce8881), at 2026-11-14T20:01:40Z, stopped at its selection
  assertion before any E[R] was computed. It wrote no output.
- slope_deg is complete in both fixture fields: 0 missing of 113 in H18_COV_R4SET9 and 0 missing of 132 in
  COV_sec1east_2017. It is a pre-treatment terrain covariate, so condition (P) holds.
- The choice was made from covariate availability only. No outcome-based quantity was seen.

**Tool:** y4_exact_fixtures_c.py (f22b62bb), which is version b with only this change. Everything else in §9 is unchanged:
fields, selection hash, δ0, τ, Δ, tables, laws, rules, checks, and the implementation tie with Evaluation.

**Main-run note.** The Y4 main runs (§2–§8) do not use this margin; they use the frozen learner's own margin. This
amendment does not affect them.

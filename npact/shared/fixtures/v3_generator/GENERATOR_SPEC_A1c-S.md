# Generator spec addendum V3-A1c-S (supplementary calibration grid)

This is an addendum to `GENERATOR_SPEC.md` (logged V3-A1c, f1eacc04…), which is not edited. There is no generator change: `v3gen.py` is GEN_VERSION 1.1, sha 3abf9512….

**Grid.** `CONFIG_GRID_SUPP_v2.json`, built by `make_grid_supp_v2.py`: 7 geometries × 5 designs × 2 knobs = 70 configurations.

**Labels.**
- **K0** of the main grid (`CONFIG_GRID.json`) is the **over-application scenario**, as on henrys 2016, where the standard rate is the top design atom. Its quantile 0.8 is an assumption; no source gives a percentile.
- **K12_profit_optimal_uniform** (R ≥ 500, co-primary with K0):
  - a_std is the atom nearest the 0.55 quantile of the experimental cells' mean optimum a*.
  - Source: the profit-optimal uniform rate exceeds the local EONR on about 55% of cells (Kakimoto et al. 2022 generator; `07_literature/V3_AGRONOMY_CALIBRATION.md`).
  - The quantile is taken of **a*, not of the local EONR**. For the quadratic-plateau response, EONR = a* − cost_ratio/(2b) = a* − cost_ratio·a*²/P. That is about 11 kg/ha below a* at a* = 130 kg/ha, P = 6 t/ha and cost ratio 0.004. With 40 kg/ha atoms the realized a_std mostly coincides with the EONR-based choice.
- **K13_cv_sourced** (R ≥ 200): astar_cv = 0.23.
  - The resulting cell-level EONR CV is 0.189–0.205 (`03_oracle/v3/ref/outputs/CALIB_SUPP_DIAG.json`, 3355d5fd…, arm `INFO_astar_cv_0.23`).
  - This matches the only sourced within-field EONR CV, 0.195 (corn, simulated).

**Frozen diagnostics** for all arms (cell EONR CV, the a_std position and the share of cells with room) are in `CALIB_SUPP_DIAG.json`.

# henrys 2018: outcome-blind design statement (for A12)

Evaluation, 2026-11-12. Written before any henrys 2018 outcome value is read.

**Status.** The henrys 2018 yield attributes have never been loaded. Only the schema and the date, orig_file and track-direction columns were read, for R10. The decisions below are the Developer's (2026-11-12, R4). The evidence files are in this folder; their sha256 values are in `v3/V3_EVAL_LOG.md`, in the entries from 06:38Z to 06:46Z.

## 1. Role and level
- henrys 2018 is the **only** OFPEDATA N field-year whose outcome has never been opened. It is the candidate R4 fresh confirmatory real-data test.
- **ε = 0.10 is infeasible by design.** In the core, the lower atoms need 42–46 fold cells, and a fold has 38.
- **ε = 0.20 is the confirmatory level.** The candidate set is restricted to π ≥ 0.1: {17.8, 42.9} below a_std = 75.2.
- The method is CertiN (= the A6 / A1b fixed-count rule, V3-CRC), in a single stratum.

## 2. The data report's "Not recommended" points
| Point | Resolution (outcome-blind) |
|---|---|
| Rate unit unresolved | **Primary reading lbs N/ac.** The OFPEDATA documentation conflicts with itself (rate_appld "lbs N/ac" vs the urea "lbs/ac, factor 0.46" template); the internal evidence favours lbs N/ac (`UNIT_EVIDENCE.json`). The verdict is made **unit-invariant**: the pooled learner uses rate standardised within field (rate / that field's a_std). N saved is reported in lbs N/ac and also × 0.46 (the urea reading). The conflict is stated. |
| 19% unsnapped records | **Primary: no exclusion.** The certificate is design-based on the ASSIGNED design atom, so the estimand is intention-to-treat (ITT). Excluding cells for post-assignment as-applied quality could bias it. Sensitivities: the strict rule (≥ 3 records and ≤ 25% unsnapped per cell), and the 10% and 50% variants (`UNSNAPPED.json`, `UNSNAPPED_PER_CELL.csv`). |
| "1 kept unit under the 10 m rule" (F1 = 0; R5 3×3 interior empty for all 112 cells, which are 5 × 2 px) | **R5 amended for henrys 2018:** the cell interior is the 3-along × 1-across erosion of the cell mask on the 10 m grid, which is non-empty for all 112 cells. Pre-stated sensitivity: yield points within 5 m of the cell's long axis only. The across-pass contamination risk of 20 m cells cannot be removed without outcomes; it is stated as a limitation. |
| Previous-yield strata = the 2016 outcome | **Lapsed.** henrys 2016 is spent. prev_yield_median for henrys 2018 was built from the 2016 yield by rule D.3 (`PREV_YIELD_henrys_2018.csv`, 194/194 cells). The read of the spent file is logged. |

## 3. Design checks (all outcome-blind)
- **R1:** 193 valid cells, of which 112 are F2. **R7** exact region identity 0.01: it fails, as on every field-year.
- **A3 design-stable core:** 111 / 112 F2 cells (minimum inclusion 0.985; `H18_ANALYSIS_REGION_A3.csv`).
- **R8, rule-D terrain:** omnibus p 0.58, join count p 0.11. **PASS.**
- **R8b, terrain + Landsat, on the core:** p 0.96 / 0.13. **PASS** (`DESIGN_CHECKS.json`, `R8B.json`).
- **R10** (schema-limited read, asserting reader): a single harvest date, 2018-07-18; no contamination; track direction 0.19° from the strip axis, 99.3% of points within ±20°. **PASS** (`R10_YIELD_INTEGRITY.json`).

## 4. Covariates (R4 covariate set; NaN native)
- **Terrain:** GLO-30, all cells.
- **S2 pre-application:** none valid in 2018-03-01 to 04-15 (`S2_PRE_STATUS.json`), so the column is NaN.
- **Landsat pre-application:** 2 clear dates (2018-03-26, 04-11), covering 63 / 111 core cells (`LS_henrys_2018.csv`).
- **Fallow-season (2017) peak NDVI:** 13 Landsat + 4 S2 dates, 111 / 111 cells.
- **Previous-crop yield (2016):** 194 / 194 cells.

## 5. Feasibility and power (outcome-free; `POWER.json`)
Core: N 111, n_cal 77, fold 38. Atom counts: 0: 6; 17.8: 24; 42.9: 26; 75.2 (a_std): 25; 88.2: 30.

P(prescribe a full fold-size group) at ε 0.20 = Σ_k P(k) P(F ≤ ⌊ε(k+1) − 1⌋ | k), with k ~ Hyp(N, n_d, M) and F | k ~ Hyp(M, rM, k):

| atom | r = 0 | r = ε/2 | half-fold group, r = ε/2 |
|---|---|---|---|
| 17.8 | 0.99 | 0.56 | 0.34 |
| 42.9 | 1.00 | 0.59 | 0.37 |

Missing yields will reduce N by an amount unknown before extraction. Under the strict unsnapped sensitivity (N 82, fold 28), the r = ε/2 values are 0.49 / 0.43.

## 6. Order of operations before any henrys 2018 outcome is read
1. Freeze A12, citing this statement, including the order-handling rule for the learner (see the E follow-up).
2. Log the extraction GO.
3. Extract the outcomes with the amended R5 interior (primary) and the 5 m-axis sensitivity.
4. Report the missing count per atom; apply the R5 worst case if more than 5% of cells are missing.

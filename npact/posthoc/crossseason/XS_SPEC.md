# XS_SPEC v1: cross-season calibration of N-PACT on henrys 2018 (pre-registered, post hoc, exploratory)

Frozen BEFORE any henrys 2018 yield is read by any code of this analysis. The sha256 of this file is recorded in
`Updates\UPDATES_FREEZE_LOG.md` before stage 1 runs. Rows of that log are never edited; any change to this specification is
a new file (XS_SPEC v2) with a new log row, written before the affected computation.

## 0. Status, honesty statement and commitment

- **The result is reported whatever it shows; this is post hoc, exploratory, and does not replace the confirmatory verdict.**
  The confirmatory henrys 2018 verdict stays as published: lambda-hat = infinity, nothing prescribed, cross-fit label
  INCONCLUSIVE (nothing prescribed) at eps = 0.20; eps = 0.10 infeasible by the candidate check.
- **This analysis is not blind.** The henrys 2018 yields (`H18_OUT_112.csv`) were read in the confirmatory analysis
  (2026-11-12) and the team has seen aggregate results derived from them (labels, group counts, one observed failure in
  the confirmatory all-CAL 42.9 group). Pre-registration therefore fixes every analysis choice; it cannot remove the
  team's prior knowledge.
- **Selection disclosure.** This analysis was chosen because an outcome-free probe (`Updates\A_probes\probe_transport.py`,
  sha256 bad3244a..., which read no henrys 2018 yield) found it feasible. The probe tried **two rate encodings** for the
  henrys 2016 -> 2018 pair: relative to the standard rate (groups (42.9 lb/ac; D = 13, k = 5), count-only bound 0.167,
  design probability 0.351 at eps = 0.20) and absolute kg N/ha / 100 (groups (42.9; 8, 1), bound 0.500, probability
  0.084). The probe used P = 16 orders and all lower atoms as candidates. Both differ from this specification (P = 64,
  candidates {17.8, 42.9}), so the groups of stage 1 may differ from the probe's; they are reported as they come.
  The relative encoding is chosen because it is the production convention (`H18_DESIGN.json`, "rate_feature";
  `v3_a12_h18.py`), not because of its probe bound. The absolute encoding is not run.

## 1. Inputs (sha256-pinned; asserted by the scripts)

| Role | File | sha256 |
|---|---|---|
| region (112 cells, base block excluded) | `PROJ_v2_dev\shared\fixtures\v4_real\H18_REGION_112.csv` | 27208621cdf58cc2c41aaa0141f2d5f0bdcd80cba9dafcaeebbc92e1c4e574a6 |
| 2018 pre-treatment covariates (R4SET9) | `...\v4_real\H18_COV_R4SET9.csv` | 4b2bba3d92c77731005e7a64dc7bd00731f95ccdeffa17e60f029ee6240a7fcc |
| DEV pool covariates (369 cells) | `...\v4_real\TRAIN_POOL_DEV_R4SET9.csv` | 3c701f27d1686f44e02bf9232205013afccc04dff37fd8a6db7e1f821cb40379 |
| DEV pool yields | `...\v4_real\TRAIN_POOL_DEV_YIELD.csv` | f51aead10b187e50e871f8ec8ea1e07de06893fe29b41081ffb2fad1c1439401 |
| henrys 2016 cells, rates, A3 core, yields, covariates | `shared\fixtures\r6\y4_source\` (manifest `Y4_SOURCE_MANIFEST.json`) | f0c14a02b2a43fe54ffc90a77a1916650f4136e4416ead4b78a6148c9bde8feb (each file sha-asserted against it by `r6_y4_placebo_v3.src`) |
| original split (self-check only) | `06_evaluation\v3\runs\a12\henrys2018_prep\H18_SPLIT_112.csv` | 78f23878f338517dae7573e32201fc1a865a0fa71098c212df1ff900ee35ecd2 |
| **2018 outcomes (stage 2 only)** | `...\henrys2018_prep\H18_OUT_112.csv` (the confirmatory primary extraction; manifest: 0 missing) | b152cbd67d16c9289a3083f486fb896b82b0f09a37d04b9cf095666c9f4e908d |
| production verdict (self-check target) | `...\henrys2018_prep\H18_VERDICT.json` | 37fb255b9f4407f45d6568ec111dfda4833bf7c6f17484585c20ca3015fc2ca9 |

Production code imported read-only (sha256): `v3_core.py` 8d22507c958a599a0308f2683537b5b531c311381c64781dacb76e8ae301531a;
`v3_a12_symm.py` 7a3b0834d9c3d6d97bfe4964ef8e9d37c50e1556ac9f9ec248b0097a79d775ac; `v3_a12_h18.py`
e3aa2a8861d7deea00d9d6e4eb060490296b97506fa50eb481cf72a1adcf3696 (= code_sha256 in H18_VERDICT.json); `v3_realdata.py`
11602eb1ceca6d107e8d2e04483282f16443754dc72d06a723655785cc35dea6; `v3_a12_split.py`
b8dfa2efb2c005ed6cc2a3e6b2e3b2ab54366c31c0369baf76b13ac46b9f6835; `v3_a12_endpoints.py`
fab503abc0447da857e4eea8aca4e77156bfaf512c64717f270457b091df9310; `r6\r6_y4_placebo_v3.py`
e7df54c34cc2b049cd8aa683c8bddae387706a1b321435a66691e7a19275aef0 (used only for the henrys 2016 population and the
R4SET9 builder; its henrys 2018 population function is never called).

## 2. Training set (no henrys 2018 data)

- **henrys 2016**: the A3 design-stable core (the paper's henrys 2016 analysis region), keepF2 cells with a non-missing
  yield (`r6_y4_placebo_v3.population("henrys_2016", "B")`; expected 150 cells), at their recorded rate. Covariates from
  the R4SET9 builder `r6_y4_placebo_v3.build_r4set9` (identity-tested against the exports). Rate feature
  rate_std = atom_native / 188.7 (the 2016 standard atom; = 86.8 lb N/ac).
- **DEV pool**: all 369 cells of `TRAIN_POOL_DEV_R4SET9.csv` (sec1west 2016: 115, sec1east 2017: 121, sec1west 2019: 68,
  sec35middle 2018: 65) with their own yields and their own rate_std, exactly as production.
- Row order: henrys 2016 rows in population order, then the pool in file order.
- Nothing from henrys 2018 enters training (no cell, no yield, no split). The 2018 R4SET9 covariates (pre-treatment,
  including `prev_yield_median`, a pre-2018 layer) are used only as prediction inputs.
- No alternative training region for henrys 2016 (e.g. all 466 valid cells) is run.

## 3. Covariates and rate encoding

- The frozen R4SET9 set: [rate_std, elev_m, slope_deg, northness, eastness, ndvi_pre_median, ls_ndvi_pre_median,
  prevseason_peak_ndvi, prev_yield_median].
- Rate encoding: **relative to the standard rate** (rate_std), the production convention. Prediction grid for 2018:
  {0, 17.8, 42.9, 75.2, 88.2} / 75.2. (The probe also tried absolute kg N/ha; not run here.)

## 4. Learner (unchanged)

- `v3_a12_symm.SymQM` with the frozen `v3_core` HGB quantile settings (q 0.1 / 0.5 / 0.9; 300 trees; depth 4; lr 0.05;
  min leaf 5; monotone in rate; early stopping off; random_state 0); raw predictions averaged over orders, then sorted and
  passed through the monotone envelope.
- **P = 64 orders, as for real data. Ensemble 1** = `perms(9, 64, "V4-perm")` **decides. Ensemble 2** =
  `seed_of("V4-perm|j").permutation(9)`, j = 64..127 (as `v3_a12_h18.orders(…, 2)`), is reported for disagreement.
- Implementation: each order's three fits and raw predictions are computed in at most 6 worker processes
  (OMP/MKL threads = 1) and averaged in the frozen order with `np.mean` over the list, which is arithmetically identical
  to `SymQM.predict_grid`. The self-check (Section 9) validates this.

## 5. Target and prescription

- tau(u) = q50(u, 75.2) - delta, **delta = 0.05 x median(henrys 2016 training yields used)** (the field's own training
  yields; pool excluded, as production; no 2018 yield).
- `v3_core.prescribe(Q, grid, base = 75.2, delta, cand)`: d-hat = smallest candidate atom with q50 >= tau, else a_std;
  margin s = q10(u, d-hat) - tau.

## 6. Candidates

- Lower candidates **{17.8, 42.9}** (mask: 17.8, 42.9, 75.2, 88.2; 88.2 is never selected because a_std always qualifies).
- Basis: the frozen R6(c) check `v3_core.candidate_atoms`, evaluated as in production at the smaller cross-fit fold
  (n_fold = 52; Section 8), returns "restricted pi >= 0.1" = {17.8, 42.9} at both eps (design-only computation,
  `xs_design_peek.py`). At n = 112 the check would admit 0.0 at eps = 0.20; it is not used, so that the deployed map and
  the cross-fit share one candidate set. Stated as a choice, fixed here.

## 7. Calibration population, strata, design law

- **All 112 cells of H18_REGION_112** (the farmer's base block excluded, as production) are calibration cells. There is
  no 2018 training split.
- **One stratum.** Design law: the reconstructed complete randomization on the 112 cells with the realized counts
  {0: 6, 17.8: 24, 42.9: 26, 75.2: 25, 88.2: 31} (region tests in the paper: consistent with complete randomization).
- (P) holds because recommendations, margins and targets depend only on 2018 pre-treatment covariates and on henrys 2016 +
  DEV pool data; (F) is the reconstructed complete-randomization law given the counts.

## 8. Rule, levels and cross-fit

- **Rule (3) as frozen**: `v3_core.crc_fixedcount(s, d, A, Y_fail, tau, sel = all 112, strata = None, base, eps)`.
  **eps = 0.20 primary, eps = 0.10 secondary.** Deployed prescription: a cell is cut iff d-hat != a_std and s >= lambda-hat.
- **Cross-fit (secondary verdict, as the paper)**: two folds of the 112 cells by the frozen `v3_a12_split` fold hash
  (tag V4-fold, key henrys_2018; train_frac 0): fold a = 52 cells, fold b = 60 (for the 74 confirmatory CAL cells these
  are their production folds). lambda from one fold is applied to the other; `v3_a12_h18.verdict_from` (exact
  hypergeometric inversion, one-sided tails at alpha_v / (2K), alpha_v = 0.025 per fold; hi failure-imputed, lo
  success-imputed; mean of the two folds); labels as the paper (certified / FAIL / INCONCLUSIVE / not certified, with
  "vacuous (nothing prescribed)" or "+ nothing prescribed" when no evaluated cell is prescribed). "Certified" is claimed only
  if ensembles 1 and 2 agree on the label (production rule).
- Missing yields as in the paper: a missing yield of a cell observed at its recommended rate is a failure in rule (3), in
  the upper bound and the point estimate, and a success in the lower bound. henrys 2016 training cells without yield are
  dropped (their missingness is fixed before 2018).

## 9. Stages (order fixed)

0. This file; its sha256 appended to the freeze log.
1. **Outcome-free stage** (`xs_stage1.py`; a Python audit hook refuses to open any path containing `H18_OUT`, `OUT_henrys_2018`,
   `H18_VERDICT`, `H18_CELLS` or `H18_COUNTS`): fit both ensembles; tau, d-hat, s for all 112 cells; groups on all 112
   (rate, D, k, u); count-only bound sum (u/U)/(k+1) and feasibility at each eps; exact design probability, under
   complete randomization given the groups, that a zero-failure cut is feasible; the same groups and bounds per fold.
   Outputs `XS_STAGE1.json`, `XS_STAGE1_Q.npz`, `XS_STAGE1_CELLS.csv`; their sha256 logged before stage 2.
2. **Self-check** (`xs_selfcheck.py`, reads 2018 yields): the same learner code on the original split (H18_SPLIT_112:
   38 TRAIN, 74 CAL, folds 34 / 40), training = TRAIN cells + pool, delta = 5% of the median TRAIN yield, production
   candidates. PASS iff, for both ensembles, deployed and fold lambdas are infinite (nothing prescribed), recommended share
   of CAL = 27/74, U_per_fold = [10, 12], cells_per_fold = [2, 1], delta, hi, lo and point equal H18_VERDICT.json (to
   1e-9), and the label is INCONCLUSIVE. A failure is reported and diagnosed; stage 3 is still run and reported.
3. **Outcome stage** (`xs_stage2.py`): loads the stage-1 predictions (sha-asserted), reads H18_OUT_112.csv, applies rule
   (3) and the cross-fit.

## 10. What is estimated and claimed (exhaustive; nothing else is computed on 2018 yields under this spec)

With all 112 cells used for calibration there is no held-out fold for the deployed map. Reported:

(a) **Deployed prescription**: lambda-hat; which cells are cut (cell list in CSV), by rate; how many are eligible
    (recommended a lower rate, not observed at it) and how many are observed at their recommendation.
(b) **Realized share R on the eligible cells: UNOBSERVABLE.** Eligible cells did not receive their recommended rate, so
    R cannot be computed; it is reported as not computable. No interval for R at the full-sample lambda-hat is reported.
(c) **Observed failures**: per group and pooled, among calibration cells observed at their recommended rate (A = d-hat):
    S = # with Y < tau (missing = failure), S / k, overall and among those with s >= lambda-hat.
(d) **Guarantee statement**: if lambda-hat < infinity, "R_cert <= eps under (P) and (F), conditionally on the training
    information (henrys 2016 + DEV pool, which involve no 2018 data) and on the 2018 rate counts (Theorem 1)"; if
    lambda-hat = infinity, nothing is prescribed and the statement is vacuous.
(e) **Cross-fit verdict** (secondary): label, hi, lo, point, per-fold U and K, fold lambdas, both ensembles.
(f) **N saved**: mean over the 112 cells of (75.2 - d-hat) x 1{cut}, lb/ac as recorded, in kg N/ha under the lb N/ac
    reading (x 1.12085) and the lb urea/ac reading (x 0.46 x 1.12085); also N_saved_cert (eligible cut cells only,
    denominator 112).
(g) Descriptives: ensemble-2 deployed prescription and its agreement with ensemble 1; standard-rate shortfall share
    (cells with A = a_std and Y < tau) and median(Y - tau) by assigned rate (target-bias diagnostic, paper Sec. IV-B).

## 11. Interpretation fixed in advance

- The guarantee is conditional on (P) and on (F) holding for the reconstructed 2018 design (complete randomization in
  the 112-cell region). It is an expectation over assignments, not a high-probability bound and not a per-location
  guarantee.
- No transport across seasons is involved in the guarantee: the learner comes from 2016 (and other fields), but the
  calibration uses 2018 cells, and Theorem 1 holds conditionally on training data that do not involve 2018. It says
  nothing about 2019 or later seasons.
- The 2018 season is past: the deployed map is a retrospective statement of which cells rule (3) would have certified a
  cut for, and the guarantee concerns the design-expected failure share among the eligible 2018 cells.
- The cross-fit check concerns the realized share at the other fold's threshold, which no theorem bounds; with about
  half the cells per fold it is expected to have weaker feasibility than the full-sample rule.

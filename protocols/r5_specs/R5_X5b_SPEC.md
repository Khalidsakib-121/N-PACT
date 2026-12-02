# R5 exploratory spec X5(b): a contrasting learner (validity is learner-free; efficiency is not)

Developer, R5. Post hoc, exploratory; frozen when logged. Inherits every common rule of R5_X2_X3_X5a_SPEC.md v2 (a4d647b2):
rep-bootstrap construction, integer recovery, null conventions, wording, CertiN composite (V3-CRC on D1-D4, V3-CRC-D5cert on
D5), stage H1_cheap, lambda_hat encoding. Can never change a confirmatory label.

## Learner "LinQM" (fixed now; no tuning on any rep)

- Features, standardized with TRAIN means and sds: [z_r, z_r^2, z_x (the frozen R4SET9 covariates of the world's arm, rate
  excluded)], additive, plus an intercept. No interactions.
- Fit: sklearn 1.7.2 `QuantileRegressor(quantile=q, alpha=0.05*sd(y_TRAIN), fit_intercept=True, solver="highs")` for q in
  v3_core.QUANTILES = (0.1, 0.5, 0.9).
- Prediction at every design rate, then the SAME post-processing as SymQM.predict_grid (sort the three quantiles; running max
  along rates). Installed by an in-memory swap of v3_analysis.fit with comparators=None; no frozen module is edited.
- Rationale (recorded before any run): opposite inductive bias to boosted trees (global, parametric, low capacity);
  deterministic; installed libraries only. Chosen on DEV rep 7 for well-posedness only (Evaluation E-b smokes e4889528 /
  efffcd31); no endpoint was computed.

## Worlds and endpoints

- All 60 H1 configs x reps 1000-1499 (30,000 worlds), the confirmatory arm and rho of each config, both eps; paired with the
  stored HGB CertiN rows of the identical worlds (stage H1_cheap).
- Step 0 (world identity): for 1 rep per config (rep 1000; 60 worlds) the rebuilt world's frozen-HGB task must reproduce ALL stored
  rows of that task by canonical row hash (X5(a) construction). Any mismatch is a STOP before any LinQM number. The X5(a) step 0
  on 800 further worlds is cited alongside.
- Per config and eps, for LinQM-CertiN: validity by the A12 section 8 rule (validity_hi <= eps + 0.01, same estimator and
  interval as A12), E1, E2, E5, E6, E7, E9 (true_n_saved_cal primary) exactly as in X2; paired differences LinQM - HGB in E1,
  E2 and E9 with the rep-bootstrap (whole reps).
- sec1west_2019 is reported as its own stratum, flagged "fewer TRAIN cells than LinQM parameters for some worlds; the median fit
  can interpolate"; pooled summaries are given with and without it.
- Wording fixed now: validity of CertiN does not depend on the learner (Theorem 1 holds for any pre-calibration score); this
  analysis shows how efficiency (non-empty maps, N saved) depends on the learner. A LinQM validity failure would be reported
  as a finding against the implementation, not explained away.

## Builds

Evaluation computes; the Oracle recomputes every number that enters the main text from an exported raw-row extract of the
LinQM rows (same acceptance as X2). Outputs to 06_evaluation/r5/runs/x5b/, to the Developer only.

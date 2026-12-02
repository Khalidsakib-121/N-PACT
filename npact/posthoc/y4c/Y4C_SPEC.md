# Y4C: conditional (nested) completion of the Y4 real-yield sharp-null placebo, with a discriminating harm table

Written 2026-11-29 (UTC), before any Y4C unit is run. **Post hoc, exploratory. Results are reported whatever they show.**
Every potential-outcome table is ARTIFICIAL; the assignment laws are DECLARED and are never claimed to be the original trial
law. The henrys 2018 confirmatory verdict and every confirmatory label are unchanged. This document does not edit any
project file; it re-uses the frozen Y4 components read-only.

## 0. What has been seen before this spec

- The original Y4 summary `06_evaluation/r6/runs/y4_summary/Y4_SUMMARY.json` (sha256 a30a30d8...) for U1-U7, and the
  diagnosis in `Updates/A_real_data_validation_feasibility.md` (NC-i non-discriminating in U2 / U4 because cut cells sit a
  median +20.7 bu/ac above tau, against a planted harm 2*delta0 of about 6.6 bu/ac).
- One outcome-free timing probe (2026-11-29 ~12:35Z): a P = 16 SymQM fit on the DEV pool only, 6 processes in parallel,
  took 76-84 s per fit under the current shared CPU load (about 4x the unloaded 20 s). No placebo endpoint was computed.
- No Y4C endpoint exists. The new table (T1tau) has never been computed.

## 1. Frozen components re-used unchanged (imported, never edited; sha256 asserted at start)

| file (PROJ_v2_dev) | sha256 prefix |
|---|---|
| 06_evaluation/r6/r6_y4_placebo_v3.py (populations, R4SET9 builder, split, `k_rule`, `feasibility`, `draw_assignment`, `tables`, `fit_predict`, `get_pop`, `src`) | e7df54c3 |
| 06_evaluation/r6/r6_y4_rules.py (`certin_map` R3 / NOPLUS1 / UNCERT, `realized`) | c1660c7a |
| 06_evaluation/v3/v3_core.py (`prescribe`, `crc_fixedcount`, DELTA_FRAC) | 8d22507c |
| 06_evaluation/v3/v3_a12_symm.py (SymQM, perms) | 7a3b0834 |
| 06_evaluation/v3/v3_a12_split.py | b8dfa2ef |
| shared/protocols/r6_specs/Y4_SPEC_FILLED_v1.md | c258fefe |
| shared/fixtures/r6/y4_source/Y4_SOURCE_MANIFEST.json (every source file sha-asserted against it) | f0c14a02 |

Populations, regions, arms {a_std, d_L}, candidates, R4SET9 covariates, the DEV pool (own field-year removed), the hash
split, the learner (SymQM, P = 16 = the first 16 of perms(9, 64, 'V4-perm'); DEVIATION from the frozen P = 64, as in Y4),
delta = 5% of the median drawn TRAIN yield under the table, tau / d-hat / g from `v3_core.prescribe`, rule (3) =
`crc_fixedcount` with the law's strata, and the per-draw endpoints are exactly those of Y4 (spec Sec. 1-4, 6).

## 2. Scheme (the change): conditional on the training information

For each unit and each training draw b = 0..B-1:

1. **Training draw.** A^(b) = `draw_assignment(P, law, rng)` with the ORIGINAL Y4 stream
   `R6|Y4|<field>|<pop>|<law>|<b>`. Only A^(b) on TRAIN is the training draw. (So the training draw, the T0 / T1 fits and
   tau, d-hat, g of training draw b are identical to those of original Y4 draw t = b.)
2. **One fit per table** (P = 16): T0, and T1. T1tau (Sec. 3) shares the T1 fit (its TRAIN cells are T1's). tau, d-hat, g
   are then FIXED for this b.
3. **Calibration redraws m = 0..M-1, no refit.** m = 0 uses the CAL part of A^(b) (= original Y4 draw t = b). m >= 1 redraws
   ONLY the CAL assignment under the same declared fixed-count law, TRAIN held at A^(b):
   - L1: one permutation of the CAL indices, the first k_C get d_L (k_C = `k_rule(n_C)`).
   - L2: per elevation tercile s = 0, 1, 2 in that order, a permutation of the CAL indices of s, the first
     `k_rule(n_C,s)` get d_L.
   - Stream: `numpy.random.default_rng(SeedSequence(int.from_bytes(sha256('Y4C|<field>|<pop>|<law>|<b>|cal')[:16], 'little')))`,
     consumed sequentially for m = 1..M-1.
4. Per redraw, for every table x feasible eps x rule: the Y4 endpoints (R = n_short_cut/u+, 0 if u+ = 0; u+, n_cut_U,
   n_short_cut, n_std_short_cut, non-empty, prescribed share, deferral share, nominal saving, lambda-hat).

The mean over m given b estimates the theorem's conditional estimand R_cert(b) = E[R | training information, counts]
(Theorem 1 applies: the fit uses TRAIN only, so (P) holds, and the CAL law is fixed-count and independent of TRAIN).
The mean over b of R_cert(b) estimates the same unconditional quantity as the original Y4 R-bar.

**Draw counts (fixed now, chosen from the timing probe only):** B = 12 training draws per unit; M = 4,000 calibration
draws per training draw (48,000 redraws per unit). Projected wall at 6 workers and 80 s per fit: 19 units x (12 x 2 + 4)
fits = 532 fits, about 2.0-2.3 h. **Workers: 6.** **Wall: 3 h** from the main launch; units are submitted in the fixed order
and, as in Y4 amendment 2, a unit not complete at the wall is reported "not run (budget)" with its completed-b count only,
and is never summarized.

## 3. Units and tables

**Units: all 19, in the original fixed order:** U1 henrys_2018 B L1, U2 henrys_2018 A L1, U3 henrys_2018 B L2,
U4 henrys_2018 A L2, U5 sec1east_2019 B L1, U6 henrys_2016 B L1, U7 sec1east_2017 B L1, U8 sec1west_2016 B L1,
U9 sec1west_2019 B L1, U10 sec35middle_2018 B L1, U11 sec35middle_2016 B L1, U12 sec1east_2019 A L1, R1 sec1east_2019 B L2,
R2 sec1west_2016 A L1, R3 sec1west_2019 A L1, R4 sec1east_2017 A L1, R5 sec35middle_2018 A L1, R6 sec35middle_2016 A L1,
R7 henrys_2016 A L1. eps in {0.10, 0.20}; feasibility per eps by the Y4 outcome-free rule (`feasibility`); an infeasible
(unit, eps) is reported as such and not evaluated.

**Tables (ARTIFICIAL):**
- **T0, no effect (sharp null):** Y(d_L) = Y(a_std) = Y_obs. (Y4 T0, unchanged.)
- **T1, harm (original):** Y(d_L) = Y_obs - Delta, Y(a_std) = Y_obs, Delta = 2 delta0, delta0 = 5% of the population median
  Y_obs. (Y4 T1, unchanged; kept.)
- **T1tau, harm below target (NEW, declared here):** TRAIN cells exactly as T1 (so the T1 fit, tau, d-hat and g are used).
  Every CAL cell: Y(d_L) = min(Y_obs - Delta, tau_i - eta), eta = 1 bu/ac, with tau_i the fixed target of training draw b;
  Y(a_std) = Y_obs. Hence every CAL cell cut to d_L falls below tau: the uncertified rule must breach whenever it cuts an
  unobserved cell, and rule (3) must still hold. The table depends on the training information only, so Theorem 1 applies
  conditionally on b.

## 4. Rules and negative controls

- **CertiN / N-PACT, rule (3)** (`certin_map('R3')`), on T0, T1, T1tau, every redraw.
- **NC-i, uncertified** (`'UNCERT'`: cut every CAL cell recommended d_L, same fit), on T1 and T1tau, every redraw.
- **NC-ii, planted leakage + no +1** (as Y4): refit on TRAIN + CAL cells at their assigned arm (breaks (P)), then rule (3)
  without +1 (`'NOPLUS1'`). Because it needs a refit per draw, it is run on T1 only, for b < 4 and m = 0 only (4 draws per
  unit; = original Y4 NC-ii draws t = 0..3).
- **NC-iii, no +1 without leakage** (`'NOPLUS1'` on the fixed fit), on T0, T1 and T1tau, every redraw. DESCRIPTIVE ONLY (no
  required outcome): without leakage, dropping the +1 raises E[R] by at most about 1/(k+1), which the 0.01 slack cannot
  reliably detect.

## 5. Statistics and pass rules (per unit x table x eps x rule)

- R-bar_b = mean over the M redraws of training draw b; sd_b its sd; **U95_b = R-bar_b + 1.645 sd_b / sqrt(M).**
- Pooled R-bar = mean over b of R-bar_b (= mean over all B x M redraws). Clustered by training draw:
  **U95_pool = R-bar + t_{0.95, B-1} sd(R-bar_b) / sqrt(B)**, and L95_pool = R-bar - t_{0.95, B-1} sd(R-bar_b) / sqrt(B).
  (NC-ii: its 4 draws, each its own cluster, same formula with t_{0.95, 3}.)
- **Conditional PASS (PRIMARY for CertiN; the theorem's estimand):** U95_b <= eps + 0.01 for every b = 0..B-1.
- **Pooled PASS (as in the original):** U95_pool <= eps + 0.01.
- **N-PACT holds in a (unit, table, eps)** iff it passes BOTH. Also reported: P(non-empty) (pooled, Wilson 95%), mean
  prescribed and deferral shares, mean nominal saving (policy output), pooled shortfall share among cuts, the number of b with
  U95_b > eps + 0.01, max_b R-bar_b, and the label "nearly all-empty: weak evidence" if P(non-empty) < 0.05.
- **A negative control FAILS** in a (unit, table, eps) iff U95_pool > eps + 0.01 (the complement of the original pass rule).
  Also reported: whether L95_pool > eps ("clear breach") and the number of b with R-bar_b > eps + 0.01.

## 6. Required outcomes and the discrimination criterion

- **Validity:** CertiN must hold (Sec. 5) in every feasible (unit, eps) under T0, T1 and T1tau. Any failure is reported as a
  failure (no re-run, no re-definition).
- **NC-i on T1tau (the new discriminating test):** must FAIL in every feasible (unit, eps) in which it is evaluable.
  Evaluable = u+ > 0 (the learner recommends d_L for at least one unobserved CAL cell) in >= 5% of the B x M redraws. A
  (unit, eps) where NC-i is evaluable and does not fail is NON-DISCRIMINATING. Non-evaluable cases are listed.
- **NC-i on T1 (original table):** the original requirement (must FAIL in every feasible unit) is evaluated and reported; its
  non-discriminating cases are listed (expected, per the diagnosis, in standard-rate units).
- **NC-ii (T1):** must FAIL in >= 1 feasible (unit, eps) per field-year (original requirement).
- **Discrimination criterion met** iff (i) NC-i on T1tau fails in every evaluable feasible (unit, eps), with at least one
  evaluable case per field-year that has a feasible unit, AND (ii) NC-ii fails in >= 1 unit per field-year, AND (iii) CertiN
  holds on T1tau in every feasible (unit, eps).

## 7. Cross-check against the completed original units U1-U7

Original rows: the three `06_evaluation/r6/runs/y4/Y4_DRAWS_part*.jsonl.gz` (sha256 e8673a1c..., d678886d..., 58e9941a...),
read with the Y4 tolerant reader logic (complete lines only; a draw counts only with its `_draw_done` line).
- **(a) Exact implementation tie.** For U1-U7 and every b < B, the Y4C m = 0 rows must equal the original Y4 rows of draw
  t = b for CertiN (T0, T1), NC-i (T1) and, for b < 4, NC-ii (T1): R, u_plus, n_cut_U, n_short_cut, nonempty,
  prescribed_share, lambda_hat (floats to 1e-12; integers and booleans exactly). Any mismatch is an implementation defect,
  reported.
- **(b) Statistical consistency (the self-check).** For U1-U7 x {T0, T1} x feasible eps x {CertiN, NC-i (T1)}:
  z = (R-bar_Y4C - R-bar_orig) / sqrt(SE_Y4C^2 + SE_orig^2), with R-bar_orig over the original draws t = B..1999 only
  (independent of the Y4C draws; SE_orig = sd / sqrt(N)) and SE_Y4C = sd(R-bar_b)/sqrt(B). Consistent iff |z| <= 3 for every
  comparison; the count with |z| > 1.96 is reported. A violation is reported and explained, not hidden.

## 8. Secondary analyses (do not enter any verdict)

- **64-order agreement (U1 only),** run after the 19 units only if the elapsed wall then is <= 2.6 h: for b = 0..3, refit
  T0 and T1 at P = 64 (all 64 frozen orders) and re-use the SAME M calibration redraws. Reported: the share of CAL cells with
  identical d-hat; per eps the share of redraws with an identical CertiN prescribed CAL set (T0, as in Y4); R-bar_b and
  U95_b at P = 64 against P = 16, for T0, T1 and T1tau.
- Per unit: median(Y_obs - tau) over CAL cells recommended d_L (T1 fit), mean over b (diagnostic of the target level).

## 9. Smoke test (before the main run)

U1, b in {0, 1}, M = 200, all tables and rules, NC-ii at b = 0, written to `runs/y4c/smoke/`. Purpose: errors, timing, and
the Sec. 7(a) exact tie on those two draws. It is not part of the analysis. If the smoke timing projects more than 2.75 h
for the 19 units, B is reduced to 8 (decided on timing only, logged in the freeze log before the main run); otherwise
B = 12.

## 10. Outputs and guardrails

Outputs in `Updates/runs/y4c/` only: the runner and summary scripts, per-(unit, b) aggregate rows (JSONL.gz), m = 0 rows,
launch log, summary JSON, and `Updates/F_placebo_completion_results.md`. The runner's and summarizer's sha256 are appended to
`Updates/UPDATES_FREEZE_LOG.md` before the main run.

Guardrails printed with every result: a pass does not validate real treatment effects, the reconstructed historical
design, or cross-year deployment; the tables and laws are artificial; savings are policy outputs; P = 16 orders, not 64;
the scheme is a post hoc amendment (conditional re-draws without refit) and its new table T1tau was declared after the
original Y4 results and the NC-i diagnosis were seen; **post hoc, exploratory; results reported whatever they show.**

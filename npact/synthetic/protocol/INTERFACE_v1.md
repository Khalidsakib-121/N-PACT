# N-PACT synthetic validation: file interface v1 (runner -> scorers)

Purpose: the runner applies the released, unchanged N-PACT code to OBSERVED trial data only and writes its decisions.
Scorers then join the decisions with the hidden potential yields. The runner process never opens a truth file.

Rates: index 0..4 = 20.4, 40, 60, 80, 97.3 kg N/ha. Index 4 is the standard rate (a_std). One stratum per field
("whole_field"), design D2: a uniform permutation of equal counts over the five rates; the training/calibration split is
independent of the assignment.

## 1. Runner input (observed table; one row per cell)
`field_year, design_cell_id, split (training|calibration), assigned_n_kg_ha, standard_n_kg_ha, observed_yield_t_ha` and the
eight pre-treatment covariates listed in `FEATURE_ALLOWLIST.json` (`pre_treatment_covariates`). No other column is a model input.

## 2. Runner output A: `DECISIONS.csv` (one row per cell, all fields)
| column | meaning |
|---|---|
| field_year, design_cell_id, split | as in the input |
| a_index | assigned rate index (0..4) |
| d_index | recommended rate index d-hat(u); 4 means "no lower rate recommended" |
| tau | yield target tau(u) = q_med(u, a_std) - delta, t/ha |
| margin | g(u) = q_lo(u, d-hat) - tau; the text `-inf` when d_index = 4 |
| lam_e10, lam_e20 | the field's threshold lambda-hat at eps = 0.10 and 0.20 (repeated on every row; `inf` = defer all) |
| presc_e10, presc_e20 | 1 if d_index != 4 and margin >= lambda-hat, else 0 (all cells, training cells included) |

## 3. Runner output B: `FIELDS.csv` (one row per field)
`field_year, n, n_train, n_cal, delta, backend, n_orders, lam_e10, lam_e20, n_recommended_cal (calibration cells with d_index != 4)`

## 4. Truth table (scorers only)
`EVALUATOR_ONLY_fixed_potential_outcomes.csv`: `field_year, design_cell_id, Y_potential_rate_0_t_ha ... Y_potential_rate_4_t_ha` (+ latent columns).

## 5. Quantities the scorers compute, per field and per eps (definitions follow the paper, Section III-B)
Let C = calibration cells. For a cell with d_index != 4 define fail_i = 1{ Y_i(d_i) < tau_i } using the potential yield at its recommended rate.
Groups D_d = { i in C : d_i = d }, d in {0,1,2,3}. For an assignment A of the calibration cells: O_d = { i in D_d : A_i = d },
k_d = |O_d|, u_d = |D_d| - k_d, u+ = sum_d u_d.

Rule (3): lambda-hat = the smallest lambda in Lambda with  sum_d (u_d / u+) * ( #{ i in O_d : margin_i >= lambda, fail_i = 1 } + 1 ) / (k_d + 1) <= eps,
Lambda = the distinct finite margins of the calibration cells with d_i != 4, in increasing order; if none qualifies (or u+ = 0), lambda-hat = +inf.
(Numerical tolerance on the comparison: `<= eps + 1e-12`, as in the released code.)

1. `lam_check`: lambda-hat recomputed from the realized assignment; must equal the runner's value.
2. `nonempty`: 1 if at least one calibration cell is prescribed (d_i != 4 and margin_i >= lambda-hat).
3. `share_cut_cal`: share of calibration cells prescribed.
4. `n_saved_cal`: mean over ALL calibration cells of (97.3 - prescribed rate), kg N/ha (deferred cells contribute 0).
5. `R_realized`: with the realized assignment, (1/u+) * #{ i in D_d \ O_d : margin_i >= lambda-hat, fail_i = 1 }, summed over d; 0 if u+ = 0.
6. `R_cert_mc`: the design expectation of R, conditional on the training information and on the calibration rate counts,
   estimated by M = 2000 re-draws of the calibration assignment (below); report mean, standard error (sd / sqrt(M)), and the share of draws with a non-empty map.
7. Truth-side context (not part of R_cert): among prescribed calibration cells, `mean_true_loss` = mean of Y_i(4) - Y_i(d_i) (t/ha) and
   `share_true_loss_gt_delta` = share with Y_i(4) - Y_i(d_i) > delta; `shortfall_at_std_cal` = share of calibration cells with Y_i(4) < tau_i;
   `oracle_saved_cal` = mean over calibration cells of 97.3 - (lowest rate a with Y_i(a) >= Y_i(4) - delta).

## 6. Re-draw of the calibration assignment (identical in every scorer, so results can be compared exactly)
Order the field's calibration cells by `design_cell_id` (ascending string order). Let a = their realized `a_index` vector in that order.
`rng = numpy.random.default_rng(int.from_bytes(hashlib.sha256((field_year + ":redraw:v1").encode()).digest()[:8], "big"))`.
For m = 1..M: `perm = rng.permutation(n_cal)`; the m-th assignment is `a[perm]` (so the rate counts among calibration cells are unchanged).
The trained model is NOT refitted: d_index, tau and margin stay fixed (the theorem conditions on the training information).
For each draw recompute lambda-hat by rule (3) and then R as in item 5.

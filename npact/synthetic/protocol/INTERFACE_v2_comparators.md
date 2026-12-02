# Interface v2 (Amendment 1, A1.2): the three risk-control alternatives

Unchanged from INTERFACE_v1: rates, the method's split, `DECISIONS.csv` (d_index, tau, margin per cell), the truth table, the
definition of fail_i, groups, the realized share R, and the re-draw procedure of section 6 (same seed formula, same draws).

Method codes: `IPWCRC` (inverse-probability-weighted conformal risk control), `IIDCRC` (i.i.d. conformal risk control), `LTTGREG`
(Learn-then-Test with regression adjustment). The released policy name behind each code is recorded in `CMP_META.json`.

## Runner output C: `DECISIONS_CMP.csv` (one row per cell, all fields)
`field_year, design_cell_id, split, a_index, d_index_cmp, tau, margin_cmp` and, for each method code M and eps tag e10 / e20,
`presc_M_e10, presc_M_e20` (1 = this cell is prescribed its recommended lower rate by method M's deployed map, else 0).
`d_index_cmp` is the recommended rate index that the comparators use (4 = none). If a comparator uses a different recommended
rate or margin than N-PACT, the runner adds `d_index_M`, `margin_M` columns for that method and says so in `CMP_META.json`.

## Runner output D: `FIELDS_CMP.csv` (one row per field x method x eps)
`field_year, method, eps, lam (inf = defer all), candidate_check_passed (1/0), n_presc_cal`

## Scores: `SCORES_CMP.csv` (one row per field x method x eps)
Columns as in `SCORES.csv` where they apply: `field_year, scenario, n, n_cal, method, eps, nonempty, share_cut_cal, n_saved_cal,
R_realized, u_plus, R_cert_mc, R_cert_mc_se, share_draws_nonempty, mean_true_loss, share_true_loss_gt_delta, oracle_saved_cal, delta`.
`R_realized`, `u_plus` and the re-draw estimate use the SAME risk quantity as for N-PACT (cells recommended a lower rate and not
observed at it; cut and short of tau), with the comparator's own prescription. In each re-draw the comparator's threshold is
recomputed by its released function from the re-drawn calibration assignment (trained model fixed).

## Clean-room scope
From `DECISIONS_CMP.csv` and the truth table alone: `nonempty, share_cut_cal, n_saved_cal, R_realized, u_plus, mean_true_loss,
share_true_loss_gt_delta`. The re-draw estimate only for methods whose threshold rule is fully stated in the paper or supplement
text (with pi = 0.2 for every rate, B = 5); otherwise marked "not recomputed".

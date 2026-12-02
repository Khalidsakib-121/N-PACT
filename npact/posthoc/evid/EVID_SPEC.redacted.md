# EVID_SPEC: paired savings of N-PACT rule (3) against the random budget rule, by outcome-free feasibility

Status: **post hoc and exploratory, not blind.** <redacted> item 4 (last sentence). No confirmatory result changes.

## 0. What was known when this specification was written (disclosure)
- The pooled result of Table S21 (eps = 0.20, candidate check off, 60 second-generator configurations, 500 replications
  each): rule (3) saved 4.83, the random budget rule 7.09 kg N/ha; difference 2.26 in favour of the budget rule.
- Rule (3) beat the budget rule (95% t interval) in 18 of the 24 configurations where it prescribed at all; all 24 are D1 or
  D2 configurations (ledger keys Y1-b0-e20-cmore, Y1-b0-e20-cpres). The grouping below is therefore expected to separate
  configurations in which rule (3) does well from those in which it cannot cut. This analysis describes where the pooled
  difference comes from. It is not a test, and it cannot support a claim that N-PACT is better in general.
- Not known to the analysis author at this point: the per-configuration savings, and the feasibility shares.

## 1. Inputs (read-only)
- `Y1_ROWS_part20261114T200520Z.jsonl.gz` sha256 f38b9269df2bf77e36eacbb87de7e807d233452f5e7b99c248f7f0ff7a13af75
  ('_arms' lines: 60 configurations x replications 1000-1499; arms B0r and CertiN-V3-CRC, level 0.2).
- `Y1_ARM_CELLS_part20261114T200520Z.csv.gz` sha256 afdf298133c9c3286bc5a8fe13defff59118ab30f155e01cacfef2f51e194756
  (per cell: config, rep, eps, stratum, d_rec, A_assigned, cal, in_U, ...). By the runner, stored for replications 1000-1049 only.
- `Y1_SUMMARY.json` sha256 b0b4953a9f2489aaf3eef3dd2d8429662fdd3ebce45e5599bede099cb5b97159 (reference values only).
- Estimator source: `r6_y1_summary.py` (26b13473...) and `v3_a12_infer.py` (ff81890a...).

## 2. Feasibility (outcome-free)
For one world (configuration, replication) at eps = 1/5, over the calibration cells (cal = 1) with d_rec != a_std:
groups = (stratum, d_rec); k = members with A_assigned = d_rec; u = members with A_assigned != d_rec; U = sum of u. The
zero-failure floor is F = sum over groups of (u/U)/(k+1), in exact fractions. World classes:
- FEASIBLE: U > 0 and F <= 1/5. INFEASIBLE: U > 0 and F > 1/5. EMPTY: U = 0 (no eligible cell).
The definition uses d_rec, stratum, assignment and the calibration flag only. It uses **no calibration yield**; d_rec depends
on training yields and covariates. The standard rate is not a stored column: a_std is the rate index for which `g` = -inf
(`v3_core.prescribe` sets s = -inf exactly when d = a_std). Only finiteness of g is used, never its value.
The columns q_*, Y_r*, fail_*, train_median are not used.

**Configuration-level share** p_c = (number of FEASIBLE worlds) / (number of stored worlds), from the 50 stored replications
(EMPTY counts as not feasible). Feasibility cannot be computed from the stored columns in replications 1050-1499, so p_c is an
estimate of the configuration's feasibility from its first 50 replications. It is reported as such and nothing is imputed.
If a configuration has no stored cells, it is reported as "not computable" and forms its own group.

## 3. Groups (fixed here, before any savings are computed)
A. Configuration groups by p_c: **C0** p_c = 0; **C1** 0 < p_c < 0.5; **C2** 0.5 <= p_c < 1; **C3** p_c = 1.
   (plus "not computable", if any). Also the two-way split p_c < 0.5 (C0 and C1) against p_c >= 0.5 (C2 and C3).
   Savings are taken over **all 500 replications** of the group's configurations.
B. World groups FEASIBLE / INFEASIBLE / EMPTY, on the stored worlds only (replications 1000-1049).
**Every group is reported, including empty groups and groups that favour the budget rule.** No group is merged or dropped
after the results are seen. No second grouping replaces this one.

## 4. Estimand and intervals (identical to Table S21)
- Savings: field `n_saved_U` of arms `CertiN-V3-CRC` (rule (3) on every design, including D5, where it has no proved bound)
  and `B0r`: kg N/ha saved on the prescribed eligible cells, averaged over all calibration cells. Empty maps count as 0.
- Paired difference per world: D = n_saved_U(rule (3)) - n_saved_U(B0r). **Positive favours N-PACT.** (Table S21 prints the
  opposite sign: row minus rule (3).)
- Estimator of Table S21: cluster = (geometry, replication), cluster mean over the group's worlds, mean of cluster means, 95% t
  interval with G - 1 degrees of freedom. Reported per group for rule (3), B0r and D. Within a group, configurations per geometry
  may be unequal, so this estimator gives geometries, not configurations, equal weight.
- Decomposition of the pooled difference: for each group, the contribution = (sum of D over the cluster's worlds in the group) /
  (number of worlds of that cluster in the analysis set), mean over all clusters, same t interval. Contributions add up exactly to
  the pooled difference.
- Also per group: number of configurations, by design D1-D5; share of worlds in which rule (3) prescribes (nonempty_cal); number of
  configurations in which the 95% t interval of D lies above 0 (N-PACT more), below 0 (budget more) or contains 0.
No p values, no multiplicity adjustment, no claims beyond description.

## 5. Checks (a failure is reported, and no result is used)
1. 60 configurations x 500 replications, no duplicates, no '_problem' line; input hashes as above.
2. The pooled values reproduce Table S21: 4.83, 7.09, difference 2.26 (and Y1_SUMMARY.json to 1e-9).
3. U from the stored cells equals the stored `u_plus` of both arms in every stored world.
4. In every INFEASIBLE or EMPTY stored world, rule (3) prescribes nothing among the eligible cells (theory; a check of the floor).
5. 18 of 24 is reproduced with the ledger's definition.
6. The headline numbers are recomputed by a second, separately written script that shares no code with the first
   (a computational cross-check, not a replication by a separate team).

## 6. Outputs
`EVID_BUDGET.json`, `EVID_BUDGET_GROUPS.csv`, `EVID_BUDGET_CONFIGS.csv`, `EVID_CHECK.json`; ledger keys U8-B-*.

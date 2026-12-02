# EVID_SPEC_T4: count-gated pooled rule on the stored second-generator worlds

Status: **post hoc and exploratory, not blind.** Triggered by a reviewer comment: the main text recommends the count-gated pooled
rule (Proposition S12a), but it was run on henrys 2018 only. No confirmatory result changes. No claim of validity rests on this run;
the proof does that. The run describes savings and checks the code against the bound.

## 0. What was known when this was written (disclosure)
- On the second generator, rule (4) (per group) saved more than rule (3) (pooled); this is printed in the paper.
- Task 2 results (EVID_BUDGET.json): pooled savings of rule (3) and the budget rule, and the share of feasible worlds by configuration.
- On henrys 2018 both gated versions give the same cut, and version (a) equals rule (4) there. Exact enumeration on synthetic
  fixtures found no exceedance by the gated rules.
- While inspecting file formats, single stored rows of rules (3) and (4) (one configuration, replication 1000) and one '_arms' line were seen.
- Not known: any result of a gated rule on these worlds. No script computing it existed.

## 1. Inputs (read-only) and feasibility of the analysis
- `Y1_ARM_CELLS_part20261114T200520Z.csv.gz` (afdf2981...): 60 configurations x replications 1000-1049 x eps 0.1, 0.2; one line per
  experimental cell: stratum, d_rec, A_assigned, cal, g, fail_d (potential yield at d_rec below tau), in_U, q_med_*, train_median, Y_r*.
- `Y1_ROWS_part20261114T200520Z.jsonl.gz` (f38b9269...): stored endpoints of rule (3) (arm CertiN-V3-CRC) and of the budget arms.
- `v3/runs/a12/v4ns/H1_cheap/rows_2516_1794537781.jsonl.gz`: stored rows of V3-CRC (rule (3), with lambda_hat) and V3-CRC-percell (rule (4)).
- Columns needed by every rule: g, cal, A_assigned, d_rec, stratum, fail at d_rec for observed members, eligible status. All are stored. g is
  stored at full precision. The standard rate is the rate index with g = -inf.
- fail_d is computed from the potential yield at d_rec. For observed members (A = d_rec) the rules use the observed yield. The two agree when
  the observed yield equals the own-rate potential yield (no interference, no missing yield). This is checked, not assumed (Section 5).
- **Limitation found before computing: no per-cell decision and no threshold of rule (4) is stored** (lambda_hat is null); only its
  aggregates are stored. For rule (3), lambda_hat is stored, which fixes every cell decision.

## 2. Rules (calibration cells with d_rec != a_std; groups = stratum x d_rec; k observed, u eligible, nf(lambda) = observed failures with g >= lambda)
Lambda = all distinct finite margins of these cells, and infinity. All comparisons with eps use exact fractions (1/10, 1/5). U = sum of u.
- **(3)** smallest lambda with sum over all groups of (u/U)(nf+1)/(k+1) <= eps; infinity if U = 0 or none qualifies.
- **(4)** per group: smallest lambda with (nf+1)/(k+1) <= eps; infinity if none.
- **Gate** K = {groups with k >= ceil(1/eps) - 1}, that is k >= 9 at eps 0.10 and k >= 4 at eps 0.20. Groups outside K defer.
- **(a)** rule (3) on K with weights u/U_K, U_K = sum of u over K; defer everything if U_K = 0.
- **(b)** sum over K of (u/U)(nf+1)/(k+1) <= eps; defer everything if U_K = 0.
A cell is cut if g >= its threshold. The gate is the one named in the main text and the proposition; no other gate is tried.
**The gate function receives only the counts (|D|, k, u) and eps.** Assertion: in every world, K computed again after all fail_d values are
replaced by 0, and again by 1, is identical; the function has no outcome argument.

## 3. Estimands (per world, then averaged; empty maps and U = 0 count as 0)
R = share of the U eligible cells that are cut and have fail_d = 1 (all groups in the denominator, also gated-out groups); N saved on
eligible cells in kg N/ha, sum of (a_std rate - d_rec rate) over cut eligible cells divided by the number of calibration cells (definition of
Table S21); P = the rule prescribes to at least one calibration cell. Paired differences: (a)-(3), (b)-(3), (a)-(4), (b)-(4), (4)-(3), (b)-(a),
for R, N and P.

## 4. Groups, intervals, reporting
- Groups: all 60 configurations; D1 and D2 (24); D3 and D4 (24); D5 (12), **reported separately as outside Theorem 1 and Proposition S12a**
  (empirical only). "All 60" includes D5 and is labelled so. The 48 D1-D4 configurations are also reported, because they are the covered ones.
- Intervals as in Table S21: cluster = (geometry, replication), mean of cluster means, 95% t interval. 50 replications only, so intervals are
  wider than those of Table S21.
- Per configuration (t interval over 50 replications): number with the upper limit of R above eps, and number with the lower limit above eps
  (called a breach), for every rule, level and group.
- Everything is reported whatever it shows: both levels, all four rules, all groups, results that favor rule (3) or (4) included.
- No p values, no multiplicity adjustment, no tuning of the gate.

## 5. Validation, completed before any gated result is computed
V1. World inputs are regenerated with the frozen generator and runner functions (no learner refit) for all 3,000 worlds; assignment,
    calibration flag, stratum and potential yields must equal the stored columns, and the observed yield must be finite and equal to the
    stored potential yield at the assigned rate. The rates in kg/ha are taken from here.
V2. d_rec, g and tau are recomputed from the stored q columns and train_median and must equal the stored d_rec and g; fail_d likewise; in_U likewise.
V3. Rule (3): my decisions against g >= stored lambda_hat, cell by cell, every world and level, calibration and other experimental cells.
V4. Rule (4): my decisions against the frozen function `crc_fixedcount_percell` run on the verified inputs, cell by cell; and every stored
    aggregate that a map determines (prescribed_share_all, n_saved_kg_ha_all, true_fail_unobs, true_fail_obs, true_prescribed_share_cal,
    true_n_saved_cal, n_saved_cert) must be reproduced. This is **not** a comparison with stored cell decisions, because none exist.
    The same aggregates are checked for rule (3).
The candidate check never applied to rules (3) and (4); their stored rows are the candidate-check-off decisions.
**Stop rule:** any mismatch stops the analysis. Because V4 differs from the instruction "reproduce the stored decisions cell by cell" for rule
(4), the gated stage does not start until the coordinator has accepted V4 or asked for a stronger check; the decision is logged in FREEZE_LOG.md.

## 6. After the gated stage
A second, separately written script that shares no code with the first recomputes the headline numbers (a computational cross-check, not a
replication by a separate team). Also checked: every cut of (a) is a cut of (b) (theory); no rule cuts outside K for (a) and (b).
Outputs: `EVID_T4.json`, `EVID_T4_GROUPS.csv`, `EVID_T4_CONFIGS.csv`, `EVID_T4_CHECK.json`; ledger keys U8-G-*.

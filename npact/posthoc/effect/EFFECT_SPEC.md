# EFFECT_SPEC v1: design-based average yield effect of the recommended cut (real henrys 2018) and two-rate vs five-rate at equal cut depth (plasmode)

Status: **post hoc, exploratory**. Written 2026-11-30 for the paper "N-PACT: Design-Based Risk Control for Learned Nitrogen
Prescriptions". Not externally registered. The sha256 of this file is appended to `Updates\UPDATES_FREEZE_LOG.md` BEFORE any
outcome used by these analyses is read by them. Any later change is a new version with a new log row.
**Results are reported whatever they show. Nothing is tuned after outcomes are seen.**

## 0. What was done before this freeze (outcome-free)

- Read the reports 00, A, C (Sec. 1), D, E and the code `xs_common.py`, `xs_stage2.py`, `xs_selfcheck.py`, `plasmode_lib.py`,
  `run_plasmode.py`, `PLASMODE_SPEC.md`.
- Schema peek of `PLASMODE_CELLS.jsonl.gz` / `PLASMODE_WORLDS.jsonl.gz`: key names of the first record only (no values read).
  Cell keys: world, cell_id, stratum, A, d, s, tau, Y_d, Y_std. World keys include ctx.delta and rules["R3|eps"].lam.
- `eff_design_peek.py` (stdout `eff_design_peek_stdout.txt`): loads only cell_id / role / A / d_hat of `H18_CELLS_E1.csv` and
  assigned_rate / dhat of `XS_STAGE1_CELLS.csv`; **no yield column loaded**. Arm counts found:
  - (a) production, CAL (74): group 42.9 lb/ac D = 26, assigned {0: 1, 17.8: 5, 42.9: 5, 75.2: 8, 88.2: 7}; stray group 17.8,
    D = 1 (assigned 75.2); recommended-standard group D = 47, assigned {0: 4, 17.8: 13, 42.9: 7, 75.2: 10, 88.2: 13}.
  - (b) cross-season XS, all 112, ensemble 1: group 42.9 D = 13, assigned {17.8: 3, 42.9: 5, 75.2: 3, 88.2: 2}; complement
    (recommended 75.2) D = 99, assigned {0: 6, 17.8: 21, 42.9: 21, 75.2: 22, 88.2: 29}. Ensemble 2: group 42.9 D = 12,
    assigned {17.8: 2, 42.9: 5, 75.2: 3, 88.2: 2}.
- Prior exposure (disclosed): the henrys 2018 yields were read by the confirmatory analysis (2026-11-12), by XS stage 2 and by
  the plasmode (as baselines). Group aggregates of failures vs τ are known (k = 5, one failure, in both 42.9 groups). The
  difference in means between arms within these groups has not, to my knowledge, been computed by anyone. This spec cannot
  remove prior knowledge; it fixes the analysis.

## 1. Estimand and the conditioning argument (Analysis 1)

Finite population of cells, potential yields Y_i(a) fixed, no interference between cells (SUTVA).
Let C be the calibration cells (production: the 74 CAL cells of the frozen hash split; XS: all 112 cells). A recommendation
group g ⊂ C is the set of calibration cells of one stratum whose recommended rate is the same lower rate d. Estimand:

  θ_g = (1/|g|) Σ_{i∈g} [Y_i(d) − Y_i(a_std)],  the average effect over g of cutting from a_std to d.

Why the difference in means is design-unbiased for θ_g:

1. The design is complete randomization (CR) of the field's 112 cells with fixed rate counts (reconstructed for henrys 2018;
   balance and join-count tests do not reject it; it is not a documented randomization).
2. The recommendations d̂_i are functions of (i) training data that contain no calibration outcome and (ii) pre-treatment
   covariates and cell ids. Production: learner fitted on the 38 TRAIN cells (their assignments and yields) plus the
   development pool; the hash split depends only on cell ids. XS: learner fitted on henrys 2016 plus the development pool, no
   2018 data. Hence, given the training information T, the partition of C into groups is fixed (non-random).
3. Under CR with fixed counts, conditional on T (production: conditional on the TRAIN cells' assignments), the assignment of C
   is uniform over all arrangements of the remaining counts (exchangeability). This holds conditionally on T because T is a
   function of the TRAIN assignment and of fixed potential outcomes only.
4. Condition further on the arm-count vector inside g, n_g = (n_g(a))_a. Every arrangement of C has equal probability, and the
   number of arrangements of C \ g that complete a given arrangement of g depends on the arrangement of g only through n_g.
   So, given n_g, the arrangement inside g is uniform: g is itself a completely randomized experiment with arms d, a_std and
   "other rates" and fixed counts. The cells of g assigned d and those assigned a_std are disjoint simple random samples of g.
   Conditioning on n_g is therefore valid, and conditioning on any event defined by n_g (such as n_g(d) ≥ 2 and
   n_g(a_std) ≥ 2) keeps unbiasedness.
5. Hence θ̂_g = Ȳ_g,obs(d) − Ȳ_g,obs(a_std) has E[θ̂_g | T, n_g] = θ_g, and (Neyman; multi-arm CR)
   Var(θ̂_g | T, n_g) = S²_d/n_d + S²_std/n_std − S²_θ/|g| ≤ S²_d/n_d + S²_std/n_std, estimated conservatively by
   V̂ = s²_d/n_d + s²_std/n_std (sample variances, ddof = 1). Requires n_d ≥ 2 and n_std ≥ 2.
6. The certified cut subset {i ∈ g : s_i ≥ λ̂} is NOT a fixed set: λ̂ uses calibration outcomes. A difference in means on that
   subset is not design-unbiased; it is reported only as a labelled, outcome-selected descriptive (Sec. 3.5).
7. Two disjoint groups g, h: given (n_g, n_h) their arrangements are independent uniform, so θ̂_g − θ̂_h has conservative
   variance V̂_g + V̂_h.

## 2. Inference per group (Analysis 1)

- **Neyman CI (primary):** θ̂ ± 1.959964·√V̂ (normal). Sensitivity: Welch t interval with Welch–Satterthwaite df.
- **Randomization test of the sharp null** H0: Y_i(d) = Y_i(a_std) for all i ∈ g. Condition on the union W of cells of g
  assigned d or a_std (given n_g, the split of W is uniform with n_d cells to d). Statistic T = difference in means. Exact
  enumeration of all C(|W|, n_d) splits when ≤ 2,000,000 (else 200,000 Monte Carlo splits, seed `EFFECT-v1|perm|<label>`).
  Two-sided p = share of splits with |T_π| ≥ |T_obs| − 1e-9 (primary); one-sided p for "the cut lowers yield"
  (T_π ≤ T_obs + 1e-9) reported as secondary.
- **Exact randomization interval under a constant additive effect** Y_i(d) = Y_i(a_std) + θ: θ in the interval iff the
  two-sided exact test of the shifted data (y − θ on the d arm) gives p > 0.05. Grid θ ∈ [−80, 80] bu/ac, step 0.01. The
  reported interval is [min, max] of accepted θ; if the accepted set is not contiguous on the grid this is stated.
- **Units:** bu/ac and t/ha, with 1 bu wheat = 60 lb = 27.2155422 kg and 1 ac = 0.40468564224 ha (1 bu/ac = 0.0672511 t/ha).
- **Net-return effect per ha** (C_practical_significance.md Sec. 1, US central): wheat P_w = US$227.8/t, N P_N = US$1.57/kg N.
  ΔNR = θ[t/ha]·P_w + ΔN_saved·P_N, ΔN_saved = (a_std − d)[lb/ac] × 1.12085 kg/ha per lb/ac under the **lb N/ac** reading,
  and × 0.46 additionally under the **lb urea/ac** reading (henrys 2018 native unit ambiguity, as in E). For 75.2 → 42.9:
  36.20 / 16.65 kg N/ha. The CI of ΔNR is the affine image of the θ CI (prices fixed). Sensitivity: price corners
  P_w ∈ {170, 227.8}, P_N ∈ {1.34, 1.68} for the point estimate. Also the break-even yield loss ΔN_saved·P_N / P_w.
- **τ leniency per group:** among the group's cells assigned a_std (and separately assigned d): share with Y < τ and
  median(Y − τ), τ being the analysis' own per-cell target (production `tau`; XS `tau_e1`).
- **Verdict wording (fixed now):** if the 95% Neyman CI contains 0 the yield effect is "inconclusive"; the same for ΔNR.
  If |W| is so small that the exact test cannot reach p ≤ 0.05, it is stated.

## 3. Rows of Analysis 1 (real data)

Sources (sha256 asserted at run time): `H18_CELLS_E1.csv` 2b187a49…, `H18_OUT_112.csv` b152cbd6…, `XS_STAGE2_CELLS.csv`
56cac08a…, `XS_STAGE1_CELLS.csv` d3f9c972…. The yields in the cell files are asserted equal to `H18_OUT_112.csv`.
a_std = 75.2 lb/ac. No 2018 yield is missing (asserted).

- **3.1 (a) production, primary:** CAL group d = 42.9 (D = 26; n_d = 5, n_std = 8), ensemble 1 (the only cell file).
  Stray group d = 17.8 (D = 1): not estimable; reported as such.
- **3.2 (b) XS, primary:** group d = 42.9 of ensemble 1 (D = 13; n_d = 5, n_std = 3). Sensitivity: ensemble 2 group (D = 12).
- **3.3 Secondary (targeting check), exploratory:** the same contrast (42.9 vs 75.2) in the complement group recommended the
  standard rate (production CAL D = 47: 7 vs 10; XS D = 99: 21 vs 22), and the difference θ_rec − θ_comp with variance V̂ sum.
- **3.4 Context:** all calibration cells regardless of recommendation (production CAL 74: 42.9 vs 75.2; XS all 112).
- **3.5 Descriptive only, outcome-selected:** XS certified cut subset at ε = 0.20 (`cut_eps0.2_e1`, 7 cells): difference in means
  42.9 vs 75.2 among cut cells. Not an effect estimate (λ̂ was placed using the 42.9 arm's outcomes, which biases the 42.9 arm
  upward). No CI is reported for it.
- The two primary rows share cells (same field, overlapping groups); they are not pooled and not treated as independent.
  No multiplicity adjustment; all rows are descriptive-inferential and post hoc.

## 4. Plasmode validation of the estimator (known truth; pre-declared)

Input: `PLASMODE_CELLS.jsonl.gz` (sha d7a5afaa…) and `PLASMODE_WORLDS.jsonl.gz` (sha d17906b4…), read-only.
- Worlds: **all** TWO and CR5 worlds (2 × 896 = 1,792; primary); STR worlds (896) as secondary (groups within strata).
- Unit: (world, group), group = calibration cells with the same stratum and the same recommended rate d ≠ a_std (97.3).
  Recommendations are ε-free (asserted in the adapter), so each world has one group set.
- Truth: θ_g = mean over g of (Y_d − Y_std) (planted). Observed arms: A = d (yield Y_d) and A = base (yield Y_std).
- **Primary (realized assignment):** units with n_d ≥ 2 and n_std ≥ 2. Report coverage of the 95% Neyman normal CI (and Welch
  t), bias = mean(θ̂ − θ), RMSE, mean V̂ / Var_rand ratio is not available here (see secondary).
- **Secondary (conditional on each world's trained model, exact design):** the scorer's M = 2,000 calibration redraws,
  reproduced exactly with `plasmode_lib.rng_of(f"{world}|redraw")` and `plasmode_lib.redraws` (within strata for STR). For each
  unit and redraw with n_d ≥ 2 and n_std ≥ 2: θ̂, V̂, coverage. Per unit: conditional coverage, conditional bias, and the
  ratio mean(V̂)/Var(θ̂) across redraws. Aggregated with equal weight per unit.
- Breakdown: design × table family (surplus, heterogeneous, limited [cov and grf pooled], LOFO) and by n_min = min(n_d, n_std)
  bins {2–4, 5–9, 10–19, ≥ 20}; the small-n bin is the one relevant to the real rows (n_min 3–5). Also henrys 2018 alone.
- Benchmarks (stated now, not tuning targets): the estimator is called "validated" if pooled conditional coverage (secondary)
  ≥ 0.93 for TWO and for CR5 and conditional bias is within 3 MC s.e. of 0. Coverage in the n_min 2–4 bin is reported
  whatever it is; under-coverage there is expected from the normal approximation and will be stated.
- Also reported: rejection rate at 5% of the two-sided permutation test of the sharp null on the realized assignment (2,000
  Monte Carlo splits when enumeration > 20,000, seed `EFFECT-v1|pperm|<world>|<d>`), as descriptive power. The constant-effect
  randomization interval is not validated in the plasmode (cost); disclosed.

## 5. Analysis 2: two-rate vs five-rate at equal cut depth (plasmode, existing outputs only)

- Per world and ε ∈ {0.10, 0.20}: realized certified cut set = {calibration cells: d ≠ base and s ≥ λ̂}, λ̂ =
  rules["R3|ε"].lam (inf = nothing cut). Cut target rate = rates[d] (CR5/STR: 20.4, 40, 60, 80; TWO: 80). Loss > δ flag =
  Y_std − Y_d > ctx.delta (the plasmode definition). These are derived from stored fields; no table is regenerated.
- **Reproduction check (asserted / reported):** per world, the derived n_cut, N saved (kg N/ha per calibration cell) and
  loss > δ share among cuts equal the stored `n_cut`, `n_saved_cal`, `lossgt_among_cut` (tolerance 1e-9).
- **Primary table:** per table family × ε × design × target rate: number of worlds, worlds with ≥ 1 cut at that rate, cut
  cells, share of cut cells losing more than δ (pooled over cut cells, as D), with a world-cluster s.e. (ratio estimator).
- **Key comparison:** CR5 cuts to 80 vs TWO cuts to 80 (difference of pooled shares), 95% paired cluster bootstrap CI
  (B = 2,000; resampling (field, table, info, rep) units jointly for both designs; seed `EFFECT-v1|boot|<family>|<eps>`).
- **Trade-off columns:** per family × ε × design: P(non-empty map) (realized share of worlds; and the stored MC share of
  non-empty redraws, averaged), N saved per world (realized mean of `n_saved_cal`; and stored `n_saved_mc` mean).
- **CR5 restricted ex post to cuts at 80** (descriptive, no guarantee claim): P(at least one cut at 80), N saved from cuts at
  80 only, loss > δ share among them (= the CR5-at-80 row).
- **Context:** the world-level share of all cells losing more than δ at 80 (`table.share_cells_loss_gt_delta_at_next_lower`).
- **Secondary (redraw-pooled):** the same by-rate loss share pooled over the M = 2,000 redraws, recomputing λ̂ with
  `plasmode_lib.rule3_literal` (fail = d ≠ base and Y_d < τ). Check: the pooled-over-rates values reproduce the stored
  `lossgt_among_cut_mc`, `n_saved_mc` and `share_draws_nonempty`; any mismatch is reported (the literal rule agreed with
  `crc_fixedcount` on 200 redraws per world in the plasmode run).
- STR is computed and written to the CSV but is not part of the key comparison.
- Caveat fixed now: the equal-depth comparison is not a randomized comparison of designs on the same cells; the CR5 learner
  chooses 80 for a selected subset of cells (others get deeper cuts), whereas on TWO 80 is the only option. Differences can
  reflect selection by the learner as well as depth.

## 6. Outputs (folder `Updates\runs\effect\`)

`eff_real.py` → `EFFECT_REAL.json`, `EFFECT_REAL_ROWS.csv`; `eff_plasmode.py` → `EFFECT_PLASMODE_COVERAGE.json`/`.csv`,
`EFFECT_PLASMODE_UNITS.csv.gz`, `DEPTH_BY_RATE.csv`, `DEPTH_TRADEOFF.csv`, `DEPTH.json`; report
`Updates\G_design_based_effect_and_depth.md`. Python: `<project venv>\Scripts\python.exe -I -B`.
Output hashes are logged after the runs (record rows).

# Y1 comparator definitions, for the Oracle clean room (definitions only)

Evaluation, R6, 2026-11-15 (UTC). These are definitions only: formulas, sets and file:line citations. They come from reading the code
that runs in `06_evaluation/r6/r6_y1_ungated_v3.py` (34246468) and its imports. No run row, output or value was read to write this
note, and no code text is reproduced here.

Abbreviations for the cited files:
- **VA** = `06_evaluation/v3/v3_analysis.py` (71cb093e)
- **K** = `06_evaluation/v3/v3_core.py` (8d22507c)
- **VC** = `06_evaluation/v3/v3_comparators.py` (641760df)
- **RN** = `06_evaluation/v3/v3_a12_runner.py` (c38dec60)
- **SYM** = `06_evaluation/v3/v3_a12_symm.py` (7a3b0834)
- **SD** = `06_evaluation/v3/v3_sim_driver.py` (3e381916)
- **Y1** = `06_evaluation/r6/r6_y1_ungated_v3.py`

## 0. Common objects (all comparators, per world and ε)

### Correction and ε
- b_n = 0. RN l.112 passes 0.0 to VA.analyse, so ε' = ε − b_n = ε (VA l.156).
- IPW-CRC and P13 use ε' (VA l.167, VC l.230). LTT and LTT-GREG use ε (VA l.177–178). These are equal here.

### Index sets and sizes
- **CAL** = the cells with train = False (VA l.42–43).
- **n = |CAL|**, every CAL cell, including cells with d̂ = a_std. These contribute 0 loss.
- **N_pop** = F.N_pop if set, otherwise G = the number of experimental cells (VA l.153).
- Every deployed map is fitted on sel = CAL. In VA.evaluate l.113 the deployed map is pol.fit(cal), recorded in `deployed` (VA l.189–190).
  The two cross-fit refits that follow (l.126–127) affect only the cross-fit row fields, never the map.

### Learner Q
- Q is an (G, R, 3) array of quantiles (q10, q50, q90) per cell and rate.
- It comes from the P = 16 order-symmetrised ensemble (SYM l.49–64). The per-order predictions are averaged, then sorted over the
  quantile axis, then given a running maximum over the rate axis (SYM l.63–64).
- The learner is installed by RN._install(16) (Y1 l.211).

### Recommendation, target and margin (K.prescribe, K l.166–177)
- τ_i = q50(u_i, a_std) − δ, with δ = 0.05 · median(Y over TRAIN) (VA l.150; K l.27, l.172).
- d̂_i = the smallest candidate atom a with q50(u_i, a) ≥ τ_i − 1e-12. If none qualifies, d̂_i = a_std (K l.173–174).
- The margin is s_i = q10(u_i, d̂_i) − τ_i, and s_i = −∞ where d̂_i = a_std (K l.175–176).
- All comparators share the same d̂, s and τ as CertiN (VA l.159, l.174–178; VC l.227).

### Candidate mask and the constant B (K.candidate_atoms, K l.148–163)
- **π̃_a, the per-atom design probability on CAL (VA.pi_atoms, l.81–84).** For each atom a, π̃_a = the minimum over CAL cells of
  π_i(a), taking only positive values. It is 0 if no CAL cell has π_i(a) > 0.
- **B(m)** = max over a in the mask m with a ≠ a_std and π̃_a > 0 of 1/π̃_a. It is 0 if no such atom exists (K l.153–155).
- **Mask choice:**
  - First the full mask is tried (or the configuration's cand_mask).
  - If it is infeasible (n_fold < B/ε' − 1), the fallback mask "a_std plus the atoms with π̃_a ≥ 0.1" is used (K l.159; PI_RESTRICT,
    K l.30).
- **Y1 change.** The frozen function is wrapped in memory to return feasible = True and nothing else (Y1 l.203–205). Its mask, B and
  label are unchanged, so the fallback mask and its B₂ stay.
- **Gate flags.** Each comparator carries `ok = feas` in VA l.167 and l.177–178 and in VC l.230. All four flags therefore become True.
  No other line changes.

### Selective map (VA.LamPolicy, l.46–54)
- The map is on_i = 1{s_i ≥ λ̂} · 1{d̂_i ≠ a_std}.
- λ̂ = +∞ means "defer all".

### Threshold grid Λ(sel) (K.lam_grid, K l.188–190)
- Λ = the distinct finite values of s over sel, plus {+∞}.
- Because s = −∞ where d̂ = a_std, the finite values are exactly the margins of the cells in sel with d̂ ≠ a_std.

### Empirical risk curve (K.risk_curve, K l.193–199)
- R̂(λ; h, sel) = (1/|sel|) · Σ_{i∈sel} 1{s_i ≥ λ} · h_i.
- It is non-increasing in λ.

## G1. IPW-CRC (VA l.163, l.167, l.176; K.ht_terms l.180–185; K.crc l.202–207)

- **Summand** (HT loss term, per cell):
  - h_i = 1{d̂_i ≠ a_std} · 1{A_i = d̂_i} · 1{Y_i finite} · 1{π_i(d̂_i) > 0} · 1{Y_i < τ_i} / π_i(d̂_i).
  - π_i(d̂_i) is the DESIGN probability of the recommended rate d̂_i at cell i, i.e. that cell's own entry of the design π array, not π̃.
  - Y_i is the OBSERVED outcome of cell i at its assigned rate A_i (F.Y).
- **Estimator:** R̂_HT(λ) = (1/n) · Σ_{i∈CAL} 1{s_i ≥ λ} · h_i.
  - The sum runs over ALL CAL cells. n = |CAL|.
  - Only cells with d̂ ≠ a_std, A = d̂ and s ≥ λ contribute a nonzero term.
- **Constant:** B = B(mask) from §0, i.e. max over candidate atoms a ≠ a_std of 1/π̃_a, with π̃_a the per-atom minimum over CAL of the
  positive design π. It is not max_i 1/π_i(d̂_i).
- **Threshold rule:** λ̂ = the smallest λ ∈ Λ(CAL) with (n · R̂_HT(λ) + B)/(n + 1) ≤ ε' + 1e-12. If no λ satisfies it, λ̂ = +∞.
  The +∞ point is in Λ: there R̂ = 0, so the rule there reads B/(n + 1) ≤ ε'.

## G2. i.i.d. CRC, P13 (VC.p13_policy l.225–231, K.crc l.202–207)

- **Complete-case set:**
  - O13 = {i : A_i = d̂_i} ∪ {i : d̂_i = a_std} (VC l.228).
  - This includes the d̂ = a_std cells, whatever their A.
  - The selection is sel13 = CAL ∩ O13, and **n13 = |CAL ∩ O13|**.
- **Loss:** h13_i = 1{d̂_i ≠ a_std} · 1{A_i = d̂_i} · 1{Y_i < τ_i}. It is unweighted 0/1 with no π (VC l.229).
  There is no explicit finite-Y factor; a non-finite Y compares False.
- **Estimator:** R̂13(λ) = (1/n13) · Σ_{i∈sel13} 1{s_i ≥ λ} · h13_i.
- **Threshold rule:**
  - λ̂ = the smallest λ ∈ Λ(sel13) with (n13 · R̂13(λ) + 1)/(n13 + 1) ≤ ε' + 1e-12, with B = 1. Otherwise λ̂ = +∞.
  - Λ(sel13) contains only the finite margins of complete-case CAL cells with d̂ ≠ a_std, i.e. those with A = d̂, plus +∞.
- **Map:** on_i = 1{s_i ≥ λ̂} · 1{d̂_i ≠ a_std} for EVERY cell, including CAL cells outside O13.

## G3. LTT (fixed sequence, Hoeffding-type) and LTT-GREG (asymptotic)

### V3-LTT (VA l.177; K.ltt l.286–308; δ = DELTA_CONF = 0.10, K l.28)

- **Loss and estimate:** it uses h and B from G1, and R̂_j = R̂_HT(λ_j) on sel = CAL with n = |CAL|.
- **Sampling-fraction factor ρ** (the default bound "bm"):
  - ρ = min(1 − (n − 1)/N_pop, (1 − n/N_pop)(1 + 1/n)), floored at 1e-12.
  - ρ = 1 only if N_pop is None, which does not happen here.
- **p-value:** p_j = exp(−2n · (ε − R̂_j)² / (ρB²)) if ε − R̂_j > 0 and B > 0. Otherwise p_j = 1.
- **Sequence:**
  - The finite grid points of Λ(CAL) are taken from the LARGEST downward (+∞ is skipped).
  - H0(λ_j) is rejected iff p_j ≤ δ, and λ̂ moves to λ_j.
  - The sequence stops at the first non-rejection. λ̂ = the last rejected λ_j, or +∞ if the first test fails.

### V3-LTT-GREG (VA l.164, l.178; K.ppi_terms l.321–325, K.fan_cdf l.312–318, K.greg_risk l.328–337, K.ltt_ppi l.340–352)

- **Auxiliary prediction per cell:**
  - f_i = 1{d̂_i ≠ a_std} · F̂_i(τ_i).
  - F̂_i is the piecewise-linear fan CDF through (q10, 0.1), (q50, 0.5), (q90, 0.9) of Q[i, d̂_i, ·], with linear tails, clipped to [0, 1]:
    - for t ≤ q50: 0.1 + 0.4 (t − q10)/max(q50 − q10, 1e-9);
    - otherwise: 0.5 + 0.4 (t − q50)/max(q90 − q50, 1e-9).
  - HT twin: g_i = 1{A_i = d̂_i} · 1{π_i(d̂_i) > 0} · f_i / π_i(d̂_i).
- **GREG estimator at λ**, on sel = CAL with n = |CAL|:
  - Let w_i = 1{s_i ≥ λ} h_i, gg_i = 1{s_i ≥ λ} g_i and ff_i = 1{s_i ≥ λ} f_i.
  - θ = cov(w, gg)/var(gg), both with ddof 1. θ = 0 if var(gg) = 0.
  - R̂_GREG(λ) = mean(w) − θ · (mean(gg) − mean(ff)).
  - SE = sd(w − θ · gg, ddof 1)/√n.
  - If n < 2: estimate = mean(w), SE = ∞, θ = 0.
- **p-value (asymptotic normal):**
  - p = Φ((R̂_GREG − ε)/SE) if SE is finite and > 0;
  - p = 1{R̂_GREG ≥ ε} if SE = 0;
  - p = 1 if SE is not finite.
- **Sequence:** the same fixed-sequence rule as V3-LTT. The grid is Λ(CAL) without +∞, from the largest downward. Reject iff
  p ≤ δ = 0.10, stop at the first non-rejection, and λ̂ = the last rejected λ, or +∞.
- **Auxiliary predictions it needs:** q10, q50 and q90 of Q at (cell i, d̂_i), plus τ_i, π_i(d̂_i), A_i and Y_i.
- **What the Y1 per-cell relay holds** (Y1_ARM_CELLS, header in Y1 l.85–87):
  - q_lo_r{r} = Q[i, r, 0] (q10) and q_med_r{r} = Q[i, r, 1] (q50) for every rate r (Y1 l.191);
  - d_rec, A_assigned, cal, pi_d_ipw = π_i(d̂_i), train_median (for δ), and g = s.
  - **q90 is NOT relayed.** Recomputing f, g, the GREG estimate and its p-value needs a column **q_hi_r{r} = Q[i, r, 2]** for every
    rate r, or at least q_hi at d̂_i.

### Two further inputs that are not in the per-cell relay (they matter for G1–G3)

- **(i) Observed outcome Y_i (F.Y) at the assigned rate.**
  - The comparators' losses h, h13, w and g, and CertiN's observed failures, use the OBSERVED Y_i.
  - The relay's Y_r{r} columns are the constant-assignment potential outcomes Ypo (SD l.148). fail_d / fail_std are truth indicators
    from Ypo.
  - This note does not establish that F.Y equals Ypo[i, A_i] in this generator. A column **Y_obs = F.Y_i** (or obs_fail = 1{Y_i < τ_i})
    would be needed.
- **(ii) The per-atom π̃_a behind B.**
  - The relay has only π_i(d̂_i). B itself is in every comparator row of Y1_ROWS (field `B`, VA l.165), with `candidate_set` = the mask
    label.
  - Recomputing B from scratch would need π_i(a) for every atom a on CAL, as columns **pi_r{r}**.

## G4. Λ for each comparator, and tie direction

| Method | Grid Λ | Choice |
|---|---|---|
| CertiN rule (3), V3-CRC (K l.222–239) | the distinct finite s of the recommended (d̂ ≠ a_std) CAL cells, **with no +∞ point**. If no grid point passes, or Σu = 0, it returns +∞. | the smallest λ passing |
| IPW-CRC | Λ(CAL): the same finite points as CertiN's, **plus +∞** | the smallest λ passing |
| P13 | Λ(CAL ∩ O13): only the finite s of CAL cells with d̂ ≠ a_std AND A = d̂, plus +∞. **A strict subset of CertiN's points.** | the smallest λ passing |
| V3-LTT, V3-LTT-GREG | Λ(CAL) minus +∞ (same finite points as CertiN) | a downward fixed sequence; λ̂ = the last rejected |

Tie direction and tolerances, for every method:
- A cell is prescribed iff s_i ≥ λ̂ (VA l.54), so cells tied at λ̂ are prescribed.
- The empirical risk counts s ≥ λ: risk_curve uses searchsorted side = 'left' on the sorted s (K l.198). Ties at λ count as cut.
- Tolerances: the CRC inequalities use + 1e-12 (K l.206, l.238); the LTT p-values compare p ≤ δ with no tolerance.

## Column headers of the Y1 part files (names only)

**`runs/y1/Y1_ARM_CELLS_part<UTC>.csv.gz`** (CSV; Y1 l.85–87):
- config, rep, eps, cluster_id, cell_id, stratum, d_rec, A_assigned, cal, g, fail_d, fail_std, pi_d_ipw, in_U, B0r_perm_order, B0r_sel,
  B0m_sel, cand_mask, train_median;
- q_lo_r0 … q_lo_r5;
- q_med_r0 … q_med_r5;
- Y_r0 … Y_r5.

**`runs/y1/Y1_ROWS_part<UTC>.jsonl.gz`** (JSON lines; there is no CSV header). It has three line types.

**(1) An ungated comparator row** per (world, ε, policy), for policy ∈ {IPW-CRC, P13, V3-LTT, V3-LTT-GREG, IPW-CRC|Gamma*}
(Y1 l.245). Its keys come from five sources:
- *VA.evaluate (l.119–122, l.136–140):* policy, eps, lambda_hat, risk_insample_selection_affected, risk_insample_se, n_saved_kg_ha_all,
  prescribed_share_all, excess_insample, netreturn_insample_yield_units, risk_cf, risk_cf_se, risk_cf_normal_lo, risk_cf_normal_hi,
  risk_cf_poststrat, risk_cf_betting_lo, risk_cf_betting_hi, verdict, lambda_fold_a, lambda_fold_b, excess_cf,
  netreturn_cf_yield_units, netreturn_cf_usd, n_saved_kg_ha_cf.
- *The common block (VA l.165–166):* eps_prime, candidate_set, feasible, B, n_cal, n_fold, delta, N_pop, tau_mode.
- *Only for IPW-CRC and V3-* (VA l.195–198):* risk_greg_insample, risk_greg_se, greg_theta. Plus risk_insample_pihat where pi_hat
  exists.
- *RN.analyse_world (l.130–131):* true_fail_unobs, true_n_unobs, true_fail_obs, true_n_obs, true_risk_cal, true_risk_cal_deploy,
  true_n_saved_cal, true_netreturn_cal_usd_ha, true_prescribed_share_cal, true_deferred_share_cal (SD l.156–161); n_saved_cert,
  n_saved_all_cal; pinball50_cal, brier_cal, brier_taum_cal, tau0.
- *Y1 (l.220, l.245):* hyp, stage, config, rep, arm, rho_S, rho_label, gate_was_binding, r6_variant.

**(2) An '_arms' line** (Y1 l.246) with keys _arms, config, rep and arms. arms[eps][arm] holds the arm_endpoints keys (Y1 l.135–140):
- u_plus, R, n_cut_U, n_short_cut, n_std_short_cut, n_std_short_U, n_saved_U, nonempty_U, nonempty_cal, prescribed_share_cal,
  deferred_share_cal, pool_loss_cal, cc_pool_loss, pool_exceeds_eps;
- plus lambda_hat (NP and the CertiN-V3-CRC δ arms) and b (B0r, B0m).

The arms are B0r, B0m, B0r+1, B0m+1, NP, CertiN-V3-CRC, CertiN, IPW-CRC, P13, V3-LTT, V3-LTT-GREG, CertiN-V3-CRC|delta0.025,
CertiN|delta0.025, CertiN-V3-CRC|delta0.1 and CertiN|delta0.1.

**(3) A '_meta' line** (Y1 l.247–248) with keys _meta, config, rep, feasible_by_eps, n_rows_run, identity_full,
identity_without_feasible and identity_fail.

The Y1_ROWS file also carries '_problem' lines on failure. There have been none.

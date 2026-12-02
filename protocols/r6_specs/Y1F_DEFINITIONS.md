# Y1f definitions (Oracle, R6; DEV-R6-61 (1)): CertiN as specified in Section III, with every rate as a candidate

Oracle, 2026-11-15 (UTC). **Self-contained; definitions only; logged before any computation.** Post hoc, exploratory,
descriptive. No confirmatory comparison, label, theorem or frozen rule changes.

**Why.** In Y1 and in the confirmatory runs, every method's recommendation uses the frozen design-only candidate check
(R6(c)) and its fallback ("a_std plus atoms with π̃ ≥ 0.1"). On D4 this leaves only a_std (D4_FACTS 0c9d658d), so CertiN
never recommends a lower rate there. Y1f recomputes CertiN's rule (3) with the candidate set of Section III ("all design
rates unless the design restricts the candidates"), so the result no longer depends on that check.

**Validity.** Theorem 1 holds for any recommendation and margin that satisfy (P). The full candidate set is fixed from
training information and the rate set alone, so (P) holds. On D5, rule (3) is the empirical arm, as in every other analysis:
Theorem 1 does not cover D5.

## 1. Scope

- Worlds: the Y1 clean-room subset, reps 1000–1049, all H1_cheap configs, both ε ∈ {1/5, 1/10}.
- Inputs: the relayed Y1_ARM_CELLS (config, rep, eps, cell_id, stratum, A_assigned, cal, train_median, q_lo_r0..5,
  q_med_r0..5, Y_r0..5) and the extraction b (67d3aa70: Y_obs, base_index, rate_r0..5).
- **Nothing else is needed.** π, q_hi and cand_mask are not used. The rates are indices 0..5, with base = base_index.

## 2. The rule, per world and ε (only these lines differ from CertiN-V3-CRC in Y1)

- τ_i = q_med_r[base] − 0.05·train_median. This is the frozen δ; it is the same as Y1's.
- **d̂_i = the smallest index a ∈ {0, …, 5} with q_med_r[a] ≥ τ_i − 1e−12, over ALL atoms (no mask); if none, d̂_i = base.**
  Because q_med is non-decreasing in the rate, d̂_i ≤ base.
- s_i = q_lo_r[d̂_i] − τ_i, and s_i = −∞ where d̂_i = base.
- Groups: the CAL cells of stratum s recommended d ≠ base. O = the members with A = d; k = |O|; u = |group| − k;
  u₊ = Σu.
- Observed failure (enters λ̂): f_i = 1{Y_obs,i < τ_i} for i ∈ O. A non-finite Y_obs counts as no observed failure; the
  number of such cells is reported.
- λ̂ = the smallest λ in Λ = {the distinct finite s_i of the CAL cells with d̂ ≠ base} satisfying
  Σ_{s,d}(u_{s,d}/u₊)(Σ_{i∈O_{s,d}} 1{s_i ≥ λ} f_i + 1)/(k_{s,d} + 1) ≤ ε + 1e−12.
  If no λ qualifies, or if u₊ = 0, then λ̂ = +∞.
- Map: on_i = 1{s_i ≥ λ̂}·1{d̂_i ≠ base}. Ties at λ̂ are prescribed.

## 3. Endpoints, per world and ε (truth from Ypo, as F1 of Y1_COMPARATOR_DEFINITIONS_b 9b988612)

- U = CAL ∩ {d̂ ≠ base} ∩ {A ≠ d̂}; P = on ∩ U.
- fail_d_i = 1{Y_r[d̂_i] < τ_i}; fail_std_i = 1{Y_r[base] < τ_i}.
- u_plus = |U|.
- R = |P ∩ fail_d|/|U|, or 0 if |U| = 0.
- n_cut_U = |P|; n_short_cut = |P ∩ fail_d|; n_std_short_cut = |P ∩ fail_std|.
- n_saved_U = (1/|CAL|)·Σ_{i∈P}(rate_r[base] − rate_r[d̂_i]).
- nonempty_cal = |on ∩ CAL| ≥ 1.
- prescribed_share_cal = |on ∩ CAL|/|CAL|.
- deferred_share_cal = 1 − |on ∩ rec|/|rec|, with rec = CAL ∩ {d̂ ≠ base}; null if rec is empty.
- Diagnostic: the share of CAL cells with d̂ ≠ base (cells recommended a lower rate).
- The same endpoints for the frozen-mask CertiN-V3-CRC of Y1 on the same world give the paired differences:
  Δn_saved_U and Δnonempty_cal (Y1f minus frozen-mask).

## 4. Summaries (descriptive), per design × ε and per config × ε

- **Cluster** = (config.split('|')[0], rep) (F3). The statistic is the mean over clusters of cluster means. The primary
  interval is the 95% t interval. No BCa, no Holm, no claims.
- Mean R with its t interval.
- P(nonempty_cal) with Wilson 95% (n = worlds).
- Mean n_saved_U with its t interval.
- The shortfall share among cuts (mean over worlds with n_cut_U > 0, and pooled Σn_short_cut/Σn_cut_U), and the
  standard-rate share among the same cuts.
- The share of CAL cells recommended a lower rate.
- The paired differences against the frozen-mask CertiN-V3-CRC (t interval on cluster means of the per-world differences).

## 5. Reading rules (fixed now; descriptive)

- **Validity reading** per design × ε, with s = 0.01 (the frozen V3P-slack):
  - upper end ≤ ε + s: "stayed within ε on R_cert in these simulations";
  - lower end > ε: "exceeded ε on R_cert in these simulations";
  - otherwise "was not distinguishable from ε on R_cert".
  - On D5 the reading carries "(empirical arm; Theorem 1 does not cover D5)".
- The upper-end check ≤ ε + 0.01 is the validity gate. A breach on D1–D4 is a possible implementation defect: STOP, and
  send it to the Oracle clean room before anything is printed. On D5 a breach is reported as a finding of the empirical arm,
  not a defect.
- Y1f is never called "certified" on D5, and never a confirmatory result. It is "post hoc, with every rate as a candidate".

## 6. Negative controls (in the same check)

- **NC-a, no +1 (NP-f):** the same rule without its +1 terms, Σ(u/u₊)(Σ_O 1{s ≥ λ} f)/k ≤ ε, with the term 0 when k = 0.
  It must breach (lower end > ε) in at least one config × ε. Otherwise the check is reported as NON-DISCRIMINATING.
- **NC-b, budget b+1:** on each world's U for Y1f, prescribe the top ⌊ε u₊⌋ + 1 cells by s (ties by the smaller
  sha256("R6|Y1|B0m|<cell_id>")).
  - The realized R must exceed ε on at least one world per ε, exactly (n_short·den(ε) > num(ε)·u₊).
  - The b version (⌊ε u₊⌋) must satisfy the exact gate R ≤ ε on every world.

## 7. Relay for the Oracle clean room

- Per (world, ε) rows of Evaluation's Y1f computation: λ̂, the §3 endpoints, NP-f's λ̂ and R, the NC-b R and the b-gate.
- The Oracle recomputes everything from the Y1 cell relay plus extraction b, using only §2–§6.
- PASS: 0 mismatches. Points must match exactly; floats to 1e−12; λ̂ with ±∞ as tokens.

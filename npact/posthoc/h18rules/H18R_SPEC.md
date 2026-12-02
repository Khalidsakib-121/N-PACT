# H18R specification: henrys 2018 (original split) under per-group rule (4) and count-gated rule (3)

Version 1. Written 2026-11-30, BEFORE any henrys 2018 calibration yield is read by this analysis. Its sha256 is appended to
`Updates\UPDATES_FREEZE_LOG.md` before stage 1 runs.

## 0. Status and honesty statement

- **POST HOC and NOT BLIND.** This analysis was chosen after a reviewer pointed out that rule (4), or rule (3) pooled over a
  count-selected set of groups, would have been feasible on the main recommendation group. The confirmatory analysis
  (2026-11-12) has already read the 2018 yields. Known to the analyst before this spec: the group table of the production
  learner (42.9 lb/ac: D = 26, k = 5, u = 21, S = 1 observed failure; 17.8 lb/ac: D = 1, k = 0, u = 1), the fold-level group
  counts and fold S counts in `H18_GROUP_TABLE.json`, and the cross-season (different learner) results in
  `E_cross_season_real_test.md`. Not seen by the analyst before stage 2: the per-cell margins, yields or the identity and margin
  of the failing observed cell for the production learner on the original split.
- **The frozen primary rule (3) and its verdict are unchanged** (henrys 2018: λ̂ = ∞, nothing prescribed, cross-fit
  INCONCLUSIVE (nothing prescribed)). Nothing here replaces or reinterprets it.
- Every number specified below is reported whatever it shows.

## 1. Data and pipeline (unchanged production path, read-only)

- Region: 112 cells of henrys 2018 (`H18_REGION_112.csv`), one stratum, reconstructed complete randomization,
  atom counts {0: 6, 17.8: 24, 42.9: 26, 75.2: 25, 88.2: 31}; a_std = 75.2 lb/ac.
- Split: the frozen production split (38 TRAIN / 74 CAL; folds a 34 / b 40) via `v3_a12_h18.load_design()`.
- Learner and prediction: exactly the XS self-check code path (`runs\crossseason\xs_common.py`, which reproduced the confirmatory
  production result: XS_SELFCHECK.json PASS, 41 checks including per-cell d̂, g, τ): SymQM, P = 64 orders, trained on henrys 2018
  TRAIN cells with non-missing yield plus the 369-cell DEV pool. **Ensemble 1 (orders 0..63) is primary; ensemble 2 (orders
  64..127) is reported** as the disjoint second sequence.
- δ = 0.05 × median(non-missing TRAIN yields); τ = q50(u, a_std) − δ; d̂ = smallest candidate atom with q50 ≥ τ, else a_std;
  g = q10(u, d̂) − τ (−∞ when d̂ = a_std). Candidates: `v3_core.candidate_atoms` at ε = 0.20 and the smaller fold (lower
  candidates asserted {17.8, 42.9}); the same recommendation map is used for ε = 0.10 (the ε = 0.10 candidate check at the fold size
  returns the same restricted atom set; asserted in stage 1).
- Missing yields: as in production, a missing yield of an observed member counts as a FAILURE in every rule (conservative). If any
  observed member of a recommendation group has a missing yield, the missing-as-success reading is also reported (sensitivity).

## 2. Definitions (paper Sec. III-B; CAL = the 74 calibration cells)

- Group g = rate d ≠ a_std (one stratum): D_g = CAL cells with d̂ = d; O_g = members with A = d, k_g = |O_g|; u_g = D_g − k_g;
  U = Σ u_g. Eligible cells = members not observed at d.
- Loss ℓ_i(λ) = 1{g_i ≥ λ, d̂_i ≠ a_std} 1{Y_i < τ_i}; R̂_g(λ) = k_g^{-1} Σ_{O_g} ℓ_i(λ) (0 if k_g = 0).
- Λ = all distinct finite margins of CAL cells recommended a lower rate (all groups) ∪ {∞} (paper, rule (3)). The same Λ is used
  for rules (4) and CG. Comparisons use the production tolerance (≤ ε + 1e−12); the independent recomputation (Sec. 6) uses exact
  rationals.
- **Rule (3), frozen (reference):** λ̂ = min{λ ∈ Λ: Σ_g (u_g/U)(k_g R̂_g(λ)+1)/(k_g+1) ≤ ε}. Must reproduce λ̂ = ∞ at ε = 0.20
  (stage-2 assertion; also cross-checked with `v3_core.crc_fixedcount`).
- **Rule (4), per group:** λ̂_g = min{λ ∈ Λ: (k_g R̂_g(λ)+1)/(k_g+1) ≤ ε} for every group. Cross-check: the calibration-cell
  prescriptions equal those of `v3_core.crc_fixedcount_percell` (own-group grid); any difference on TRAIN cells (deployment map)
  is reported.
- **Rule CG, count-gated rule (3):** gate K_ε = {g: k_g ≥ ⌈1/ε⌉ − 1} (equivalently 1/(k_g+1) ≤ ε, i.e. a zero-failure certificate
  is possible in the group alone; computed in integers: k_g + 1 ≥ 1/ε). Groups outside K_ε are deferred (λ̂ = ∞ for them).
  U_K = Σ_{g∈K} u_g; if U_K = 0, everything is deferred. Otherwise
  λ̂_K = min{λ ∈ Λ: Σ_{g∈K} (u_g/U_K)(k_g R̂_g(λ)+1)/(k_g+1) ≤ ε}, applied to every group in K. R_cert-scale bound = (U_K/U) × the
  kept-normalized criterion at λ̂_K.
- **Deployment map:** a cell (any of the 112) is prescribed d̂_i iff d̂_i ≠ a_std and g_i ≥ its group's threshold (pooled λ̂ for
  rule (3); λ̂_g for rule (4); λ̂_K for groups in K and ∞ otherwise for CG).
- ε ∈ {0.20 (primary), 0.10}.

## 3. Stage 1 (outcome-free for CAL; TRAIN yields are read as in production, which (P) allows)

- The production outcome file `H18_OUT_112.csv` is the only source of TRAIN yields; its CAL rows are discarded at parse, before any
  value is converted. An audit hook refuses opening `H18_CELLS*`, `H18_VERDICT*`, `H18_COUNTS*`, `H18_OUT_112_5M*`,
  `XS_SELFCHECK.json`, `XS_STAGE2*` and any `H18R_STAGE2*` file.
- Outputs: `H18R_STAGE1.json`, `H18R_STAGE1_CELLS.csv` (112 cells: id, role, fold, A, d̂, g, τ for both ensembles, observed-at-rec
  and eligible flags; no yields), `H18R_STAGE1_Q.npz` (predictions). Contents: groups (D, k, u) on CAL and on each fold; Λ;
  count-only (zero-failure) bounds per rule and ε: rule (3) Σ(u/U)/(k+1); rule (4) 1/(k_g+1) per group; CG gate, K, U_K,
  kept-normalized bound and R_cert-scale bound (U_K/U)/(k+1)-sum; per-fold versions of the same (cross-fit feasibility context).
- Stage-1 assertions: ensemble-1 CAL groups equal (42.9: 26, 5, 21) and (17.8: 1, 0, 1); counts agree with `H18_GROUP_TABLE.json`
  (D, k, u only).
- Stage-1 outputs and the stage-2 and independent-recomputation code are hashed into the freeze log BEFORE stage 2 runs.

## 4. Stage 2 (reads CAL yields)

Asserts stage-1 d̂, g, τ reproduce (and equal the production cell file `H18_CELLS_E1.csv` for ensemble 1), then for each rule
× ε × ensemble reports:

1. λ̂ per group (rule (4)), λ̂_K and K (CG), pooled λ̂ (rule (3)).
2. Cut cells: CAL total, CAL eligible, CAL observed-at-rec; TRAIN cells prescribed by the deployment map; per group.
3. Observed failures: total S_g, and S_g(λ̂) with g ≥ λ̂ (must be consistent with the criterion), missing observed members.
4. Criterion value at λ̂ (kept scale and R_cert scale) and the count-only bound.
5. N saved (kg N/ha): mean over the 112 region cells of (75.2 − d̂)·1{prescribed}, under the lb N/ac reading (× 1.12085) and the
   lb urea/ac reading (× 0.46 × 1.12085); the same mean over the 74 CAL cells; N_saved_cert = eligible cut cells only,
   denominator 74 (production `n_saved_cert`), and the same with denominator 112.
6. τ leniency (rule-independent, per ensemble): among CAL cells assigned a_std, share with Y < τ and median(Y − τ); the same for all
   112 cells assigned a_std (TRAIN yields are in-sample); and Y − τ of every observed-at-rec member of each group with its margin.
7. Fragility (rules with a non-empty CAL cut): for m = 1, 2, … additional observed failures among currently non-failing observed
   members of the kept groups (all subsets enumerated), the minimum and maximum resulting eligible cut; the smallest m that can
   remove the eligible cut entirely, or "never" when eligible cells have margins above every observed member; the gap between λ̂
   and the margin of the highest-margin observed failure; and the smallest (Y − τ) among passing observed members at or above λ̂.
8. Cross-fit context: count-only feasibility of each fold under each rule (outcome-free, from stage 1). No new cross-fit verdict is
   computed; if a fold cannot prescribe under the count-only check, the cross-fit is reported as INCONCLUSIVE (nothing prescribed)
   by construction.

Outputs: `H18R_STAGE2.json`, `H18R_STAGE2_CELLS.csv`.

## 5. Theory note

`COUNT_GATE_NOTE.md`: proof that CG keeps R_cert ≤ ε under (P), (F), with the extra condition(s) stated; checked against the proof
of Supplement Theorem S-thm:v3fixed and Corollary S-cor:v3cellwise. A small exact enumeration (synthetic fixtures only, no field
data) checks rule CG and a deliberately invalid outcome-dependent gate.

## 6. Independent recomputation

`h18r_indep.py`, written from Sec. 2 without importing any function of the stage-1/2 scripts or of v3_core: reads the stage-1 cell
table and the CAL yields, recomputes groups, Λ, every λ̂, cuts, failures, criteria (exact rationals) and N saved, and compares with
`H18R_STAGE2.json`. Any mismatch is reported, not fixed silently.

## 7. Report

`Updates\H_h18_rule4_countgate.md`: bottom line, tables, proof-note summary, caveats (post hoc; not blind; frozen verdict unchanged;
fragility; τ leniency; single field, single season; cross-fit context), and draft text (one main-text sentence, one supplement
paragraph).

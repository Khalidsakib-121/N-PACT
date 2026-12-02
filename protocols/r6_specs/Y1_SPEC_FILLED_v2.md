# Y1 (FILLED v2): comparators as deployed without the extra gate, plus the budget, no-+1 and δ-sensitivity arms (review A3; mock review MR1, MR2(b), MR5(c))

Oracle, 2026-11-14 (UTC). v2 = Y1_SPEC_FILLED_v1 (f23d2956) plus the δ-sensitivity arms of §3a (DEV-R6-15); nothing else
changes. It supersedes v1 for the run. v1 itself superseded Y1 draft db3031f9 plus the addendum 707abf3c, merged, with the
strengthened gate and the Developer-relayed code choices. **Self-contained.** Post hoc, exploratory. No confirmatory
comparison or label changes. Rulings applied: DEV-R6-1 and DEV-R6-10 (fixed full scope; the runtime is recorded at run time,
and no decision depends on it).

## 1. Scope (fixed)

- **Worlds:** all H1_cheap worlds, regenerated from their logged seeds, which gives CRN with every R5 row. That is geometry A
  (4 fields) and geometry B (2 mines), at the reps listed for H1_cheap in H1_CONFIGS (1000–1499), year 0.
- **Levels:** ε ∈ {0.10, 0.20}.
- **Module and namespace:** Evaluation's new module (r6_y1_ungated 2defca99); no logged .py is edited. Namespace 'R6' is
  asserted for the new analysis streams. The world streams keep their logged namespaces (V4/V3), and the module asserts that.

## 2. What changes for the comparators (DEV-R6-1)

- In `v3_analysis.analyse`, the gate result of `v3_core.candidate_atoms` (feasible iff n_fold ≥ B/ε − 1) no longer sets
  λ = +∞. Only that flag is removed.
- The shared candidate fallback (a_std plus atoms with π ≥ 0.1) stays.
- Each comparator then runs its own deployed rule:
  - **IPW-CRC:** (n·R̂_HT + B)/(n + 1) ≤ ε on all calibration cells, n = |CAL|.
  - **i.i.d. CRC (P13):** the complete cases, (n·R̂ + 1)/(n + 1) ≤ ε.
  - **LTT and LTT-GREG:** the asymptotic fixed-sequence test at δ = 0.10.
- A comparator whose own rule cannot prescribe defers by its own rule.

## 3. Arms added (analysis only, on the same worlds)

All arms use CertiN's recommendations d̂, margins g and targets τ for the world.

- U = CAL ∩ {d̂ ≠ a_std} ∩ {A ≠ d̂} (truth_rows 'tu'), u_+ = |U|, b = ⌊ε·u_+⌋.
- **B0r, random budget rule.** Prescribe the first b clusters of rng.permutation(U in ascending cluster order). The rng uses
  the tag `R6|Y1|B0r|<truth_key>|<rep>|<eps>`.
- **B0m, margin budget rule.** Prescribe the top b clusters of U by g, ties broken by the smaller
  sha256("R6|Y1|B0m|<cell_id>").
- **NP, CertiN without the +1.** λ̂ = min{λ ∈ Λ : Σ_{s,d} (u_{s,d}/u_+)·nf_{s,d}(λ)/k_{s,d} ≤ ε}, with the term 0 when
  k_{s,d} = 0, on the frozen `_fc_cells` cells and grid Λ.
- **Negative controls of the budget arms:** B0r+1 and B0m+1, i.e. budget b+1.
- **(i) D5 configs:** U and b depend only on the recommendations and the assignment, so they are the same for rule (3) and
  for the composite D5cert map. Both CertiN references are reported: V3-CRC, and the composite (V3-CRC-D5cert on D5).
  The budget arms are valid on D5 too: the budget-rule proposition holds under any design.

## 3a. δ-sensitivity arms (DEV-R6-15; review MR5(c); analysis only, shared fit)

- **CertiN-δ2.5 and CertiN-δ10:** CertiN rule (3), and on D5 configs also the composite (V3-CRC-D5cert), recomputed with the
  target allowance δ = 2.5% and δ = 10% of the median recorded yield of the field's own training cells. That is the frozen δ
  formula with only its percentage changed.
- **Shared fit:** they use the SAME fitted learner, the same quantile predictions, the same split and the same assignment
  as the frozen CertiN (δ = 5%). Only τ = q̂_med(u, a_std) − δ changes, and with it everything that depends on τ: the
  recommended rate d̂, the margin g, the loss, the groups, U and u_+.
- **Per-arm populations:** U and u_+ are recomputed per arm. Each arm's R is over its own U. The paired comparisons with
  CertiN-δ5 are reported with that caveat: the arms certify different targets, so R values are not differences of one
  quantity.
- **Reported method unchanged:** the frozen δ = 5% stays the reported method. The δ arms are descriptive only: no claim, no
  label, and no change to any confirmatory result.
- **Endpoints:** the same as CertiN (§5), plus the standard-rate shortfall share on each arm's own U, so that the target
  shift is visible.
- **Gating:** each δ arm's realized R must satisfy the same validity reporting as CertiN, but it is NOT a gate. Theorem 1
  holds for any τ fixed before calibration, so a δ arm whose upper bound exceeds ε + 0.01 is reported and flagged for the
  Oracle clean room, without a STOP.
- **I1 identity:** the δ = 5% arm recomputed through the new δ code path must equal the stored CertiN rows exactly. This
  proves that the parametrisation changes nothing at 5%.

## 4. Gating checks (any failure = STOP, report, nothing printed as a finding)

- **I1:** CertiN (V3-CRC and V3-CRC-D5cert) equals the stored v4ns rows exactly: decisions, and R to 1e-12, on every world.
  The same holds for the δ = 5% recomputation through the δ-arm code path (§3a).
- **I2:** on every (world, ε) where the R5 gate was feasible, each comparator's ungated decisions equal its stored gated row
  exactly.
- **I3 (discriminating):** at least one (world, ε) exists where the gate was infeasible and an ungated comparator prescribes.
  If none exists, the result is "the gate was never binding for prescriptions".
- **Budget gate (B0r, B0m), per world and ε, in exact integer arithmetic (ε = 1/5 or 1/10):**
  - n_cut_U == b, or 0 if u_+ = 0;
  - n_short_cut ≤ n_cut_U;
  - n_short_cut·den(ε) ≤ num(ε)·u_+.
- **Budget negative controls:** B0r+1 and B0m+1 must each give n_short_cut·den(ε) > num(ε)·u_+ on at least 1 world per ε.
  If not, the budget gate is reported as non-discriminating (it is not a STOP).

## 5. Endpoints (per world × method or arm × ε; from the simulation's known potential outcomes)

- n_cut_U; n_short_cut (cut in U and Y(d̂) < τ); n_std_short_cut (the same cut cells with Y(a_std) < τ).
- R = n_short_cut/u_+, or 0 if u_+ = 0.
- **N saved over U:** the n_saved_cert formula, with denominator n_CAL, applied to the method's prescribed cells in U. This is
  (ii), the same units as CertiN's U-endpoint, stated once in the table note.
- The non-empty indicator (≥ 1 calibration cell prescribed); prescribed and deferral shares.
- **Each comparator's own target:**
  - IPW-CRC: the pool loss over all calibration cells.
  - P13: the complete-case pool loss.
  - LTT/LTT-GREG: 1{R_pool(λ̂) > ε}.
- Runtime is recorded at run time; no decision depends on it.

## 6. Estimators (frozen convention V3_amendment_A12 Sec. 6, as relayed, with no Holm claims)

- Cluster = (geometry, rep) for A-field and (rep, mine) for B. The statistic is the mean over clusters of cluster means.
- **Primary:** a t interval on the cluster means, 95%.
- **Sensitivity:** cluster bootstrap BCa, B = 10,000, seed tag "R6-Y1-boot", plus a sign test on the cluster means.
- These are intervals only: no Holm adjustment and no claim language; everything is labelled post hoc and exploratory.
- **Per config and pooled:** the MC mean of R, the own targets, N saved, and P(non-empty) (Wilson 95%).
- **Paired differences against CertiN rule (3)**, per world, for N saved and non-empty.
- **The shortfall share among cuts** = n_short_cut/n_cut_U, as the mean over worlds with cuts and as the pooled ratio; and the
  standard-rate share among the same cuts.

## 7. Reporting rules (fixed now; every result is reported)

- **On R_cert, with s = 0.01 (the frozen V3P-slack):**
  - lower bound > ε: "exceeded ε on R_cert in these simulations";
  - upper bound ≤ ε + s: "stayed within ε on R_cert in these simulations";
  - otherwise "not distinguishable from ε".
  - The same three-way wording is used for each own target, at its own level.
- **Excluded words:**
  - Comparators are never called "certified" and never said to "control R_cert". LTT-GREG is "an asymptotic test of the
    pool risk".
  - B0 is "valid by construction (budget-rule proposition)", never "certified by the design".
- **NP:** "breaching" in a configuration iff its R lower bound > ε. The arm is DISCRIMINATING iff it breaches in at least 1
  configuration at either ε. Otherwise it is reported as "NON-DISCRIMINATING: the no-+1 rule did not breach on these worlds".
- **B0 versus CertiN, fixed sentences per ε, on the pooled paired N-saved difference (B0m minus CertiN):**
  - interval above 0: "a data-free budget rule saved more nitrogen than CertiN on these worlds at ε = …";
  - interval below 0: the reverse;
  - otherwise "not distinguishable".
  - The same is reported for B0r.
- **Tables:**
  - The ungated rows and the R5 gated rows are printed side by side; the gated rows are quoted from logged R5 outputs only.
  - The proven-target table (each method's own guarantee) is printed separately from every empirical table.
  - The confirmatory comparison is unchanged and is not re-run.

## 8. Relay for the Oracle clean room (Evaluation → Developer → shared/fixtures/r6/y1_cleanroom/)

- Per (world, method or arm, ε) rows of §5.
- For reps 1000–1049 (all configs), per-cell rows: cluster id, cell_id, stratum, recommended rate, assigned rate, CAL flag,
  margin g, Y(d̂) < τ, Y(a_std) < τ, π used by IPW-CRC, membership in U, and the B0r permutation order.
- For the δ arms, add per-cell rows: q̂_med(u, a_std), q̂_lo(u, d) for every candidate d, q̂_med(u, d) for every candidate
  d, the training median used for δ, and Y(d) for every candidate d. With these the Oracle can recompute τ, d̂ and g for
  each δ.
- With these, the Oracle recomputes IPW-CRC, P13, LTT-GREG (asymptotic), B0r, B0m, NP, the δ arms, R, N saved and the own
  targets.
  Pass: 0 mismatches (points strict at 1e-12; interval endpoints at the operand scale).

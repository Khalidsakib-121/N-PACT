# X1: diagnosis of the failed satellite negative control (design-only spec; Oracle, R5 task O3)

Oracle, 2026-11-13 (UTC). **Status: DRAFT for the Developer to log before any X1 run.** This is post hoc and exploratory.

Binding facts:
- The original result stays on record: the NC guard "LEAK" at ε = 0.20, lo95 0.20 (A12 §8 M4).
- B6 is never relabelled.
- Nothing here changes a confirmatory label, the A12 text or a frozen output.
- Any corrected arm contrast is exploratory and needs its own logged spec.

Sources:
- A12 (shared/protocols/V3_amendment_A12.md): §2 items 3–7, §3, §8 M4.
- Generator v1.2b: shared/fixtures/v3_generator/v3gen_v12b.py **b6087bd6**, which imports v3gen.py v1.1 3abf9512. Line numbers below refer to b6087bd6.
- No 06_evaluation file was read.

The NC as frozen:
- **Configurations:** H2 primary (A-field, 4 development layouts; D2 and D3; K0), R = 500, both ε.
- **Contrast:** N_saved over all calibration cells (all-CAL), arm TS minus arm T, at ρ_S = 0, with n_T = 4, n_P = n_S = 1 and φ_S = 0.
- **Guard:** LEAK iff the unadjusted cluster-t lower 95% bound > 0.

---

## (i) Generator audit: the S proxy at ρ_S = 0 (code reading; numerical confirmation in (iv))

**What the S column is.** Each column is `Z_S = ρ_S·sig_S + sqrt(1−ρ_S²)·std(e)` (l.118). At ρ_S = 0 this is
`Z_S = std(e)`, where:
- `e = η − B(BᵀB)⁻¹Bᵀη` (l.117);
- `B = [1, L_prod, L_resp, latent]` (l.114; v1.2b adds `latent`, while the l.116 comment still says (1, L_prod, L_resp));
- `η` is an RFF Matérn field of range `proxy_range_S` (100 m by default, l.113) drawn from stream `proxies`.

**Q1. Does Z_S still see the field-fixed productivity H_ff?** No.
- H_ff enters S only through `ρ_S·sig_S` (l.101–102, l.118), which is zero at ρ_S = 0.
- `H_ff = std(√(1−fu)·L_prod + √(0.7fu)·latent)` lies in span(B), and `e` is orthogonal in-sample to span(B).
- So Z_S has exactly zero in-sample correlation, in every world, with L_prod, L_resp, latent and H_ff (and with sig_S for any φ_S).
- The test file tests/test_v12b_pairing.py (ccd0aada) asserts this for the drivers.

**Q2. Is Z_S independent of every truth stream?** Not strictly, in two ways.
- **(a) Conditional on the field-fixed drivers.** Given them, Z_S is mean-zero: `E[Z_S | truth] = 0`, because η is
  independent and mean-zero. But it is not independent of them. Its conditional covariance,
  `(I−H)Σ_η(I−H)` with `H` the rank-4 projection on B, depends on the drivers through the leverages `h_ii`. These are
  O(4/n), so this dependence is expected to be negligible; (iv) measures max h_ii per field.
- **(b) Within one world.** Z_S is a spatially smooth random field. It is not orthogonalized to:
  - the year field `yl` (stream `response`, l.149);
  - the spatially correlated noise `eps_s`, `eps_r` (stream `noise`, l.177–185);
  - nonlinear functions of the drivers (`P` clipped at 0.5, `a*` through cluster means and clipping, the strata = terciles of
    cluster means of L_prod, l.142–146).

  Across worlds these are independent of Z_S, or uncorrelated with it. **Within one fixed world**, two independent smooth fields have
  sample correlations of order 1/√n_eff, which can be large at a 100 m range on a field a few hundred metres across.
  Because training and calibration cells are interleaved in the same field, a chance alignment learned on training
  cells carries over to calibration cells. This is design-based information about *this* field's fixed yields, not a leak.
  See (ii).

**Q3. Are the S streams disjoint from the truth and arm-pairing streams?** Yes.
- Seeds are `SHA-256("NS|1.2b|tag")` → 128-bit SeedSequence (l.85–86).
- The tags are:
  - `field|<field_key>|rep|geometry/latent`;
  - `cfg|<truth_key>|rep|year|response/noise/design/split/delivery`;
  - `proxy|<field_key>|<proxy_key>|rep`;
  - the D5 Monte Carlo tags `...|design-mc|t`.
- The three prefixes differ, so the streams are distinct, barring a hash collision.
- `truth_key` excludes every proxy parameter (l.63–69), so Y_po, A, the split and the delivery are byte-identical across arms and the ρ grid.
- Arms only select columns (l.262–263).
- NS is hard-coded `"V3"` (l.41), so production must set `NS='V4'` (DEV-R4-54). X1 must assert it at run start.

**Q4. A pairing gap that X1 must check.**
- `proxy_key` contains ρ_S (l.63), and all three families are drawn from **one** `proxies` stream (l.106–108).
- So the ρ_S = 0 world has **different T and P columns** from the calibrated world: the same law, but a different realization.
- A12 §2.7 re-asserts only Y_po, A and train_c across the ρ grid, not the T columns.
- **If** the NC contrast used the T arm of the calibrated world rather than the T arm of the ρ_S = 0 world, the contrast is not paired in
  its terrain columns.
- Its expectation is unchanged, because the T-column law is the same; it adds variance only. But it is an integrity fact that must be recorded (check I2).

**Q5. Documentation fixes (no code change; v1.2b is frozen).**
- The l.116/l.18 comments omit `latent` from B.
- The GENERATOR_SPEC "only the proxies change" across the ρ grid includes the T and P proxies.
- These go into the R5 erratum list (the Developer logs them).

---

## (ii) The correct null distribution of the NC contrast

Fix everything the A12 NC conditions on: the worlds ω (potential-outcome tables, assignments, splits, T and P columns, learner
settings and seeds). Write the contrast as `D(Z_S) = mean over clusters of [N_saved(TS; ω, Z_S) − N_saved(T; ω)]`.

**Null hypothesis H0-X1.** The pipeline implements the specification: the TS arm differs from the T arm only by the
S column, generated by the v1.2b law at ρ_S = 0, and nothing else differs.

**The exact reference distribution.**
- Under H0-X1, the observed S columns are one draw from the v1.2b S-law given ω.
- K further independent draws from the same law, with everything else fixed, give contrasts `D_1..D_K`.
- `(D_obs, D_1, …, D_K)` are then exchangeable given ω.
- So the rank p-value `p = (1 + #{k: D_k ≥ D_obs})/(K + 1)` is **exact** under H0-X1 for any K, with ties counted against H0.

**Why the null mean μ0 = E[D | ω] need not be 0.** A learned, order-symmetrised pipeline can change its savings when a
column with no information in distribution is added, through three mechanisms:
1. **M1, chance spatial alignment.** This is (i) Q2(b). Within a fixed field, a smooth S column predicts part of the smooth
   year and noise fields. The learner exploits it on training cells, and it carries over to calibration cells, sharpening
   the quantiles. Expected effect: an increase in savings (μ0 > 0), growing with `proxy_range_S`.
2. **M2, the mechanical extra-column effect.** An extra column changes the HGB split competition and the fixed sequence of
   column orders that are averaged (6 columns versus 5, including the rate). It changes the ensemble's diversity, and hence the spread
   of q̂_lo and the margin g, and also the model-defined target τ if the target comes from each arm's own model. It acts even for
   i.i.d. noise. Its sign is not known in advance.
3. **M3, a defect.** Misalignment, masks, outcome use, a wrong monotone-constraint index after a column is added, an unpaired
   T arm, or a seed difference between arms.

The A12 guard tests μ = 0. That is the right null only if μ0 = 0, which M1 and M2 can break. **The guard and its LEAK verdict
stay as frozen.** X1 only asks whether D_obs is what the specified pipeline produces.

**Wording consequence (G1 item f9).** "Carries no information" is true across worlds: the S column is generated from a separate random stream and is
uncorrelated with the drivers. It is false within one world. The suggested exact phrase:

> "...is generated independently of the simulated truth and is exactly uncorrelated, in each world, with the simulated
> productivity and response drivers; within one field it can still align by chance with the spatially correlated
> year and noise fields."

---

## (iii) Diagnostic tasks for Evaluation (each run only after this spec is logged)

General rules:
- Configurations, replications and learner settings exactly as the frozen NC (H2 primary, R = 500, both ε).
- The T-arm results are reused, not refit.
- Only the TS arm is refit, with a replaced S column.
- Run-start asserts: generator sha b6087bd6, `NS == 'V4'`, n_T = 4, n_P = n_S = 1, φ_S = 0, ρ_S = 0.
- Priority Idle, verified from outside. A preflight (static audit plus a DEV smoke test of every variant) comes first.
- **Compute fallback, fixed before any run:** if the full R is too costly, the Developer logs a replication subset (the first R′ reps of every
  configuration) *before* any X1 run, and D_obs is recomputed on the same subset from the frozen per-cluster rows. That recomputation is
  exploratory, and the full-R D_obs stays on record.

### Gate A: integrity checks (each PASS/FAIL; Oracle recomputes I1 and I3)

**I1. Feature equality.**
- Scope: all 4 fields × {D2, D3} × reps 0–4, for the ρ_S = 0 world and the calibrated world.
- Evaluation exports the SHA-256 of the S block and the T block: float64 little-endian, generator unit order, plus the learner-level cell
  table with cell ids.
- The Oracle regenerates the blocks from v1.2b. PASS = every hash equal.

**I2. Pairing.**
- For the NC contrast, state which T arm was used (its proxy_key).
- For every NC world, assert that the T and TS arms have byte-equal Y_po, A, train_c, cell ids and T columns.
- Assert the **target τ** is equal between the arms. If τ comes from each arm's own model it is not equal; then report this as a fact, since
  it contradicts "held-out targets are identical by construction" (sec_setup_r4.tex:11).
- PASS = all equal, or a documented, protocol-conformant difference.

**I3. Realized orthogonality.** Every S column at ρ_S = 0 must have |in-sample corr| ≤ 1e-9 with L_prod, L_resp, latent
and H_ff. Descriptive only: its correlation with `yl`, `eps_s`, `het`, `a*` and Y_po at a_std.

**I4. Alignment and masks.**
- S joined to the cells by id, not by position.
- The per-column NaN masks are identical between the arms.
- No row is dropped in one arm only.

**I5. Outcome isolation (discriminating).**
- Refit both arms on 10 DEV worlds with the calibration yields permuted: the predictions must be byte-identical.
- Negative control: with the training yields permuted instead, the predictions must change.
- PASS = both behave as stated.

**I6. Learner configuration.**
- The exact column-order sequences used in T and TS.
- The monotone-constraint index points at the rate column in **every** order of both arms.
- HGB `random_state`, early stopping and its validation split are identical across the arms.

**I7 (done in R4).** The reported NC numbers equal the Oracle clean-room inference on the frozen per-cluster rows (0 mismatches).
The defect, if any, lies upstream of the inference.

### Gate B: null realizations (namespaced seeds)

All new S columns come from the Oracle module `shared/fixtures/r5/oracle/x1_null_proxies.py`, written after this spec is logged,
hash-pinned and self-tested. Seeds:
- `SeedSequence(int.from_bytes(SHA-256("R5X1|1.2b|<variant>|<k>|<field_key>|<rep>")[:16], "little"))`.
- The `R5X1|` prefix cannot coincide with any v1.2b tag (`V4|1.2b|...`).
- The world itself is generated by v1.2b under NS 'V4' and the frozen NC config; only the S column is replaced.

| variant | construction (n_S = 1 column) | K | role |
|---|---|---|---|
| `redraw` | the v1.2b construction exactly (RFF Matérn, range = proxy_range_S, rff_features as configured; orthogonalized on B = [1, L_prod, L_resp, latent]; standardized) with the new seed | 39 | the exact null of H0-X1 |
| `iid` | η ~ N(0, I) per generator unit, then the same orthogonalization and standardization | 19 | M2 alone (no spatial structure) |
| `perm` | a uniform permutation of the *original* NC S column over the generator units of the field | 19 | M2 with the original marginal |

Optional, exploratory and off by default: `redraw` at proxy_range_S ∈ {50, 200} with K = 19 each, as a dose–response check of M1.

### Decision rule (written now; applied at ε = 0.20, the failing level; ε = 0.10 reported descriptively)

1. **Gate A fails** (any of I1–I6).
   - Report the defect.
   - Run the corrected pipeline (exploratory; its own logged spec), including a corrected NC and `redraw` K = 39 under the
     corrected pipeline.
   - **"Cause identified: <defect>"** if the corrected NC has p > 0.05 against its own redraws. Otherwise **"defect found; NC not
     explained → not identified"**.
2. **Gate A passes.** Compute p_redraw = (1 + #{k: D_k ≥ D_obs})/(K + 1) with K = 39.
   - **p_redraw > 0.05 → "consistent with the null":** the specified generator and pipeline produce a contrast like D_obs.
     Then attribute the mechanism, descriptively, with pre-stated criteria (95% Welch t-intervals over the K values):
     - M2 present if the `iid` mean's interval excludes 0.
     - M1 present if the interval for mean(`redraw`) − mean(`iid`) excludes 0 on the positive side.
     - `perm` is reported beside `iid`.
   - **p_redraw ≤ 0.05 → "not identified":** D_obs is extreme under the specified null, and no defect was found.
3. **Always report:**
   - the null mean μ̂0 = mean(D_k) with its t-interval;
   - the **guard's false-alarm rate under H0-X1**, #{k: lo95_k > 0}/K, with a Clopper–Pearson interval;
   - D_obs and its original label, unchanged.

**Limits stated with the result.**
- "Consistent with the null" does not prove the absence of a defect, and it supports no satellite claim.
- Subtracting μ̂0 from the H2 contrasts is not part of X1. Any null-calibrated contrast needs its own exploratory spec, and B6 stands.

---

## (iv) Oracle clean room (fixtures only; behind the wall)

After logging:
1. **Generator facts.** For the 4 A-fields × {D2, D3} × reps 0–49 of the NC config:
   - exact orthogonality of S at ρ_S = 0 (I3);
   - max leverage h_ii (Q2a);
   - the T-column difference between the ρ_S = 0 and calibrated worlds (Q4);
   - stream-tag disjointness, asserted programmatically.
   Output `03_oracle/r5/outputs/X1_GENFACTS.json`.
2. **Chance-alignment capacity (M1, descriptive, no learner).** For each such world, the in-sample correlation of Z_S
   with `yl`, `eps_s`, Y_po(a_std) and Y_po at the lower rates, on the training cells and on the calibration cells separately. The train-versus-calibration
   agreement measures how far a chance alignment carries over. Done for `redraw` and `iid`.
3. **The module `x1_null_proxies.py` and its self-tests**, all to PASS before release to Evaluation:
   - (a) **replay identity:** fed the original `proxies` stream, advanced past the T and P draws, `redraw` reproduces the v1.2b S column byte for byte;
   - (b) a different k gives different bytes;
   - (c) the I3 orthogonality holds;
   - (d) `perm` is a permutation of the original column;
   - (e) **negative control:** a planted leaky variant `std(e) + 0.3·H_ff` fails I3 in the same check.
4. **I1 comparison.** The Oracle's block hashes against Evaluation's export.
5. **Clean-room inference** of every X1 number, from Evaluation's per-cluster X1 rows, with the infer_a12_cleanroom_h conventions (DEV-R4-38..38l):
   - D_k and lo95_k;
   - p_redraw, μ̂0 and the guard rate;
   - the attribution intervals.
   Criterion: 0 mismatches before any X1 number is printed.

Needed from the Developer before (iv): the frozen NC run configs as a configuration-only fixture (no results).

Not done here: no learner run, no read of any NC or arm result beyond the already-published NC label and interval.

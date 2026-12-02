# DEV-R4-38: inference implementation rulings for A12 §5–§8 and §13 (Developer; logged BEFORE any confirmatory endpoint is summarised or read)

These rulings are clarifications where frozen A12 (45c97442) is silent or ambiguous. Where A12 is explicit, it governs, and these rulings only restate it. They bind BOTH the production module (`v3_a12_infer.py`, Evaluation) and the clean-room module (`infer_a12_cleanroom.py`, Oracle). They are disclosed in the supplement as implementation clarifications. No endpoint value has been seen.

## Inference mechanics (A12 §6, §7)
- **R1 Statistic.** θ̂ = the mean over clusters of the cluster-level mean of Δ_w (§6). Worlds with an undefined metric are dropped, so a cluster mean is taken over its remaining worlds. A cluster with no remaining world is absent, and G counts only the clusters present.
- **R2 Primary interval and p-value.** A t interval on the G cluster means: mean ± t_{G−1, 1−α/2}·SD/√G, with SD the sample SD (ddof 1). The p-value is the two-sided t_{G−1} p-value of the mean. **Holm runs on these t p-values.** Step k (k = 1..m, sorted by p) rejects iff p_(k) ≤ α/(m−k+1), and stops at the first non-rejection. The normal/CR1 quantities of the frozen summariser eadee388 are descriptive only. Every "Holm-significant" mark in tables and figures comes from the inference output.
- **R3 α_j.** As in A12 §6: the level at which Holm tested contrast j. For a hypothesis retained after Holm stops, it is the level of the step at which Holm stopped. Intervals are reported at 1 − α_j, and TOST uses 1 − 2α_j. Unadjusted 95% intervals are also reported, labelled.
- **R4 "Agreement in sign" (§6, §8).** STRICT reading. All three must exclude 0 on the same side as the t interval:
  - (i) the t interval at 1 − α_j;
  - (ii) the BCa interval at 1 − α_j;
  - (iii) the sign test: two-sided p ≤ α_j, with n₊ − n₋ of the same sign.
  - If Holm rejects but these do not all hold, the case is **UNSTABLE**.
- **R5 BCa protocol (exactly reproducible).**
  - Clusters are sorted by their key (see R7).
  - One RNG stream per contrast: `numpy.random.default_rng(numpy.random.SeedSequence(int.from_bytes(sha256(f"V4-A12-boot|{hyp}|{contrast}|{set}|{eps}|{metric}".encode()).digest()[:16], "little")))`.
  - Resampling: `idx = rng.integers(0, G, size=(10000, G))`, giving B = 10 000 bootstrap means of the resampled cluster means.
  - z₀ = Φ⁻¹((#{θ* < θ̂} + 0.5·#{θ* = θ̂}) / B).
  - Acceleration a from the leave-one-cluster-out jackknife of the mean: a = Σ(θ̄ − θ_(i))³ / (6·[Σ(θ̄ − θ_(i))²]^{3/2}).
  - Adjusted levels: α₁ = Φ(z₀ + (z₀ + z_{α/2})/(1 − a(z₀ + z_{α/2}))), and α₂ likewise with z_{1−α/2}. Endpoints via `numpy.quantile(θ*, [α₁, α₂], method="linear")`.
  - Both implementations run in the same workspace `.venv`.
  - Required agreement: every decision and label identical; BCa endpoints within 1e-9 absolute.
- **R6 Sign test.**
  - On the cluster means; clusters with a cluster mean exactly 0 are dropped.
  - n = n₊ + n₋; exact binomial(n, 1/2); two-sided p = min(1, 2·min(P(X ≤ n₋), P(X ≥ n₋))) (the doubling convention).
- **R7 Cluster keys (§6).**
  - A-field: (geometry, rep).
  - Geometry B: (rep, mine). Each B geometry (B:6D7C, B:B0CF) is one mine layout, so the key is (B-geometry, rep). The code asserts one mine per B geometry.
  - A cluster pools that rep's configurations within the contrast's set.

## H1 (A12 §3, §5, §7, §8)
- **R8 CertiN in Δ_w** = rule (3) (V3-CRC) on D1–D4, plus rule (5) (V3-CRC-D5cert) on D5 (A12 l.127). Group A (rules (4) and (5)) is reported alongside, with no claim. Rule (4) is the per-group variant, on the designs where v3 defines it (Evaluation states which in the output).
- **R9 Validity guard for H1.**
  - A method "fails" in a contrast iff at least one configuration of that contrast's set has validity_hi > ε + 0.01 on **R_cert** (the deployment target; A12 l.228, l.265). The sets: the A-field contrast has 4 geometries × D1–D5 × K0/K10 = 40 configurations at that ε; geometry B has 2 × 10 = 20.
  - valid_arm = CertiN holds; valid_ref = comp_valid = the comparator holds on R_cert.
  - If CertiN itself fails, the generator stops and the Developer handles it (A12: "reported as failing, its savings are not used for a GAIN claim").
- **R10 Own-target counts.**
  - Group B's own target is R_pool, the pool risk over all CAL cells (true_risk_cal), as in R4_COMPARATOR_TABLE_DESIGN.md (A12 §5: "on its own target").
  - The P14 own-target slot is DROPPED: its own harm event is not computed in the simulation. The table note says "not computed".
- **R11 Groups C–E** as in v3: band policy = P6, uncertified prescription = P1. Context only, with no claim.
- **R12 Counts and Table A.**
  - R4H1-ncfg = 40 (A-field); B reports its own 20.
  - Table A "N saved" = θ̂ of R1 for the method's own N_saved (not Δ), over the A-field configurations at that ε, on (geometry, rep) clusters.

## H2 (A12 §7, §8; DEV-R4-21)
- **R13 Validity for H2.**
  - The contrast's set = the 8 primary configurations (4 A-field geometries × D2/D3, K0), at the contrast's ε, calibrated ρ.
  - valid_arm = the arm meets in all 8; valid_ref = T meets in all 8.
  - nfail = #configurations where the arm fails and T meets (DEV-R4-21); ncfg = 8.
  - GAIN requires valid_arm AND valid_ref (§8 "both arms").
  - A Holm GAIN with nfail > 0 gives **B7**.
  - If T itself fails in any configuration, the generator stops and the Developer handles it, because it is a CertiN validity failure. The B7 sentence must not be used for a T failure.
- **R14 Pure-Sentinel-2 row.** Computed as the frozen summariser does (arm S − arm T at the pureS2 label). Its LABEL must match the arm's actual covariate set, read from the runner/generator code ("terrain + Sentinel-2 only", or "Sentinel-2 without terrain"). Evaluation reports the code lines. The computation is unchanged.
- **R15 R4H2-valid set:** calibrated ρ, both ε, arms T/TS/TP/TPS, the 8 primary configurations: 64 arm × configuration × ε cells.
- **R16 Deferral share** follows R1. The undefined worlds are dropped, and the number of dropped worlds per arm is reported.
- **R17 Negative control (§8 M4):**
  - the metric is N_saved (all-CAL, DEV-R4-8);
  - ρ label = zero; contrast TS − T; the 8 primary configurations; both ε;
  - leak iff the unadjusted cluster-t lower 95% bound > 0 at either ε.

## H5 (A12 §13)
- **R18 Validity for H5.**
  - nfail_e20 = #geometries where D6@0.20 fails and D2 meets at ε = 0.20; nfail_e10 likewise at 0.10.
  - h5.nfail = nfail_e20, which decides case A5 for the primary contrast (wording rule 1).
  - A secondary-contrast failure (nfail_e10 > 0) is reported in its own Section-VI sentence as failing, and its savings are not used. If no approved sentence exists for that case, the generator stops.
- **R19 Clusters:** (geometry, rep) = world.
- **R20 All-CAL N_saved for H5** = n_saved_all_cal (DEV-R4-15). The code asserts equality with true_n_saved_cal.
- **R21 Learning metrics** (reps 1000–1199 only):
  - per design, the mean and 95% t interval over worlds;
  - plus the paired D6@ε − D2;
  - D2's learning row is shared by both ε.

## Figure feed (Manuscript's contract)
- **R22 One estimand per method:** each method's OWN risk target (R_cert for groups A and C–E and for CertiN; R_pool for group B), as gen_a12_figs' y-axis states.
- **R23 Geometry values:** "ALL" = the pooled 4 A-field layouts; B rows carry geometry = "B".
- **R24 Negative-control rows** carry sensitivity = "negative_control". Manuscript draws the NC explicitly as a distinct guard marker (its filter is updated; a tool change, not a rule change).

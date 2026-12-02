# DEV-R4-38g: output conventions so the two A12 inference builds can be compared exactly (Developer; BEFORE any confirmatory summary)

Source: the mock comparison of clean-room infer_a12_cleanroom_d (81221724) against production v3_a12_infer (540cc079) on the 10 FABRICATED scenarios (shared/fixtures/mock_a12/csv). The NUMERICAL results agree: θ̂, se, p_t, the t, TOST and BCa intervals, and the sign-test p. The remaining differences are conventions, ruled here. Both builds implement exactly these. The layout is the clean-room layout d (2530c738), with the clarifications below.

## G1 Holm ordering with near-ties (refines 38b P8)
- Sort key = (float(f"{p_t:.12g}"), order).
- So p-values equal to 12 significant digits are ties, broken by the A12 reporting order.
- Example: sc5 B-set p-values 0.9155774657156642/…646 differ only in the last ulp.

## G2 holm_order format
- A list of objects {contrast, set, eps, metric}, as in layout d.

## G3 STOP records (38d)
- Kept: family, contrast, set, eps, metric, order, primary, G, n_worlds_dropped, theta_hat (if G = 1, else null), holm_step, alpha_j, case = "STOP", notes.
- EVERY other inferential field is null: se, p_t, all interval ends, tost_equiv, sign_*, agree_*, valid_arm, valid_ref, nfail, ncfg, claim_eligible.
- The family-level nfail_e10 / nfail_e20 exclude STOP contrasts (null if their contrast is STOP).

## G4 Outside-family and NC contrasts with G < 2 (P7)
- theta_hat if G = 1; every interval end and every sign_* field null.

## G5 claim_eligible
- = (case ∈ {GAIN, LOSS}). It is false for every other case, including B7, A5, the comparator overrides, UNSTABLE, NMC and INCONCLUSIVE, and for STOP (null per G3).
- Abstract eligibility (only primaries) is decided by the wording generator, not by this field.

## G6 nfail / ncfg per family (contrast records)
- **H1:** nfail = #configurations in the contrast's set where the COMPARATOR fails on R_cert (validity_hi > ε + 0.01); ncfg = the set size (40 for A, 20 for B). valid_arm = CertiN holds in all; valid_ref = the comparator holds in all.
- **H2:** as R13. nfail = #configurations where the arm fails and T meets; ncfg = 8.
- **H5:** nfail = #geometries where D6@ε fails and D2 meets, at that ε; ncfg = 4.

## G7 exceed_counts targets (38b P9 / R10)
- R_cert rows for EVERY method.
- R_pool rows ONLY for the group-B comparators (IPW-CRC, iid-CRC, LTT-GREG).
- No R_pool rows for CertiN, group A or groups C–E.

## G8 Family strings in output records
- "H1", "H2", "H5", "outside", "negative_control" (exactly these). Input aliases are accepted.

## G9 Outside-family record fields
- Exactly layout d's D7 list: family, contrast, order, primary, eps, set, metric, G, n_worlds_dropped, theta_hat, se, t_lo_95, t_hi_95, bca_lo_95, bca_hi_95, sign_npos, sign_nneg, sign_nzero, sign_p.
- No α_j, Holm or agreement fields.

## G10 negative_control record fields
- family, contrast, set, eps, metric, G, n_worlds_dropped, theta_hat, t_lo_95, t_hi_95, leak.

## G11 h5_learning design labels
- Levels: "D2", "D6@0.10", "D6@0.20".
- Paired: "D6@0.10 - D2", "D6@0.20 - D2" (one space either side of the hyphen).
- kind ∈ {level, paired}.

## G12 deltas_without_contrast
- Both builds emit it: a sorted list of delta keys (family|contrast|set|eps|metric) present in deltas.csv but absent from contrasts.csv. It is empty when there are none.

## Acceptance
- compare_infer_b (d5b7ac17) must report 0 mismatches on all 10 mock scenarios before any real use.
- Under the logged rule: discrete EXACT, BCa 1e-9 absolute, other floats 1e-12 relative, null = null.

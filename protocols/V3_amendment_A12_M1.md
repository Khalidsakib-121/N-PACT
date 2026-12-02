# Amendment A12-M1 (DRAFT, frozen at its freeze-log row): M1 verification record and H5 execution pins

**Purpose.** Frozen A12 (45c97442) made H5 conditional on the M1 verification. This addendum records that verification, pins the H5 code and states the clarifications. **It changes no H5 claim rule, endpoint or hypothesis family. It records one disclosed correction to a descriptive, no-claim metric (§3a; DEV-R4-22).**

## 1. M1 verification (all logged)
- **Theory:** `03_oracle/v3/math/v3_11_cert_design.tex` 288214b8. It contains:
  - the Theorem "Exactness under D6";
  - Prop. power/allocation: J is a conservative lower bound; the Z = 1 maximisers are step points; Z ≥ 2 uses exhaustive enumeration with a lexicographic tie-break;
  - Prop. fewer/larger groups, with the equality condition corrected and the inclusion under condition (C).
- **Exact enumeration:** `03_oracle/v3/ref/outputs/D6_ENUM_CHECK.json` b1905784.
  - Validity: 336 one-zone and 122 two-zone enumeration rows. The maximum E[R] is ≤ ε everywhere and equals ε, so the bound is sharp.
  - Script: `03_oracle/v3/ref/d6_enum_check.py` 25bc23e2. Optimiser tests: `shared/fixtures/cert_design/test_cert_design.py` 409c2968.
  - The negative controls (no +1 terms; a non-uniform within-zone design) violate the bound, as they must.
  - P(full) = P_all exactly (471 rows). E[N_saved_cert] at g = f equals J. The optimiser equals the enumerated argmax in 77/77 cases.
- **Independent clean-room implementation:** a fresh, context-free agent was briefed only with `03_oracle/v4/D6_STATEMENT_CLEANROOM.md` 9a1c1154 and the inputs `D6_REFERENCE_INSTANCES_INPUTS.json` 4f7eba7a. It matched the Oracle reference on **20/20 instances and 40/40 option rows**, with 0 mismatches: identical allocations including lexicographic tie-breaks, step points, P_all and J within 1e-9, and the same chosen design and Z (`shared/fixtures/cert_design/D6_CLEANROOM_COMPARISON.json` 15e46732; code in `shared/fixtures/cert_design/cleanroom_d6/`).
- **Hostile mathematical read:** `07_literature/R4_HOSTILE_READ_V3_11.md` (sha b0c8de4b74fe9dd6143500727d0b3bd042f2cefab7d1458ab0b7afe49d252dec). The first read gave 13 items (rulings DEV-R4-14). The second read on 288214b8 is a PASS: all 13 resolved, every proof re-derived, and an exhaustive check of Prop. merge (ii) on 80,096 instances found 0 violations.

## 2. H5 execution pins
- `shared/fixtures/cert_design/cert_design.py` 474314f8.
- `shared/fixtures/cert_design/d6_design_b.py` 88338db5. It takes the runner's A12 hash split (train_c), shared with the D2 base world (DEV-R4-23).
- `06_evaluation/v3/v3_a12_h5.py` 9afdc53e256c0b076380959f27007310bda76bd566d637be609e4ee9780dbf5f.
- `06_evaluation/v3/v3_a12_h5_run.py` 2fb35d6ee108c82071696bfc0fed395a23c6effeb1d6a4c9330f3897c8eeedf1.
- `06_evaluation/v3/v3_a12_launch2.py` 9c6b4dd875dc7d847d71a5041450ef457888c7e71030fa380571b30b77e34aaa. It runs H5 after H2, then H1 cheap, then H1 costly, re-asserting every A12 pin.
- The pre-pin smoke test: one DEV world, structure and timing only (`runs/a12/v4/H5_SMOKE.json` a5536067e1afc9fa37eaed359a5f6171fd3aff556adb91b95ac9018a57b161c6).

## 3a. Disclosed correction to a descriptive (no-claim) output
- **Descriptive learning metrics (DEV-R4-22).**
  - IMSE = the mean over experimental cells and atoms of (cross-fitted symmetrised q50 − μ_c(a))², using 5 learning folds paired across designs.
  - Atom-identification share: δ = 5% of the world's median observed TRAIN yield (CertiN's own δ), on both sides. The fitted atom is min{a : q50_cf(x, a) ≥ q50_cf(x, a_std) − δ}; the true atom is min{a : μ(a) ≥ μ(a_std) − δ}. The share is the mean over experimental cells of 1{fitted = true}.
  - Both are reported as paired D6 − D2 differences, with no claim.
  - **Compute rule (pre-stated):** both learning metrics are computed only on reps 1000–1199 (200 reps). All claim-bearing H5 endpoints (N_saved_cert, N_saved, validity, chosen Z) use all reps 1000–1499.
  - The frozen §13 TRAIN-fitted metric is replaced, because it is identical in D2 and D6 by construction.

## 3b. Clarifications. These record wording that was not explicit; no rule changes.
- **Endpoint scale.** v3_11 writes N_saved_cert as a sum; A12 §13 writes it as the CAL mean (1/n_CAL)·Σ. They differ by the fixed factor n_CAL, which is identical in paired D6/D2 worlds, so J/n_CAL is the lower bound on the A12 endpoint.
- **Tie tolerance.** Relative 1e-12 in the D6 optimiser (§4–§6 of the clean-room statement).
- **Prop. merge (iii)** carries no ordering in general. Literature also found a J-level instance where the zoned design beats the merged design with the SAME K and U: ε 0.1, r 0.05, k (8, 10), u (1, 30), with P_all higher by 0.198. It does not beat the best merged design. With a common rate, no case was found where zoning beats the best single-group design; this is a numerical observation, not a theorem.
- **Planning inputs (DEV-R4-22).**
  - Per-atom OLS for relative yield on other A-fields' observed D2 data, leave-one-field-out, planning reps 10000–10001.
  - Planning failure rate: r(x, d) = Φ((m(x, a_std) − 0.05 − m(x, d)) / σ_d).
  - Zones are equal-count bins of the predicted one-step loss, with Z ∈ {1, 2, 3} chosen by J.
  - Zones and d_z come from the T and P proxy families only (never S).
- **Earlier wording corrected.** "Z = 1 beats zoning at about 60 CAL cells" (DEV-R4-12) is not general (CORRECTION row). Z is chosen per world.

## 4. Statement
Before this addendum's freeze row:
- no D6 or H5 confirmatory world has been run;
- the H2 block of the A12 confirmatory run is in progress under its own pins;
- no H2, H1 or H5 endpoint has been summarised or read.

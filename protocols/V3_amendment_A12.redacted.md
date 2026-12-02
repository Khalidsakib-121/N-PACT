<!-- FROZEN COPY of 07_literature/A12_FINAL_draft.md (source sha c7ec371098d7a1ffd8f08299346556f22266547ced1cffdb0c042a9297e9d666), produced by the Developer at the A12 freeze. -->
> **FREEZE NOTE (Developer).** A12 is frozen at the time of its freeze-log row. The grid, runner and summariser shas are filled above. The response-learning metric is defined in §13. The ONLY open item, `v3_11_cert_design.tex` `[VALUE: logged sha]` with the M1 verification (exact enumeration, clean-room pass), concerns H5 alone: it is recorded in a later addendum A12-M1 that changes NO H5 rule, and H5 runs only after that addendum; if verification fails, H5 is not run. M2 (§14) is frozen before §9.4.0 step 5 or excluded. No v1.2 or v1.2b world has been generated for an endpoint and no R4 real-data outcome has been read at this freeze.

# Amendment A12: R4 hypotheses, paired satellite test, endpoints, inference and claim rules. READY TO FREEZE, pending the Oracle items listed in §12

**Merged by PROJ-Literature, 2026-11-13.**

**Sources:**
- `07_literature/A12_DRAFT.md` (hypotheses and claim rules);
- `03_oracle/v3/A12_paired_ablation_PROTOCOL_DRAFT.md` (sha 0a9bfe7f…; statistics);
- `GENERATOR_SPEC_v12.md` (d2ed985a…), `v3gen_v12.py` (3677cd5c…) and **`v3gen_v12b.py`**, the R4 generator (b6087bd6…, GEN_VERSION 1.2b, logged 2026-11-12T06:53:15Z), with its pairing test `tests/test_v12b_pairing.py` (ccd0aada…, 4/4 PASS);
- `03_oracle/v3/ref/outputs/V12_CALIBRATION_c.json` (4a7fae5e…; the v1.2b calibration) and `V12_CALIBRATION_c_TABLE.json` (6d626cdf…); `V12_CALIBRATION_c_B.json` (ce9d6625…; geometry B); `03_oracle/v3/V12B_MODEL_STATEMENT.md` (d870b28a…; the plain-language model statement for the Supplement). The earlier V12_CALIBRATION.json (e425f968) is superseded.
- `03_oracle/v3/math/v3_10_NOTES.md` (core and missing-outcome results);
- freeze-log rows DEV-R4-1 to DEV-R4-20, DEV-R4-4b, DEV-R4-8b, the CORRECTIONs to DEV-R4-5, DEV-R4-8b and DEV-R4-13 (3), the A12 score-decision row, `SCORE_DECISION_FINALCONV.json` (c9bf4226), and the erratum to V12_CALIBRATION_c;
- `shared/protocols/V3_protocol.md` §4 and `06_evaluation/v3/v3_sim_summarise.py` (lines 6, 117), the v3 validity criterion, and `V3_amendment_A7.md` (the v3 replication plan);
- the Developer's rulings of 2026-11-13.

**Status:**
- No results. To be frozen and hash-logged in `V3_FREEZE_LOG.md` **before** any v1.2 or v1.2b world is generated for endpoints and before any R4 real-data computation.
- **READY TO FREEZE pending** the items in §12 (Open), all from the Oracle or the Developer. Every other item is logged and quoted with its sha. The Developer's binding rulings on the merge points (2026-11-13) are applied throughout and recorded below.

## Rulings record (Developer, 2026-11-13, binding)
- **M1.** Holm across the four H2 contrasts at α = 0.05. The order is the reporting order. A contrast **must not** carry an abstract claim unless it is the primary contrast (TS − T, calibrated, ε = 0.20). The title is fixed (§8, DEV-R4-7).
- **M2.** Core reading: **exact** only under invariance (I); the bound min{ε/p_L, ε + 1 − p_L} if p_L > ε; "design-conditional" if p_L ≤ ε.
- **M3.** Secondary endpoints carry no claims.
- **M4.** The negative control fails only on a GAIN at ρ_S = 0.
- **M5.** H1 configurations as in §3; only common reps are compared.
- **M6.** R4SET9, as listed in §4.2. `prev_yield_median` is included, and is NaN where no previous-crop yield exists.
- **M7.** The high-fidelity point is the **per-field v1.1-like** value, not a constant.
- **M8.** The per-field ρ_S = max(Sentinel-2 real, Landsat real).
- **M9.** Seeds "V4" and "V4-A12-boot".
- **M10.** The manuscript reports kg N/ha. Primary reading of the henrys 2018 atoms: lb N/ac (×1.12085). Alternative: lb urea/ac (×0.46 × 1.12085).
- **M11.** R5-WC (the worst-case row) is retired and replaced by Prop. missing. R5-INT (the interior rule) is amended for henrys 2018.
- **R8.** The two statistics are the omnibus covariate-balance p and the join-count p.

---

## 0. Scope
1. **What A12 adds.** New hypotheses and new runs. No v3 result, rule or endpoint changes. The v3 results are generator v1.1 results, and they stay reported as such.
2. **Why a new generator** (DEV-R4-1).
   - **(i)** In v1.1 the simulated truth is built from the analyst's covariates:
     - in A-field worlds, productivity is the mean of all seven standardized observed covariates, three of them Sentinel-2 (median and latest pre-application NDVI, and the clear-date count);
     - in the synthetic layout and in geometry B, productivity = 0.6·F_elev + 0.4·F_ec, and the covariates [elev, slope, ec, prev_ndvi] contain the same fields.

     Any v1.1 satellite effect is therefore circular.
   - **(ii)** The v1.1 driver of the optimum rate described as slope is the elevation column.
   - Neither affects validity, because Theorem 1 holds for any fixed potential outcomes. **The R4 satellite test uses v1.2b only.**
3. **Method.** CertiN; rules (3), (4) and (5) are the v3 rules, unchanged.
4. **Seeds and replicates.** Every R4 stream uses the namespace **"V4"**, which is disjoint from every v3 stage-1, stage-2 and DEV seed. The generator version string is **"1.2b"** (it enters every stream hash).
   - **Replicate ranges (DEV-R4-18):** reps **1000–1499** (R = 500) for CertiN, the inexpensive comparators, H2 and H5; reps **1000–1099** (R = 100) for the costly baselines P9, P9-full, P10 and P11.
   - All are disjoint from the DEV reps 0–499, and the runner asserts this.
   - **Calibration input:** `shared/fixtures/v4_calib/V4_CALIB_RUNNER.json` (fa83a81b), converted from V12_CALIBRATION_c and c_B, parameters only. The A-field geometries are listed per field; `_default` is the B transfer rule for B:6D7C and B:B0CF.

## 1. Hypotheses
- **H1, utility on a consistent target.** On the common target R_cert, CertiN's nitrogen saved is compared with each fixed group-B method (IPW-CRC, i.i.d. CRC (P13), LTT-GREG) on the same worlds. This is a two-sided estimation question; no direction is presumed.
- **H2, satellite value (paired).** Adding pre-application satellite covariates to terrain changes CertiN's certified nitrogen saved, on worlds that are identical across arms.
- **H3, reproducibility: closed (DEV-R4-3).** The production and clean-room implementations differ only in their inputs: the covariate set and the feature order passed to the gradient-boosting learner. With identical inputs, they give identical predictions and decisions on all calibration cells. A12 therefore fixes, for every new analysis, one covariate set, one base column order, and an order-symmetrised learner over a fixed sequence of column orders (§4).
- **H4, real-data scope.** Real-data claims are limited to what the design supports (§9).

## 2. Generator, calibration and arms
1. **Generator v1.2b** (derived from v1.2 by the Oracle; it replaces v1.2, which could not match the real development fields jointly).
   - The truth comes from latent fields only: L_prod, a standardized Matérn(1.5) field; L_resp, orthogonalized to L_prod; and the field-fixed latent field of the unexplained-heterogeneity term. It is never built from observed covariates.
   - The v1.1 code path is unchanged for P, a\*, b, a_std, noise, D1–D5 and K0–K13.
   - D3–D5 strata are terciles of L_prod.
   - No data-quality variable (clear-date or observation counts) enters the truth or any proxy.
2. **Covariate families.** Each family is a noisy proxy Z = ρ_f s_f + √(1−ρ_f²) η. Its fidelity corr(Z, s_f) = ρ_f holds exactly in every world.
   - **Terrain signal:** s_T = std(cos φ_T L_prod + sin φ_T L_resp).
   - **EO signal (P and S):** s_f = std(cos φ_f H_ff + sin φ_f L_resp), where H_ff = std(√(1−fu) L_prod + √(0.7 fu) latent) is the field-fixed productivity pattern. This includes variation that terrain does not explain. On the development fields, the satellite covariates explained yield variation beyond terrain: the per-field partial correlations given terrain are the calibration targets recorded in V12_CALIBRATION_c (`fields.*.targets`).
   - **Noise η** is orthogonalized in-sample to (1, L_prod, L_resp, latent).
   - **T**, terrain;
   - **P**, prior-season EO: the fallow-season peak NDVI, which is satellite-derived;
   - **S**, pre-application EO, Sentinel-2 **or** Landsat.
3. **Calibration (per development field; V12_CALIBRATION_c, joint).** Each family has a fixed number of columns: n_T = 4 and n_S = n_P = 1.
   - **Terrain** (ρ_T, φ_T) is set so that the simulated **adjusted** R² of yield at a_std on the four terrain columns equals the real value.
   - **Imagery** (ρ_S, ρ_P) is set so that the simulated partial correlation with yield at a_std, given terrain, equals the real value.
   - **Method.** Values are solved by numerical inversion per geometry. All targets are met within 0.05.
   - **φ_T is a stated model assumption.** Yield-at-a_std statistics do not identify φ_T, so it takes the protocol default 1.0 where that attains the terrain target, and otherwise the largest value in {1.0, 0.8, …, 0} that does. This means terrain carries less nitrogen-response information than the earlier placeholder.
   - **φ_P = φ_S = 0** (generator default): the imagery families observe the field-fixed productivity pattern only.
   - A negative real partial correlation gives ρ = 0 (clipped; stated).
   - A value above the attainable maximum gives ρ = 1 (capped; stated).
   - **Final values (V12_CALIBRATION_c, `fields.*.final`):**

     | Field | ρ_T | φ_T | ρ_P | ρ_S (source) | ρ_S Sentinel-2 only | ρ_S v1.1-like |
     |---|---|---|---|---|---|---|
     | sec1east 2017 | 0.87 | 0.0 | 0.815 | 0.882 (Landsat) | 0.596 | 0.953 |
     | sec1west 2016 | 0.925 | 0.6 | 0.697 | 0.047 (Landsat) | 0.0 | 0.735 |
     | sec1west 2019 | 0.611 | 0.6 | 0.512 | 0.613 (Landsat) | 0.0 | 0.38 |
     | sec35middle 2018 | 0.721 | 0.6 | 0.405 | 0.653 (Sentinel-2) | 0.653 | 0.664 |

     The Sentinel-2 real partial correlations on sec1west 2016 and 2019 are negative, so they are clipped to 0.
   - **Geometry B** (V12_CALIBRATION_c_B, ce9d6625): a stated **transfer rule**, not calibrated to B, because no real B statistic exists. Each parameter is the median of the four A-field values: ρ_T = 0.7955, φ_T = 0.6, ρ_P = 0.6045, ρ_S = 0.633, with n_T = 4 and n_P = n_S = 1. It applies to B:6D7C and B:B0CF, for **H1 only, arm TPS**.
   - **Column counts** n_S = n_P = 1 and n_T = 4 are **set explicitly in every run config**, because the generator default is n_S = 2.
   - **Verification:** confirmed through v1.2b. `calibrate_v12c.py` imports `v3gen_v12b` and verifies through its `generate` with n_S = n_P = 1 explicit. Only the c.json definition text ("v3gen_v12.generate") was stale; the erratum `V12_CALIBRATION_c_ERRATUM.md` (01349ffa…) is logged. c and c_B stand.
   - The v1.2 values (e425f968) are superseded and are not quoted.
4. **Arms (four, identical worlds).**
   - **T** (terrain only);
   - **TS** (+ pre-application EO);
   - **TP** (+ prior-season EO);
   - **TPS** (all three).

   The learner settings (A8), the recommendation (A6.1), rule (3), ε and the candidate set are identical across arms. Only the covariate columns differ.
5. **The ρ_S grid (paired, same worlds).**
   - **0**, the negative control: spatially structured but uninformative;
   - **calibrated** (item 3);
   - **high = the per-field "v1.1-like" value** (M7): ρ_S set so that the partial r equals what v1.1 produced on that field (the table above).
   - All grid values are **per geometry** from `V4_CALIB_RUNNER.json` (rho_S, rho_S_v11_like, rho_S_pure_S2); no single global number is used (DEV-R4-18).
6. **Sensitivity arm (exploratory, §11).** **Pure Sentinel-2:** ρ_S = the Sentinel-2-only calibrated value per field (the table above).
7. **Pairing.**
   - Guaranteed by construction: the truth streams are keyed on a configuration key that excludes all proxy parameters, and every family is drawn in every arm. This is tested by `tests/test_v12b_pairing.py` (ccd0aada…, 4/4 PASS): byte-identical truth, assignment and split across arms and the ρ grid; exact fidelity; ρ = 0 proxies uncorrelated with the truth.
   - **Re-asserted at run time:** Y_po, A and train_c are byte-equal across arms and across the ρ_S grid for every world. Any mismatch stops the run.

## 3. Configurations and replications
- **H2 primary:**
  - geometry A-field (the 4 development layouts);
  - designs D2 and D3;
  - knob K0;
  - calibrated ρ;
  - ε ∈ {0.10, 0.20};
  - **R = 500** reps per configuration, the same for every arm.
- **H2 secondary** (reported, no confirmatory claim):
  - the high ρ_S point (the ρ_S = 0 negative control runs with the primary configurations at R = 500, §8);
  - the sensitivity arms;
  - D1 and D4;
  - K12;
  - (geometry B is **not** in H2: its calibration is a transfer rule for H1 only, arm TPS);
  - **R = 500** (reps 1000–1499), the same for every arm (DEV-R4-20; the earlier "R = 200" is superseded).
- **H1** (M5, scope ruling 2026-11-13). **"CertiN" in H1** means the valid rule for each design, as in v3: rule (3), the pooled fixed-count CRC, on D1–D4, and rule (5), the swap-weighted certificate, on D5.
  - geometries:
    - **primary:** A-field (the 4 development layouts, calibrated fidelity);
    - **secondary:** the v3 geometry-B layouts B:6D7C and B:B0CF, labelled "fidelity by transfer rule (median of A-field calibration)" (V12_CALIBRATION_c_B). The method comparison within each B world is fair, because every method shares the world; only its realism is less certain.
  - designs D1–D5 × knobs K0 and K10;
  - arm **TPS**, calibrated ρ;
  - **R = 500** for CertiN and the inexpensive set P1–P6, P8 and P12–P14 (P7 was dropped, A5.2), together with the CertiN-family methods. This includes **all three group-B comparators**.
  - **R = 100** only for the costly context baselines, as in v3 (A7 stage 2; DEV-R4-8): P9 (R-learner random-forest CATE), P9-full, P10 (GWR, own implementation) and P11 (random-forest S-learner).
  - **Common reps only:** every contrast uses only the reps that both methods share (reps 1000–1099 for the costly context rows, DEV-R4-18), so every contrast stays paired.
  - **Compute check (before the freeze):** Evaluation's estimate is 8–11 h with 8 workers, within the 16 h limit, so geometry B is **not trimmed**: both v3 layouts B:6D7C and B:B0CF stay in H1.
- **Fixed in advance:** no interim looks and no early stopping.

## 4. Score and covariate set, frozen before the first V4 seed
1. **Score.** The learner, its hyperparameters and the margin score g(u) are fixed on development worlds (DEV seeds). **Score decision: the A6 margin is kept** (`SCORE_DECISION_FINALCONV.json` c9bf4226, applying the rule below). Compared with A6, both shortfall-probability variants saved significantly **less** nitrogen on DEV: P-interp by 0.146 / 0.297 kg N/ha and P-clf by 0.108 / 0.453 kg N/ha at ε = 0.10 / 0.20, with every CI below 0. All three scores met the validity criterion in 70 of 70 configurations. A first decision file (`SCORE_DECISION.json` 61cfafb2) dropped worlds with an empty target set. It is superseded, kept for the record and disclosed; the deciding file counts those worlds as 0.
   - **Score-C rule (DEV-R4-8 and DEV-R4-8b, logged before the C result was read).** The shortfall-probability score replaces the A6 margin **if and only if**, at **both** ε (0.10 and 0.20), pooled over the DEV configurations of the C run:
     - (i) the paired mean N_saved difference (C − A6, same worlds) has a cluster-robust 95% **lower** limit > 0, with clusters = geometry × rep over all DEV configurations at that ε; **and**
     - (ii) C meets the validity criterion (§8) in **every** DEV configuration in which A6 meets it.
   - **The two variants.** The rule is applied separately to two variants:
     - P-interp: minus p̂ from monotone interpolation of the three predicted quantiles;
     - P-clf: minus p̂ from a monotone gradient-boosting classifier.
   - **Choice.** If exactly one variant passes, it is chosen. If both pass, P-interp is chosen. If neither passes, **the A6 margin is kept**. No other criterion is used. The validity check in (ii) uses the §8 criterion, ≤ ε + 0.01 (CORRECTION to DEV-R4-8b).
   - **Independence.** Selection uses DEV worlds only, independent of the V4 confirmatory seeds and of every confirmatory calibration set, so it does not affect Theorem 1 on confirmatory data (Oracle Prop. score). **Learner (DEV-R4-4):** the gradient-boosting quantile learner is order-symmetrised; its predictions are averaged over P fixed column orders, because single-order fits break exact split-gain ties by column position.
   - **Order-stability record.**
     - P = 8 failed the order-stability test (max mean disagreement 9.6%, sec1west 2016; `SYMM_META_P8.json` 3e40d95c).
     - P = 16 failed on one DEV field only (sec1west 2016, 6.4%; `SYMM_META_P16.json` eeb01fbd).
     - The fallback DEV-R4-4b (logged before the P = 16 result) therefore applies.
   - **Order sequence (fixed):** the identity order, followed by column permutations drawn with seed tag **"V4-perm"**. Every analysis takes its orders from this one sequence.
   - **Simulations: P = 16** (the first 16 orders). The measured residual order instability per DEV field is reported as a stated limitation of the prescription; validity is unaffected.
   - **Real data: P = 64.**
     - **Ensemble 1** (orders 1–64) decides the verdict.
     - **Ensemble 2** (orders 65–128, disjoint) is computed only to report the decision disagreement. If the two ensembles give different verdicts, both are reported and **certification is not claimed**.
     - **DEV residual (`SYMM_META_P64.json` 61a97fb3):** the mean cell-decision disagreement between the two disjoint 64-ensembles is 0.5 / 4.3 / 1.6 / 1.0% on sec1east 2017 / sec1west 2016 / sec1west 2019 / sec35middle 2018, all ≤ 5% (accepted). The **worst single split is reported: 34.6% on sec1west 2016** (`SYMM_ACCEPTANCE_P64.csv`).
   - **Comparator learners (DEV-R4-7).** Comparators that consume quantile predictions (IPW-CRC, i.i.d. CRC, LTT-type methods and the band policies) use the **same** order-symmetrised quantile model as CertiN. Methods with their own models (kriging, causal forest, GWR, plug-in optima) keep their own learners.
   - All of this is hash-logged before the first V4 seed, with no tuning on confirmatory worlds.
2. **Real-data covariate set (all new real-data analyses).**
   - **R4SET9** (FROZEN, `SYMM_META_P8.json` 3e40d95c; on 1 of 4 DEV fields, sec1west 2016, it is worse than the 14-column production set, a documented artefact of that set's quality columns), in this exact order: `[rate_kg_ha, elev_m, slope_deg, northness, eastness, ndvi_pre_median, ls_ndvi_pre_median, prevseason_peak_ndvi, prev_yield_median]`;
   - `prev_yield_median` is NaN (handled natively) where no previous-crop yield exists, and Evaluation states its source year per field-year;
   - **rate first**;
   - no observation counts, no missing indicators, no `*_latest` columns.
3. **Simulation column order:** rate, then T, P, S (each family's columns in index order), whatever the arm.
4. **Reproducibility check before any new real-data analysis.** Production and clean-room, on this set and order, must give identical decisions on the henrys 2016 calibration cells **with the order-symmetrised learner (P = 64, ensemble 1), the same orders and the same seeds** (a re-run of the RECON_REFIT_IDENTITY check). A failure stops the analysis.
5. **Split rule (DEV-R4-16), for ALL new R4 analyses** (V4 simulations, henrys 2018, and any descriptive re-analysis).
   - The TRAIN/CAL split is assigned by a keyed hash of the **cell identity**: sha256 of `V4-split|<field_or_world>|<cell_id>`, mapped to a uniform and thresholded at the design's TRAIN fraction.
   - The cross-fit folds use the tag `V4-fold` in the same way.
   - A change of the analysis population therefore does not re-draw the split of the remaining cells.
   - The split is fixed before outcomes and is independent of the assignment, so Theorem 1 is unaffected.
   - Implementation: `06_evaluation/v3/v3_a12_split.py` (b8dfa2ef; removal and addition invariance self-test PASS).
   - The frozen v3 results keep their original, position-based rule.

## 5. Endpoints (per world, per method or arm, ε ∈ {0.10, 0.20})
| | Endpoint | Definition |
|---|---|---|
| (i) **primary** | N_saved | Mean over the **calibration (CAL) cells** of (rate[a_std] − rate[d̂])·1{prescribed}, in kg N/ha. Here prescribed = 1{s ≥ λ̂ and d̂ ≠ a_std}, with the deployed λ̂ |
| (ii) | Deferral share | The share of recommended-lower CAL cells that are **not prescribed** (undefined if there are none) |
| (ii′) | Prescribed share | Mean over CAL of 1{prescribed} |
| (iii) | Realized R_cert | Computed exactly from Y_po (validity guard) |
| (iv) | Certification power | 1{λ̂ < ∞} |
| (v) | Prediction skill (secondary, descriptive; DEV-R4-19) | On the CAL cells at their assigned rate: the pinball loss of q̂_0.5, and the Brier score of the shortfall event |

- These are the simulation definitions (DEV-R4-8). N_saved_cert (§13) and N_saved come from one implementation for all designs: `06_evaluation/v3/v3_a12_endpoints.py` (fab503ab; hand-counted self-test PASS).
- **Real data (DEV-R4-8)** report N_saved **both** as the deployed-map mean over **all** analysis-region cells (TRAIN + CAL; the farmer-facing quantity) and as the CAL mean. The cross-fit evaluation-fold mean is the verdict-relevant quantity.
- **H1 estimand:** Δ_w = N_saved(CertiN) − N_saved(M), for each fixed group-B method M.
  - Group A (rules (4) and (5)) is reported alongside.
  - There is no oracle (per-configuration best) comparator.
  - For each M, its count of configurations exceeding ε on R_cert and on its own target is reported next to its savings. A saving by M where M exceeds ε on R_cert is reported as "saves more while exceeding the deployment target".
- **H2 estimand:** Δ_w = N_saved(arm) − N_saved(T).

## 6. Dependence and inference
- **Cluster.** Configurations share the field (geometry, latent and proxy streams) at a given rep. The cluster is therefore (geometry, rep) for A-field and (rep, mine) for B. Configurations sharing random numbers are never treated as independent.
- **Statistic.** The mean over clusters of the cluster-level mean of Δ_w.
- **Primary interval.** A t interval on the cluster means.
- **Sensitivity intervals.**
  - a cluster bootstrap, BCa, B = 10 000, seed "V4-A12-boot";
  - a sign test on the cluster means.
- **Claims.** A GAIN or LOSS claim requires the Holm decision (§7) **and** agreement in sign of all three (t, BCa, sign test).
- **Reported intervals.** Each tested contrast's interval is reported at confidence 1 − α_j, where α_j is the level at which Holm tested it. For a hypothesis retained after Holm stops, α_j is the level of the step at which Holm stopped. Unadjusted 95% intervals are also shown, labelled.
- **Equivalence (TOST).** The equivalence margin is **±1 kg N/ha**, fixed now. Equivalence for contrast j holds if its cluster-t **1 − 2α_j** interval lies within (−1, +1), so NO MATERIAL CHANGE is also Holm-controlled.

## 7. Multiplicity
- **H1 family** (FWER 0.05): N_saved, CertiN vs **each** group-B method (IPW-CRC, i.i.d. CRC, LTT-GREG), at ε = 0.20, for A-field (**primary**) and geometry B (**secondary**). That is six contrasts, tested with **Holm** in one family. The A-field and B statistics are computed separately, on their own clusters (§6). The ε = 0.10 contrasts are secondary.
- **H2 family** (FWER 0.05; DEV-R4-19): Holm across **exactly four** contrasts at the calibrated ρ_S, on **N_saved** (all-CAL, the DEV-R4-8 definition; the arms share the design, so there is no design-assigned mechanical effect), in this fixed reporting order (M1):
  1. **primary:** TS − T, calibrated ρ, ε = 0.20;
  2. TS − T, ε = 0.10;
  3. TPS − T, ε = 0.20;
  4. TP − T, ε = 0.20.
- **Other contrasts (outside every family, no claims; DEV-R4-19):**
  - the remaining ε combinations;
  - the pure-Sentinel-2 contrast;
  - the negative control TS − T at ρ_S = 0 (a guard, with its failure rule in §8);
  - the v1.1-like (high) sensitivity;
  - N_saved_cert, the certified risk and the deferred share for H2;
  - the secondary configurations;
  - endpoints (ii)–(v).

  These are reported with 95% intervals. `required_trial_cells` is **not** an endpoint: it has no frozen definition and was dropped (DEV-R4-19).
- **H5 family** (§13, DEV-R4-15): two Holm-adjusted contrasts, D6@0.20 − D2 (primary) and D6@0.10 − D2, at FWER 0.05, separate from H1 and H2.
- **H3 and H4** are not hypothesis tests.

## 8. Claim rules (verbatim; fixed before any run)
- **Binding interpretation (every H2 sentence is read with it, and it is stated in Section IV-A):**
  > "In the controlled study, the informativeness of each satellite covariate is calibrated to its measured informativeness on the real development fields. The paired test therefore estimates how much real-level satellite informativeness changes certified nitrogen savings and deferral; whether the imagery is informative at all is answered by the real-field analysis, not by the simulation."
- **Validity guard.** The criterion is the v3 FINAL convention (`V3_protocol.md` §4; `v3_sim_summarise.py` l.6, 117; CORRECTION to DEV-R4-8b). Per configuration, validity_hi = the mean over reps of the true target R_cert (from potential outcomes) + 1.96·SD/√n_reps. A world with an **empty** A1b target set counts as 0. A method **meets** the criterion if validity_hi **≤ ε + 0.01**. The same criterion is used everywhere in R4: here, in the score-C guard, and in every description of the v3 results. A method or arm holds validity in a contrast if no configuration in that contrast's set fails. One that fails is reported as failing, and its savings are not used for a GAIN claim.
- **GAIN** (Holm rejects, the interval lies above 0, the three statistics agree, and validity holds in both arms):
  > "In the controlled study, adding [family] covariates to terrain raised the certified nitrogen saved by [Δ] kg N/ha (paired [1−α_j] interval [lo, hi]) at the [looser/stricter] risk level, with validity unchanged."
- **LOSS** (Holm rejects, the interval lies below 0, the three statistics agree). It must be reported:
  > "In the controlled study, adding [family] covariates to terrain reduced the certified nitrogen saved by [Δ] kg N/ha (paired [1−α_j] interval [lo, hi])."
- **NO MATERIAL CHANGE** (no rejection, and TOST equivalence within ±1 kg N/ha):
  > "In the controlled study, adding [family] covariates to terrain changed the certified nitrogen saved by less than 1 kg N/ha ([1−2α_j] interval [lo, hi]); no gain is claimed."
- **INCONCLUSIVE** (otherwise):
  > "In the controlled study, the paired interval for the change in certified nitrogen saved from adding [family] covariates to terrain was [lo, hi] kg N/ha, which includes zero; the result is inconclusive and no gain is claimed."

  Do not use "comparable", "robust", "no loss" or "did not detectably raise".
- **UNSTABLE** (Holm rejects, but the t, BCa and sign statistics do not agree in sign):
  > "In the controlled study, the change in certified nitrogen saved from adding [family] covariates to terrain was statistically detectable ([1−α_j] interval [lo, hi]), but its sign was not consistent across the pre-specified sensitivity analyses, so no gain or loss is claimed."

  Holm's step-down continues on the p-values regardless of this reading.
- **MIXED** (contrasts fall in different cases):
  - each contrast gets its own sentence, in the §7 order;
  - **the abstract must not claim a satellite gain unless the primary contrast is a GAIN**;
  - a gain only at ε = 0.10, only for TPS or TP, or only at the high ρ_S is reported as "a gain appears only when [condition]", never as the headline;
  - secondary endpoints never upgrade a primary result.
- **Negative control (M4).** It runs on the H2 **primary** configurations (A-field, D2, D3, K0) at **both** ε, with R = 500. If TS − T at ρ_S = 0 shows a gain at either ε (cluster-t lower 95% bound > 0, unadjusted), the pipeline is treated as leaking. No satellite claim of any kind is made; the leak is reported and the satellite analysis stops.
- **Title and abstract.**
  - **The title is fixed (DEV-R4-7, PI decision, logged before any A12 result): "CertiN: Risk-Certified Variable-Rate Nitrogen Prescription From Satellite Imagery", whatever H2 shows.**
  - On a GAIN for the primary contrast: the abstract states it, scoped "in the controlled study".
  - Otherwise: the abstract and the text state plainly that **no satellite gain is shown**.
- **Abstract word budget (≤ 250; revised Developer ruling, outcome-independent, fixed before results).** The pre-written sentences are in `R4_OUTCOME_WORDING.md` §A–C, and the minimal forms in §E.
  - **Never dropped:** the H1, H2 and H5 sentences, the negative pre-specified result, and the scope sentence.
  - **To reach ≤ 250 words,** apply in order, stopping when it fits:
    1. the minimal form of every family sentence;
    2. drop the first-generator recap clause (except the negative pre-specified result);
    3. the minimal form of the real-data sentence (keeping "not certified" or "inconclusive" and the field-year);
    4. the minimal form of the guarantee sentence.
  - **If it is still over,** Manuscript stops and asks the Developer. No ad hoc cut is allowed.
  - **Whatever the case,** the H1 result also appears in one sentence in the conclusion and in the contributions list.
- **H1 title and abstract claims rest on the A-field contrasts only.** A geometry-B result is reported in the results with the label "fidelity by transfer rule (median of A-field calibration)". It never carries a headline or upgrades an A-field result.
- **H1 headline.** The abstract states the reading of each of the three A-field comparisons.
  - "CertiN saves more nitrogen than the simpler risk-control methods" requires a **GAIN against all three**.
  - If a comparator fails the validity guard, the reading of that comparison is "[M] saves more while exceeding the deployment target" (or "[M] saves less while exceeding the deployment target"), never a GAIN or LOSS for CertiN.
- **H1 sentences.** Each names the common target R_cert, the comparator and ε in one sentence (the comparator-group rule). The same GAIN/LOSS/NO MATERIAL CHANGE/INCONCLUSIVE cases apply, with "CertiN" and "[comparator]" in place of the arms.
- **H3 sentence (final, DEV-R4-3):**
  > "The two implementations differ only in their inputs: the covariate set, and the order in which features are passed to the gradient-boosting learner. With identical inputs, they produce identical predictions and decisions on every calibration cell. The prescription is therefore sensitive to learner details, while the guarantee is not, because it holds for any score fixed before calibration."

## 9. Real data
1. **Missing outcomes: Prop. missing replaces R5-WC (the worst-case row; retired).** Every missing calibration outcome of an observed member is imputed as a failure, 1{prescribed}. The bound is valid under any missingness mechanism (v3_10, Prop. missing), and this is the **primary** real-data reading. Complete-case results are secondary, labelled "exact only if missingness does not depend on the assignment".
2. **The analysis region: the reading follows invariance (M2; DEV-R4-5, logged 2026-11-12T06:56:52Z before any henrys 2018 outcome read).** p̂ is the joint probability that a uniformly rearranged calibration assignment reproduces the same region, and p_L is its Clopper–Pearson lower limit, both computed design-only.
   - **If invariance (I) holds:** the reading is exact at ε.
   - **Otherwise, if p_L > ε:** the stated level is the bound min{ε/p_L, ε + 1 − p_L} (with imputation; missingness adds no term).
   - **If p_L ≤ ε:** the bound is vacuous, and the verdict is reported as design-conditional only.
   - **Measured (`CORE_STABILITY.json` 0a95aac3):** the A3 core is **not** invariant. On henrys 2016, p̂ = 0.0608 (CP 0.0575–0.0642); on sec35middle 2016, exactly 12/180. The bound is vacuous at ε = 0.20.
     - henrys 2016 and sec35middle 2016 are therefore **design-conditional, with no exactness claim**.
     - **No near-invariance bound exists** (`v3_10b_near_invariance.tex` 06e0f9dc, Prop. nolip). One counterexample suffices: removing a single observed member can flip R_cert from 1 to 0, so a small change in the core does not imply a small change in risk. These field-years are therefore **exact only under (I) and (R)**, and (I) fails.
     - The measured stability (H) is reported **descriptively only, never as a bound**: p̂ ≈ 0.061, and 94% of rearrangements change at most 2 core cells.
3. **henrys 2016 decision stability** (descriptive, on outcomes already analysed; `DECISION_STABILITY.json` 8fe45f40).
   - Across 500 nearby analysis cores, the verdict at ε = 0.10 was INCONCLUSIVE in 500 of 500, and at ε = 0.20 it was never certified.
   - The deployed prescribed CAL share of 0.533 is the **maximum** over the 500 cores (median 0.31). The cause is the position-based v3 split rule, which re-draws the split when N changes.
   - **The robust henrys 2016 statement is the non-certification.**
   - The henrys 2016 candidate map moves to the Supplement with this caveat, and the main-text map shows henrys 2018, labelled by its verdict and illustrative unless certified (DEV-R4-16).
3b. **henrys 2016 and sec35middle 2016** (design-conditional, §9.2). Both are recomputed at ε ∈ {0.10, 0.20} with the real-data learner (§4.1: P = 64, ensemble 1), R4SET9 and Prop. missing. This happens **after** the henrys 2018 verdicts are logged (§9.4.0), and the results are reported as descriptive. The companion fits T / T + pre-application EO / T + prior-season EO / all are descriptive only and labelled "one field, not a test" (the A12.7 quantities: recommended share, λ̂, prescribed share, N saved, verdict).
4. **henrys 2018: confirmatory block** (DEV-R4-6, logged 2026-11-12T07:04:31Z before any outcome read; it supersedes the N = 113 rule of DEV-R4-5 and its correction). Evaluation's outcome-blind preparation is complete, and the yield file has not been opened.
   - **Sources:**
     - `H2018_DESIGN_STATEMENT.md` (2ac0ebdc…);
     - addendum 1 (1cfb3220…);
     - addendum 2 (23d55d59…; checks on the superseded 113-cell region);
     - addendum 3 (800cef1d…), which corrects addendum 1's "loss always 0" and flags the base-block cell as not randomized;
     - addendum 4 (6b95776e…; the checks and coverage on the final 112-cell region);
     - `H18_REGION_INVARIANCE.json` (28da048c…; it concerns the superseded 113-cell region);
     - `CORE_STABILITY.json` (0a95aac3…);
     - the realized split `H18_SPLIT_112.csv` (78f23878…) and `H18_SPLIT_POWER.json` (27702ee9…), evaluated pre-freeze (DEV-R4-17).
   - **§9.4.0 Order of operations (each step logged before the next):**
     1. A12 frozen;
     2. P, the order rule, the acceptance record and the score decision logged (§4.1; done: 61a97fb3, 67c6544d, c9bf4226);
     3. addendum 4 and `H18_REGION_112.csv` logged (done: 6b95776e, 27208621); addendum 5 logged (done: 644484a6);
     3b. addendum 6, the realized V4 split (**evaluated pre-freeze, disclosed; DEV-R4-17**): n_TRAIN 38, n_CAL 74, folds 34 / 40; ε = 0.10 infeasible by design; ε = 0.20 feasible on {17.8, 42.9};
     4. production and clean-room each assert N = 112, the atom counts, n_TRAIN 38, n_CAL 74 and folds 34 / 40 on the frozen inputs;
     5. the R10 schema-limited read of the yield file, **the first henrys 2018 outcome read**;
     6. each implementation computes the verdict independently (ensemble 1, §4.1);
     7. both verdicts are logged **before** they are compared;
     8. reporting.
   - **Disagreement rule.** Both implementations' verdicts are reported. **"Certified" is claimed only if both certify.** Otherwise the reported verdict is the less favourable of the two, and the difference is traced as in H3.
   1. **Analysis region (final): N = 112 randomized cells.** These are all keepF2 cells **minus the farmer's realized base block**. The base block is cell henrys_2018_c01291, assigned the standard rate by design and not randomized, and it is held fixed as a design property.
      - The region is invariant by construction: identical in 2000 of 2000 calibration rearrangements (addendum 3).
      - There is no Monte Carlo core step.
      - **Both implementations analyse exactly these 112 cells** (`shared/fixtures/v4_real/H18_REGION_112.csv`, 27208621…; c01291 dropped). Each asserts N = 112, the atom counts, **n_TRAIN = 38, n_CAL = 74 and folds 34 / 40** (addendum 6) before any outcome is read. The 113-cell export (`H18_REGION_113.csv`) is not used.
   2. **Reading (R), stated explicitly** (Prop. canon, v3_10b): exactness on a construction-fixed region requires complete randomization within strata on that region. henrys 2018 is analysed under **complete randomization, one stratum, π = n_a/N on these 112 cells**. The verdict then reads **"exact under the reconstructed-design reading (R)"**, with no core-selection caveat. It is conditional on (R) only (§9.5).
   3. **Split, feasibility and power: realized V4 hash split, evaluated pre-freeze and disclosed (DEV-R4-16, DEV-R4-17).**
      - **Timing (disclosed here and in Supplement G).** Because of a crossed request, Evaluation evaluated the henrys 2018 V4 hash split **before the A12 freeze**. That evaluation is a deterministic function of the cell IDs under the rule, the tag, key `henrys_2018` and train_frac 0.3, all fixed by DEV-R4-16 (07:49Z) before it ran. The module was logged at 07:51:04Z before running, and the evaluation was outcome-free.
      - **The realized split STANDS.** The rule, key and train_frac must not be changed; re-keying after seeing a split would be a forking path.
      - **Realized split (addendum 6, "evaluated pre-freeze, disclosed"; 7429e38b):** n_TRAIN = 38, n_CAL = 74, folds 34 / 40.
      - **Exact power at ε = 0.20 (addendum 6).** P(a full fold-size group is prescribed):
        - 1.0 at r = 0, for both rates and both folds;
        - at r = ε/2: 0.49 (fold a) / 0.70 (fold b) for 17.8, and 0.55 (fold a) / 0.51 (fold b) for 42.9.
      - **Context (addendum 5, 644484a6; mixture over the hash-split distribution, no cell hash used).**
        - E[n_CAL] = 78.4, E[fold] = 39.2.
        - At ε = 0.20: P(full-fold group prescribed) 0.987 / 0.993 (17.8 / 42.9) at r = 0, and 0.588 / 0.615 at r = ε/2.
        - At ε = 0.10: feasibility probability 0.0004 / 0.014.
        - Context only; the realized split governs.
      - The earlier figures (n_cal 78, fold 39, and their power values) came from the old position-based split and are **withdrawn**.
   4. **Risk levels: rule binding (confirmed by the Developer), applied to the realized split.**
      - The rule: ε = 0.10 is confirmatory if and only if the split-based R6(c) check states it feasible. Otherwise it is "infeasible by design", and no outcome is analysed at ε = 0.10. The decision uses the design and the split only, and is logged before step 5.
      - **Result:** **ε = 0.10 is INFEASIBLE BY DESIGN**, because the smaller fold (34) is below the 42–46 cells the lower rates need, so no ε = 0.10 outcome is analysed. **ε = 0.20 is confirmatory**, with candidates {17.8, 42.9} (recorded atoms; primary reading lb N/ac, M10).
   5. **Design checks on the 112-cell region** (outcome-blind; frozen R8 statistics: summed Kruskal–Wallis H over the covariates and the rook join count, 5000 single-stratum relabellings; reject if either p < 0.05).
      - Source: `H18_112_CHECKS.json` (1546e414…); addendum 4 `H2018_DESIGN_STATEMENT_ADDENDUM_4.md` (6b95776e…).
      - R8 (terrain): omnibus p = 0.576, join-count p = 0.113, PASS.
      - R8b (terrain + Landsat pre-application + fallow-season peak + 2016 yield): omnibus p = 0.945, join-count p = 0.111, PASS.
      - The paper reports **the p-values, not only "pass"**. The 113-cell values (addendum 2: 0.546 / 0.064; 0.924 / 0.067) belong to a superseded region and are not reported as this field-year's checks.
   6. **Loss accounting** (addendum 3; DEV-R4-6). Every member with unknown loss enters the without-replacement inversion as unknown. Deferred unobserved members are also treated as unknown, conservatively, with **no known-zero tightening in R4**.
   7. **Field-year decisions** (Developer, fixed before the yield read):
      - **(1) Unit (M10).** The learner is unit-invariant (rate standardised within the field), so the verdict does not depend on the unit. The manuscript reports N saved in kg N/ha under both readings of the recorded atoms: **primary**, lb N/ac (×1.12085); **alternative**, lb urea/ac (×0.46 × 1.12085).
      - **(2) Unsnapped cells.** The primary analysis is intention-to-treat on the reconstructed design rate, with no exclusion. Sensitivities: the strict ≤ 25% unsnapped rule, and the 10% and 50% variants.
      - **(3) R5-INT (the interior rule)**, amended for this field-year: a 3-along × 1-across yield interior, with a 5 m long-axis sensitivity.
      - **(4) `prev_yield_median`** is built from the spent henrys 2016 yield. 2016 is the previous crop under the crop–fallow rotation, so for this field-year it is a genuine previous-crop yield covariate.
      - **(5) R10:** a schema-limited read of the yield file, reading only the columns the schema allows.
      - **Sensitivity verdicts.** The primary verdict (ITT, the 3 × 1 interior, ensemble 1) is the claim. A sensitivity verdict that differs (an unsnapped variant, the 5 m interior, or the unit reading of N saved) is reported in the results and in the limitations as "the verdict is not robust to [variant]". It never replaces the primary verdict.
   8. **Covariates** (R4SET9, rate first; §4):
      - coverage on the 112 cells (addendum 4):
        - `ls_ndvi_pre_median`: 63 of 112, NaN handled natively, no missing indicator;
        - `ndvi_pre_median` (Sentinel-2): 0 of 112, no valid pre-application data;
        - the terrain columns, `prevseason_peak_ndvi` and `prev_yield_median` (henrys 2016 yield): 112 of 112.
   9. **Missing yields.** Prop. missing (§9.1).
   10. **Verdict labels, as frozen.** **certified / INCONCLUSIVE / FAIL**, from the exact without-replacement bounds (the A11 rule).
5. **Design-conditional throughout.** The reconstructed design is an assumption.

## 10. Stop and void rules
- **Code defect found during the runs:** log it, fix it, and rerun **all** arms and comparators on the same seeds. Partial reruns are not allowed. A defect counts only if a test that does not use endpoint values fails, and that failure is logged before the fix. If any endpoint summary has been seen, both the pre-fix and the post-fix results are reported.
- **Pairing mismatch at run time:** stop (§2.7).
- **Negative-control gain:** no satellite claim (§8).
- **Any change** to the arms, grid, calibration, score, covariate set, endpoints or claim rules after the first V4 seed: reported as a post hoc deviation, and the affected results become exploratory.
- **No summary before completion.** Endpoint summaries are produced only after every arm and comparator finishes, by a summariser frozen with this amendment.

## 11. Exploratory: reported, never claimed
- Per-geometry and per-design heterogeneity of the H1 and H2 effects.
- The ρ_S curve: 0 (the negative control, §8) and the per-field v1.1-like high point. Also the pure-Sentinel-2 sensitivity arm, and the φ and n_f sensitivities.
- The secondary endpoints (ii)–(v) and the ε = 0.10 H1 contrasts.
- The H2 secondary configurations: D1, D4 and K12.
- Sentinel-2 vs Landsat. S covers either sensor in simulation, so the sensor contrast is not identified there; it is real-data descriptive only.
- Covariate importance in the learner.
- Comparator groups C–E (P14; the coverage-band policies; the uncertified prescriptions): context only.
- The other K-knobs, and transport (year shift).
- The henrys 2016 companion covariate fits (§9.3b).
- The complete-case real-data reading (§9.1).

## 12. Freeze checklist
### Logged (quoted with shas in this text)
- Generator v1.2b (b6087bd6), spec, and the pairing test (ccd0aada).
- V12_CALIBRATION_c (4a7fae5e) with its erratum (01349ffa); c_B (ce9d6625); `V12B_MODEL_STATEMENT.md` (d870b28a); `V4_CALIB_RUNNER.json` (fa83a81b).
- The score decision (c9bf4226; the superseded 61cfafb2 disclosed); `SYMM_META_P8` (3e40d95c), `SYMM_META_P16` (eeb01fbd), `SYMM_META_P64` (61a97fb3), `SYMM_ACCEPTANCE_P64.csv` (67c6544d); R4SET9.
- The split module `v3_a12_split.py` (b8dfa2ef) and the endpoint module `v3_a12_endpoints.py` (fab503ab).
- henrys 2018:
  - the design statement (2ac0ebdc) and addenda 1–6 (1cfb3220, 23d55d59, 800cef1d, 6b95776e, 644484a6, 7429e38b);
  - `H18_REGION_112.csv` (27208621), `H18_112_CHECKS.json` (1546e414), `H18_SPLIT_112.csv` (78f23878), `H18_SPLIT_POWER.json` (27702ee9);
  - superseded but kept: `H18_REGION_INVARIANCE.json` (28da048c), `H18_R8_113.json` (383ef700).
- `CORE_STABILITY.json` (0a95aac3), `DECISION_STABILITY.json` (8fe45f40), `v3_10b_near_invariance.tex` (06e0f9dc).
- Decision rows DEV-R4-1 to DEV-R4-18, 4b, 8b, and the CORRECTIONs to DEV-R4-5, DEV-R4-8b and DEV-R4-13 (3).

### Open, all must be logged before the freeze
1. **M1 (§13):**
   - the revised `v3_11_cert_design.tex` (per DEV-R4-14) sha;
   - the `cert_design.py` and `d6_design.py` shas;
   - the exact-enumeration verification (DEV-R4-11);
   - the **clean-room pass** on the 20 pre-stated instances.
2. **M2 (§14):** the `v3_12` specification and proof sha. Alternatively, an explicit exclusion of M2 from R4.
3. **The response-learning metric** (§13): its definition, logged.
4. Resolved by DEV-R4-20: the H2 R (500) and the H5 configurations, both now in the text.

### At the freeze (shas in the freeze row; DEV-R4-20)
- This amendment's sha.
- The confirmatory grid file, generated by Evaluation from the frozen text `51d502df441acf914adbcbd04df2fe24fbd77e60d1f0541f7029a0b60db7a993`.
- The runner and summariser scripts (endpoints, intervals, Holm, TOST, BCa, sign test) runner `c38dec609fc4fbffc89737034b070cc257a7285d88b771609bdc3b98f5556664`, summariser `eadee388123e58b3e2486616bc0b398896391a7808cedc9e10ad90e539f75341`. The §10 defect rule applies only after this point.
- A statement that no v1.2 or v1.2b world has been generated for endpoints and that no R4 real-data outcome has been read.

## 13. Extension M1: certification-aware, EO-informed trial design (DEV-R4-9). PLACEHOLDER, frozen here before any confirmatory run
- **Status:** pending the items in §12 (Open). The novelty and credit wording come from `07_literature/R4_NOVELTY_M1_M2.md`, and no novelty claim is made beyond it.
- **Rulings (DEV-R4-10).**
  - The only claimable novelty is the **objective**: choosing the design to maximise the power of a design-based risk certificate. The credit sentences of `R4_NOVELTY_M1_M2.md` are binding.
  - D6 uses **pre-planting EO and terrain information only**.
  - It is evaluated on **fresh V4 worlds** with the **same CertiN**.
  - It reports a **response-learning metric** the integrated response-curve error: the mean, over CAL cells and all design atoms, of |q50_hat(u, a) - Y(a)|, the absolute error of the fitted median response curve against the true potential yield (simulation truth), in yield units; reported per design, no claim (no claim).
  - Every M1 statement says it is **simulation-only**.
- **Design family D6.** Before planting, zones are defined from the world's **pre-treatment EO and terrain proxies only** (never from the truth or from outcomes). Each zone gets a binary design: a_std vs one zone-tailored lower rate. The allocation is chosen to maximise the full-certificate saving J (below), computed with the v3_08/v3_09 machinery. The zoning rule, the solver, the tie rule and the permitted inputs are as stated in v3_11 (§12, Open).
- **Comparison.** D6 vs D1–D5 under generator v1.2b, with **CertiN held fixed** (rule (3), the A6 margin, the §4 learner). Reps are 1000–1499, R = 500 (DEV-R4-18). **H5 configurations (DEV-R4-20):** the four A-field geometries × the base design D2 at knob K0_base, at ε = 0.10 and 0.20, with R = 500 (reps 1000–1499). Each D6@ε world is generated from that same D2 K0_base configuration with the design reassigned. No other knobs.
- **D6 design rules (DEV-R4-12, DEV-R4-14; maths: `v3_11_cert_design.tex` `[VALUE: logged sha]`).**
  - Under D6, CertiN's candidate set in zone z is {a_std, d_z}, a design-induced candidate restriction.
  - The optimiser chooses the number of zones Z (Z = 1, one field-wide binary design, is admissible) and the allocation (k_z). The chosen Z is reported per world.
  - **Allocation:** for Z = 1, the step points k_f = ⌈(f+1)/ε − 1⌉. For Z ≥ 2, **exhaustive enumeration** over (k_z). "Optimal" is used only in this sense.
  - **Objective:** the **full-certificate saving (a conservative lower bound)**, J = P_all·Σ_z u_z Δ_z, under the stated planning model.
  - **Verification before freezing (DEV-R4-11):**
    - a written proposition with proof (v3_11);
    - **exact enumeration on small designs**, checking the validity of CertiN under D6 and comparing the closed-form power with the enumerated power;
    - the independent clean-room implementation (below);
    - a hostile mathematical read (done: `07_literature/R4_HOSTILE_READ_V3_11.md`; rulings DEV-R4-14).
  - Zones, d_z and the planning failure rates come only from pre-planting proxies and from a model trained on **other** v1.2b fields. TRAIN cells stay randomized over all atoms, and CAL is binary per zone.
  - Separate designs D6@0.10 and D6@0.20, each allocated and evaluated at its own ε (DEV-R4-13).
  - **All step functions use exact rational arithmetic** (ε = 1/q).
- **Independent implementation** (CORRECTION to DEV-R4-13). Production uses the Oracle's logged `cert_design.py` / `d6_design.py`. A fresh, context-free clean-room agent implements the optimiser and the closed-form power from the verbatim v3_11 statements alone, and the Developer compares it with the Oracle's reference outputs on the 20 pre-stated instances **before any D6 endpoint is computed**.
- **Hypothesis H5 (DEV-R4-14).**
  - **Primary endpoint:** **N_saved_cert** = (1/n_CAL)·Σ, over the CAL cells whose **assigned rate ≠ recommended rate**, of (a_std − d̂)·1{prescribed}, in kg N/ha. This is the saving on the certified population. It is computed by **one implementation, identically for every design** (DEV-R4-15).
  - **Primary contrast:** **D6 − D2**, exactly paired. Each D6 world is generated from the same geometry's D2 configuration with the design reassigned, so truth, noise and split are shared (DEV-R4-13).
  - **Reported alongside:** the all-CAL N_saved (§5), labelled **"includes design-assigned cells"**, because the k_z observed cells at d_z add to it independently of certification. Comparisons with D1, D3, D4 and D5 are field-level only (the same latent field, not the same draws) and are labelled so.
  - **H5 family (DEV-R4-15):** separate from H1 and H2, FWER α = 0.05, **two Holm-adjusted contrasts** on N_saved_cert, paired, geometry A-field:
    1. **primary:** D6@0.20 − D2 at ε = 0.20;
    2. **secondary:** D6@0.10 − D2 at ε = 0.10.
  - **Claim rule.** The GAIN / LOSS / NO MATERIAL CHANGE / INCONCLUSIVE / UNSTABLE cases are as in §8, with "D6" and "D2" in place of the arms. **Only the primary contrast may carry an abstract claim.** A claim needs a Holm GAIN **and** D6 meeting the validity criterion (≤ ε + 0.01) in **every** configuration where D2 meets it.
  - **Descriptive only (no claim):** the response-learning metric, the all-CAL N_saved, the chosen Z per world, and the field-level comparisons with D1, D3, D4 and D5.
- **Scope.** This is simulation evidence only. The real trials were designed before R4, so M1 makes no real-data claim. The abstract may state an M1 result only within the §8 rules for its own primary contrast, scoped "in the controlled study".

## 14. Extension M2: exact known-zero without-replacement inference (DEV-R4-9). PLACEHOLDER, an ALTERNATIVE inference
- **Status:** the M2 specification and proof, `v3_12` (§12, Open). The novelty and credit wording come from `R4_NOVELTY_M1_M2.md`.
- **Rulings (DEV-R4-10).** M2 is **not novel**, so it is not a contribution and not the primary verdict. It is a **credited secondary reading**, using the credit sentences of `R4_NOVELTY_M1_M2.md`. It is frozen before §9.4.0 step 5, is never retroactive, and the chronology (DEV-R4-6, then DEV-R4-9, then DEV-R4-10) is disclosed in the paper.
- **Role.** M2 is an **alternative** inference reported beside the primary. **It is not used for the primary henrys 2018 verdict unless this section, when frozen, says so explicitly before the §9.4.0 step-5 read.** Until then, the primary verdict uses the DEV-R4-6 accounting (§9.4, with no known-zero tightening).
- **Validity condition to be stated by the Oracle.** Which units count as "known zero" (for example, deferred members) depends on the assignment, through d̂ and λ̂ (addendum 3). The specification must show that the bound stays exact when the known-zero set is data-dependent, or must restrict M2 to the cases where it is.
- **No retroactive use.** On already-analysed outcomes (henrys 2016, sec35middle 2016, and the v3 excess-risk analyses), M2 is reported as **descriptive only**. It never upgrades a reported verdict.

# V3 protocol: FROZEN v1.0 (Developer, 2026-11-11)
Working title: *Certified Variable-Rate Prescription Maps from Satellite Imagery and Randomized On-Farm Experiments* (PROJ v3).

Inputs that this freeze rests on:
- 07_literature/V3_NOVELTY_GAP_MAP.md;
- 03_oracle/v3/V3_THEORY_SCOPING.md;
- 06_evaluation/v3/V3_DATA_DESIGN_REPORT.md;
- DEV-V3-1.

No reserved outcome has been opened. No v3 method has been run on any outcome.

## 0. Contributions (binding novelty wording)
1. **Exact design-based conformal inference for the designs on-farm experiments actually use.**
   - These are: stratified designs with random count allocation across strata; prescription-mode designs with randomized check cells inside prescription strata; and restricted designs (rate-jump constraints).
   - Method: condition on design-invariant sets. Where enumeration is infeasible, the exact Besag–Clifford MCMC over admissible assignments is used, which is where the v2 orbit and exact-MCMC machinery reappears, as a randomization law rather than a spatial model.
   - Simulated design weights carry an explicit weight-error bound.
   - Prior art, CREDITED as a lemma, not claimed: per-dose CP under complete randomization, i.e. SRSWOR, is Wieczorek (2023). The open case named there is dependent, unequal-probability designs.
2. **Design-based finite-sample certification of EO-driven variable-rate prescriptions.**
   - For selective prescription: conformal risk control on Horvitz–Thompson cell losses, which are monotone because deferral goes to the standard rate.
   - High-probability variant: Learn-then-Test with sampling-without-replacement concentration (Serfling; Bardenet–Maillard).
   - Multi-dose, stratified, cell-clustered. The guarantee holds under ARBITRARY spatial dependence, because potential outcomes are fixed.
   - Novelty wording: "a design-based, finite-sample policy-risk guarantee for multi-dose prescriptions, combining established conformal risk-control and finite-population concentration tools". NOT "the first conformal method for treatment decisions".
3. **Prediction-powered, design-unbiased certification.**
   - Satellite predictions on EVERY cell serve as a surrogate, with the randomized ground yield as the truth (a PPI/AIPW-type estimator). It stays exactly design-unbiased for any EO model, while the model supplies the power.
4. **Design-based validation of prescription maps from Earth observation on untouched randomized trials.** This is a contribution of the EO validation protocol, extending Imai & Li (2023) to multi-dose and cluster designs. The method contribution is NOT claimed.

**Scope statement (binding):**
- The guarantees are IN-FIELD and IN-SEASON, for the randomized experimental cells and the field population they were sampled from.
- Transport to another year or field is NOT design-based. It is tested empirically and labelled as such.
- For 2016–2017, validity is conditional on the reconstructed design (the original Rx files are not deposited).
- Interference is assumed absent beyond the cell buffer.

## 1. Method under test
- **Analysis unit:** the reconstructed design cell. The cell value follows rule F2 (DEV-V3-1).
- **Outcomes:** primary is grain yield (yield monitor, bu/ac); secondary is the heading-window Sentinel-2 NDVI (the WP9 rule).
- **Covariates U:** rule D (V3_FROZEN_RULES, D2D8E3A8): the pre-application S2 L2A median and latest, GLO-30 terrain, and previous-crop yield when it is not reserved.
- **Splits, per field-year (seed "V3-split"):**
  - experimental cells are split at random into 30% TRAIN and 70% CALIBRATION;
  - the learner is also trained on the non-confirmatory field-years (§3 D);
  - the base (standard-rate) cells that are not randomized are not used for calibration.
- **Learner:** LightGBM, or sklearn HistGradientBoosting if LightGBM is unavailable, with frozen hyperparameters:
  - 300 trees, depth 4, learning rate 0.05, monotone non-decreasing in rate;
  - quantile objectives at 0.1, 0.5 and 0.9;
  - the rate enters as a feature.
- **Per-dose layer:**
  - CQR scores; design-based split CP per rate atom.
  - Complete randomization: calibrate on the CAL cells assigned that atom (the SRSWOR lemma).
  - Stratified with random allocation, prescription mode, or restricted: use the §0.1 construction.
- **Prescription layer, primary (selective family):**
  - a_std is the field's base rate.
  - d̂(u) is the smallest atom with q̂_0.1(u, a) ≥ τ(u), where τ(u) = q̂_0.5(u, a_std) − δ and δ = 5% of the field's TRAIN median yield. If no atom qualifies, d̂ = a_std.
  - s(u) = q̂_0.1(u, d̂) − τ(u). Prescribe d̂ when s(u) ≥ λ; otherwise DEFER to a_std. Deferral is an operational outcome, not a failure.
  - Loss: ℓ_i(λ) = 1{s(U_i) ≥ λ, d̂(U_i) ≠ a_std} · 1{Y_i(d̂(U_i)) < τ(U_i)}.
  - HT estimate: 1{A_i = d̂(U_i)}/π_i(d̂(U_i)) · ℓ_i(λ), non-increasing in λ.
  - λ̂ is chosen by CRC at ε ∈ {0.10, 0.20}.
- **Secondary:** the LTT high-probability variant at δ_conf = 0.1, and the PPI-design estimator (contribution 3).

## 2. Comparators
All use the same learner, splits, τ and a_std.
- **P1:** plug-in prescription, i.e. d̂ with no deferral.
- **P2:** uniform a_std.
- **P3:** prescription from split-CP per-dose bands that ignore the design (pooled across atoms).
- **P4:** Mondrian per-atom bands, without design weights.
- **P5:** CQR bands without calibration by atom.
- **P6:** Gaussian kriging (MB) bands.
- **P7:** the v2 PROJ M6 per-dose sets, on a 10% subsample for cost.
- **P8:** a Bonferroni dose-curve policy (α/|A|).
- Prescriptions P3–P8 use the same rule, with the corresponding band's lower bound in place of q̂_0.1.

## 3. Evidence
- **(S) Controlled study**, using the shared generator shared/fixtures/v3_generator (GENERATOR_SPEC.md; its sha and config grid are frozen as amendment V3-A1 BEFORE any simulation run):
  - geometry A: OFPE-like, built from the REAL development-field layouts and covariate surfaces;
  - geometry B: the MDB graphs;
  - designs D1 Bernoulli, D2 complete randomization, D3 stratified with random allocation, D4 prescription mode with check cells, D5 rate-jump restricted;
  - knobs: field dependence, heteroscedasticity, response misspecification, interference, a year shift, and a wrong-π branch;
  - seeds "V3", independent streams, R ≥ 500 per configuration.
- **(R) Real-data CONFIRMATORY**, extracted only after this freeze, with an append-only extraction log:
  - henrys 2016 is PRIMARY (397 F2 cells; complete-randomization reading over the experimental cells);
  - sec35middle 2016 is SECONDARY;
  - sec1east 2019 check cells enter as a prescription-mode case (§0.1) ONLY IF Evaluation's outcome-blind check confirms randomized checks within prescription strata. That check is logged before extraction.
- **(D) Development and demonstration:** sec1west 2016 experimental cells, sec35middle 2018 and sec1west 2019, all PREVIOUSLY ANALYSED in v2 and labelled as such. sec1east 2017 serves as training data only.

## 4. Endpoints and decision rules
**Simulation (S):**
- **Validity:** the mean realized policy risk over reps, with a 95% CI. A method "certifies" if the upper CI is ≤ ε + 0.01.
- **Utility, primary:** N saved per hectare relative to a_std, among methods that certify. Paired v3 − best certifying comparator, with a cluster-bootstrap CI.
- **Secondary:** the deferred share; per-dose coverage per atom; the interval score; time per field.
- **A3 test:** under D3, D4 and D5, compare the coverage of naive SRSWOR-CP with the exact construction.

**Real data (R):**
- Design-based HT estimate of the policy risk with a design CI, and of the N saved.
- Per-dose coverage at the assigned rates.
- Power is stated per field before extraction, by Evaluation, from design information only.
- **INCONCLUSIVE** means the CI contains ε and the point estimate is ≤ ε + 0.05. **FAIL** means the lower CI is above ε.

**Claims allowed:**
- "certified" only under (S) validity, or under a real-data CI upper bound ≤ ε;
- "saves N" only with a CI excluding 0.

## 5. Discipline
- An append-only freeze log: shared/protocols/V3_FREEZE_LOG.md.
- Every deviation is logged before the result it affects.
- Numbers only via ledger macros.
- The wording is "prospectively frozen", never "pre-registered with a third party".

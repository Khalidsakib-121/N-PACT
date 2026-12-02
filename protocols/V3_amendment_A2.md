# V3 amendment A2: adversarial pre-review fixes
Logged BEFORE any simulation or real-data run, and before any reserved outcome is opened.
Source: 07_literature/V3_ADVERSARIAL_PREREVIEW.md (items A1.1–A1.18 there are renumbered A2.x here).
This amendment supersedes conflicting parts of V3_protocol.md (9a6507a3) and A0 (51b2a49f).
Every check below uses dose, geometry, timestamps or pre-treatment imagery only.

## A2.1 A valid guarantee whether or not the exact theorem lands
- CRC is calibrated at ε' = ε − b_n, where b_n is the Oracle's explicit fixed-count correction bound. The Oracle fixes its constant and formula BEFORE any run and logs it as V3-A1b.
- If the exact fixed-count theorem is proved, b_n = 0 and that is stated.
- Either way, the reported guarantee is a finite-sample valid statement.

## A2.2 Satellite covariates on the flagship field
- Covariate rule D is extended to ALL field-years by one uniform rule:
  - (i) Landsat 8/9 Collection-2 Level-2 (PC `landsat-c2-l2`), pre-application median and latest, with the QA_PIXEL clear mask;
  - (ii) a prior-season productivity index: the peak NDVI of the PREVIOUS growing season (1 May – 31 Aug of year − 1) from Landsat C2 L2, plus S2 L2A where available.
- Both are pre-treatment. Coverage is logged before extraction.
- If henrys 2016 has neither of these, its prescriptions are labelled "terrain-only", and the title claim is supported by the other fields. The text states this.

## A2.3 Design-unbiasedness of the GREG/PPI auxiliary
- The auxiliary ℓ̂ uses ONLY pre-treatment U and the TRAIN-fitted model.
- Post-treatment imagery (heading-window NDVI) is NEVER an auxiliary; it is only ever an outcome.

## A2.4 Reconstructed-design risk
- The WP9 §4 design checks (balance of pre-treatment covariates across atoms; join-count; relabelling) are run on the v3 F2 cells of the confirmatory field-years, outcome-blind, and logged.
- A Γ-sensitivity analysis on π is added, Γ ∈ {1.25, 1.5}: the risk bound is reported under worst-case π perturbation within a Γ-ratio (the design analogue of Jin, Ren & Candès 2023).
- If the checks reject, the label is "design-conditional; diagnostics adverse", fixed in advance.

## A2.5 Randomized region independent of the realized assignment
- Before use, the R1 region rule is checked for invariance: apply R1 to 1,000 within-field permutations of the realized atom labels over the valid cells.
- If the region is identical in ≥ 99% of permutations, R1 stands.
- Otherwise the region is replaced by a geometry-only polygon from the pass structure and the experimental flag of the cell lattice, as logged by Evaluation.
- A ±1-cell boundary sensitivity is reported.

## A2.6 The finite-sample real-data verdict
- The confirmatory CI for the HT risk is the finite-sample without-replacement betting CI (Waudby-Smith & Ramdas). The normal-approximation CI is secondary.
- The verdicts certified / INCONCLUSIVE / FAIL use the finite-sample CI.

## A2.7 Claim wording for real data
- henrys 2016 is a BINARY certified decision: reduce to the 95.6 lb-urea atom, or keep the standard rate. It is described exactly that way.
- P14 (Jin & Egami conformal policy learning; binary) is the PRIMARY real-data comparator.
- sec35middle 2016 is reported in the main text as "certification infeasible by design".

## A2.8 Operating characteristics stated before extraction
For the restricted candidate set, Evaluation computes from the design only P(certified), P(INCONCLUSIVE) and P(FAIL) at true risk R ∈ {0, 0.02, 0.05, 0.10}, and logs them before extraction.

## A2.9 Target definition and baseline risk
- τ(u) stays the primary site-specific target. It is fixed given TRAIN only, which is independent of CAL.
- Added sensitivities:
  - the model-free τ0 = the TRAIN empirical median of standard-rate cells − δ;
  - the HT failure rate of a_std itself, so the risk of deferral is visible;
  - excess risk over a_std, certified by LTT (secondary).

## A2.10 Guarantee wording
- CRC is stated as an EXPECTED-risk guarantee.
- The LTT high-probability result is co-reported wherever CRC is.

## A2.11 Fair comparison across objectives
For ALL methods, report:
- the risk–N frontier;
- N saved at MATCHED realized risk;
- net return, using the 2016 MSU/OFPE prices (V3_PRICE_SOURCE.md).
P13 (i.i.d. CRC) is shown honestly: under complete randomization it is expected to be close to v3, and the paper says so.

## A2.12 Yield-file integrity
Done before extraction, using geometry and timestamps only:
- a contamination test for mixed-year harvest records;
- the harvest heading against the strip direction;
- a 5×5 erosion sensitivity analysis.

## A2.13 Transport
- A transport DEMONSTRATION: sec1west 2016 → sec1west 2019 (same field, different year).
  - Both years are development data, labelled as previously analysed in v2.
  - The risk in 2019 is design-based on 2019's randomized cells.
- henrys 2018 is dropped: the layout is not random and the unit is unresolved.
- Mixed-deployment framing (Oracle §2.6b) goes in the Discussion.

## A2.14 Decisions (Developer; PI asleep, delegated)
- No external timestamp; the wording is "prospectively frozen".
- v3 is prepared as a NEW SUBMISSION to IEEE TGRS. The internal critiques are answered in a companion response document, not a TGRS revision letter.

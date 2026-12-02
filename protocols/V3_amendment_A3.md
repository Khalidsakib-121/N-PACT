# V3 amendment A3: outcome-blind decisions after the A2 checks
Logged BEFORE any reserved outcome is opened. These are POST-HOC changes made after seeing failed outcome-blind checks; the paper must say so.
Source: 06_evaluation/v3/runs/a2_checks/V3_A2_CHECKS.json and V3_R7_DIAG.json.

## A3.1 Analysis region: the design-stable core (replaces the R7 eroded-core fallback)
- **What failed.** R7's exact region-identity test failed in every field-year (invariance 0.000–0.014). Its pre-stated fallback, the R1 region eroded by one lattice cell, removes nearly every cell (henrys 15/195; sec35middle 2016 0/38), because the regions are only 2–3 cells wide.
- **Why the yardstick is replaced.** Exact identity is the wrong yardstick. Under the within-region design null, the instability comes from the null ADDING base-edge cells; realized cells are not dropped.
- **New region.** The realized-R1 F2 cells whose inclusion frequency is ≥ 0.99 under 1,000 within-region design-null permutations (henrys 192/195; sec1east 2019 152/172; sec35middle 2016 9/38).
- **Reported alongside:**
  - the R1 region and the ±1-cell sensitivity;
  - the failed exact-identity test, verbatim;
  - the eroded-core counts, verbatim.
- **Disclosure, verbatim:** "the analysis population depends on the realized assignment for at most 1% of permutations per cell; the guarantee is stated conditional on the design-stable core."

## A3.2 Role of the Γ-sensitivity, given R8
- **R8 outcome.** R8 rejected the design diagnostics for henrys 2016 (join-count p = 0.0002; omnibus balance p = 0.56), sec1west 2016, sec1east 2017 and sec1east 2019. Their pre-stated label applies: "design-conditional; diagnostics adverse".
- **henrys 2016.** The real-data reading is therefore reported in TWO rows:
  - (i) the design-conditional result (π = n_r/N), with the label;
  - (ii) the Γ-sensitivity (Γ ∈ {1.25, 1.5}), giving the largest Γ at which the certification verdict still holds.
  - Neither row is presented as unconditional validation.
- **sec35middle 2016** passes R8 but is infeasible by design (9 design-stable cells).

## A3.3 Informative risk level on real data
- R9 gives P(certified | R = 0) ≤ 0.035 at ε = 0.10 for henrys, so ε = 0.10 is uninformative by design. Real-data verdicts at ε = 0.10 are reported but described as "uninformative by design (R9)".
- ε = 0.20 is the informative real-data level: P(certified) ≥ 0.99 at R ≤ 0.02.
- In simulation, both ε levels stay primary.

## A3.4 Evidence hierarchy (binding framing)
- The PRIMARY evidence for validity and utility is the controlled simulation (S), on real field layouts and covariates.
- Real data (R) is a design-conditional demonstration of feasibility and decision value on untouched randomized trials. It does NOT independently validate the guarantee.

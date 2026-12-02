# V3 amendment A11: the real-data verdict CI and the sec1east 2019 role
Logged BEFORE extraction. Based on A9.3, which is design-only (06_evaluation/v3/runs/a2_checks/V3_A93.json).

## A11.1 Exact without-replacement CI for binary losses (replaces the A9.2 betting CI when the loss is 0/1)
- **Why.** A9.3 shows the A9.2 per-cell betting CI cannot certify on henrys by construction: P(certified) = 0 at every true risk.
- **Replacement.** The EXACT hypergeometric inversion:
  - the observed failures are S ~ Hypergeometric(N_c, L, k), conditional on the cell counts;
  - invert for the total number of failures L at the per-cell level, then bound the UNOBSERVED-members mean (L − S)/u;
  - this is the without-replacement Clopper–Pearson analogue (Buonaccorsi 1987; Wright 1991), exact in finite samples.
- **Combining cells.** A u-weighted Bonferroni union, as in A9.2.
- **Scope.**
  - The betting CI is kept only for non-binary quantities: the mean yield difference, and N saved.
  - For the A10.1 two-sample excess risk, each arm's binary shortfall mean uses the exact hypergeometric CI at α/2, combined as in A10-PH. The simulation post-hoc pass uses the same rule for its real-data-analogue CIs.
- **Before extraction.** Evaluation re-runs the A9.3 operating characteristics with the exact CI and logs them.

## A11.2 sec1east 2019
- **Strata.** Its design strata are the THREE prescription zones {37, 20, 21}, unmerged. The deterministic 20/21 zoning is NOT treated as randomization. Each check cell is assigned to the zone by the R2 neighbour-plurality rule, unmerged.
- **What it supports.** With 2–5 checks per atom, no certified variable-rate prescription is identifiable beyond the farmer's own zones.
- **Label.** sec1east 2019 is "design-informative for its randomized checks only; certification infeasible by design".
- **Reporting.** The check-cell randomization diagnostics, the per-dose layer where non-vacuous, and the feasibility statement, all in the supplement.

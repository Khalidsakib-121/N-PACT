# V3 amendment A9: the real-data estimand under A1b, recomputed operating characteristics, and an A1b erratum.
Logged BEFORE any real-data outcome is extracted or any endpoint computed.

## A9.1 Erratum to A1b (V3_amendment_A1b.md, sha 85a867ed)
- A1b's text quoted "max E/ε = 0.82" and "24/40 violations without the +1 slack". Both came from the Oracle's message.
- The pinned VERIFY_FIXEDCOUNT_CRC.json (2f7a84f4) gives max E/ε = 0.675, and its max_excess = 0.0 is an initialisation artefact (the true maximum excess is −0.098). No no-slack output was frozen.
- Correct statement: 60 fixtures (20 adversarial), 0 violations, max E/ε = 0.675.
- The no-slack sensitivity check is to be RE-RUN, written to a frozen output and logged by the Oracle before it is cited. Until then it is not cited.
- The A1b rule and theorem are unchanged.

## A9.2 Real-data estimand and verdict under the A1b rule (replaces R6's HT step for the PRIMARY rule)
- The R6 2-fold cross-fit within CAL is kept: λ̂ is chosen on fold A by the A1b rule and evaluated on fold B, and vice versa.
- Evaluation target on fold B: the A1b target, the mean failure at λ̂ over the fold-B clusters NOT observed at their recommendation.
- By the within-cell uniformity lemma, it is estimated without IPW by the u-weighted per-cell mean failure of the fold-B clusters OBSERVED at their recommendation.
- Verdict CI: per-cell without-replacement betting CIs (Waudby-Smith & Ramdas), combined over cells by a u-weighted Bonferroni union.
- Labels: certified / INCONCLUSIVE / FAIL, as in A2.6.
- The HT-IPW estimate is kept only for the secondary IPW-CRC arm.

## A9.3 Operating characteristics and feasibility, recomputed for the A1b rule
Before extraction, Evaluation recomputes from design information only:
- the R3 feasibility statement (a cell is necessarily deferred if k + 1 ≤ 1/ε);
- the R9 operating characteristics (P(certified / INCONCLUSIVE / FAIL) at R ∈ {0, .02, .05, .10}) under the A1b rule and the A9.2 verdict.
They are logged, and they replace the IPW-based values in the paper.

## A9.4 Γ-sensitivity under the A1b rule
- In A1b the inclusion probabilities cancel. Design misspecification shows up instead as NON-UNIFORM selection of which cell members are observed at their recommendation.
- The Oracle defines a Rosenbaum-type Γ bound: within a cell, any two members' odds of being observed at their recommendation differ by at most a factor Γ. The Oracle gives the resulting worst-case adjustment of the A1b bound and verdict.
- It is logged before use. Γ ∈ {1.25, 1.5} is unchanged.

## A9.5 Replication counts (A7)
The paper states R per configuration exactly as in A7: K0/K10 at R = 500; knob configurations at R = 200; costly comparators at R = 100 on paired worlds. Generator v1.1 (V3-A1c).

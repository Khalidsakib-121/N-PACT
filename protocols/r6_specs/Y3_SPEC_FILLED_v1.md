# Y3 (FILLED v1): certifiability and utility curves, and useful operating regimes (review A1; mock review MR8)

Oracle, 2026-11-14 (UTC). The draft e603b74d is superseded. **Self-contained.** Post hoc, exploratory.

## (a) Exact design-only curves (DONE)

- Output: Y3A_CERTIFIABILITY.json (358089b9), logged.
- With zero observed failures, the criterion of rule (3) equals Σ_g (u_g/u_+)/(k_g+1) at every λ, so a zero-failure cut is
  certifiable iff this design-only sum is ≤ ε. Here k* = ⌈1/ε⌉ − 1.
- The output gives, exactly:
  - the minimum group size for one group, under D6-step-point and balanced-R allocations;
  - the minimum total calibration size for G = 1..8 groups, under the pooled and the per-group rules;
  - the design probability of a zero-failure certifiable cut against stratum size n, for R ∈ {2, 4, 6} and a group share
    ρ ∈ {1, 1/2, 1/4};
  - an ARTIFICIAL planning-model utility.
- These are "design-only, necessary" statements for the certified rule. A budget rule (Supplement Prop. budget) is not
  bound by them.

## (b) Re-tabulation of the logged X2 rows (Evaluation; no rerun)

- **Input:** the logged X2 rows, which carry config, design, n_cal and N_pop, plus the non-empty indicator, the prescribed
  share, the nominal saving and R, at both ε.
- **Table:** design × n_cal bin.
  - Bins: the distinct n_cal values per design if there are ≤ 6; otherwise the quintiles of n_cal pooled over that design's
    worlds, computed from the n_cal column only.
  - Cells: P(non-empty) (Wilson 95%), the mean prescribed share, the mean nominal saving (all worlds, and non-empty worlds),
    and the mean R with its 95% interval.
- **Overlay:** the (a) curve for the same design, R and ε, at the bin's median n_cal, labelled "design-only ceiling for a
  zero-failure certificate (group = the stratum's calibration cells)". If P(non-empty) exceeds the overlay, it is reported
  and explained by the overlay's group convention.

## (c) Larger trial sizes (Evaluation; existing generator setting only)

- **Setting:** n_clusters_B, the B geometries, currently 60, raised to 120 and 240.
  - Every B config of H1_cheap (all its designs and knobs, from H1_CONFIGS), with only n_clusters_B changed.
  - A-synth is not used: it is not a confirmatory geometry, and using it would widen the scope.
- **New worlds, with no CRN with R5:** stream tag `R6|Y3c|<config>|<n_clusters_B>|<rep>`, namespace 'R6' asserted. Both ε
  share each world.
- **Reps:** 200 per (config, size).
  - Fallback: if the projected cost exceeds 15 worker-h, use 100 reps. The projection is (#configs × 2 sizes × reps ×
    per-world time). The per-world time comes from a timing-only pilot of 1 world per size that writes no endpoint.
  - This is decided before the first production world and never changed afterwards.
- **Endpoints:** as in (b).
- **Validity gate per cell:** the upper 95% bound of R must be ≤ ε + 0.01. A breach is a possible defect: STOP and send it to
  the Oracle clean room.
- **Estimators:** the frozen convention V3_amendment_A12 Sec. 6.
  - Clusters = (rep, mine); the statistic is the mean of cluster means.
  - Primary: the t interval. Sensitivity: BCa (B = 10,000, seed "R6-Y3-boot") and a sign test.
  - No Holm, no claims.

## Useful operating regime (definition fixed now; descriptive only)

- A cell (design, size or n_cal bin, ε) is **useful** iff all three hold:
  - P(non-empty) ≥ 0.5, with its Wilson lower bound ≥ 0.4;
  - the mean prescribed share among non-empty worlds is ≥ 0.10;
  - the validity gate passes.
- The text states the smallest useful size per design and ε. If none is useful, it says: "no useful regime within the
  simulated sizes".

## Main-text figure (MR8)

- P(non-empty certified map) and the nominal saving against trial size, by design, both ε, from (b) and (c), with the (a)
  ceiling as a line.
- Logged numbers only. Every point carries "post hoc, exploratory".

## Clean room

- **Relay:** per-world rows of (b) and (c) → shared/fixtures/r6/y3_cleanroom/.
- The Oracle recomputes every table cell and figure point. Pass: 0 mismatches.
- Runtime is recorded at run time.

# Y2 (FILLED v1): D6 factorial ablation, candidate restriction × zoning × allocation (review A4)

Oracle, 2026-11-14 (UTC). The draft ca2d3f74 is superseded. **Self-contained.** Post hoc, exploratory. The H5 A1 label and
every logged H5 number are unchanged. D6 itself is not changed: zones, one lower rate per zone, the objective J, and its
exactness theorem. Ruling DEV-R6-10: fixed full scope; the runtime is recorded at run time, and no decision depends on it.

## 1. Production path (from Evaluation's code findings, as relayed)

- D6 design production is d6_design_b (88338db5), run per world via v3_a12_h5.run_world.
- The factor switches are set in memory or by a wrapper in a NEW module; no logged .py is edited.
- TRAIN keeps its D2 assignment, so there is one learner fit per world, shared by all 8 cells. The module asserts this,
  hashing the fitted predictions per world.

## 2. Factors and cells

| Factor | Level 1 (D6 as deployed) | Level 0 |
|---|---|---|
| C, candidate restriction | each cell's candidates {a_std, d_z} (cand_by_cell on) | analysis-level full lower set: all design lower rates are candidates (cand_by_cell off). Calibration cells recommended a lower rate that was not randomized in their zone form groups with k = 0. |
| Zn, zoning | the zones D6 chooses | one zone: Z_CANDIDATES = (1,), so D6 chooses its single lower rate d and k by J as deployed |
| Al, allocation | k_z from exhaustive J (as deployed) | fixed half: k_z = ⌊c_z/2⌋, with the zones and d_z kept as D6 chose them in the same Zn level; a zone with c_z < 2 gets k_z = 0 |

- **Dropped, and reported as such:** a DESIGN-level full lower set (several lower rates randomized within a zone). It
  cannot be built without changing D6's definition and its objective J. It is reported as "not built: would change D6".
- **8 cells (C, Zn, Al) ∈ {0,1}³.** C0 and C1 use the SAME calibration assignment, so C is an analysis-only switch. The Zn
  and Al levels change the calibration assignment.
- **Streams:** the deployed cell (Zn1, Al1) uses the logged design seeds. A new calibration assignment, for (Zn0, ·) or
  (·, Al0), is drawn from the stream `R6|Y2|<Zn><Al>|<truth_key>|<rep>`, with namespace 'R6' asserted.

## 3. Worlds and levels

The four H5 configurations × the 500 reps per configuration of the logged H5 run (the same rep ids and year as that run;
the module asserts the rep list against it); ε ∈ {0.10, 0.20}.

## 4. Endpoints (per world × cell × ε)

- The frozen H5 endpoint, with its definition unchanged: the nitrogen saved on the calibration cells not observed at their
  recommended rate.
- R (realized share over U) for the validity check.
- P(non-empty), prescribed share, deferral share; for C0, the number of k = 0 groups.
- Runtime is recorded at run time; no decision depends on it.

## 5. Analysis (fixed now)

- **Validity gate, per cell and ε:** the 95% upper bound of the MC mean R must be ≤ ε + 0.01 (V3P-slack). Theorem 1 covers
  every cell, because (F) holds with the zones as strata. A breach is an implementation defect: STOP, and nothing is
  reported as a finding.
- **Negative control (same gate):** an uncertified rule (cut every recommended calibration cell) in the deployed cell (1,1,1)
  must fail the gate in at least 1 configuration at each ε. If not, the gate is reported as non-discriminating.
- **Effects.** Per world, let Y_c be the H5 endpoint in cell c, and code the factor levels 1 → +1 and 0 → −1.
  - Each factorial effect is (1/4)·Σ_c s_c·Y_c, with the sign vector s_c = the product of the coded levels of the factors in
    that effect.
  - So a main effect is the mean of the four cells at level 1 minus the mean of the four at level 0. A two-way interaction
    is half the difference of the simple effects. The three-way interaction is defined the same way.
  - The full contrast is deployed minus all-zero = Y_(1,1,1) − Y_(0,0,0).
  - Reported per configuration and pooled over the four.
- **Intervals:** frozen convention V3_amendment_A12 Sec. 6.
  - Cluster = (geometry, rep) for A-field and (rep, mine) for B; the statistic is the mean of cluster means.
  - Primary: a 95% t interval on the cluster means. Sensitivity: BCa, B = 10,000, seed tag "R6-Y2-boot", plus a sign test.
  - No Holm adjustment and no claims.
- **Wording:**
  - "The candidate restriction explains most of the D6 gain" is allowed only if the pooled C main effect is ≥ 50% of the
    pooled full contrast and its interval excludes 0. Otherwise all shares are reported without that sentence.
  - No effect is confirmatory. Every result is reported.

## 6. Relay for the Oracle clean room (→ shared/fixtures/r6/y2_cleanroom/)

- Per (world, cell, ε) rows of §4.
- For the first 50 reps of the run's rep list, per-cell rows: zone, d_z, c_z, k_z, CAL flag, assigned rate, recommended rate under C0 and C1, margin,
  failure indicator at the recommended rate; and the logged r_z used by J.
- The Oracle recomputes:
  - the Al1 J maximizer (exhaustive) and Al0 = ⌊c_z/2⌋;
  - the CertiN decisions, R and the H5 endpoint per cell;
  - every effect estimate, from the per-world rows.
- Pass: 0 mismatches.

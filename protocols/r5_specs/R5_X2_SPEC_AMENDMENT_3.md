# Amendment 3 to R5_X2_X3_X5a_SPEC v2: does the design-only bound (PROP-1) explain the never-certifying configurations?

Developer, R5. Logged BEFORE the computation. Prompted by the accepted X2 result that 74 of 120 (H1 config, eps) cells have E1 = 0
(all D3 and D4 configurations, most D5). Design-only: uses assignments, strata and the train/calibration split, never an outcome or
a learner output, so no endpoint can be tuned by it.

Quantity, per H1_cheap world (60 configs x reps 1000-1499) and eps in {0.10, 0.20}:
- RO(eps) = 1 iff, in every stratum s used by the certified rule for that design (the CertiN composite: V3-CRC on D1-D4 with its
  groups, V3-CRC-D5cert on D5) and every lower design rate d, the number of calibration cells in stratum s assigned rate d is at most
  ceil(1/eps) - 2. By PROP-1 (Oracle; rules (3)-(5), D5 indicator weights included), RO = 1 implies the rule cannot prescribe,
  whatever the model and yields.
Reported per (config, eps) and pooled by design: the share of worlds with RO = 1.
Built-in identity check (STOP on failure): every world with RO = 1 has E1 = E2 = 0 in the stored rows (keyed by config, rep, eps).
Reading fixed now: the share of E1 = 0 worlds that RO explains is descriptive; worlds with RO = 0 and E1 = 0 are not explained by
the design alone.

Builds: Evaluation computes from regenerated designs and splits (generation only); the Oracle recomputes RO from an exported
per-world design-count fixture (counts only, no outcomes). Printed numbers need 0 mismatches.

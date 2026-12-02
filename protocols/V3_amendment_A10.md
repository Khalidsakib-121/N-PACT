# V3 amendment A10: from the hostile review of the r3 text (07_literature/V3_HOSTILE_REVIEW_r3text.md)
Logged BEFORE any endpoint is computed. The stage-1 simulation rows are being written, but no summary endpoint has been computed. A10 changes REPORTING and adds one post-stage-2 run. It does not change the primary rule or theorem.

## A10.1 What is certified, and its baseline (review C1)
- **Naming.** The certified event is named "shortfall below the target τ(u)", never "yield loss".
- **Reported alongside EVERY certified risk, in the same recommendation groups:**
  - (i) the shortfall rate of the standard rate a_std;
  - (ii) the shortfall rate among the PRESCRIBED clusters;
  - (iii) the EXCESS shortfall risk of the prescription over a_std.
- **Excess-risk certification is CO-PRIMARY.** This is the R14 Learn-then-Test of excess risk (prescribed minus standard), at ε_excess ∈ {0.05, 0.10}, using two-sample without-replacement betting tests within recommendation groups (both arms are uniform random subsets under fixed-count designs). It is co-primary with the A1b CRC in reporting, for simulation and real data alike.
- **Reading.** The CRC theorem remains the primary THEOREM. The practical headline states BOTH what is certified (A1b) and the excess risk.
- **Also reported:** the mean yield difference (prescribed − standard) per group, with a WoR CI.

## A10.2 What the certificate covers (review C2)
- The guarantee covers, on average over the design, the calibration clusters in the analysis region that are recommended a reduction and NOT observed at it, conditional on TRAIN and the realized counts. The convention for U = 0 is stated.
- There is NO guarantee at a fixed location (Oracle v3_01, "No guarantee at a fixed location"). Every map caption says so.
- Before extraction, Evaluation states U and N per real field.

## A10.3 Value of the satellite data (review M7)
- **Covariate ablation**, added as a post-stage-2 run, logged now:
  - covariate sets: (a) terrain only; (b) + S2/Landsat pre-application; (c) + the prior-season productivity index;
  - learner and everything else unchanged;
  - geometry A-field (4 real development layouts, real covariates) × designs D2/D3 × K0/K12 × R = 200;
  - plus the real confirmatory fields (henrys 2016 where its imagery exists; otherwise noted).
- **Endpoint:** N saved and excess risk at the certified level, per covariate set.
- **Contribution 3 reworded:** it concerns the secondary LTT arm only.

## A10.4 Wording (reviews M10 and M8)
- The DEPLOYED λ̂ carries the A1b theorem. Only its in-sample risk ESTIMATE is "selection-affected".
- The theorem statement includes "conditionally on TRAIN and the realized counts".

## A10.5 Implementation check
If the stage-1 rows do not contain what A10.1 needs (the a_std shortfall per group, the prescribed shortfall, the excess-risk LTT decision), Evaluation computes them by a POST-HOC pass from the stored worlds/seeds. This uses the same generator and code and is deterministic. It is logged before any endpoint.

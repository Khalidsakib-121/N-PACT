# Amendment 2 to R5_X2_X3_X5a_SPEC v2 (a4d647b2): standard-rate baseline for E5, computed inside X5(a)

Developer, R5. Logged BEFORE the X5(a) run (GO2) starts. Frozen spec file not edited.

Why: E5 (descriptive failure fraction among all prescribed calibration cells) is defined against the model-defined target
tau(u) = q_med(u, a_std) - delta, which a cell can miss even at the standard rate. Without the same fraction at the standard
rate, E5 cannot be read (review item 3.2: shortfall below the target is not a yield loss caused by the cut). The confirmatory rows
do not store potential yields at a_std, but X5(a) re-runs the frozen task on 800 worlds and has them in memory.

Added to X5(a), for the FULL ensemble (the frozen model; same worlds, same eps, CertiN composite), descriptive only:
- B1: among prescribed calibration cells, the fraction with Ybar_po(a_std) < tau (shortfall at the standard rate for the same
  cells; Ybar_po as in the truth fields, same tau as the deployed rule);
- B2: among prescribed calibration cells, the fraction with Ybar_po(d_hat) < tau (must equal E5's per-world fraction for those
  worlds: an identity check against the stored rows, STOP on mismatch);
- B3: among ALL calibration cells, the fraction with Ybar_po(a_std) < tau (baseline shortfall rate of the standard rate).
Reported as world-weighted means over E2-event worlds (B1, B2) or all worlds (B3), with the rep-bootstrap of section 0.
Wording fixed now: B1 and B3 put E5 in context; they are not causal effects of the cut and carry no guarantee.

The per-cell fixture for the Oracle gains, per CAL cell of the FULL ensemble: Ybar_po(a_std), Ybar_po(d_hat), tau.

# V3-A1b: exact fixed-count CRC (b_n = 0). Logged BEFORE any simulation endpoint or real-data run.
The Oracle has PROVED A0.1(a): v3_05_fixedcount_crc.tex (3ddea5feaeeb72c5…).
Verification: exact enumeration over 60 fixtures with 0 violations (max E/ε = 0.82). Without the +1 slack, the same enumeration finds 24/40 violations, which confirms the check is sensitive.
Verifier: verify_fixedcount_crc.py (fb1801914d69adaa…); output VERIFY_FIXEDCOUNT_CRC.json (2f7a84f4c1fd186d…).

## Binding consequences (supersede the HT-loss CRC rule of protocol §1 and A2.1)
1. **b_n = 0.** A2.1's ε − b_n equals ε, and the guarantee is EXACT in finite samples.
2. **PRIMARY CRC rule**, for designs D1 (stratum-constant π, conditional on counts), D2, D3 (conditional on the allocated counts), D4 (zones as strata), and for the real data:
   - Cells are (stratum × recommended rate d ≠ a_std). O = the observed-at-recommendation clusters, k = |O|; u = the unobserved count.
   - λ̂ = min{λ : Σ_cells (u_cell/Σu) · (k·R̂_cell(λ) + 1)/(k + 1) ≤ ε}, where R̂ is the plain observed failure rate on O. There is NO IPW, and B = 1.
   - The grid includes λ = ∞ (defer everything).
   - The per-cell-threshold variant is reported as a secondary.
3. **Guarantee target (the simulation validity endpoint).** E[mean failure at λ̂ over CAL clusters with A_c ≠ d_c and d_c ≠ a_std] ≤ ε. It is computed exactly from Y_po.
   - The failures of observed-at-recommendation clusters are realized and REPORTED, not bounded.
   - The HT-IPW CRC of the original §1 is kept as a secondary arm ("IPW-CRC"), for comparison.
4. **Design D5** (rate-jump restricted) is NOT covered.
   - D5 runs the v3_05 rule as an EMPIRICAL arm, labelled "not certified".
   - If the Oracle's exact D5 construction (via the A3 design-conditional law) is logged before any D5 endpoint is computed, it is added as the certified D5 arm.
5. **Condition (P).** Recommendations, margins, τ and the GREG auxiliary are functions of pre-treatment U and the TRAIN model ONLY: no pool outcome, no refit (v3_05; v3_03 53c2fb35d0190f9e…).

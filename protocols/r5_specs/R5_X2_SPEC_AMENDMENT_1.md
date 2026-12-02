# Amendment 1 to R5_X2_X3_X5a_SPEC v2 (a4d647b2)

Developer, R5. Logged before any H5 X2 number is computed. The frozen spec file is not edited.

Section 1, H5 line: the clause "pooled (b) only within a configuration, where n_cal is constant" is WRONG. Evaluation showed
that the H5 TRAIN/CAL split is the A12 cell-identity hash keyed by truth_key and rep (v3_a12_h5.py:66; v3_a12_split.hash_split
l.18-23), so n_cal varies by rep within a configuration. A pooled float ratio would weight worlds by 1/n_cal and would not be
the cut-weighted ratio.

Ruling (option A): for H5, E5 is reported ONLY as (a), the world-weighted mean over E2-event worlds of the per-world float
ratio true_risk_cal / true_prescribed_share_cal. E5(b) is not computed for H5. H1 is unaffected (its E5(b) uses per-row integer
counts recovered with each row's own n_cal).

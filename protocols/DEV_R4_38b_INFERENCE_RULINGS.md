# DEV-R4-38b: addendum to DEV-R4-38 (cc310b5a). Canonical identifiers and the remaining open points (Developer; logged BEFORE any confirmatory endpoint is summarised or read)

It binds both `v3_a12_infer.py` (production) and `infer_a12_cleanroom.py` (clean-room). The output layout is the Oracle's `03_oracle/v4/A12_INFER_LAYOUT.json` (9f7dd2c8). Production emits exactly that layout.

## Canonical strings (P1); these also form the R5 seed tag
- **hyp:** "H1", "H2", "H5".
- **eps:** "0.10" or "0.20" (always two decimals).
- **set:**
  - "A" (A-field, the 40 H1 configurations);
  - "B" (geometry B, 20 configurations);
  - "P8" (the H2 primary configurations: 4 A-field geometries × D2/D3 × K0, calibrated ρ);
  - "H5" (4 A-field geometries × D2 K0_base).
- **metric:** "N_saved" (all-CAL, DEV-R4-8); "N_saved_cert" (A12 §13); "deferral_share"; "prescribed_share"; and the learning metrics "IMSE" and "atom_id_share".
- **contrast:**
  - H1: "CertiN-IPWCRC", "CertiN-iidCRC", "CertiN-LTTGREG";
  - H2 family: "TS-T", "TPS-T", "TP-T";
  - outside the families: "TS-T@zero" (negative control), "TS-T@pureS2" (from the DEV-R4-39 fix block), "TS-T@v11like";
  - H5: "D6-D2".
- **R5 tag:** f"V4-A12-boot|{hyp}|{contrast}|{set}|{eps}|{metric}", using exactly these strings.

## Open points
- **P2 Cluster sort:** (geometry as its string id, rep as an INTEGER), ascending. For B, the geometry string is the B layout id ("B:6D7C", "B:B0CF").
- **P3 Validity SD:** ddof = 1. This is confirmed: v3_sim_summarise.py l.84 computes `1.96 * x.std(ddof=1) / sqrt(n)`.
- **P4 Case vocabulary:** the Oracle's vocabulary is canonical (GAIN, LOSS, NO_MATERIAL_CHANGE, INCONCLUSIVE, UNSTABLE, B7_GAIN_WITH_VALIDITY_FAILURE, H5_GAIN_NO_CLAIM_VALIDITY, H5_SECONDARY_VALIDITY_FAIL, M_SAVES_MORE_WHILE_EXCEEDING, M_SAVES_LESS_WHILE_EXCEEDING, STOP).
  - Manuscript maps these to the outcome-wording codes; its mapping table is tested.
  - H5_GAIN_NO_CLAIM_VALIDITY for the primary contrast is case A5.
  - More precisely, A5 = "D6 fails the criterion where D2 meets it" (wording rule 1). It applies whenever nfail_e20 > 0, whatever the Holm result.
- **P5 H1 comparator override:** if the comparator fails the R_cert guard, the case is M_SAVES_MORE_WHILE_EXCEEDING when θ̂ (CertiN − M) < 0, and M_SAVES_LESS_WHILE_EXCEEDING otherwise, for every Holm outcome (A12 l.265).
- **P6 TOST:** the 1 − 2α_j interval must lie strictly inside the open interval (−1, +1).
- **P7:** G < 2 gives INCONCLUSIVE with null intervals.
- **P8:** Holm ties are broken by the A12 reporting order.
- **P9:** Table A (R12, each method's own N_saved θ̂ per ε and set) and the own-target counts (R10, the number of configurations with validity_hi > ε + 0.01 on R_pool for group B and on R_cert for all methods) ARE implemented in BOTH builds. They are printed numbers, so they are checked independently. Layout: `table_a[]` (method, set, eps, G, theta_hat, t_lo_95, t_hi_95) and `exceed_counts[]` (method, set, eps, target, n_exceed, n_cfg).
- **P10:** H5 learning treats worlds as clusters, pairs on common (geometry, rep), and asserts reps 1000–1199.

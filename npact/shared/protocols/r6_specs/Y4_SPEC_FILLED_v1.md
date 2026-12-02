# Y4 (FILLED v1): real-yield sharp-null placebo, harm table and planted-effect plasmode (review Sec. B; plan Sec. 2)

Oracle, 2026-11-14 (UTC). The draft 77462caf is superseded. **Self-contained.** Post hoc, exploratory. Every
potential-outcome table here is ARTIFICIAL (imposed, not observed). The assignment laws are DECLARED for the placebo and are
never claimed to be the original trial law. The henrys 2018 verdict and every confirmatory label are unchanged. Inputs are
the frozen source files byte-copied to shared/fixtures/r6/y4_source/ (manifest Y4_SOURCE_MANIFEST.json f0c14a02) and the
Day-0 facts R6_DAY0 (964c57e4).

## 1. Fields, regions, populations (Day-0 facts; outcome-free)

| field-year | region | region N | cells at a_std | missing yield | pop A (a_std, with yield) | pop B (all with yield) | elev terciles A / B |
|---|---|---|---|---|---|---|---|
| henrys_2018 | H18_REGION_112 | 112 | 25 | 0 | 25 | 112 | [8,8,9] / [37,37,38] |
| henrys_2016 | A3 design-stable core | 192 | 60 | 42 | 21 | 150 | [7,7,7] / [50,50,50] |
| sec1west_2016 | all | 116 | 59 | 1 | 59 | 115 | [20,19,20] / [38,38,39] |
| sec35middle_2018 | all | 65 | 41 | 0 | 41 | 65 | [14,13,14] / [22,21,22] |
| sec1west_2019 | all | 68 | 59 | 0 | 59 | 68 | [20,19,20] / [23,22,23] |
| sec1east_2017 | all | 121 | 41 | 0 | 41 | 121 | [14,13,14] / [40,40,41] |
| sec35middle_2016 | all | 53 | 39 | 0 | 39 | 53 | [13,13,13] / [18,17,18] |
| sec1east_2019 | all | 216 | 128 | 0 | 128 | 216 | [43,42,43] / [72,72,72] |

- millview_2019 is excluded: it has no outcome file.
- Cells without a yield are removed before any redraw.
- **Regions:** henrys_2018 keeps its frozen 112-cell region, and henrys_2016 its frozen design-stable core. The other fields
  use all their cells. The placebo's validity rests on the DECLARED law, not on a reconstructed design, so any region fixed
  before the draws is valid. These regions are the Day-0 table's, fixed before any draw.
- **Elevation terciles:** elev_m, computed on each population.

## 2. Pipeline (frozen settings; one stated deviation)

- **Learner:** the order-symmetrised quantile ensemble (SymQM) with the R4 settings.
  - Columns R4SET9: [rate_std, elev_m, slope_deg, northness, eastness, ndvi_pre_median, ls_ndvi_pre_median,
    prevseason_peak_ndvi, prev_yield_median], with rate_std = rate/a_std.
  - For fields without an R4SET9 export, the columns are built from the COV, LS and prev-yield source files. The builder must
    reproduce H18_COV_R4SET9.csv and TRAIN_POOL_DEV_R4SET9.csv exactly on their cells (identity check; STOP otherwise).
- **DEVIATION (compute; stated wherever Y4 is printed):** P = 16 column orders, the first 16 of the frozen ensemble-1 list
  perms(9, 64, 'V4-perm'), instead of the frozen P = 64.
  - Agreement check, reported: on unit U1 (§5), the first 100 T0 draws are also run at P = 64. The share of draws with an
    identical prescribed set is reported.
  - Ensemble 2 (the disagreement report) is not run.
- **Pool:** the DEV pool TRAIN_POOL_DEV_R4SET9 (369 cells). On a DEV target, its own field-year's cells are removed from the
  pool (DEV-R6 ruling). Pool cells keep their recorded rate and yield and are never redrawn.
- **Split:** the R4 hash split. TRAIN iff sha256("V4-split|<field>|<cell_id>")[:8]/2^64 < 0.3; for henrys_2018 this is the
  frozen key and is asserted against H18_SPLIT_112. Applied to each population, so TRAIN and CAL are fixed before the
  draws. No folds are used: the CertiN rule is applied to the whole CAL (Theorem 1 is stated for one calibration set).
- **Target and rule:** δ = 5% of the median recorded yield of the population's TRAIN cells (recomputed per draw: it uses the
  drawn TRAIN yields under the table). τ, d̂ and g are frozen. Candidates: §3. Rule: CertiN rule (3), with the strata of the
  law.

## 3. Declared laws (counts from n only; outcome-free)

- **Arms:** {a_std, d_L}, where d_L is the largest design rate strictly below a_std in that field-year. The candidate set is
  {d_L}: this is the frozen "all design rates" rule on this design. The frozen candidate gate keeps d_L because π(d_L) ≥ 0.1.
- **L1, complete fixed-count, drawn separately within TRAIN and within CAL:**
  - TRAIN: ⌊n_T/2⌋ cells at d_L.
  - CAL:
    - k_C = max(⌊n_C/2⌋, 9) if n_C ≥ 10 (feasible at both ε; one law serves both);
    - else k_C = max(⌊n_C/2⌋, 4) if n_C ≥ 5 (ε = 0.20 only);
    - else infeasible by design, reported and not run.
- **L2, stratified fixed-count:**
  - Strata are the elevation terciles. The L1 rule is applied within each stratum, separately for TRAIN and CAL.
  - ε = 0.10 is feasible iff some stratum has n_C,s ≥ 10. ε = 0.20 is feasible iff some stratum has n_C,s ≥ 5
    (Corollary S-cor:v3designonly).
  - CertiN uses the terciles as strata.
- **Seeds:** the tag is `R6|Y4|<field>|<pop>|<law>|<t>`, with namespace 'R6' asserted. The table does not enter the seed, so
  T0, T1 and T2 share the assignment draws (CRN). Each table refits the learner, because the drawn TRAIN yields differ by
  table.

## 4. Tables (ARTIFICIAL)

- **T0, sharp null:** Y_i(d) = Y_i^obs for both arms.
- **T1, harm:** Y_i(d_L) = Y_i^obs − Δ and Y_i(a_std) = Y_i^obs. Δ = 2·δ0, where δ0 = 5% of the median Y^obs over the
  population; Δ is fixed before the draws.
- **T2 (Y4c, optional):** Y_i(d_L) = Y_i^obs − Δ·1{x_i < m_x}, with x = elev_m and m_x its population median. It is run
  ONLY if the Developer allocates budget after the units of §5, and then on U1 only (2,000 draws).

## 5. Units, draws and budget (rule fixed now)

- **Budget:** 20 workers × 8 h = 576,000 worker-s, after Y1/Y2 (Developer relay).
- **Per-fit cost:** P = 16 with the pool, about 10.2 s (Day-0). The rule's CertiN step is under 1 ms.
- **Per unit:** N = 2,000 draws × 2 tables (T0, T1) + 500 leakage-control draws on T1 ≈ 45,900 worker-s. So 12 units fit.
  5,000 draws or P = 64 do not fit, by the plan's own rule: 2,000 draws are used.
- **Priority order (outcome-free; the confirmatory field first, then the largest populations):**
  1. U1 henrys_2018 B L1
  2. U2 henrys_2018 A L1
  3. U3 henrys_2018 B L2
  4. U4 henrys_2018 A L2
  5. U5 sec1east_2019 B L1
  6. U6 henrys_2016 B L1
  7. U7 sec1east_2017 B L1
  8. U8 sec1west_2016 B L1
  9. U9 sec1west_2019 B L1
  10. U10 sec35middle_2018 B L1
  11. U11 sec35middle_2016 B L1
  12. U12 sec1east_2019 A L1
  - Reserve, in order, if wall time remains: sec1east_2019 B L2, sec1west_2016 A L1, sec1west_2019 A L1, sec1east_2017 A L1,
    sec35middle_2018 A L1, sec35middle_2016 A L1, henrys_2016 A L1, then the remaining L2 units.
- **Run rule:** units run in this order. A unit that is infeasible by design at an ε is reported as such at that ε. Units not
  reached by the 8 h wall are reported as "not run (budget)". Nothing is reordered after a result is seen.

## 6. Per draw (from the known table)

- R = n_short_cut/u_+, or 0 if u_+ = 0.
- The shortfall share among the actual cuts in U (undefined if there are none).
- The standard-rate share on the same cuts.
- Non-empty (≥ 1 CAL cell prescribed); prescribed and deferral shares.
- Nominal saving = (a_std − d_L) × the prescribed share. This is a policy output, never a real saving.

## 7. Report and pass rule (per unit × table × ε)

- R̄ with its two-sided 95% t interval, and U95 = R̄ + 1.645·sd/√N. Draws are independent redraws, so each draw is its own
  cluster.
- **PASS iff U95 ≤ ε + 0.01** (the frozen V3P-slack).
- **Also reported:**
  - P(non-empty), with Wilson 95%;
  - the mean prescribed and deferral shares;
  - the mean nominal saving;
  - the shortfall share among cuts, as the mean over draws with cuts and as the pooled ratio, and the standard-rate share;
  - the share of draws with R > ε, as description only. A single realized R > ε does not contradict an expectation
    guarantee.
- **Weak evidence:** P(non-empty) < 0.05 is labelled "nearly all-empty: weak evidence", whatever the PASS.

## 8. Negative controls (in the SAME check, on T1)

- **NC-i, uncertified:** cut every CAL cell recommended d_L, with no threshold. It uses the same fit.
  - It must FAIL §7 (U95 > ε + 0.01) in every feasible unit.
  - A unit where it does not is reported as NON-DISCRIMINATING.
- **NC-ii, planted leakage:** 500 draws per unit. The learner is refit on TRAIN ∪ (CAL cells at their assigned rate), which
  breaks (P), and rule (3) is then applied without its +1 terms.
  - It must FAIL §7 in at least 1 feasible unit per field run.
- **Discriminating overall** iff NC-i fails in every feasible unit and NC-ii fails in at least 1 unit per field run.

## 9. Exact small-fixture enumeration (Oracle; implementation tie)

- **Fixtures:** henrys_2018 and sec1east_2017, population B, the 12 cells with the smallest
  sha256("R6|Y4fix|<field>|<cell_id>"). The Oracle reads cell_id, Y^obs, elev_m and ndvi_pre_median from the y4_source copies
  itself.
- **Setup:** all 12 cells are CAL and recommended d_L. Stand-in margin g = ndvi_pre_median; constant τ = median(Y^obs of the
  12) − δ0. All are fixed before calibration, so (P) holds.
- **Enumeration:** L1 = all C(12,6) = 924 half assignments. L2 = all 6³ = 216 within-elevation-tercile (4/4/4 by rank)
  half assignments. Tables T0, T1 and T2. ε ∈ {0.20, 0.25, 1/3}; 0.10 is structurally infeasible at k = 6. Exact Fractions.
- **Checks:**
  - identity: E[R] of rule (3) ≤ ε in every case; a breach is a defect;
  - planted breaches: rule (3) without +1, and the uncertified rule, must exceed ε in at least 1 case each;
  - implementation tie: Evaluation's CertiN function, on the same 12 cells, stand-in g, τ and the same enumerated
    assignments, must reproduce the Oracle's exact E[R] to 1e-12.
- The Oracle tool is written and logged before it runs. Evaluation receives the fixture definition and the expected
  assignment lists, not the Oracle's values.

## 10. Guardrails (printed with every Y4 result)

- A pass does not validate real treatment effects, the reconstructed historical design, or cross-year deployment.
- The tables and laws are artificial. The savings are policy outputs. The ensemble used P = 16 orders, not the frozen 64.

## 11. Clean-room relay (→ shared/fixtures/r6/y4_cleanroom/)

- Per-draw rows for every unit and table (R, u_+, n_cut_U, n_short_cut, n_std_short_cut, non-empty, shares).
- Per-cell rows for the first 100 draws of each unit: cell_id, role, stratum, A, d̂, g, τ, Y(d̂) < τ, Y(a_std) < τ.
- The Oracle recomputes every §7 summary from the per-draw rows, and the rule, R and the shares from the per-cell rows.
  Pass: 0 mismatches.
- Runtime is recorded at run time.

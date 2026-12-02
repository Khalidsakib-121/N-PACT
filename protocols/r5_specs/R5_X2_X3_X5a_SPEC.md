# R5 exploratory spec X2 / X3 / X5(a): certification utility, baseline cost, ensemble agreement

Developer, R5 (IEEE TAI revision). Status: v2, incorporating Evaluation's implementability review (12 points) and the Oracle's
statement review (14 points); frozen when its sha is logged in V3_FREEZE_LOG.md. All analyses are POST HOC and EXPLORATORY (prompted by review). They
can never change a confirmatory result or case label (H1 C3, H2 B6, H5 A1). Inputs are the frozen confirmatory rows
runs/a12/v4ns (read-only, keep-first; INVENTORY_X2X3X5.md 55638b25 gives every field definition). runs/a12/v4 stays unread.

## 0. Common rules

- Unit of resampling: the replicate rep. A config's rows are one per rep, and configurations of one rep may share random
  numbers (on v1.2b the latent stream is keyed by (field, rep)), so pooled summaries and contrasts resample whole reps (all
  configs of a rep together), which keeps any such dependence.
- Intervals: nonparametric percentile bootstrap, B = 2000, index matrix
  `numpy.random.default_rng(20261114).integers(0, R, size=(2000, R))` over the ascending-sorted rep ids of the summary's own rep
  set (R = number of reps of that summary; e.g. costly comparators have their own rep set). The statistic on each draw uses the
  drawn reps with multiplicity; ends are `numpy.percentile(..., [2.5, 97.5], method="linear")`. If any draw leaves a ratio
  statistic undefined (e.g. no E2-event world), print the number of undefined draws and give NO interval. Both builds use this
  exact construction (same .venv numpy).
- Integer recovery: count = round(x * n) with the assert |x*n - round(x*n)| < 1e-6 (n = n_cal or N_pop); a failing row is a STOP.
- A null field is undefined, never 0, except where a convention below says so explicitly.
- Rounding for print: HALF_UP on repr (DEV-R4-38l); range ends round outward.
- Every printed number goes through the ledger; main-text numbers need the Oracle clean-room build with 0 mismatches.
- Wording: "post hoc, exploratory"; no claim of a guarantee from any number below. Theorem 1 bounds R_cert = E_D[R], the
  expectation over the design given the training information and the calibration rate counts, where R is the realized
  unobserved loss share of one world; it does not bound E[R | map non-empty], R in a single world, or any per-cell rate.
  Quantities conditional on a non-empty map, and averages over simulated worlds, are descriptive.
- Integer-recovery asserts and every identity check are applied independently in both builds, from raw fields.

## 1. X2: when does CertiN certify something useful? (H1, CertiN composite, stage H1_cheap)

Policy and stage (A12 composite, A12 l.127 R8; v3_a12_export.py l.17, l.132): CertiN = V3-CRC on D1-D4 and V3-CRC-D5cert on D5;
V3-CRC on D5 is not the certified rule and appears in X3 only. CertiN and every policy except P9, P9-full, P10, P11 are read from
stage H1_cheap only (reps 1000-1499); the CertiN-family rows duplicated in H1_costly (reps 1000-1099) are NOT used, except for a
provenance assert that they equal the cheap rows by canonical hash (pass/fail only). Rep sets are asserted per (config, arm,
label) against the frozen grid (STOP otherwise). lambda_hat: finite iff a float with math.isfinite; JSON Infinity parses to
float inf (non-finite); null = "not defined for this policy"; any string is treated as non-finite.

Per (config, eps) over its reps, and pooled by stratum:

| id | quantity | definition from stored fields |
|---|---|---|
| E1 | P(map non-empty) | mean of 1{round(prescribed_share_all * N_pop) >= 1} |
| E2 | P(calibration non-empty) | mean of 1{round(true_prescribed_share_cal * n_cal) >= 1} |
| E3 | prescribed share (CAL) | mean of true_prescribed_share_cal |
| E4 | deferral share (CAL) | mean of true_deferred_share_cal over rows where it is non-null (denominator per world: the calibration cells recommended a lower rate); print the non-null count |
| E5 | descriptive failure fraction among all prescribed calibration cells (simulation truth; not observable in a trial) | on the E2 event only: per world f = round(true_risk_cal*n_cal)/round(true_prescribed_share_cal*n_cal), i.e. prescribed-and-short over prescribed, counting calibration cells observed and not observed at their recommendation; it is NOT the fraction within U. Report (a) the world-weighted mean of f over E2-event worlds and (b) the cut-weighted pooled ratio sum(fails)/sum(cuts) over E2-event worlds; print E2 next to it. Never 0/0 -> 0 |
| E6 | mean realized unobserved loss share (estimates R_cert averaged over worlds) | (a) mean of true_fail_unobs with null -> 0 (A12 section 8 convention); (b) mean over rows with non-null true_fail_unobs, with that count |
| E7 | mean realized unobserved loss share on the E2 event (estimates E[R given E2]; outside Theorem 1) | mean of true_fail_unobs (null -> 0) over E2-event worlds. E2 is exactly "at least one prescribed calibration cell"; it can hold with no prescribed cell inside U. Built-in check: every off-E2 row has true_fail_unobs in {0, null}, and E7 * E2 = E6(a) to 1e-12 over the same reps. Print beside E7 that it can reach eps/P(E2) > eps while R_cert <= eps; this is why it is descriptive |
| E8 | R_pool | mean of true_risk_cal |
| E9 | N saved (kg N/ha) | H1: mean of true_n_saved_cal (primary; the A12 H1 utility endpoint M, so consistent with the H1 numbers in the paper); secondary n_saved_cert and n_saved_kg_ha_all. H5: n_saved_cert primary (A12 section 13) |

Strata (pre-treatment or design quantities only; fitted-skill fields are excluded):
- design D1..D5 (config field 2); candidate knob K0_base vs K10_binary_candidates; geometry class A vs B;
- terrain fidelity (rho_T): geometry, ordered by its calibrated rho_T (V4_CALIB_RUNNER fa83a81b); the B geometries share one
  level. This is a generator fidelity, not "learner informativeness"; the H2 arm x rho_label strata are the covariate-information
  strata;
- eps in {0.10, 0.20}; the n strata are n_cal / N_pop as stored (they are fixed by geometry and the split).

H5 (D2 vs D6 at each eps, per config; reps 1000-1499): E2 defined as true_prescribed_share_cal > 0 (exact; H5 rows store no
n_cal or N_pop, so no E1), E3, E5 (float ratio true_risk_cal / true_prescribed_share_cal, as H5 has no n_cal;
pooled (b) only within a configuration, where n_cal is constant; across configurations only (a)),
E6, E9 (n_saved_cert, true_n_saved_cal); paired differences D6 - D2 in E2 and E9 with the rep-bootstrap.

H2 (V3-CRC; arm x rho_label, including pureS2 in its own folder): E2, E3, E9 per arm. Descriptive only; the H2 contrasts and
the NC record are untouched.

Main-text candidate (decided at fill, page rule permitting): one figure with one point per (H1 config, eps), x = E1, y = E9
true_n_saved_cal, marker by design, colour by eps, plus a sentence giving the pooled E1, E2 and E5 at eps 0.20. All other values go
to Supplement H.

## 2. X3: what the guarantee costs (H1 cheap + costly)

For every policy with simulation-truth fields (CertiN family: V3-CRC, V3-CRC-percell, V3-CRC-D5cert, IPW-CRC, V3-LTT,
V3-LTT-GREG; the context comparators P1-P6, P8, P12-P14, P9, P9-full, P10, P11): E1-E9 as in section 1, plus the means of
true_n_obs and true_n_unobs and the share of worlds with finite lambda_hat where defined. Policies with no truth fields (Gamma and
LTT-excess variants) are listed as "no simulation truth stored". Policy-id to method-name map (A12 l.55, l.206; export l.39-41):
IPW-CRC = "IPW-CRC", i.i.d. CRC = "P13", LTT-GREG = "V3-LTT-GREG", CertiN = composite above; other comparator names are copied
verbatim from the A12 comparator list. Comparisons with P9, P9-full, P10, P11 (stage H1_costly, reps 1000-1099) pair them with
CertiN from the H1_cheap rows of the same reps 1000-1099, so both sides are the same worlds; each summary uses the index matrix of
its own rep set.

Each method's own guarantee, assumptions, target and whether it controls R_cert under D1-D6 (proved / not proved / known
counterexample) come from the Oracle's O4 table, never from these numbers. Columns stay separate.

DEV timing (labelled "DEV timing" wherever printed): ONE DEV world (rep 7, the R4 DEV-smoke rep; DEV reps are < 500) per H1
config, serial, with NO other compute job on the machine. The frozen code fits one shared learner for CertiN and every
quantile-consuming comparator, so report (a) the shared learner fit time once per world, and (b) per policy, its own model
construction (inside make_comparators) plus its evaluate() time (threshold selection and cross-fit included), from in-memory
timing wrappers (no frozen module edited). Per-policy total = (b), with (a) printed alongside as "shared". Report median and IQR
over the 60 configs. No confirmatory rep is used.

## 3. X5(a): agreement between disjoint halves of the symmetrised learner

Subset (fixed now): H1 cheap, the 40 geometry-A configs, reps 1000-1019 (800 worlds), arm and rho as in the confirmatory grid,
both eps. Per world, re-run the frozen NS task (v3_a12_ns.assert_ns(); runner task with the H1-cheap comparators) and capture
the fitted symmetrised model in memory (SY.perms(1 + p, 16, "V4-perm"), v3_a12_symm.py l.39-46; 0-based permutation index j,
j = 0 base order with rate first, j = 1 rate last, j = 2..15 seeded random orders). FULL = j 0..15 (the frozen model). Halves,
interleaved so each has one structured order: A = even j {0,2,...,14}, B = odd j {1,3,...,15}. Halves are formed by slicing the
SAME fitted models and calling the unchanged predict_grid (mean, sort, monotone envelope); the CertiN rule per ensemble re-runs
v3_analysis.analyse in memory with the half model. No frozen module is edited.

Step 0 (identity, before any agreement number): ALL stored rows of that world's task (meta without timing fields, every policy
line) must match the re-run by canonical row hash (the fresh-clone construction). Only the hash and pass/fail are printed. Any
mismatch is a STOP, with the world id reported and no agreement number computed.

Per world and eps, policy = the CertiN composite, on CAL cells: (i) share with identical recommended rate (A vs B; A vs FULL;
B vs FULL); (ii) share with identical prescription indicator under each ensemble's own threshold; (iii) agreement of
certificate STATUS (both finite or both non-finite lambda_hat; for D5cert, which has no single threshold, status = E2) and of
the E1 and E2 events. Thresholds themselves are not compared (each is on its own ensemble's score scale). Report means and
rep-bootstrap intervals; strata as in section 1.

X5(b) (the contrasting learner) gets its own spec after Evaluation's E-b proposal.

## 4. Builds and comparison

Evaluation computes everything from the frozen rows. For the Oracle clean room, Evaluation exports a RAW extract (keys plus the
raw stored fields named above, no derived column; one CSV per folder) that the Developer copies to shared/fixtures/r5/x2_extract/;
the Oracle computes E1-E9 and the intervals from this spec alone. The extract contains ALL raw rows, duplicates included, with
the source row-file shas and row counts; each build applies keep-first itself. Each fixture copy is logged with its sha before
the Oracle reads it. Acceptance: every mean equal after rounding to 12 significant digits; interval ends identical (same index
matrix, same order-statistic inputs). X5(a) agreement numbers enter the main text only after the Oracle recomputes them from an
exported per-cell fixture (recommended rates and prescriptions per ensemble for the 800 worlds); Step 0 (refit identity) is
Evaluation-only evidence and is printed as such.

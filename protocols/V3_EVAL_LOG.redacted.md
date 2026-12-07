# V3 Evaluation log (append-only; rows mirror what the Developer appends to shared/protocols/V3_FREEZE_LOG.md)

## 2026-11-10T21:30:46Z — PRE-STATED RULES (before computing; dose/geometry/pre-application imagery only; no reserved outcome opened)
R1 Randomized region (A0.3.2), cell lattice of v3/runs/design_cells (F2 valid cells): non-base valid cells -> queen binary closing
   with a 5x5 (radius 2) structuring element on the (ia, ic) lattice -> dilation by 1 cell (3x3). Valid cells inside = RANDOMIZED
   REGION (base cells inside are randomized base); base cells outside = CONTIGUOUS BASE BLOCK (excluded from calibration and from
   the risk target; still mapped). Applies to every field-year.
R2 sec1east 2019 check-cell test (protocol §3 R). Prescription strata = zones of prescribed TargetRate {37} and {20, 21} gal/ac;
   check rates = all other atoms. A check cell's stratum = majority zone of its queen-neighbouring non-check valid cells (ties:
   nearest non-check cell). Per stratum with >= 3 check cells: (a) mean nearest-neighbour distance among check cells and (b) mean
   distance (cells) from check cells to the stratum boundary, each vs 10000 uniform random placements of the same number of checks
   among the stratum's valid cells; two-sided p. QUALIFIES iff every stratum with >= 3 checks has p >= 0.05 on (a) and (b), AND
   at least 10 F2 check cells exist in total, AND at least 2 check atoms have >= 2 F2 cells. Otherwise sec1east 2019 is NOT used.
R3 Power statements (henrys 2016 primary, sec35middle 2016 secondary): randomized region R1, F2 cells; n_cal = floor(0.7 N) per
   atom (V3-split); report per atom n_r, pi_r = n_r/N; CRC feasibility n_cal >= 1/(pi_min eps) - 1 (eps 0.1, 0.2); per-dose CP
   non-vacuity n_cal_r >= 9 (alpha 0.1); worst-case HT SE of the risk sqrt(eps (1/pi_min - eps) / n_cal) and the 1.96 SE margin.
R4 L2A coverage (A0.3.4): for henrys 2016 and sec35middle 2016, every Planetary Computer sentinel-2-l2a item in the frozen
   pre-application window: SCL class histogram over the field footprint; L1C fallback is used only if NO L2A item exists.
## 2026-11-10T21:32:04Z — PRE-EXTRACTION RESULTS (R1-R4 applied as pre-stated; no reserved outcome opened)
File: v3/runs/preextract/V3_PREEXTRACT_CHECKS.json sha256 8d8130ba114814f7e2ddf26becfb4376f8c2180ed1de3efd69bc95bb25975b2f ; script v3/v3_preextract_checks.py sha256 e815a3b3519f4a6a290998ef675e3021977f3d1694de1abaf9f8464df5dbd1d0
R1 region (F2 cells in region / valid): henrys 2016 195 (202 west-base-block cells excluded); sec35middle 2016 38 (15 excluded);
   sec1east 2019 172; dev: sec1west 2016 110, sec35middle 2018 47, sec1west 2019 29, sec1east 2017 114; henrys 2018 112; millview 0.
R2 sec1east 2019 checks: 21 F2 check cells (atoms 8/17/18/23/24/25/42/51: 2/3/5/3/2/2/2/2); strata zone_37 (15 checks; NN p 0.091,
   edge p 0.462) and zone_20_21 (6 checks; NN p 0.097, edge p 0.329) -> placement consistent with random at 0.05; count rule met ->
   QUALIFIES (prescription-mode case). Caveat: checks per atom 2-5, so per-dose CP is vacuous at alpha 0.1 for every check atom.
R3 power (randomized region, F2, n_cal = floor(0.7 N)):
   henrys 2016 (PRIMARY): N 195, n_cal 136; atoms 39.6/66.7/95.6/148.4/188.7 lb urea n = 10/11/98/14/62 (pi .051/.056/.503/.072/.318);
     CRC all-atom: eps 0.1 needs 194 -> NOT feasible; eps 0.2 needs 96.5 -> feasible; restricted to pi >= 0.1 (95.6, 188.7): feasible at both;
     per-dose CP non-vacuous only for 95.6, 148.4, 188.7 (n_cal 68/9/43; 39.6 and 66.7 have n_cal 7);
     worst-case HT SE of the risk 0.119 (eps 0.1) / 0.168 (eps 0.2). Covariates: GLO-30 terrain only (NDVI_pre missing).
   sec35middle 2016 (SECONDARY): N 38, n_cal 26; atoms 8.7/12.9/16.4/31.2 gal n = 4/24/7/3; CRC NOT feasible at eps 0.1 or 0.2,
     even restricted to pi >= 0.1 (needs 94 / 46.5); per-dose CP non-vacuous only for 12.9; worst-case HT SE 0.22 / 0.31 ->
     UNDERPOWERED: any real-data verdict is expected INCONCLUSIVE.
R4 L2A coverage (window 2016-03-01..04-15 / 04-20): henrys 2016: 3 L2A items; SCL over the field = 0 (no data) on 2016-03-30 and
   2016-04-03, 9 (cloud high) on 2016-03-17 -> no valid pixel; L2A items EXIST, so per R4 the L1C fallback is NOT triggered.
   sec35middle 2016: 3 items; 2016-04-03 has 34.3% valid (SCL 4/5/7), the others SCL 0 -> NDVI_pre from 1 date.

## 2026-11-10T21:43:51Z — PRE-STATED RULE R5 (cell outcomes); written BEFORE any v3 cell outcome is computed, on any field-year
R5 Cell outcome values (all field-years; applied to the reserved field-years only after the Developer's extraction go):
   Yield (PRIMARY outcome): frozen WP9 rule Y1 (runs/WP9/wp9_outcomes_yield.py, OFPE AggDat commit 766679d8): (a) per original
   file drop resp >= mean+4SD, resp <= 0, dist >= mean+4SD, dist <= max(0, mean-4SD); (b) per 10 m grid cell drop resp >= cell
   mean+2SD (SD := 10 if NA/0) and resp <= 0, the 10 m grid being the field-year's v3 cell raster (cellid_<fy>.npz origin);
   field-year filter by the file's date column where one exists; henrys 2016 per A0.3.3 (all points of the file). Cell value =
   median of the cleaned points inside the cell INTERIOR = 3x3 erosion of the cell's lattice mask on the 10 m grid (all pixels of
   the cell regardless of the as-applied atom: the cell is analysed at its DESIGN atom, intention-to-treat); < 5 points -> missing.
   NDVI (SECONDARY outcome): WP9 rule (runs/WP9/wp9_outcomes_s2.py: L2A, window <year>-06-01..07-15, SCL in {4,5}, BOA offset
   -1000 for baseline >= 04.00, same-date tiles first-valid, per-pixel median over clear dates); cell value = median over the
   cell-interior pixels with >= 1 clear date; < 4 such pixels -> missing.
   Missing outcomes: the cell is dropped from the analysis population (calibration and risk target) and counted per atom. If
   more than 5% of a field-year's randomized-region F2 cells are missing, the policy risk is ALSO reported under the worst case
   (loss = 1 for every missing cell the policy prescribes away from a_std).
   Rate unit for the learner: kg N/ha = atom lbs N/ac (V3_CELLS_ATOMS.csv atom_lbsN) x 1.12085.

## 2026-11-10T21:45:25Z — PRE-STATED RULE R6 (real-data risk evaluation sample; Developer decision); before any real-data run
R6 (a) CONFIRMATORY real-data policy risk = 2-fold cross-fit within CAL: CAL cells split at random into folds F_a, F_b
   (seed "V3-evalfold", sizes floor/ceil of n_cal/2); lambda-hat chosen by CRC on F_a, HT risk computed on F_b, and vice
   versa; reported value = mean of the two fold estimates; SE = conservative design SE sqrt((s_a^2/n_a + s_b^2/n_b))/2 of the
   HT terms (no finite-population correction); 95% CI = estimate +/- 1.96 SE. The SAME cross-fit is applied to every comparator.
   (b) The DEPLOYED map uses lambda-hat from CRC on the full CAL set; its in-sample HT risk on CAL is reported, labelled
   "selection-affected".
   (c) Candidate dose set: all atoms; if CRC at eps is infeasible on the FOLD size (n_fold < max_(a != a_std) 1/(pi_a eps) - 1),
   the candidate set is restricted to a_std plus the atoms with pi_a >= 0.1, the SAME set being used for the folds and the
   deployed map at that eps; if still infeasible, the field-year/eps is reported as "certification infeasible by design"
   (all cells deferred, risk 0 trivially), not as a pass.
   (d) pi_a = n_a / N over the randomized-region F2 cells with a non-missing outcome (complete-randomization reading); B = the
   largest 1/pi_a over the candidate non-base atoms.
Power-statement addendum (per-fold feasibility, R3 numbers, base atom excluded from the bound since its loss is 0):
   henrys_2016 eps 0.1: fold n 68 (full CAL 136); all candidate atoms need 194.0 -> NOT feasible; restricted (pi >= 0.1, non-base: 1 atom(s)) need 18.9 -> feasible
   henrys_2016 eps 0.2: fold n 68 (full CAL 136); all candidate atoms need 96.5 -> NOT feasible; restricted (pi >= 0.1, non-base: 1 atom(s)) need 8.9 -> feasible
   sec35middle_2016 eps 0.1: fold n 13 (full CAL 26); all candidate atoms need 125.7 -> NOT feasible; restricted (pi >= 0.1, non-base: 2 atom(s)) need 94.0 -> NOT feasible
   sec35middle_2016 eps 0.2: fold n 13 (full CAL 26); all candidate atoms need 62.3 -> NOT feasible; restricted (pi >= 0.1, non-base: 2 atom(s)) need 46.5 -> NOT feasible

## 2026-11-10T22:02:31Z — DEV-E1 + A2 RULES R7-R17 (amendment A2 a6884134...; Developer acceptances); PRE-STATED before any of them is computed
No reserved outcome opened. Reserved yield files: SCHEMA ONLY read so far (field names/types/counts), no attribute value.
DEV-E1 (implementation deviation, accepted): sklearn HGB does not honour monotonic_cst under the quantile loss (unit test:
   0.2-6% of rate steps decrease, max 0.024). "Monotone non-decreasing in rate" is enforced by a running maximum along the
   rate axis on the atom grid (isotonic upper envelope), after the quantile-crossing sort (v3_core.QuantileModel.predict_grid).
R7 (A2.5) region invariance, every analysed field-year, seed "V3-A2.5|<fy>", 1000 permutations each:
   (a) PRIMARY (design null): permute the atom labels among the valid cells INSIDE the realized R1 region, base block (valid
   cells outside R1) fixed; recompute R1; invariance = share of permutations whose region (over valid cells) equals the
   realized one. R1 stands iff >= 99%; else the analysis region = R1 eroded by one lattice cell (3x3 on the (ia, ic) lattice).
   (b) DIAGNOSTIC: the same over ALL valid cells (expected to fail where a deliberate base block exists; reported with that
   explanation). (c) +/-1-cell sensitivity: region dilated / eroded by one lattice cell (3x3), restricted to valid cells;
   cell counts now, risk at analysis.
R8 (A2.4) design checks on the randomized-region F2 cells (confirmatory field-years; development ones for reference), seed
   "V3-A2.4|<fy>": (i) |SMD| per (atom vs the other atoms, U), pooled SD, reported with the small-n caveat (not a trigger);
   (ii) omnibus balance = sum over U of the Kruskal-Wallis H across atoms (cells with a missing U value dropped for that U;
   U missing everywhere skipped), p from 5000 relabellings; (iii) join count = rook-adjacent same-atom pairs on the lattice,
   two-sided p from 5000 relabellings. Relabelling = permutation of atom labels among the region F2 cells (sec1east 2019:
   within the R2 strata). REJECT iff (ii) p < 0.05 OR (iii) p < 0.05 -> label "design-conditional; diagnostics adverse".
   U = rule-D covariates; re-run including the A2.2 covariates once those are extracted (still before outcome extraction).
R9 (A2.8) operating characteristics, henrys 2016 restricted set {95.6, 188.7 lb urea}, eps 0.1 / 0.2, design only: region
   N 195, CAL folds of 68 (R6), observed reduce-atom count per fold ~ hypergeometric(195, 98, 68); fixed policy prescribing a
   share q in {1, 0.5} of the fold; true risk R in {0, .02, .05, .10} (losers placed at random among prescribed cells); R13
   cross-fit betting CI; 20000 Monte Carlo designs (seed "V3-A2.8"); P(certified), P(INCONCLUSIVE), P(FAIL), P(other).
R10 (A2.12) yield-file integrity, every analysed field-year; reserved files read with ONLY geometry + date/year/orig_file +
   heading columns (never yield, mass, moisture, flow, volume): (i) contamination: points per date / year / orig_file; flag if
   any point is dated outside the field-year's year or the harvest dates contain a gap > 30 days (henrys 2016: 'year' and
   orig_file only; no date -> "date untestable", A0.3.3 fallback); (ii) heading: axial mean (mod 180) of the recorded heading
   of points inside the field footprint vs the pass bearing (V3_CELLS_SUMMARY); share of points within +/-20 deg of the strip
   axis; flag if < 0.5; (iii) 5x5 erosion sensitivity (applied at extraction): if fewer than 50% of the region F2 cells have a
   non-empty 5x5-eroded interior, the sensitivity uses a 5 (along-pass, grid rows; passes within 2 deg of N-S) x 3 (across)
   rectangular erosion, labelled "anisotropic substitute"; feasibility counts now.
R11 (A2.2) Landsat covariates, all analysed field-years, one rule: PC collection landsat-c2-l2, platforms landsat-8/9 only;
   (i) pre-application window = the rule-D window of the field-year (COV_MANIFEST 'window'); clear = QA_PIXEL bit0 (fill),
   bits 1-5 (dilated cloud, cirrus, cloud, shadow, snow) and bit 7 (water) all 0; SR = DN x 2.75e-5 - 0.2, valid 0 < SR < 1;
   NDVI = (SR_B5 - SR_B4)/(SR_B5 + SR_B4), read nearest onto the 10 m cell grid; per-pixel median and latest; cell value =
   median over the cell's pixels; n valid. (ii) prior-season peak NDVI: window (year-1)-05-01..08-31, Landsat 8/9 (as (i))
   plus S2 L2A (SCL 4/5, BOA offset rule) where available; per-pixel MAX over all clear observations of both; cell value =
   median over the cell's pixels; n observations. Coverage logged per field-year before any outcome extraction. henrys 2016
   with neither -> "terrain-only".
R12 (A2.1) CRC is run at eps' = eps - b_n with b_n from V3-A1b (Oracle); until V3-A1b is logged, b_n is a required
   argument and no result is labelled confirmatory.
R13 (A2.6) finite-sample verdict CI (alpha 0.05): within each fold, the risk is the mean over the fold of the per-cell loss;
   strata = (design group, prescribed atom d != a_std); in each stratum the observed cells (A = d) are a without-replacement
   sample of the stratum (complete randomization, conditional on counts); per stratum the WoR betting CI of Waudby-Smith &
   Ramdas (hedged capital, theta 1/2, predictable plug-in lambda_t = sqrt(2 log(2/a)/(n sigma2_(t-1))) truncated at 1/2 of the
   admissible range, observations in a random order seed "V3-betting|<tag>", m grid step 1e-3, reject iff max_t K_t >= 1/a)
   at a = alpha/(2 K) (Bonferroni over the K strata of the fold and the 2 folds); fold bounds = stratum-share-weighted sums
   (a stratum with no observed cell contributes [0, 1]); cross-fit CI = mean of the two fold bounds; point = mean of the
   post-stratified fold means. Verdict: certified iff hi <= eps; FAIL iff lo > eps; INCONCLUSIVE iff lo <= eps < hi and
   point <= eps + 0.05; otherwise "not certified". The normal CI (R6) is secondary. D5 (restricted): not exchangeable ->
   betting CI not claimed valid (label).
R14 (A2.9) (i) tau0 = median outcome of the TRAIN cells at a_std - delta (constant per field), the whole pipeline re-run with
   tau0 in place of tau(u); (ii) a_std failure rate = HT over CAL of 1{A = a_std} 1{Y < tau} / pi_std, with the R13 betting CI
   (one stratum); (iii) excess risk e(lambda) = 1{prescribed} (1{Y(d) < tau} - 1{Y(a_std) < tau}), HT terms in
   [-1/pi_std, 1/pi_d]; LTT (Hoeffding on that range, delta_conf 0.1, fixed sequence) at eps_excess in {0.05, 0.10}.
R15 (A2.11) for every method: (i) risk-N frontier over its threshold family (v3, P3-P8, P13, P14: lambda grid; single points
   for P1, P2, P9-P12); (ii) N saved at MATCHED risk = N saved at the smallest threshold whose risk (simulation: realized;
   real data: cross-fit HT) <= the risk achieved by V3-CRC at that eps; (iii) net return vs a_std with the 2016 MSU/OFPE prices
   (v3_core PRICE_*): real data USD/ac by HT over CAL, simulation USD/ha exact from Y_po.
R16 (A2.13) transport demonstration sec1west 2016 -> 2019: learner on sec1west 2016 TRAIN + the other development
   field-years except sec1west 2019; lambda-hat by CRC on sec1west 2016 CAL; deployed on sec1west 2019 with the 2019 atoms
   and a_std (119 kg N/ha), tau = q50(u, a_std 2019) - delta(2016); risk by HT + R13 betting CI over ALL 2019 randomized-region
   F2 cells with the 2019 pi. Labelled "transport demonstration, not design-based transport; both years previously analysed".
R17 (A2.4) Gamma-sensitivity, Gamma in {1.25, 1.5}: HT terms inflated by Gamma (worst case of 1/pi within a Gamma ratio;
   the terms are non-negative); CRC re-run with h x Gamma and B x Gamma; reported: lambda-hat_Gamma, cross-fit HT risk x Gamma,
   betting-CI upper bound x Gamma (capped at 1).

## 2026-11-10T22:14:25Z — A2 RESULTS R7-R10 (rules as pre-stated) + Developer decision A3 (a3: d2b79ee7...); no reserved outcome opened
Files (v3/runs/a2_checks/): V3_A2_CHECKS.json 12aacd24fb115c70137c93ef64848e40a3fb4b98f651127296fc9fa8edbe9a85 (script
v3_a2_checks.py 3725525776bfdefa574ede62f039fd12430430a2ee6e2e2dbf055bcaf3fb838b); POST-HOC diagnostic V3_R7_DIAG.json
f3e7acd5f2d7fe105b58f4adb6664a8abcd06c30d5fa35488e2dbc6d0fcb6d5f and the A3 analysis region V3_ANALYSIS_REGION_A3.csv
b47feccf17f2a3f84ef466d9e994ca87b3dc8b65e54b7129cc025d49361745df (script v3_a2_r7_diag.py f68a0417a7faf94e9d43fc8b9252eeed7ba6d7fb2aa7e0063d8fdbd4e9503749).
R7 FAILED everywhere: exact-identity invariance (within-region null) 0.000 (henrys 2016, sec35middle 2016, sec1east 2019,
   sec1west 2016, sec1east 2017), 0.005 (sec35middle 2018), 0.014 (sec1west 2019); whole-field diagnostic 0.000 everywhere.
   Pre-stated fallback (eroded core) F2 counts: henrys 15/195, sec35middle 2016 0/38, sec1east 2019 77/172, sec1west 2016 14/110,
   sec35middle 2018 9/47, sec1west 2019 0/29, sec1east 2017 3/114. +/-1 cell: dilated F2 245/45/196/114/51/37/117.
   DECISION A3.1 (Developer; post hoc, outcome-blind): analysis region = design-stable core (realized R1 F2 cells with
   inclusion >= 0.99 under the within-region null): henrys 192, sec35middle 2016 9, sec1east 2019 152, sec1west 2016 87,
   sec35middle 2018 31, sec1west 2019 0, sec1east 2017 110. R1 and +/-1 cell reported alongside.
R8: REJECT ("design-conditional; diagnostics adverse"): henrys 2016 (omnibus KW p 0.560, join-count p 0.0002), sec1east 2019
   (0.0002 / 0.0002), sec1west 2016 (0.612 / 0.0004), sec1east 2017 (0.0002 / 0.0002). PASS: sec35middle 2016 (0.497 / 0.851),
   sec35middle 2018 (0.349 / 0.646), sec1west 2019 (0.638 / 0.474). |SMD| >= 0.1 in 65-100% of (atom, U) pairs (caveat).
   Rule-D U only; the R8 re-run with the A2.2 covariates is due once R11 is computed (before outcome extraction).
R9 (henrys restricted, cross-fit betting CI): P(certified) at R = 0 / .02 / .05 / .10: eps 0.2: q=1 1.000/0.990/0.616/0.031,
   q=0.5 1.000/0.998/0.920/0.210; eps 0.1: q=1 0/0/0/0, q=0.5 0.035/0.007/0.000/0; P(FAIL) <= 0.0005 everywhere.
   A3.3: eps 0.1 on real data = "uninformative by design (R9)".
R10: (i) sec35middle 2016 file: 52.7% of footprint points dated 2014-09-01/02, rest 2016-08-09/10 (removed by the R5 year
   filter, as sec1west 2016: 56.5% dated 2014); henrys 2016: 'year' = 2016 for all points, one source file, date untestable;
   sec1east 2019 clean (2019-08-16..20, max gap 2 d). (ii) heading along strips everywhere: axial difference 0.2-3.0 deg,
   70-96% of points within +/-20 deg; no flag. (iii) 5x5 erosion empties every cell (cells are 3 px wide) -> the pre-stated
   anisotropic 5 (along) x 3 (across) substitute is used (all region F2 cells non-empty).
DEV-E2 (implementation note, before any result it affects): R13 WoR betting CI for 0/1 losses evaluates m on the exact
   lattice {j/N} (the population mean of a 0/1 population lies on it) instead of the 1e-3 grid; the 1e-3 grid with an exact
   impossibility check under-covered in a unit test (0.923 at N 68, 3 ones). Unit-tested coverage >= 0.95 after the change.
R11 (A2.2 Landsat) NOT YET COMPUTED; outcome extraction waits for its coverage log and the R8 re-run.

## 2026-11-11T11:40:44Z — PRE-EXTRACTION BLOCK B: implementation notes, R11, R8 re-run, A10.2, A9.3 under A11; no reserved outcome opened
Implementation notes (each before any result it affects):
 DEV-E3 v3_core.conformal_quantile float guard (ceil((n+1)(1-alpha) - 1e-9)); unit-tested (alpha 1/3 off-by-one).
 A1b primary rule = v3_core.crc_fixedcount; A1d D5 certified arm = v3_core.crc_restricted (generator admissible());
 A6 prescription rule in v3_core.prescribe; A8 min_samples_leaf 5 in v3_core._make_regressor; A9.2 verdict, A9.4 Gamma maps,
 A4.1 estimated pi, A11 exact hypergeometric CI (binary losses), sec1east 2019 three zone strata: new module v3_realdata.py
 (eb2a754c3b4032f7a6be7da4e648b0f61cbb71b7a1f6c73923cae0d12193807b); A11 strata v3/runs/preextract/V3_SEC1EAST2019_STRATA3.csv (b88a6bf766d664055827a8493e0a617ac302970a8e0723a8cedc372229e253a2).
 Gates: Gate V3 6/6 ALL_PASS (Developer); Gate V3b written (v3/gate/v3b/).
 Simulation: stage 1 COMPLETE 105000/105000 worlds (v3/runs/sim/stage1, finished 2026-11-11T01:29:46Z, code/generator shas
 unchanged); stage 2 running (driver PID 13804; driver gained --grid/--ufeat/--supp before launch, logic unchanged).
R11 (A2.2) coverage (PC landsat-c2-l2 L8/9; prior season Landsat + S2 L2A): pre-application dates contributing / prior-season
 dates (Landsat, S2): henrys 2016 3 / (11, 0); sec35middle 2016 1 / (7, 0); sec1east 2019 1 / (10, 15); sec1west 2016 1 / (7, 0);
 sec35middle 2018 2 / (12, 6) (4 cells missing pre); sec1west 2019 1 / (10, 16); sec1east 2017 2 / (13, 6). henrys 2016 is NOT
 terrain-only (Landsat pre-application NDVI from 3 dates + prior-season peak). Files LS_<fy>.csv / LS_MANIFEST_<fy>.json
 (script v3_landsat.py f4ff6022f1b7ff4e796e763bbcb89c4cf6ad57d1e403003f5d30ec94cc8f6224).
R8 re-run (A3 core, rule-D + R11 U; v3/runs/a2_checks/V3_R8B_A102.json 78cb863565e71e8e618b1b0ee7ea63001a27cfaf80d2e3055a01aede5b1349b7; script v3_r8b.py
 038bcb00648006401301ca58172f81569c48318be2c288802776c894105f2c33): REJECT henrys 2016 (omnibus p 0.0002, join p 0.0002; balance now ALSO rejects with the Landsat U), sec1east
 2019 (0.0006 / 0.0022; three-strata relabelling), sec1west 2016 (0.465 / 0.0002), sec1east 2017 (0.0002 / 0.0002); PASS
 sec35middle 2016 (0.177 / 1.000), sec35middle 2018 (0.398 / 0.232); sec1west 2019 core empty.
A10.2 U and N per real field (A3 core): henrys 2016 N 192, U = terrain + Landsat pre (median, latest) + prior-season peak/nobs
 (S2 NDVI_pre, prev yield missing); sec35middle 2016 N 9; sec1east 2019 N 152; sec1west 2016 N 87; sec35middle 2018 N 31;
 sec1east 2017 N 110; sec1west 2019 N 0 (R1 29 for R16). Learner extra training on the development field-years (all F2 cells).
A9.3 under A11 (exact hypergeometric CI; deferred iff k + 1 < 1/eps; v3/runs/a2_checks/V3_A93_A11.json
 0e6a03fb3776118df8ff0d8aa8372162d007517120da05f2088abb36353055b8; script v3_a93.py cdb55768098f2f3ac8ce4de8da02c0fda8b1fd0a7850b59fb0fbaea5324c4922):
 feasibility: henrys (core 192, fold 67, binary 95.6 vs 188.7): E[k] 33.8 (q 1) / 16.9 (q 0.5) vs 9 (eps .1) / 4 (eps .2) needed,
 P(not deferred) = 1.000 all; sec35middle 2016 (core 9, fold 3) infeasible both eps; sec1east 2019 (three zones; supplement only,
 "design-informative for its randomized checks only; certification infeasible by design").
 OC henrys, P(certified) at R = 0 / .02 / .05 / .10: eps 0.2, q 1: 1.000 / 0.628 / 0.078 / 0.000; eps 0.2, q 0.5: 0 / 0 / 0 / 0;
 eps 0.1: 0 everywhere (INCONCLUSIVE; uninformative by design, A3.3). P(FAIL) = 0.

## 2026-11-11T16:19:22Z — REAL-DATA RUN (after extraction 11:45:52Z and the pre-verdict counts 16:09:28Z; rules unchanged)
Outputs v3/runs/real/: REAL_ROWS.csv 3613ceea0f57194e2e2411052e705c7bb6fba3dfa0f21fd14b5aba96fc9310e3; REAL_GROUPS.csv dfb453a0aea8431a81411e2c4a1de5be97d7b8268f6368357dd6183f1c723e7c;
REAL_ABLATION.csv a7af29f974ed1afd258bdd54fdbc171130f79736c82c380afac040476fa19375; REAL_TRANSPORT.json 3e57e6dcaa237d375d68ae822a09a2952147afeb2d12c722643b0f2e3b4fd122;
REAL_RESULTS.json fc3bf05b36936589821662d100195c7f920c70f8a70f600a0c22020313f2e8af; REAL_META.json 7b8be0286b4386109bdadbf82326e4b5fb52b0973f7a618f9a31399467c664f4; script v3_real_run.py 67d2a6303a0353eaa388227234c960cccafb7c6f4f566889fc13b155b2a976e2.
Reporting rule applied downstream (as for the simulation): no prescription => "all deferred (no prescription)", never "certified".
henrys 2016 (PRIMARY; design-conditional; diagnostics adverse; missingness-conditional): V3-CRC A9.2/A11 verdict INCONCLUSIVE at
eps 0.1 (point 0.111, CI [0, 0.404]) and eps 0.2 (0.158, [0, 0.456]); R5 worst case INCONCLUSIVE (upper 0.239 / 0.358);
excess-risk LTT certifies excess <= 0.05 at 12.0% prescribed (5.8 kg N/ha) and <= 0.10 at 22.7% (10.9 kg N/ha) (thin a_std arm).
sec35middle 2016: all deferred (infeasible by design). sec1east 2019: V3-CRC all deferred (supplement). Transport: INCONCLUSIVE.

## 2026-11-11T18:04:10Z — DEV-V3-5a QUARANTINE: 6 TEST_ summariser outputs whose run (17:16Z) included the ablation-stage dirs moved UNREAD to runs/sim/summary/_quarantine_test_ablation/ (manifest sha256 5204b7d7dce3bc926eafd78644a679a1fde7d88d44d5878f7e203f1a1f1d2427); only config counts and median R per stage were ever printed from that run; no TEST_ file is a dependency of the POST script, the figure builders or the ledger

## 2026-11-11T22:01:51Z — FRESH-CLONE TEST (README step 6) PASS: repo <archive> (manifest None); clone clone_20261111T215940Z; pytest rc 0; REAL_ROWS.csv BYTE-IDENTICAL; REAL_GROUPS.csv BYTE-IDENTICAL; REAL_ABLATION.csv BYTE-IDENTICAL; REAL_TRANSPORT.json BYTE-IDENTICAL; REAL_REPORT.csv BYTE-IDENTICAL; REAL_RESULTS.json IDENTICAL (timing/provenance fields excluded); REAL_META.json IDENTICAL (timing/provenance fields excluded); REAL_REPORT.json IDENTICAL (timing/provenance fields excluded); result file runs/fresh_clone/FRESH_CLONE_20261111T215940Z.json sha256 458276ada16d286addfcd5eed8325048fd73baca4df60769b3daa0d4b88c84ef

## 2026-11-11T22:06:02Z — FRESH-CLONE TEST (README step 6) PASS: repo <archive> (manifest None); clone clone_20261111T220358Z; pytest rc 0; REAL_ROWS.csv BYTE-IDENTICAL; REAL_GROUPS.csv BYTE-IDENTICAL; REAL_ABLATION.csv BYTE-IDENTICAL; REAL_TRANSPORT.json BYTE-IDENTICAL; REAL_REPORT.csv BYTE-IDENTICAL; REAL_RESULTS.json IDENTICAL (timing/provenance fields excluded); REAL_META.json IDENTICAL (timing/provenance fields excluded); REAL_REPORT.json IDENTICAL (timing/provenance fields excluded); result file runs/fresh_clone/FRESH_CLONE_20261111T220358Z.json sha256 45a957ccb2f692ba5e80dd48a769dfb278a112055380d7a2e576890143b2eebc

## 2026-11-12T06:17:07Z — ROUND R4 DAY 0 (Developer, freeze-log 06:08:36Z): read-only tasks (A) pairing, (B) inventory, (D) trace, (F) fresh fields
New modules only; frozen modules/outputs untouched; no confirmatory run and no held-out read before A12 is frozen.
(A) v3/v3_a12_pairing_check.py sha256 55f3edf668e7bb495836bf01bbdf1b8afff3ea49c0ac7924a6997d6da914b85f — ALREADY RUN at about 06:2xZ (disclosed: logged after the
   run; read-only, NO ablation endpoint read: only non-endpoint fingerprints config_key / gen_version / n_clusters / n_experimental /
   n_cal / design_n / naive_n of the _coverage rows, and presence counts of V3-CRC rows). Output runs/a12/pairing/PAIRING_CHECK.json
   sha256 ceff400377b8ba94b13a1bfd32b188cce73775bc531494cf4c6c087f98a7fb45.
(B) REAL_ABLATION.csv structure read (header and identifier columns only; the unique-label printout also showed the three
   a92_verdict labels, already published). Covariate availability from COV_/LS_MANIFEST files.
(D) v3/v3_a12_trace.py sha256 cc4a74f712c2a6b34a88fdd7b3efa0810563cb05250bfdcad1ec71fac59c537c — to be run now: calls the frozen production functions
   unchanged, recomputes production's henrys 2016 per-cell intermediates (no new analysis; outputs carry NO yield value) and must
   reproduce the frozen REAL_ROWS V3-CRC lambda-hat / fold lambdas / prescribed share / N saved exactly; also writes the DATA-ONLY
   development-cell list PROD_TRAIN_DEV_CELLS.csv (written under 06_evaluation; the Developer copies it to shared/).
(F) status of the unused OFPEDATA field-years from file listings and logs only; no yield file opened.

## 2026-11-12T06:17:58Z — R4 (D) trace DONE. v3_a12_trace.py edited once after its first run (JSON bool cast of two reproduction flags only;
   outputs byte-identical across both runs), final sha256 20c3a7bf7d18f44a8b05b07a2a8f7a4e3e106109b4c61c8fcba8689844874d11. Reproduces the frozen REAL_ROWS V3-CRC
   lambda-hat, fold lambdas, prescribed share and N saved exactly at eps 0.1 and 0.2 (all checks True).
   PROD_HENRYS2016_TRACE.csv f1d66bcee42777c1dec4c8e2b7866482a3a37e74d0f0778be4d5e9d9c1195273 (META c6e2704525c354e4b467869b05762696a472fcfb6e77e21ea4dd98a92a70891d);
   PROD_TRAIN_DEV_CELLS.csv 2ff521c536fa9a8e6ea851dd9d8ea33f243c0afb0c1cd7803a2612c1b215f746 (META a13e35142d42bd406dd42bc4fc00986bb2fd449ca56995d4eaa2b4c5bc6f2343); no yield value in either.

## 2026-11-12T06:29:03Z — R4 DESIGNS LOGGED BEFORE RUNNING: (E) DEV EO skill / partial correlation; (H) A3-core stability (design-only)
(DEV-R4-2 export, done just before this entry, data only, no yields: v3/v3_a12_xexport.py dce568c024e18d34917f91bdeae80c85188f43c85a405a9faade9a1c2e37ee47;
 X_train_prod.csv 3e0a0bf9491c0877bd6adaf1b6b1aee99cdd00ec1bd1dbcead106e55bebea2b0 (414 rows = 45 henrys TRAIN + 369 DEV; captured where QuantileModel receives Z);
 X_cal_prod.csv cbd857d9fdab09af6e9b5d4322d5dbc146df1cd95010b01f303447981476802a (105 CAL cells x 5 atoms); X_pred_all_analysed_prod.csv 7dcbf99a6f547509d2729dfe1549a135e9b51533e6a15247e94ad2ee23272942.)
(E) v3/v3_a12_eo_skill.py sha256 568d748d2865dd46f3e4894360203e32decbc36e0b5ba4222d487b3f6552845c; helper v3/v3_a12_cdf.py sha256 6e3f6ece0c0242158717c944a6a8e38c99dc7277d0bcea64e2559e6a7b6c0810.
   DEVELOPMENT / DESCRIPTIVE, DEV field-years ONLY (sec1west 2016, sec35middle 2018, sec1west 2019, sec1east 2017); full design
   in the module docstring: nested covariate levels L0 terrain / L1 +S2 pre / L2 +Landsat pre / L3 +prior season (+ single-group
   terrain+Landsat, terrain+prior); learner v3_core.QuantileModel unchanged; E1 production-structured (target 30% TRAIN, 20 splits
   seed 'V3-A12-E1|<fy>|<k>', + all cells of the other 3 DEV fields; evaluated on the target's 70%), E2 pure leave-one-field-
   year-out; metrics pinball 0.1/0.5/0.9, Brier + AUC of the interpolated shortfall probability at the fixed model-free tau0
   (R14(i)), secondary model-tau event; paired differences vs L0 with cell-bootstrap 95% intervals; partial correlations with
   yield at a_std given terrain (Fisher-z CI) + group Delta-R2 / partial F; simulation analogue on generator v1.1 worlds of the
   4 DEV A-field geometries (D2 K0_base, reps 0-49, namespace V3, already spent). The 'prior-season' family is labelled per the
   rotation table (Literature request; table to follow in runs/a12/).
   Workers 10.
(H) v3/v3_a12_core_stability.py sha256 fa9d8ace73bf39b57e6e84e86aa2fdb6ae6c58194590ad5fc241f1d5b97e4066. DESIGN-ONLY (no outcome file opened; the
   yield-missing set comes from the existing trace / extraction log). henrys 2016 and sec35middle 2016; NREP = 20000 per null
   (Developer asked >= 10000); PRIMARY null = uniform permutation of the atom labels among the CAL cells (single stratum; TRAIN,
   yield-missing, non-core cells and the base block fixed); SECONDARY = the R7 within-R1 null. The A3 core is recomputed each
   time with its frozen rule (R1 via v3_a2_checks.region_mask; inclusion frequency over 1000 within-R1 permutations with the
   frozen seed 'V3-A2.5|<fy>' and stream alignment; core = keepF2 & R1 & inc >= 0.99); the realized core reproduces the frozen
   V3_ANALYSIS_REGION_A3.csv (asserted: 192 and 9 cells). Outer seeds 'V3-A12-H|<fy>|<null>|<j>'. Reported: p-hat, Clopper-
   Pearson 95% [p_L, p_U], core-size and symmetric-difference distributions; sec35middle 2016 also exact by enumeration of the
   distinct CAL label arrangements. Workers 10.

## 2026-11-12T06:31:45Z — R4 (C) DEV SCORE DESIGN LOGGED BEFORE RUNNING; (E) finished (exit 0; results not yet read)
(C) v3/v3_a12_score.py sha256 df634d86511e428e57c7c899dde1e24f39734b1a22e522908205bae515dd0098 (helper v3_a12_cdf.py 6e3f6ece0c0242158717c944a6a8e38c99dc7277d0bcea64e2559e6a7b6c0810). DEV-ONLY development,
   not confirmatory, no A12 choice implied. Prescription rule unchanged (A6 d-hat, candidate_atoms, crc_fixedcount V3-A1b b_n = 0);
   scores A6 (q10 - tau, production) vs P-interp (-p_hat, monotone interpolation of the 3 quantiles at tau) vs P-clf (-p_hat, HGB
   classifier on TRAIN, label 1{Y < tau}, monotone non-increasing in rate; settings in the docstring).
   SIM: DEV worlds = namespace V3 reps 0-199 (spent by v3 stage 1) of all 70 K0_base + K10_binary_candidates configs
   (CONFIG_GRID 72372dcc); truth via v3_sim_driver.truth_rows; endpoints per (config, eps, score): mean A1b target fail_unobs and
   its upper bound mean + 1.96 SE (configs exceeding eps counted), realized deployment risk risk_cal_deploy, N saved, prescribed /
   deferred share; paired (alt - A6) differences per world with cluster-robust 95% CIs, clusters = geometry x rep (CRN);
   regression check A6 vs frozen stage-1 V3-CRC (lambda-hat, true N saved). REAL DEV: the 4 DEV field-years, production structure,
   regions R1 and A3 (>= 10 cells), lambda-hat / prescribed share / N saved / A9.2 cross-fit point, hi, verdict.
   NOTE for A12: the confirmatory run must use a seed range DISJOINT from reps 0-499 of namespace V3.
   Workers: 14 now (H holds 10), resumable by (config, rep).

## 2026-11-12T06:33:22Z — R4 DEV-R4-2 POST HOC refit diagnostic (Developer request; 1 core): v3/v3_a12_refit_diag.py 7a1acf128c2d7a9d0bf6b33209a924b8e5b4bbbb256e404bfd8870df58c69bf4
   prod (frozen path, asserted identical predictions): recommended_lower 99/105 CAL at eps 0.1 and 0.2.
   (a) rate column moved to column 0 (monotonic_cst moved with it), same data: 93/105 at both eps; q50(a_std) max |diff| vs prod
   on CAL 3.19 bu/ac. (b)/(c) not run (they need the clean-room rate vector as a data file; none supplied; no Oracle file read).
   Per-CAL-cell q50(a_std) / d-hat for the Developer's diff: REFIT_DIAG_CAL.csv 1564d78eb4599261088f17ebc3c0a17316acef9de34449a0f2c72bc556a61fae; REFIT_DIAG.json ac1a8551c201b308c885fd19d1588f2f0b53f0f865753631bc27e154afe07710.

## 2026-11-12T06:38:06Z — R4 (G) henrys 2018 OUTCOME-BLIND preparation: steps logged BEFORE running; the 2018 yield file is never opened
v3/v3_a12_henrys2018_prep.py sha256 2eb4968287bb4ac71cb20b5b7dbc43cc9879f62000be2b22daaf23f2d012fa5e; outputs runs/a12/henrys2018_prep/. Steps (docstring):
   unit (dose-file schema + OFPEDATA documentation, rdrr.io quotes), unsnapped (records outside the frozen max(1, 12%) snap:
   value class, along-path transition / excursion, edge distance, per-cell share; threshold table; proposed dose-only rule),
   design (frozen R7 and R8 functions on henrys_2018; A3 design-stable core by the v3_a2_r7_diag rule, seed 'V3-A2.5|henrys_2018';
   R5 interior feasibility by erosion), covariates (frozen R11 pipeline v3_landsat.run, output folder redirected; satellite DATA
   download from Planetary Computer, no new code), r8b (R8 on the core with terrain + Landsat), power (CertiN = V3-CRC:
   pi per atom, need 1/(pi eps) - 1 at the fold size, R6(c) restriction, exact P(prescribe the group) at r = 0 and eps/2).
   R10 (yield-file integrity: geometry / date / heading columns) is NOT run: it opens the yield file (Developer: never open it).
Also: (E) results sent; ROTATION_TABLE.md 19e92292378b12011ed9a052f315d0a85e76632a4ea8475b801a09194056343d written (Literature request).

## 2026-11-12T06:40:52Z — R4 (E) DEV FOLLOW-UP logged BEFORE running (Developer requests): v3/v3_a12_eo_r4set.py sha256 3649cc5f1297b348ed41591243f796b71329bbb8be81cf360a4cfcae9f56c578
   terrain_r2: OLS R2 / adj R2 / n of yield at a_std on the 4 terrain columns per DEV field-year (partial-correlation cells; also
   the S2-present subset). skill: E1 (same 20 split seeds as E) and E2 for L0_terrain (must reproduce E), PROD14 (production
   columns, rate last) and R4SET9 (rate first, monotone on rate only, NaN native); feature-order robustness = R4SET9 refitted under
   3 random column permutations (seed 'V3-A12-E-perm|<j>'), max |change| of the held-out recommended_lower share and cell
   disagreement. Decision rule stated by the Developer: A12 freezes R4SET9 if it is not worse than PROD14 on DEV.
(G) so far: unit, unsnapped, design steps run (outputs in runs/a12/henrys2018_prep/); covariates (R11 download) running.
## 2026-11-12T06:43:52Z — R4 (G) henrys 2018 outcome-blind preparation DONE (no yield file opened). Outputs (sha256):
   UNIT_EVIDENCE.json c6a365ee8a6250988c4987ba0b2de2ce0dac706f813cb72bae92ba34ee3d0f8c
   UNSNAPPED.json d6070fccadc0b963dbc8e3de95864b100b5150b9161605df7f90c4b55d547c55
   UNSNAPPED_PER_CELL.csv 219198806097ea6d441bf41b94633d3f254e6f213b97b1193421e523f5477461
   DESIGN_CHECKS.json 3cea76aa1aee39f71d05a72d942d352e2985dc86c81df2b72d7883e1deab972e
   H18_ANALYSIS_REGION_A3.csv 3c436f39cd8c8e4fedfa71ff8754dffe951f83247922355b9334372e82effcb5
   LS_henrys_2018.csv 263db90eb4cfd8e19e6466e881ba5af0443fcf8f1d4e1539bf5d46d92447ff86
   LS_MANIFEST_henrys_2018.json 0ce0c65e3b3aa5ea2bbc4f64d9c138ff27bc352d10a71413434b32b41c0c5dd3
   S2_PRE_STATUS.json b84a1c60c0b2ccbb14e89b0517379197ce6e24ff6372a0e22e680b042a573494
   R8B.json 321abd3cf7f328b7a46a10d9d486c0a8de74c9f46ca946c1e7282310e5ba4566
   POWER.json 78a74bf9f00481918eb35e376bc23499089a921d95a28f98d55ed46af43a01d3
   Key: R7 exact identity 0.01 (fails, as everywhere); A3 core 111/112 R1-F2 cells; R8 (terrain) omnibus p 0.58, join p 0.11, PASS;
   R8b (terrain + Landsat) p 0.96 / 0.13, PASS; R5 3x3 interior EMPTY for all 112 cells (5 x 2 px), 3-along x 1-across non-empty for
   all; Landsat pre 2 dates, 63/111 core cells covered; fallow-season (2017) 111/111; S2 pre none valid; unsnapped 18.9% (1395 above
   the top atom, 1042 between atoms, 203 below 17.8; 1607 transitions, 1033 excursions); power: eps 0.1 INFEASIBLE BY DESIGN, eps 0.2
   feasible with the restricted set {17.8, 42.9}.

## 2026-11-12T06:45:57Z — R4 (G) Developer decisions (4)-(5), logged BEFORE running: v3/v3_a12_henrys2018_prep2.py sha256 768de8323d34b4317dd02b11f6a0f0ab07bd9b6d549bb88ddf6a45b7a8275518
   (4) READ OF A SPENT OUTCOME FILE: FarmerI_YE_YLD_2016_henrys.zip (henrys 2016 yield, spent), column 'yield', to build
       prev_yield_median for henrys 2018 by rule D.3 (frozen v3_covariates helpers). (5) R10 on FarmerI_YL18_YLD_2018_henrys.zip:
       schema (field names / types) + date / year / orig_file / heading columns ONLY, through an asserting column-restricted reader;
       no henrys 2018 yield value is loaded (asserted in code).

## 2026-11-12T06:46:20Z — R4 (G) R10 amendment (disclosed): the first R10 run found no heading column (the henrys 2018 schema names it 'trck_d_',
   track direction in degrees); 'trck_d_' added to the heading candidates (one line; not an outcome column), R10 re-run.
   v3/v3_a12_henrys2018_prep2.py now sha256 6357d4b89e64441a3ee242747274324ed5ee8211f94583bb28af54271a5035fb. First run: date 2018-07-18 only, no contamination.

## 2026-11-12T06:51:25Z — R4 DEV-R4-4 test logged BEFORE running (decision rules fixed by the Developer before the test): v3/v3_a12_symm.py sha256 7a3b0834d9c3d6d97bfe4964ef8e9d37c50e1556ac9f9ec248b0097a79d775ac
   Order-symmetrised HGB (P = 8; ensemble A 'V4-perm' incl. rate-first and rate-last; ensemble B 'V4-perm-alt', asserted disjoint;
   raw predictions averaged, then sort + monotone envelope). (i) accept iff mean E1 cell-decision disagreement A vs B <= 5% on
   every DEV field (else P = 16, once); (ii) R4SET9 frozen unless worse than PROD14 on E1 pinball-0.5 on >= 3 of 4 DEV fields;
   E1/E2 seeds as in E. (iii) sec35middle 2018 prev_yield from its SPENT 2016 layer (read of a spent outcome file, logged here);
   runtime of the symmetrised learner on simulated worlds. Smoke test run before this entry (1 task each set; no results used).
H2018_DESIGN_STATEMENT.md sha256 2ac0ebdc9a30a0eea572ae6305bfddac3e64223e1f36f4d38e99d79757dbf8df.

## 2026-11-12T06:52:42Z — R4 DEV-R4-4 DECIDING RUN logged BEFORE running (Developer): v3/v3_a12_symm2.py sha256 5dae006605e077535b526b924d7b3b4390c8eaad6367c0f4f3cd35de293f7d9f
   = v3_a12_symm.test unchanged, with sec35middle 2018 prev_yield_median injected from PREV_YIELD_sec35middle_2018.csv
   (ab2fe4edbd0333421bb62e3ee3a963b192d6717b49fefc3955a4af2e56bd9ec2); outputs runs/a12/symm_covupd/. Decision (ii) is taken on THIS run;
   the old-input run (runs/a12/symm/, launched 06:51Z) is reported alongside. Rules unchanged.

## 2026-11-12T06:55:59Z — R4 (H) A3-core stability DONE (design-only): CORE_STABILITY.json 0a95aac3434aecd69b99dd37eae0fe9aba443fc28f7c2be8d076904a5c68e37c, reps 680f1c682db18aa8c42411c484f01b99d1d9516bd411f48a5bf6cf75c352e97f
   PRIMARY (CAL within-stratum rearrangement, 20000 each): henrys 2016 p-hat 0.0608, CP95 [0.0575, 0.0642] (symdiff 0/1/2/3/4/6:
   1216/12288/5324/1098/73/1); sec35middle 2016 p-hat 0.0699, CP95 [0.0664, 0.0735], exact 12/180 = 0.0667. SECONDARY (R7 within-R1
   null): 0/20000 for both. Diagnostic: 14 henrys core cells have realized inclusion in [0.98, 1), 8 of them within the 1000-
   permutation Monte Carlo half-width (~0.006) of the 0.99 threshold, consistent with threshold flips of the frozen rule's own MC.

## 2026-11-12T06:56:36Z — R4 runner requirements recorded (Developer: n_S = n_P = 1 explicit + asserted; V12_CALIBRATION_c / _c_B parameters; disjoint seeds): runs/a12/R4_RUNNER_REQUIREMENTS.md f0426f49f2d5f392a116e64cb10515e342af7e755f8017c9e83a938ededd2f95

## 2026-11-12T06:57:41Z — R4 DEV-R4-5 henrys 2018 region invariance logged BEFORE running (design-only): v3/v3_a12_h18_region.py sha256 b119654c972e0909f65c256351f065dc3c34d6e1b025c4227c0287b48e338071
   Rules allF2 (all keepF2 cells, 113) and R1F2 (keepF2 & recomputed R1, 112); PRIMARY CAL null, 5000 rearrangements each (>= 2000
   asked); outcome-free power per rule. Note: the Developer wrote 'ALL F2 cells (112)'; 112 = R1 & F2, all F2 = 113; both are tested.

## 2026-11-12T06:58:13Z — R4 DEV-R4-5 henrys 2018 region DONE: allF2 (113) p-hat 5000/5000 = 1 (CP lo 0.99926) -> INVARIANT; R1F2 (112) p-hat 0.0358
   [0.031, 0.041] -> not invariant. H18_REGION_INVARIANCE.json 28da048c64ca32e785913ae114ff63008c43c2e46aaa63afcf9eab03698d396f; ADDENDUM (new file)
   H2018_DESIGN_STATEMENT_ADDENDUM_1.md 1cfb3220ff93663d0ad9107807b5dd9d0c784cb137a9cea6f11815a98a25c582; power N 113: eps 0.1 infeasible, eps 0.2 feasible.

## 2026-11-12T06:58:51Z — R4 DEV-R4-4: P = 16 re-test (corrected inputs, v3_a12_symm2.py 16, unchanged code) launched EARLY on idle cores; per the logged rule it is USED ONLY IF the deciding P = 8 run fails (i); otherwise reported, not used. Old-input P = 8: (i) failed (7.4% / 7.1% on sec1west 2016 / sec35middle 2018), (ii) worse on 2/4.

## 2026-11-12T06:59:45Z — R4 DEV-R4-5: R8 / R8b on the 113-cell henrys 2018 region, logged BEFORE running (design-only): v3/v3_a12_h18_r8_113.py sha256 18498797bb8610ab6a06797cc8d8c8c7f0350c3a5c8d7c7118ff3e0200792b70 (frozen R8 statistics; R8 U = terrain; R8b U = terrain + Landsat pre + fallow-season + prev_yield 2016).

## 2026-11-12T07:00:10Z — R4 DEV-R4-5 R8/R8b on 113 cells DONE: R8 omnibus p 0.546, join p 0.064 PASS; R8b p 0.924 / 0.067 PASS (join margin small). H18_R8_113.json 383ef70046cbbdd09831e227b2738f3a960cf31cbde1df0cd646b494fa67d727; ADDENDUM 2 23d55d59d268bdf12ff92d30b98c85231da10fe6da8afe1de9c458b65f4a4dd5

## 2026-11-12T07:01:32Z — R4 DEV-R4-4 DECIDING RUN (corrected inputs, P = 8) DONE: SYMM_META_P8.json 3e40d95c2f09d484df1209c1f5938445f353e9d80a54e23d0f7b393c8a57c516
   (i) FAILS: mean E1 disagreement sec1east 2017 1.1%, sec1west 2016 9.6%, sec1west 2019 4.4%, sec35middle 2018 5.0% -> the logged
   P = 16 re-test applies (already running on the corrected inputs). (ii) R4SET9 worse than PROD14 on E1 pinball-0.5 on 1 of 4 DEV
   fields (sec1west 2016 +1.08 [0.73, 1.46]) -> R4SET9 FROZEN under the logged rule. Outputs: {"SYMM_ACCEPTANCE_P8.csv": "e44ee8ee96b56951f0628c81fce27e171abf28ff7c4473c861613a4194316168", "SYMM_CELLS_P8.csv.gz": "cd4639c5c7a639b7e44f4c65504d609c76f0f80b4d4eafcfcb93cf0bf7e0536b", "SYMM_SET_COMPARISON_P8.csv": "0f71c933fa777f994853d2c658dec786b95cc74c22f7d91d8c5618c484c40f96"}

## 2026-11-12T07:03:43Z — R4 henrys 2018 ADDENDUM 3 (new file; CORRECTS Addendum 1's 'loss always 0' for the base-block cell c01291; WoR accounting
   checked against a92_fold / crc_fixedcount; new issue: c01291's a_std assignment was not randomized -> recommends the 112-cell
   region with the base block held fixed, invariant 2000/2000): 800cef1d2d44534435dcc82cfbb47e73862485049d6d724605e3cfe3456f9b12
   V4-real export module logged BEFORE running (data only; no outcomes; no split; written under 06_evaluation, the Developer copies
   to shared/fixtures/v4_real/): v3/v3_a12_v4real_export.py 0df7b792c5ae314120e7450fafbcde8e1221611af35a8454cfa5461b5abb76f4

## 2026-11-12T07:05:48Z — R4 (C) sim RESUMED (unchanged module; paused at about 06:43Z by killing the process tree to free cores for H / the E follow-up, per the Developer's priority): 4942 worlds done, 9058 remaining, 10 workers; the interrupted chunk's truncated tail is skipped by the resume loader (worlds without a complete _meta row rerun).

## 2026-11-12T07:06:55Z — R4 DEV-R4-6 checks on the FINAL 112-cell henrys 2018 region logged BEFORE running (design-only): v3/v3_a12_h18_112.py 632138ec7ab18603eb77d268424689ccc15bec55ad83951e0ba1b59033bd0269 (R8 / R8b frozen statistics and seeds; R4SET9 coverage; H18_REGION_112.csv).

## 2026-11-12T07:07:21Z — R4 DEV-R4-6 DONE: R8 0.576 / join 0.113 (reproduces frozen r8), R8b 0.945 / 0.111, both PASS on the 112 cells; Landsat pre 63/112; S2 pre 0/112. H18_112_CHECKS.json 1546e4148206719a2ee76407e01c671214d7f0484e51a587eb07748c04b2e9b1; ADDENDUM 4 6b95776e69c5b08ebf7bd9f7b5a402e010195ca50781e1ed94e028a0a3788e48; H18_REGION_112.csv 27208621cdf58cc2c41aaa0141f2d5f0bdcd80cba9dafcaeebbc92e1c4e574a6

## 2026-11-12T07:09:51Z — R4 DEV-R4-4 P = 16 RE-TEST (corrected inputs) DONE: SYMM_META_P16.json eeb01fbdff00a5952e2caa98367d90d8f923fdbe82ca380419709a87db24275f
   (i) FAILS on ONE field only: mean E1 disagreement sec1east 2017 1.1%, sec1west 2016 6.4% (> 5%), sec1west 2019 3.0%, sec35middle 2018
   3.8%. -> Developer's pre-logged fallback DEV-R4-4b applies: confirmatory SIMULATIONS P = 16 (residual instability reported as a
   limitation); REAL-DATA analyses P = 64, with the residual between two disjoint 64-ensembles on DEV computed and reported (next run:
   v3_a12_symm2.py 64, unchanged code). (ii) R4SET9 worse than PROD14 on E1 pinball on 1 of 4 (sec1west 2016) -> still FROZEN.

## 2026-11-12T07:12:28Z — R4 symmetrised-learner RUNTIME measured (v3_a12_symm.py runtime; 1 simulated world per geometry, D2 K0_base rep 0; measured
   WITH contention: C 10 workers + another session's processes): SYMM_RUNTIME_P16.json 73f1041e999aa76d28150361d0ca4b1ce06684e7cda881cd8e658846bdb5f51e, SYMM_RUNTIME_P64.json 64bf1836d8579eae3e4d48f18cdea8824f2ff587c3c4f47177fecbfc01486d23.
   P = 16: 9.5 s (A-field) / 7.0 / 6.7 s (B:6D7C / B:B0CF) per learner fit vs single 1.6 (incl. first-call warm-up) / 0.47 / 0.36 s.
   P = 64: 39.8 / 30.6 / 26.3 s. DEV-R4-4b P = 64 DEV residual run launched now: v3_a12_symm2.py 64 (unchanged code; corrected inputs).

## 2026-11-12T07:31:28Z — R4 (C) sim COMPLETE (14000 worlds = 70 configs x 200 reps; no errors; 1 truncated chunk from the 06:43Z pause, handled);
   NO endpoint read yet. DEV-R4-8 decision module logged BEFORE running: v3/v3_a12_score_decide.py 0eeeb6ff549309a14c866cb2c62a5d7d228d4275c4030bf9cd92d895f2a29e7a
   (rule as logged by the Developer; per variant; validity = mean fail_unobs + 1.96 SD/sqrt(n) <= eps per config; pooled cluster-
   robust CI over the 70 configs, clusters geometry x rep; both pass -> P-interp preferred: PROPOSED, awaiting the Developer's
   confirmation; the module will be run only after that confirmation).

## 2026-11-12T07:33:51Z — R4 (C) DEV-R4-8 decision RUN (v3_a12_score_decide.py): SCORE_DECISION.json 61cfafb2c9ce5cc4c4a7e1dd9d9bb02141ff375f003e2e119fc26114e0186630. Both variants FAIL (i)
   at both eps (paired N_saved diff < 0, CI entirely below 0) -> KEEP A6. Frozen summariser regression: A6 reproduces stage-1 V3-CRC
   lambda-hat and N saved on 28000/28000 rows.
   CORRECTION (disclosed): the decision module's validity estimator DROPPED worlds with an empty A1b target set; I had told the
   Developer it was 'the v3 FINAL convention'. It is not: v3_sim_summarise counts an empty target as 0 and certifies at
   validity_hi <= eps + 0.01. Under my estimator A6 'failed' all 14 D4 configs, an artefact of conditioning on non-empty targets.
   The guard is recomputed with the true FINAL convention (both thresholds <= eps and <= eps + 0.01) in v3/v3_a12_score_decide2.py
   a512c9612150b02c24e46ff34219af587bf4f7d285f544b272547253271754f0, logged before running. Condition (i), which alone decides here, is unaffected.
   Real-DEV part: v3_a12_score.real crashed (build_field on a region with no a_std cell); robust re-implementation
   v3/v3_a12_score_real2.py 0189462a4db90b532c7be9b401d1f00ce90b6d3a3f8f6a0410be0f53aeef5ab4 (same computation; skips empty regions), logged before running.

## 2026-11-12T07:34:44Z — R4 (C) FINAL: SCORE_DECISION_FINALCONV.json c9bf4226ad6d2649775edf8d839516dc189f8028c672b41a28fc5998cbcc5d2a: under the true FINAL validity convention A6,
   P-interp and P-clf are valid in ALL 70 DEV configs at both eps (both thresholds); (i) fails for both variants at both eps ->
   DEV-R4-8 DECISION: KEEP A6. Real-DEV descriptive: REAL_DEV_SCORE.csv 8d46177b711f7e5673137959ad55fe4864609e320d39719c3076297a3d1f3e8d (all verdicts INCONCLUSIVE /
   not certified; sec1west 2019 A3 skipped, empty). Frozen summaries: SCORE_SUMMARY_TOP.csv 0414749b9f31eef0dcde9dc378e5e2dc8fc0967d54612620f063518a9f1c659a, SCORE_PAIRED.csv 17b2005c28df2551ce4c2072377cbf3578fae61eb1567b93b130e2b9afc39bbf.

## 2026-11-12T07:35:07Z — R4 (C) Developer correction (validity_hi <= eps + 0.01 everywhere): already computed in SCORE_DECISION_FINALCONV (both thresholds; decision unchanged). Equality-with-frozen-summariser check logged BEFORE running: v3/v3_a12_score_decide_check.py 36b9006d034cdca9acfee5a5bf138e7fcfe3a4424ca1e4449dba5783800f796e

## 2026-11-12T07:36:46Z — R4 (M1) D6 runner SKELETON written (DEV only; zones / lower atom / allocation are SPEC-PENDING placeholders, outcome-free; timing mode computes NO endpoint): v3/v3_a12_d6.py 6becc43e805c41e757de2d6beda5d7e7a037a70f3b04487853707a5fdf0323cc. Timing test to run after the P = 64 residual lands.

## 2026-11-12T07:44:53Z — R4 item (I) henrys 2016 DECISION STABILITY logged BEFORE running (descriptive; spent 2016 outcomes only; no new outcome):
   v3/v3_a12_decision_stability.py d83ec111c3b647642341a7dfa1b806e833ab27e17e635f5be79b3af0bcb4dcf7 (first 500 PRIMARY-null rearranged cores; frozen rule (3) on
   observed assignment + outcomes with production's tag; observed-core row must reproduce REAL_ROWS V3-CRC lambda + verdict; 10 workers).
   Also: D6 runner scaffold v3/v3_a12_d6b.py 2f708629f2d17bc938e86fde4aa6ae3a6a4e7d67aba8a7746e34f633fa9d992d (D2-paired; hooks pending; no endpoint). Developer's revised rule:
   production may import the Oracle's logged cert_design.py / d6_design.py; independence via a fresh clean-room agent (Developer);
   no D6 endpoint before that comparison passes.

## 2026-11-12T07:48:29Z — R4 item (I) DONE (descriptive): DECISION_STABILITY.json 8fe45f4025d9f324e17619e953415843c60e7ae1d15a0869d237981c7b029dc9, reps 46f98ebd2cc22507afa54fdd40f9f661e8d583d12af5e957d050a621f582795c.
   Observed core reproduces REAL_ROWS (asserted). eps 0.1: verdict INCONCLUSIVE in 500/500; prescribed CAL share median 0.058 (observed
   0.324 = max). eps 0.2: observed verdict (INCONCLUSIVE) in 43.8%, 'not certified' 56.2%; prescribed share median 0.31 (observed 0.533 =
   max). Identical cores (39) reproduce exactly; a 1-cell change flips eps-0.2 to 'not certified' in 92%. Driver: the frozen split
   rule re-draws TRAIN/CAL whenever N changes (results cluster by N), so this measures split sensitivity more than design dependence.

## 2026-11-12T07:48:55Z — R4 DEV-R4-14/15 endpoint N_saved_cert implemented ONCE for all designs + N_saved_all; hand-counted self-test PASSED: v3/v3_a12_endpoints.py fab503abc0447da857e4eea8aca4e77156bfaf512c64717f270457b091df9310

## 2026-11-12T07:49:15Z — R4 D6 scaffold edited BEFORE any run (no endpoint ever computed; hooks still raise): N_saved_cert + N_saved_all via v3_a12_endpoints for BOTH the D2 and D6 arms. v3/v3_a12_d6b.py now c1fdd07d055123a57db89fae85913060f8c67b6d092d2c5c4934d85d85205934

## 2026-11-12T07:49:55Z — R4 DEV-R4-16 cell-identity hash split implemented: v3/v3_a12_split.py b8dfa2efb2c005ed6cc2a3e6b2e3b2ab54366c31c0369baf76b13ac46b9f6835; self-test PASSED (deterministic;
   drop/add of a cell leaves every other cell's split and fold unchanged; key-independent; TRAIN share 0.2962 for target 0.3, N 20000).
   Wired into the D6 scaffold (D2 and D6 arms share it; still pre-run): v3/v3_a12_d6b.py now e5fa2c1d133c38a8a51dc2f08468d9fb21ed13b666e80decdb080b1b0eee2049. Also to be used in
   the henrys 2018 analysis and the V4 runner. Note: TRAIN / fold sizes are now random (Binomial), not fixed counts.

## 2026-11-12T07:51:04Z — R4 henrys 2018 ACTUAL hash split + power (Developer request; outcome-free, deterministic; DRAWS the split, authorised by the Developer after DEV-R4-16), logged BEFORE running: v3/v3_a12_h18_split_power.py 80672b019d84b0041a7469aceaf378b2c39c5eae6baa4880c3a616092561b694

## 2026-11-12T07:51:38Z — R4 DISCLOSURE (request crossing): the henrys 2018 ACTUAL hash split was evaluated at 07:51:04Z on the Developer's then-current
   request; the Developer's next message (received after) asked for mixture-only power before the freeze. Split is outcome-free and fixed
   by DEV-R4-16 (tag, key 'henrys_2018', train_frac 0.3 set before evaluation). Realized: n_TRAIN 38, n_CAL 74, folds 34 / 40.
   H18_SPLIT_112.csv 78f23878f338517dae7573e32201fc1a865a0fa71098c212df1ff900ee35ecd2; H18_SPLIT_POWER.json 27702ee908db1e27e6661f2e493f80e544acf316472def3f3a17766d937ced3c. Recommended to the Developer:
   keep the rule/key as logged (no re-keying), disclose in A12. Addenda 5 (mixture) and 6 (actual) held pending the Developer's ruling.

## 2026-11-12T07:52:45Z — R4 DEV-R4-17: henrys 2018 ADDENDUM 5 (mixture power; H18_MIXTURE_POWER.json 6bfff940523f5d9f1cbc351c3b6f9dfd6d3d0f881d7a85699f6655469366aeba; module
   v3_a12_h18_mixture_power.py 622ef4fc64e97fce7a33e1f9faecc1622a6416cda9e1ab5b81dc2e174b7adb0e) 644484a6dace67d01d0ede330a49beadb81920a182f8997adf6fffb8bc3cd7a7;
   ADDENDUM 6 (realized split, evaluated pre-freeze, disclosed; stands per DEV-R4-17) 7429e38b4354538df68c9705ce934edccf2a9c42bf9a2fe1b9e4fc41583112a0.

## 2026-11-12T07:53:13Z — R4 DEV-R4-4b P = 64 DEV RESIDUAL (corrected inputs) DONE: SYMM_META_P64.json 61a97fb311638260e4108cd18892763adb21220d52c8803d3c9654ec50242bfc. Mean E1 cell-decision
   disagreement between two disjoint 64-ensembles: sec1east 2017 0.5%, sec1west 2016 4.3% (max per split 34.6%), sec1west 2019 1.6%,
   sec35middle 2018 1.0% (all <= 5%); E2 (single fit per field) 0 / 9.6 / 0 / 7.7%. (ii) unchanged (R4SET9 worse on 1/4). Median wall per
   E1 task 84 s (64 fits x 3 quantiles, ~400 rows) under contention.

## 2026-11-12T07:56:10Z — R4 A12 CONFIRMATORY RUNNER prepared (NOT run on confirmatory seeds; A12 not frozen): v3/v3_a12_runner.py eb4536279fdf268e37a646413e0233d28e67144e5f5df5c91795bf04e9fb7e59
   (v1.2b worlds, n_S = n_P = 1 asserted, per-geometry calibration JSONs required for runs, hash split + hash folds, order-symmetrised
   learner P = 16 installed as v3_analysis.fit, N_saved_cert per policy, raw rows; H1 cheap / costly, H2 arms x rho grid; H5 via
   v3_a12_d6b once released). TIMING-ONLY tests on DEV rep 0 (no endpoint printed or written): H1 cheap 5.2 s (A-field) / 3.5 s
   (B:6D7C) per world; H2 5.2 s per arm-world. Files: TIMING_H1_cheap_P16.json 6e85bbd4910ff7080aba1e8fd39d7bc6019c74eb67a36d978537a18e2618fcd0, TIMING_H2_cheap_P16.json 22956dcea24c977d8d86d599a4b0672eafcd538211fc189af8633227343b4cbe.
   Structural check (names / counts only): 21 policies; n_saved_cert on every deployed policy; fit / eval_folds wrappers active.

## 2026-11-12T07:59:43Z — R4 DEV-R4-18 applied to the A12 runner (pre-run edits; never run on confirmatory seeds): v3/v3_a12_runner.py c445c7f42adda24561c89ea0b682d026432b79aa0a4228433e473a288f4510a3
   (one calibration file shared/fixtures/v4_calib/V4_CALIB_RUNNER.json fa83a81b55c3525744e99638907fffe5873ea897f99cc760b23e66614da6ab28; A-field keys mapped without the
   prefix and ASSERTED for every A-field geometry; _default for B; non-Config keys stripped; rho grid by LABEL zero / calibrated / v11like /
   pureS2 with per-geometry values; pureS2 runs arms T and S; resume keyed by rho label; reps asserted >= 500). Timing-only re-test with
   the real calibration file: 5.3 / 4.5 s per arm-world, no endpoint.
   A12 SUMMARISER (schema rev 2 + n_saved_cert; validity <= eps + 0.01, empty target = 0; rho by label; Holm family = TS-T, TPS-T, TP-T x
   eps on n_saved at calibrated rho; cluster identities asserted): v3/v3_a12_summarise.py 2d1fe8a8d4f0e06b45b1439208f3face8e982e02b68921f593cfd493386abae9; MOCK self-test PASSED
   (test band corrected to +/- 4 SE after a too-tight fixed band failed on mock noise; no real data involved).

## 2026-11-12T08:01:55Z — R4 DEV-R4-19 applied (pre-run edits): Holm family = exactly 4 (TS-T@0.20 PRIMARY, TS-T@0.10, TPS-T@0.20, TP-T@0.20; n_saved;
   calibrated rho), asserted; pinball50 + Brier (fixed tau0 event; model-tau Brier kept as brier_taum_cal) added to the runner (CAL cells
   at the assigned rate) and to PAIRED_EO as metrics outside the family; required_trial_cells removed.
   v3/v3_a12_runner.py c38dec609fc4fbffc89737034b070cc257a7285d88b771609bdc3b98f5556664; v3/v3_a12_summarise.py b0de6822a3b0678dbe6f6e44b34b791a1624f40f595d6d6ee42a9e17f7950858. MOCK self-test PASSED (the
   mock's random stream changed with the new columns: injected +0.3 recovered as 0.150, negative control 0.184, both within the +/- 4 SE
   band; the mock is small: plumbing test, not an accuracy test). Runner timing-only re-test OK (no endpoint); skill keys on every row.

## 2026-11-12T08:04:55Z — R4 summariser STRONG discriminating self-test PASSED (Developer pre-freeze request), with a REAL BUG FIXED on the way:
   (1) BUG: the dedupe key omitted rho_label, so labels sharing a numeric rho_S (zero and pureS2 = 0.0 on sec1west 2016 in the real
       calibration) silently lost rows; key now includes rho_label. Found by the strong test before any real use.
   (2) A single-seed 'null CI contains 0' assertion failed once (NC_rhoS0 eps 0.2: -0.013, 2.2 SE; a chance-level miss among 4 null CIs);
       replaced, NOT by changing the seed, by a CI-COVERAGE experiment over 40 independent mocks (160 null intervals) plus |null| < 3 SE.
   Result: 2400 paired worlds / 1200 clusters per contrast; planted +0.3 / 0 / -0.2 / 0 / +0.05 recovered within 3 SE and 0.05; signs
   correct; Holm fires on planted effects (p_holm ~0) and not on the exact null (0.37); paired S-T CI [0.041, 0.063] vs unpaired
   0.052 +/- 0.169 (pairing discriminates); null 95% CI coverage 0.938 over 160.
   FINAL: v3/v3_a12_summarise.py eadee388123e58b3e2486616bc0b398896391a7808cedc9e10ad90e539f75341; v3/v3_a12_runner.py c38dec609fc4fbffc89737034b070cc257a7285d88b771609bdc3b98f5556664;
   grid runs/a12/A12_CONFIRMATORY_GRID.json 51d502df441acf914adbcbd04df2fe24fbd77e60d1f0541f7029a0b60db7a993 (module v3_a12_grid.py c2f30fd7a9bfaaccd53f6c144aa08fc3997f57f1bbcb299cda5d4c575092783b;
   H1 cheap 30000, H1 costly 6000, H2 56000, H5 2000 tasks; counts asserted).

## 2026-11-12T08:07:04Z — R4 A12 CONFIRMATORY LAUNCH (after the A12 freeze row 08:06:09Z, V3_amendment_A12.md 45c97442): launcher v3/v3_a12_launch.py
   109b7286f028474361598060a48850d5fa999be66ce7c229dc09628d6e430e9a asserts the pinned runner c38dec60 / summariser eadee388 / grid 51d502df and every grid-recorded helper,
   calibration, generator and CONFIG_GRID sha before each block; runs the three LOGGED commands unchanged, sequentially H2 -> H1 cheap ->
   H1 costly, 22 workers, P = 16, --calib shared/fixtures/v4_calib/V4_CALIB_RUNNER.json; detached; resumable; progress lines only in
   runs/a12/v4/LAUNCH.log. H5 NOT launched (awaits the A12-M1 addendum). Rules: no code edits during the run (defect rule only); no
   endpoint read before the summariser.

## 2026-11-12T08:14:28Z — R4 H5 path wired (NEW module; pinned v3_a12_d6b.py untouched because the launcher asserts it; NOT run): v3/v3_a12_h5.py
   06b9d9136be90aef0af890d85865da149cc67cf388ef0117ebcd4222f5c59dc5. Uses d6_design_b.py 88338db53587518f0aba1a5a65dfd1da7cb988ce1532809e8d5ae8f70f50183f (d6_world with train_c = the A12 hash split of
   the D2 base world; train / cal identity asserted), planning model DEV-R4-22 (leave-one-field-out, reps 10000-10001), CertiN per-cell
   candidates {a_std, d_z} with zone strata, n_saved_cert, IMSE (5 learning_folds, mu_truth) and a PROVISIONAL atom-identification share
   (definition requested from the Developer). The Oracle's d6_design_b self-test is NOT run (it reads 03_oracle).

## 2026-11-12T08:15:41Z — R4 H5 scheduling modules written (NEW; nothing pinned edited; NOT started): H5 pool runner v3/v3_a12_h5_run.py 2fb35d6ee108c82071696bfc0fed395a23c6effeb1d6a4c9330f3897c8eeedf1;
   follow-on launcher v3/v3_a12_launch2.py 9c6b4dd875dc7d847d71a5041450ef457888c7e71030fa380571b30b77e34aaa (starts only after an A12-M1 row exists; asserts the H5 shas;
   waits for 'END run --hyp H2 ... rc 0'; stops the first launcher + any H1 runner it started; runs H5 -> H1 cheap -> H1 costly with the
   logged commands and per-block pin re-assertion). H5 compute estimate: 18 symmetrised (P = 16) fits per task (D2: 1 + 5 learning folds;
   each D6@eps: 1 + 5) ~ 90 s single-process; x 2.7 contention at 22 workers -> ~6 h wall for 2000 tasks.

## 2026-11-12T08:16:55Z — R4 H5 atom-identification share set to the Developer's A12-M1 definition (delta = the world's own A6 delta, 5% of the median
   observed TRAIN yield, same on fitted and true sides; share over experimental cells); pure helpers a6_atom / atom_id_share with a
   hand-counted toy self-test PASSED (2/3). v3/v3_a12_h5.py now 8751b37412c1986863e0cb95bfaa180a5a662deb42ab25b5811bd0bfa93d666d; v3_a12_h5_run.py 2fb35d6ee108c82071696bfc0fed395a23c6effeb1d6a4c9330f3897c8eeedf1 and
   v3_a12_launch2.py 9c6b4dd875dc7d847d71a5041450ef457888c7e71030fa380571b30b77e34aaa unchanged. NOT run.

## 2026-11-12T08:17:30Z — R4 H5 SMOKE TEST logged BEFORE running (Developer YES; DEV rep 0, sec1west 2016 D2 K0; 1 process alongside H2; no endpoint printed / written): v3/v3_a12_h5_smoke.py 0d11e6f5b39acbc2fa6cc5c838a7d33ca18d8ab3c8cf526696c88c20241dd0b6 on v3_a12_h5.py 8751b37412c1986863e0cb95bfaa180a5a662deb42ab25b5811bd0bfa93d666d

## 2026-11-12T08:24:50Z — R4 H5 SMOKE TEST found a DEFECT (pre-pin): truth fields lacked the 'true_' prefix used by the A12 runner / summariser (the D6 allocation checks had PASSED; run_world completed). Fixed (prefix added for D2 and D6 rows); v3/v3_a12_h5.py now 175a7e26f4ffb7e3a1519fda9c838c9741aa905a101823b7e05c201943a6276d; smoke test re-run next (unchanged smoke module).

## 2026-11-12T08:31:40Z — R4 H5 SMOKE TEST PASSED (DEV rep 0; no endpoint printed / written): H5_SMOKE.json 72c7f4af6aea13a2a5dd54ce912fac8d3d347173287352ff7e58b2db888d9dcf. All checks true
   (zone counts = allocation at both eps; TRAIN assignment = D2's; train / cal identity D2 = D6; run_world completed; all keys present).
   Measured run_world 379 s for one world under full contention (vs the extrapolated ~243 s) -> H5 ~9-10 h at 22 workers.
   FINAL for the A12-M1 pin: v3_a12_h5.py 175a7e26f4ffb7e3a1519fda9c838c9741aa905a101823b7e05c201943a6276d; v3_a12_h5_run.py 2fb35d6ee108c82071696bfc0fed395a23c6effeb1d6a4c9330f3897c8eeedf1; v3_a12_launch2.py 9c6b4dd875dc7d847d71a5041450ef457888c7e71030fa380571b30b77e34aaa;
   (smoke module v3_a12_h5_smoke.py 0d11e6f5b39acbc2fa6cc5c838a7d33ca18d8ab3c8cf526696c88c20241dd0b6).

## 2026-11-12T08:32:54Z — R4 H5 learning-metric subset rule (Developer, pre-A12-M1): IMSE + atom-id share computed iff rep <= 1199, NaN otherwise ('computed' flag); claim-bearing endpoints on all reps. Gate unit-tested in the toy self-test (PASSED). v3/v3_a12_h5.py now 9afdc53e256c0b076380959f27007310bda76bd566d637be609e4ee9780dbf5f; DEV smoke test (rep 0, structure only, unchanged smoke module) re-run next.

## 2026-11-12T08:39:45Z — R4 H5 DEV smoke re-run PASSED with the learning subset rule (rep 0 <= 1199, so learning computed; structure only; no endpoint): H5_SMOKE.json a5536067e1afc9fa37eaed359a5f6171fd3aff556adb91b95ac9018a57b161c6; FINAL v3_a12_h5.py 9afdc53e256c0b076380959f27007310bda76bd566d637be609e4ee9780dbf5f

## 2026-11-12T08:42:52Z — R4 launch2 STARTED after the A12-M1 freeze (V3_amendment_A12_M1.md e3462c6b, row 08:40:27Z); shas verified: v3_a12_h5 9afdc53e, v3_a12_h5_run 2fb35d6e, v3_a12_launch2 9c6b4dd8, d6_design_b 88338db5, cert_design 474314f8. It waits for H2, then H5 -> H1 cheap -> H1 costly with per-block pin re-assertion; progress lines only.

## 2026-11-12T08:44:34Z — R4 henrys 2018 PRODUCTION ANALYSIS module (A12 9.4 / 9.4.0; DEV-R4-23 / 24 / 26) written; self-test on FABRICATED yields PASSED
   (no henrys 2018 outcome read; nothing extracted): v3/v3_a12_h18.py e3aa2a8861d7deea00d9d6e4eb060490296b97506fa50eb481cf72a1adcf3696. Tests: (1) imputation-only FAIL prevented
   (literal failure-imputed lo 0.440 > 0.2, missing-as-success lo 0.000 -> 'not certified'); (2) genuine FAIL detected; (3) design / split
   asserts (N 112, atom counts, TRAIN 38 / CAL 74 / folds 34 / 40 re-derived from the hash rule = H18_SPLIT_112); NaN-safe delta with
   missing TRAIN yields; eps 0.10 'certification infeasible by design' (not analysed); both ensembles and labels present. Disclosure: the
   first version of test (1) used a 40-cell toy whose exact interval was too wide for the scenario to arise (the label was correctly not
   FAIL); the toy was enlarged to 400 cells so the scenario is actually exercised. Pool loader (spent DEV yields) checked: 369 finite rows.
   Note: the R5 OUTCOME EXTRACTION for henrys 2018 (amended 3-along x 1-across interior + 5 m long-axis sensitivity) is a separate module,
   still to be written and pinned before step 5.

## 2026-11-12T08:48:52Z — R4 henrys 2018 OUTCOME EXTRACTION module written + self-tested on FABRICATED points (the real 2018 yield file NEVER opened;
   guard verified to raise before any open): v3/v3_a12_h18_extract.py 4c4364d1de22111edbc3ec72887830d73ce86c958f2e37b99cb5607c4dd0e827. Spec fixed BEFORE any read from the
   schema + OFPEDATA docs (FarmerI_yld_henrys_2018: 'yld_vl_d ... harvest yield in bushels per acre'; 'dstnc_f ... in feet'):
   (zip, yld_vl_d, dstnc_f, date). Primary R5-INT 3-along x 1-across interior, < 5 points -> missing; sensitivity = interior points within
   5 m of the cell's long axis (Evaluation operationalisation, stated before any read); frozen v3_cell_outcomes y1_clean / interior_labels
   / yield_points reused unchanged; run mode refuses without --go AND a 'GO henrys_2018' line in V3_EXTRACTION_LOG.md.
   Tests: <5 -> missing; edge rows excluded by the 3x1 interior; 5 m axis drops far points (22 -> 10); Y1 cleaning active. Disclosure: the
   first fabricated set had a CONSTANT distance column, which the frozen Y1 rule (dist >= mean + 4 SD with SD 0) removes entirely; the
   distances were made variable (N(4, 0.5)); not a module defect. Pool-yield export (spent DEV outcomes, TRAIN_POOL order):
   runs/a12/v4_real_export/TRAIN_POOL_DEV_YIELD.csv f51aead10b187e50e871f8ec8ea1e07de06893fe29b41081ffb2fad1c1439401 (369 rows).

## 2026-11-12T08:53:10Z — R4 henrys 2018 STEP-5 DRY RUN on FABRICATED yields logged BEFORE running (pinned v3_a12_h18 e3aa2a88 + v3_a12_h18_extract 4c4364d1 imported, not edited; real 2018 file guarded; outputs only under runs/a12/h18_dryrun/ with DRY_ names): v3/v3_a12_h18_dryrun.py 3a55562ea1876c2a6c6b4cfa2411420a14cb44d88141848b245db35936348a0a. Step 5 NOT a go; no GO line written.

## 2026-11-12T09:03:28Z — R4 henrys 2018 STEP-5 DRY RUN DONE (FABRICATED yields; not a result): DRY_H18_OUT_112.csv fedd45523cd8c67c00847324e406a6a481a15b14a7bb56e237459c73c648fbe5, DRY_H18_VERDICT.json 4a431dffd02eb12b814c04e1690d8aaf03bce0bd0b5e9d43007416c94db3466c. End to end OK (extract -> analyse P = 64 ensembles 1 + 2, both unit readings, hi / lo / literal lo, M-loc counts; eps 0.10 infeasible by design; 5 m-interior sensitivity verdict). Wall at full CPU load: 274 s primary + 264 s sensitivity (~9 min). H2 progress: 5100 / 56000, no errors.

## 2026-11-12T09:33:07Z — R4 henrys 2018 PER-CELL EXPORT module (Developer's exact input contract for the frozen secondary-reading runner) written; self-test on
   DRY outputs PASSED (open-guard active; no GO line; no real read): v3/v3_a12_h18_cells.py d47166a31b41f65900b0ce00530855364119ab26524db30592eb7909e13bd62e. Imports the pinned
   v3_a12_h18 / v3_a12_h18_extract unchanged; ensemble 1 re-fit through the same fit_predict (deterministic) and asserted EXACTLY equal to the
   verdict JSON (lambdas, hi / lo / literal lo / points, label). Fold mapping: lambda_hat_selected_on_fold_a = JSON lambda_fold_a (selected on a,
   evaluates b), asserted; discriminated on a toy with distinct fold lambdas (the DRY run's fold lambdas were equal, so it could not). Two
   issues fixed BEFORE logging: (i) the real step-5 5 m verdict JSON has per_eps top-level (dry-run JSON nests it) -> both formats handled and
   asserted identical; (ii) v3_a12_h18 run reads only yield_bu_ac, so a 'derive5m' mode writes H18_OUT_112_5M.csv (yield_bu_ac := yield_5m_axis)
   for the 5 m verdict. DRY files: DRY_H18_CELLS_E1.csv 51c4a891788bc9fa1b745c896be7da9cb240d50e5b20e654b30426989c3f50a1; DRY_H18_CELLS_E1_META.json a6630c5041e256ceb553ba9f8203e35ed3a6cefa0566c3b80d011bf612927d60; DRY_H18_CELLS_E1_5M.csv 2fead32c3e8a965aab91e561b0b63b7e59c0da25d9d1c6b84cd463fe97c07e06; DRY_H18_CELLS_E1_5M_META.json c0c32babaaad9e26b661c6a8603aa3552ca89774c65b804fd76f34d95ba6cac8; DRY_H18_OUT_112_5M.csv da019a817f6081116c35388e67c8e4c2e4841ba46369e1fd8fc1411127a7cb22.

## 2026-11-12T09:52:40Z — R4 two NEW modules logged (nothing pinned edited; neither run on real / confirmatory data):
   (1) v3/v3_a12_h18_counts.py 686315b2d18af017a2ddd94b5676479d9c7bea2e4c00faece9c1a1204c68ad14 (DEV-R4-32 per-direction prescribed counts, ensembles 1 AND 2, primary and 5 m;
       fold / deployed lambdas and prescribed_share_cal asserted == verdict JSON); self-test on DRY outputs PASSED; gated (--go + GO line).
       DRY: DRY_H18_COUNTS_E1.json 089ccc9e1f8be0dddfd8fc96b5e6fbe3a0b936a96263a46bf0abfccced0965ce, DRY_H18_COUNTS_E1_5M.json e1d6c7819eea8567d1ca72adef753c5b17b8f22cd0fe86ffac913940c14b7d4d.
   (2) v3/v3_a12_sets.py 885edf85e9e1340f92fcd6ff74ac2127f6a9cf3dadabcbfb4b02e89499572423 (Gate V4-sim prescribed sets; the Oracle's frozen key set relayed: 800 keys = 4 fields x
       D2 / D3 x reps 1000-1049 x arms T, TS, calibrated; frozen reading E1 = deployed map over ALL experimental clusters; train_clusters,
       n_prescribed, lambda (null for inf); gate layout; BLIND provenance assert prints only 'match k/N' + mismatching keys); DEV rep-0
       self-test PASSED (structure only). Not run: the calibrated reps 1000-1049 rows do not exist yet (row counts only: 11332 worlds done,
       all of the 'zero' label; the calibrated label starts after task 16000, its last needed config at ~task 30200).

## 2026-11-12T10:09:46Z — R4 DEV-R4-33 unsnapped-sensitivity module: self-test on DRY outputs PASSED (open-guard active; no real read):
   v3/v3_a12_h18_sens.py 42255211148706c69c2d3c3b419e5c736120db767ab57fab5a819c439a76da6e; MANDATORY t = 1.0 equivalence: analyse_cells(all cells) == v3_a12_h18.analyse EXACTLY.
   H18_UNSNAPPED_112.csv 08bf9c370ae263b48c8734829e802e1663dd9e2a754fca502b676bb2d241f048 (dose-only). DESIGN-ONLY consequence (independent of yields):
   strict t = 0.25 keeps N 83 (TRAIN 30, folds 24 / 29) and t = 0.10 keeps 68 (26, 17 / 25): eps 0.20 'certification infeasible by design'
   (smaller fold below the R6(c) need); t = 0.50 keeps 109 (36, 33 / 40): feasible (restricted pi >= 0.1). DRY JSON 1eefd118455b87d5128127569f36c695ea17976571f282ad226d380200976b91.

## 2026-11-12T11:21:29Z — R4 henrys 2018 STEP 5 STOPPED at step (1) (DEFECT, logged BEFORE any fix; nothing patched):
   GO line written 11:19:53Z; yield file FarmerI_YL18_YLD_2018_henrys.zip sha256 db4e0a1afd1d6d2edf38a0cf3149dbe74106ca32f8c3fb1c80062a592a2c204f recorded before (1)
   (runs/a12/henrys2018_prep/H18_PRE_EXTRACTION_SHA.json). v3_a12_h18_extract run --go (4c4364d1) -> v3_cell_outcomes.yield_points (2158e163) l.95:
   KeyError 'henrys_2018' (the frozen YEAR dict, l.33-34, has no henrys 2018 entry). Y1.read_points HAD parsed the spec columns into memory
   (yld_vl_d, dstnc_f, date) before the error; the process exited with NO output: no H18_OUT_112.csv, no manifest, no value printed (traceback
   only). Root cause: the extract self-test (fabricated points) exercised cell_values but never yield_points / the year filter. Steps (2)-(7) not run.

## 2026-11-12T11:41:19Z — R4 henrys 2018 STEP 5 (RE-GO DEV-R4-42) STOPPED at step (5) (DEFECT, logged BEFORE any fix; nothing patched):
   (1) extract2 -> H18_OUT_112.csv b152cbd67d16c9289a3083f486fb896b82b0f09a37d04b9cf095666c9f4e908d (+ H18_OUT_MANIFEST.json c7fcd9a1..., yield sha db4e0a1a asserted);
   (2) H18_OUT_112_5M.csv 977b899a...; (3) H18_VERDICT.json 37fb255b...; (4) H18_VERDICT_5M.json 8b1e6b26... (all rc 0).
   (5) v3_a12_h18_cells run --go --tag E1 (d47166a3): export() WROTE H18_CELLS_E1.csv 2b187a49..., H18_CELLS_E1_META.json 7c27bef0...,
   H18_CELLS_E1_PROVENANCE.json b8070971...; then main() l.148 print -> KeyError 'cells_sha256' (the key is not in export()'s returned meta;
   the self-test exercised export(), never main()). rc 1. Steps (6), (6a), (6b), (7) NOT run. Wrapper v3/v3_a12_h18_cells2.py written, NOT run.

## 2026-11-12T13:52:16Z — R4 Gate V4-sim sets (v3_a12_sets 885edf85, 4 workers, 12:57:06Z-13:45:12Z, rc 0): SETS_GATE_V4SIM.jsonl 81f52fe7851fc461ccc77836875d0a56966c1d26b9efa60db1f5919e99a299b7
   (800 lines). Its printed blind provenance line reads 'match 248/1600'. DIAGNOSED (counts only, no lambda / share value printed): ALL 1352
   'mismatches' are lambda-hat = inf on BOTH sides; the module's frozen_index keeps a frozen JSON 'Infinity' (parsed to float inf) as a float
   while the recomputed side encodes inf as the string "inf" (fin()), so equality can never hold for inf; for those 1352 the frozen
   prescribed_share_all is 0.0 and the recomputed n_prescribed is 0 (1352/1352). The 248 finite-lambda comparisons match exactly.
   Corrected provenance reading: 1600/1600 consistent. The gate file content is unaffected (the comparison only gates the print).

# Real-field plasmode of N-PACT: specification v1 (frozen before any planted outcome is generated)

Status: post hoc, exploratory. Written 2026-11-29 after reading `Updates/A_real_data_validation_feasibility.md` (Rank 3).
Not externally registered. The sha256 of this file is logged in `Updates/UPDATES_FREEZE_LOG.md` before the main run; any
later change is a new version with a new log row. **Results are reported whatever they show.**

## 1. Question

On the eight real yield-bearing field-years, with their real cell geometry, real pre-treatment covariates, real yield level and
real spatial yield structure, and with nitrogen responses planted so that every potential yield is known: does the unchanged
N-PACT procedure keep its design-expected risk R_cert within ε, how often does it cut, how harmful are its cuts, and how much
nitrogen does it save against a known-truth reference? The planted responses are not real treatment effects.

## 2. What was done before this freeze (none of it uses a planted outcome)

1. Adapter self-check (`selfcheck.py`, output `SELFCHECK.json`): on V7 synthetic fields FY001 and FY040 the plasmode adapter
   reproduces the V7 runner's τ, d, margin and λ̂ exactly, and the plasmode scorer engine reproduces the V7 official scores
   (R_cert MC estimate, its s.e., non-empty draw share, realized R, N saved, reference) to ≤ 1e-12. On tiny fixtures where every
   calibration assignment is enumerated, the exact single-group dynamic programme equals enumeration (≤ 1e-12) and the
   2,000-redraw Monte Carlo engine agrees with enumeration (|z| ≤ 3.5 with s.e. floor 1/M), for rule (3), the no-+1 rule and
   the uncertified rule, with one or several groups and strata.
2. Timing smoke (`run_plasmode.py smoke`, output `SMOKE_TIMING.json`): 18 worlds with a FLAT table (observed yield at every
   rate; not a plasmode scenario; replicate index 0, which the main run never uses). Only the timing was read: about 7.5 min
   wall per replicate block of 168 worlds at 11–12 workers. The replicate count below was set from this.
3. LOFO curve fits (`prespec_lofo.py`, output `PRESPEC_LOFO.json`): real observed yields at historical rates only, no N-PACT
   step. Their parameters are declared in Section 5.2.
4. Prior exposure (disclosed): the real yields of all eight field-years were examined in earlier work (Y4 placebo, A1.3 skill,
   development use). This plasmode never uses N-PACT output on any field to choose a parameter.

## 3. Field-years and cells

Population "B" of the Y4 placebo (`r6_y4_placebo_v3.population(fy, "B")`, sha-asserted sources in
`shared/fixtures/r6/y4_source`): the analysis region (henrys 2018: H18_REGION_112; henrys 2016: the A3 design-stable core;
others: keepF2 cells) restricted to cells with a recorded yield; R4SET9 covariates (8, NaN kept; the learner handles NaN);
split TRAIN iff `v3_a12_split.hash_split(field_year, cell_id, 0.3)`; elevation terciles of the population. millview 2019 is
excluded (no yields).

| Field-year | Cells n | Train | Cal | Cal per elevation tercile | Median yield (bu/ac) |
|---|---|---|---|---|---|
| henrys 2016 | 150 | 43 | 107 | 36 / 35 / 36 | 35.0 |
| henrys 2018 | 112 | 38 | 74 | 19 / 25 / 30 | 64.7 |
| sec35middle 2016 | 53 | 15 | 38 | 12 / 15 / 11 | 42.8 |
| sec35middle 2018 | 65 | 16 | 49 | 15 / 16 / 18 | 68.3 |
| sec1west 2016 | 115 | 30 | 85 | 26 / 28 / 31 | 30.3 |
| sec1west 2019 | 68 | 24 | 44 | 11 / 15 / 18 | 72.0 |
| sec1east 2017 | 121 | 34 | 87 | 32 / 29 / 26 | 71.1 |
| sec1east 2019 | 216 | 73 | 143 | 49 / 50 / 44 | 81.2 |

## 4. Baseline

Each cell's observed yield Y_i^obs (bu/ac) stands in for its potential yield at the standard rate 97.3 kg N/ha:
Y_i(97.3) = Y_i^obs, for every cell of population B, whatever rate it historically received (no de-treatment). Any real
historical-rate effect thus becomes a fixed part of the table; this does not affect validity and is a realism caveat.

## 5. Planted response families (potential yields at the rates 20.4, 40, 60, 80, 97.3 kg N/ha)

Y_i(a) = Y_i^obs · g_i(a) / g_i(97.3).

### 5.1 V7 generator family (surplus, heterogeneous, limited) × two information levels

g_i is the per-cell response of `NPACT_V7_synth/gen/generator_v7.py` (sha256 3c650a65…; the scenario constants and response
lines are asserted verbatim at run time):
soil = clip(45 + 13 s + 5 w + SOIL_SHIFT, 4, 105) [heterogeneous: + 15 sin(4π x), clipped again], moisture = clip(.55 + .12 w + .035 s, .2, .9),
ymax = clip(3.55 + 1.25 moisture + .22 s + .10 t, 2.2, 5.3), k = clip(.016 + .004 moisture + .002 s, .009, .029) · K_FACTOR
[heterogeneous: × clip(1 + .28 s, .55, 1.45)], plateau = clip(92 + 12 w + 7 s + PLATEAU_SHIFT, 60, 125),
g(a) = max(.2, ymax (1 − exp(−k (min(a, plateau) + soil))) + residual(a) − .00018 max(a − plateau, 0)(.35 + .25 max(s, −1))),
residual(a) = r0 + r1 z + r2 (z² − .08), z = (a − 59.54)/76.9, r0 ~ N(0, .018), r1 ~ N(0, .012), r2 ~ N(0, .006) per cell
(noise multiplier 1). SOIL_SHIFT / K_FACTOR / PLATEAU_SHIFT: surplus +19 / 1 / −8; heterogeneous 0 / 1 / 0; limited −25 / 0.55 / +25.
The cell-level shared shock of the generator is not used (it cancels in the ratio; the real yield carries the real shock).

Latent surfaces on the real cells. x = (centroid_x − min)/(max − min). Each of s, w, t is standardized over the field and equals
standardize(√ω · Z + √(1 − ω) · G):
- Z (real-covariate index): for s and t, the standardized mean of the standardized elevation and previous-year yield; for w, the
  standardized mean of the standardized S2 NDVI, Landsat NDVI and previous-season peak NDVI (missing values count as 0; a
  covariate that is all missing is dropped).
- G: a Gaussian random field on the real centroids with correlation exp(−d²/(4σ²)), σ = 120 m (s), 200 m (w), 240 m (t)
  (the generator's smoothing widths of 3, 5 and 6 cells of 40 m), drawn by Cholesky with 1e-6 jitter.
- Information level "cov": ω = 0.8 (the planted response is largely predictable from the learner's covariates);
  "grf": ω = 0.2 (largely unpredictable).
Seeds: `PLASMODE-v1|<field>|<scenario>|<info>|r<rep>|potential`. The parameter ranges are those of generator_v7 (k about
0.009–0.029 per kg N/ha; plateau 60–125 kg N/ha); they were NOT re-checked against published Montana response fits (deviation
from the feasibility plan; disclosed).

### 5.2 Non-circular empirical curve: LOFO quadratic-plateau

For target field-year f, a pooled quadratic-plateau with field fixed effects is fitted on the OTHER seven field-years' observed
(historical rate in kg N/ha, yield) pairs: y_gi / median_g = α_g + b·h(x), h(x) = min(x, x0) − min(x, x0)²/(2 x0), b ≥ 0,
x0 by grid search on 20–250 kg N/ha (step 1), least squares otherwise. The planted relative curve is
g(a) = ᾱ + b·h(a) (ᾱ = mean α_g), the same for every cell of f; replicates vary only the design assignment. Historical rates
are atom_lbsN × 1.12085 (henrys 2018: native lb N/ac × 1.12085). Declared fits (`PRESPEC_LOFO.json`):

| Target | Rows | x0 | b | R² gain over FE only | g(a)/g(97.3) at 20.4 / 40 / 60 / 80 |
|---|---|---|---|---|---|
| henrys 2016 | 750 | 146 | 0.00423 | 0.038 | 0.812 / 0.876 / 0.930 / 0.972 |
| henrys 2018 | 788 | 112 | 0.00935 | 0.054 | 0.681 / 0.806 / 0.903 / 0.968 |
| sec35middle 2016 | 847 | 144 | 0.00461 | 0.048 | 0.797 / 0.866 / 0.924 / 0.970 |
| sec35middle 2018 | 835 | 132 | 0.00453 | 0.037 | 0.815 / 0.881 / 0.935 / 0.975 |
| sec1west 2016 | 785 | 142 | 0.00487 | 0.066 | 0.790 / 0.862 / 0.923 / 0.970 |
| sec1west 2019 | 832 | 143 | 0.00463 | 0.047 | 0.801 / 0.869 / 0.926 / 0.971 |
| sec1east 2017 | 779 | 142 | 0.00392 | 0.033 | 0.830 / 0.888 / 0.937 / 0.975 |
| sec1east 2019 | 684 | 182 | 0.00404 | 0.054 | 0.799 / 0.862 / 0.918 / 0.966 |

The historical designs of several sources are rejected or reconstructed, so these curves are descriptive fits, not causal
estimates; they serve only as a planted response whose parameters do not come from the target field or from any N-PACT output.

So there are 7 tables per field and replicate: surplus/heterogeneous/limited × cov/grf, and LOFO.

## 6. Designs (declared, re-randomized; the historical law is not used)

- **CR5**: complete randomization over the field's n cells, 5 rates, counts ⌊n/5⌋ with the n mod 5 extra cells going to
  97.3, 80, 60, 40 in that order; one stratum.
- **TWO**: two rates {80, 97.3}, ⌊n/2⌋ at 80 and the rest at 97.3; one stratum. Only these two rates exist for the learner.
- **STR**: CR5 within each elevation tercile (counts per tercile by the CR5 rule); the terciles are the strata of rule (3).
Seeds: `PLASMODE-v1|<field>|<design>|r<rep>|assignment`. The planted table of a replicate is shared by the three designs.
Design probabilities pi passed to the released code = realized count / (stratum) size.

## 7. Method (unchanged; as the V7 synthetic runner)

Production modules of `PROJ_v2_dev/06_evaluation/v3` (sha256 pinned in `plasmode_lib.py`; identical to the V7 runner's
released pins): `v3_a12_runner._install(16)` (SymQM, 16 fixed column orders, sklearn HGB; lightgbm must not be importable),
learner trained on the field's own training cells only (as in V7; no external pool), δ = 5% of the median training yield,
τ = q50(u, a_std) − δ, `candidate_atoms`, `prescribe`, rule (3) = `crc_fixedcount` on the full calibration set with the design's
strata, ε ∈ {0.10, 0.20}. The learner and rule see only the observed table (planted yield at the drawn rate). The scorer uses
the planted table afterwards in the same process (no audit hook; disclosed).

## 8. Replicates and size

R = 16 replicates per field × table × design: 8 × 7 × 3 × 16 = 2,688 worlds, each scored at both ε. Run order is
replicate-major. Budget: 12 worker processes at below-normal priority, wall guard 3.0 h. If the guard stops the run, only
complete replicate blocks (all 168 worlds of a replicate) are reported, with the number of replicates stated.

## 9. Estimands and scoring (per world and ε; calibration cells ordered by cell id)

- **R_cert** = design expectation of R given the trained model and the realized calibration rate counts per stratum, where
  R = #{eligible cells cut with Y_i(d_i) < τ_i} / u+ (0 if u+ = 0). Estimated by M = 2,000 redraws (within-stratum uniform
  permutations of the realized calibration rates; seed `PLASMODE-v1|<world>|redraw`), learner fixed, with MC s.e.
  sd/√M. **Exact** R_cert by the hypergeometric dynamic programme whenever the world has at most one recommendation group
  (always computed for those worlds; zero groups gives R_cert = 0). Multi-group worlds: MC only (enumeration infeasible).
- Non-empty map (realized assignment) and share of non-empty redraws; cut share of calibration cells.
- **Shortfall share among cuts**: among cut calibration cells, the share with Y_i(d_i) < τ_i, pooled over cut cells (realized
  assignment; also pooled over redraws). Also the share of cut cells whose planted loss Y_i(97.3) − Y_i(d_i) exceeds δ.
- **N saved** = mean over calibration cells of (97.3 − cut rate) for cut cells, 0 for deferred (kg N/ha), realized and
  redraw mean. **Known-truth reference** = mean over calibration cells of 97.3 − the lowest design rate a with
  Y_i(a) ≥ Y_i(97.3) − δ (V7 definition; on TWO the design rates are {80, 97.3}).
- Context: standard-rate shortfall share (Y_i(97.3) < τ_i), median(Y_obs − τ), group counts, feasibility term
  Σ (u/u+)/(k+1), mean planted loss by rate.
- Internal checks: the scorer's λ̂ on the realized assignment equals the adapter's (asserted); a literal re-implementation of
  rule (3) agrees with `crc_fixedcount` on the realized assignment and on the first 200 redraws (mismatches counted; expected 0).

## 10. Negative controls (same fit, same redraws)

- **NOPLUS1**: rule (3) without its +1 terms (`r6_y4_rules.noplus1_lambda`; a group with k = 0 contributes 0).
- **UNCERT**: every recommended calibration cell is cut.
- Must-breach set (pre-computable from the table, τ and d, without any rule): world × ε with at least 5 calibration cells
  recommended a cut and a planted failure share among them ≥ ε + 0.05.

## 11. Pass criteria (pre-specified)

- **P1 validity (primary)**: for rule (3), in every world × ε, the MC estimate ≤ ε + 3 s.e.; and in every world with an exact
  value, exact R_cert ≤ ε. Any exceedance is reported and investigated, never removed.
- **P2 MC–exact agreement**: in worlds with an exact value, |MC − exact| ≤ 3.5 · max(s.e., 1/M) in at least 99% of world × ε × rule
  (R3, UNCERT).
- **P3 uncertified control must breach**: UNCERT R_cert > ε (exact where available, else MC) in every must-breach world × ε.
- **P4 no-+1 control**: reported as the number of world × ε with R_cert > ε + 3 s.e.; it is called discriminating if this number
  is at least 1 at each ε (no other requirement; the fixed learner makes it a mild control).
- Literal-rule mismatches = 0.
Stated expectations (not criteria): saving surplus > heterogeneous > limited; in limited tables most cuts lose more than δ;
TWO gives more non-empty maps than CR5 and STR on small fields; at ε = 0.10 most small fields defer.

## 12. Reporting

All worlds are reported, including empty maps. Tables: (i) by scenario × information × design × ε (pooled over fields and
replicates); (ii) by field-year × table × design × ε (means over replicates; full CSV); (iii) negative controls; (iv) MC–exact
agreement and checks. Wording: "plasmode", "planted response", "post hoc, exploratory"; never "real-field validation of
treatment effects". The summary script is written after this freeze and implements exactly the definitions above.

## 13. Deviations from the feasibility plan (declared now)

No D6 design, no as-run-count design, no half-field or 0.2-training-fraction variants, no P = 64 subset, no external training
pool, no B-std baseline, no published-fit check of the V7 ranges, and no separately written second scorer (replaced by the V7
reproduction, the brute-force enumeration, the exact DP and the literal rule).

## 14. Frozen code and inputs (sha256 at freeze)

- `plasmode_lib.py`: ad3b07a93ef286d91fb98f640a217c319c2278c2cc47ab2c3bb63c4188b338dd
- `run_plasmode.py`: 94a25ad2759ae31ff579d88c674a76a340486f5ede7234aa1ea33add4b1f0c20
- `selfcheck.py`: ba7d8174545742c1855bd9158024f6cdfe27d83770df91dc4bef925a2c2725ff
- `prespec_lofo.py`: 721aa70add9fb43b5f262ec0575bcf467721cd3eba01f16a21bd438fa3f83d24
- `probe0_data.py`: 04881b1fb87617f7666cf204786e90530c336552b4f526fd63f7521e461ac577
- `SELFCHECK.json`: 5441a6bec23eeb797431c98de4f9102939beabdebe2bd6a85d6ba92df422cb3a
- `PRESPEC_LOFO.json`: 7252992294e6c03bc5e82c9ea09bb78bfca7915c8f432b85f650d91f112271da
- `SMOKE_TIMING.json`: 2c91358821bb5cbe175c7b73d14bef4537d712e7f011f68fe69d8a7503ca85ec
- generator_v7.py: 3c650a6574804b6f7de1218f7976672bd5490189a6edb44e67ade1095563fc68; v3_core.py: 8d22507c958a599a0308f2683537b5b531c311381c64781dacb76e8ae301531a; r6_y4_rules.py: c1660c7afc51ba3b2041abe25dda467d41927db7be32359e504c8710161977bb; r6_y4_placebo_v3.py: e7df54c34cc2b049cd8aa683c8bddae387706a1b321435a66691e7a19275aef0

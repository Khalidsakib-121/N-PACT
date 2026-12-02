# N-PACT synthetic benchmark v7: analysis protocol v1 (frozen before the final data were generated)

Status: prospectively frozen (logged with its checksum in `logs/SYNTH_LOG.md` before the final dataset was generated and before the
method was run on any final field). Not externally registered.

## 1. Question
On synthetic fields with known potential yields: does the released, unchanged N-PACT procedure prescribe lower nitrogen rates where
nitrogen is in surplus, hold the standard rate where nitrogen is limiting, and keep its design-based risk R_cert within eps in both
cases? This is a simulation-based demonstration, not field validation.

## 2. What was used for development (not reported as results)
- The author's dataset v6 (48 fields) and two development sets from this generator (master seeds `DEV-1`, `DEV-2`). The method was
  run on v6 and on `DEV-2`. From these runs four generator choices were made, all on the data side:
  (i) terrain tied to the latent surfaces; (ii) the N-limited scenario made clearly limited (v6: loss from the standard rate to
  80 kg N/ha was 5.8% of yield against the method's 5% tolerance, and the method cut those fields as much as the others);
  (iii) an explicit information-level factor replacing the separate noisy-imagery scenario; (iv) a third field size (1,200 cells).
- No final field shares a seed with a development field. The method, its settings and the scoring rules were not changed.

## 3. Final design (108 fields)
Generator `gen/generator_v7.py`, master seed `NPACT-V7-FINAL-20261122`:
`--levels high:0.25:0.25,low:1.44:1.0 --scenarios surplus,heterogeneous,limited --sizes 300,600,1200 --reps 6`
- Response scenario (3): N surplus; spatially heterogeneous response; N limited (negative control).
- Information level (2): high = measurement noise of the pre-treatment proxies and unexplained cell-level yield variation at one
  quarter of the base values; low = NDVI noise 0.065 (1.44 x base) and unexplained variation at the base value.
- Field size (3): 300, 600, 1,200 cells; 6 fields per combination. Rates 20.4, 40, 60, 80, 97.3 kg N/ha (standard 97.3; the three
  intermediate rates are illustrative). Design D2: a uniform permutation of equal counts over the five rates; one stratum.
- Acceptance checks on the generated data BEFORE the method runs (truth-side and design-only; a failure means STOP and report, not
  regenerate): checksums; equal counts per rate; observed yield = potential yield at the assigned rate; no truth column in the observed
  table; limited fields: mean loss from 97.3 to 80 kg N/ha at least 1.5 x delta in every field; surplus fields: oracle saving at least
  20 kg N/ha in every field.

## 4. Method (unchanged)
Released code in `06_evaluation/v3` of the archive (= `npact/evaluation/v3` here; the folder prefix is redacted in this copy) (checksums pinned in the runner): `v3_a12_runner._install(16)` (order-
symmetrised quantile learner, 16 column orders, sklearn HistGradientBoosting), `v3_a12_split.hash_split(field_year, cell ids, 0.3)`,
`v3_analysis.analyse` -> policy `V3-CRC` = rule (3) of the paper on the full calibration set; delta = 5% of the median training
yield; eps = 0.10 and 0.20. The eight covariates are those of the released real-data covariate set, in that order. Runner:
`eval/npact_runner_b.py` (reads the observed table only). One run; no re-run with other settings.

## 5. Scoring (definitions in `protocol/INTERFACE_v1.md`, sections 5 and 6)
Official scorer `eval/npact_score_b.py` (threshold in the re-draws by the released `crc_fixedcount`); clean-room scorer
`oracle/oracle_score_a.py`, written apart from the specification only. The two outputs must agree on every row (tolerance 1e-9);
otherwise nothing is reported until the difference is explained.
Per field and eps: non-empty map; share of calibration cells prescribed a lower rate; nitrogen saved (kg N/ha, mean over all
calibration cells); realized share R; R_cert estimated by 2,000 re-draws of the calibration assignment with the trained model fixed
(mean and standard error); truth-side context: oracle saving, mean true yield loss of the prescribed cells against their own
standard-rate yield, and the share of prescribed cells whose loss exceeds delta.

## 6. Reporting rules
- Every one of the 108 fields is reported, including empty maps and infeasible cases; no field, scenario or level is dropped.
- Main table: one row per response scenario x information level (18 fields each), both eps; by-size results in the supplement.
- Validity reading: R_cert estimate <= eps + 3 standard errors in every field x eps. Any exceedance is investigated and reported.
- Stated expectations (not acceptance criteria): nitrogen saved is largest in surplus fields and near zero in limited fields; it is
  larger at the high information level and at eps = 0.20; R_cert is within eps everywhere.
- The truth-side context is reported next to the savings, also where it is unfavourable (e.g. cut cells that lose more than delta).
- Wording: results are "synthetic"; "prospectively frozen", not "pre-registered"; the second scorer is "separate" or "clean-room".
- If the outcome is negative (no cuts, or cuts in the limited fields comparable to the surplus fields), it is reported as such.

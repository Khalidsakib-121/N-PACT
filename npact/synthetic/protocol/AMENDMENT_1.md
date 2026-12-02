# N-PACT synthetic benchmark v7: Amendment 1 to protocol v1 (frozen before any of its runs)

Status: written after the final run of protocol v1 was scored and reported (so every item here is a post hoc addition and is
labelled as such in the paper). Each item is fixed here, and logged with this file's checksum, before its data are generated or its
analysis is run. Protocol v1, its 108 fields and their results are not changed. The method is not changed.

## A1.1 Small fields (feasibility transition)
Question: at what field size do prescriptions start to appear? (The real confirmatory trial had 112 cells.)
- Data: the same generator (`gen/generator_v7.py`, checksum as frozen in protocol v1), master seed `NPACT-V7-AMEND1-20261122`,
  `--levels high:0.25:0.25,low:1.44:1.0 --scenarios surplus,heterogeneous,limited --sizes 100,150 --reps 6` = 72 new fields.
- Acceptance checks, runner, scorers, definitions and reading rules: exactly those of protocol v1 (limited fields: mean loss from
  97.3 to 80 kg N/ha at least 1.5 x delta; surplus fields: known-truth reference saving at least 20 kg N/ha; a failure means STOP and
  report). One run. Both scorers must agree on every row.
- Reporting: every field; a by-size table and one figure over the five sizes (100, 150, 300, 600, 1,200): share of fields with a
  non-empty map and mean nitrogen saved, by response scenario, information level and eps. The design-only feasibility term
  sum_d (u_d/u+)/(k_d+1) is reported for empty maps. Stated expectation (not a criterion): fewer non-empty maps at 100 and 150 cells,
  mostly for design-only reasons, more so at eps = 0.10.

## A1.2 The paper's three fixed risk-control alternatives on the benchmark
Question: on fields with known truth, do the alternatives save more, and does any of them exceed eps?
- Methods: the three fixed risk-control comparators of the paper (inverse-probability-weighted conformal risk control, i.i.d.
  conformal risk control, Learn-then-Test with regression adjustment), exactly as the released code computes them in the same
  `v3_analysis.analyse` call (deployed on the full calibration set, with the paper's design-only candidate check). The mapping from
  the released policy names to these three methods is read from the released export code and logged (names only) BEFORE any of
  their scores is computed.
- Fields: the 108 final fields and the 72 fields of A1.1. Scoring: the quantities of INTERFACE_v1 section 5, with the comparator's own
  prescription and, in the 2,000 re-draws (the same draws as for N-PACT), the comparator's own released threshold function.
- Clean-room check: the separately written scorer recomputes, from each comparator's decision columns, every quantity that does not
  need the comparator's threshold rule (share cut, nitrogen saved, realized share, truth-side context); it also recomputes the
  re-draw estimate for each comparator whose rule is fully stated in the paper or supplement. Its coverage is reported as it is.
- Reporting, whatever the outcome: per method and per response scenario x information level: non-empty maps, share cut, nitrogen
  saved, the paired difference to N-PACT, the largest estimate of the risk and the number of field x eps estimates above eps by more
  than 3 standard errors. No method is dropped. If the alternatives save more and stay within eps, the paper says so.

## A1.3 Predictive skill of the covariates: synthetic levels next to real field-years
Question: which information level is closer to the real fields of this study?
- Measure (observed data only; no hidden truth): the 5-fold cross-validated R^2 of the observed cell yield, predicted from the eight
  covariates and the applied rate by the released learner's median model (order-symmetrised ensemble, 16 orders, released settings).
  Folds: fold = floor(5 x u) with u = int.from_bytes(sha256(("AM1-cv|" + field + "|" + cell id).encode()).digest()[:8], "little") / 2^64.
  R^2 = 1 - SSE / SST, SST around the mean of the field's observed yields; cells with a missing yield are left out.
- Synthetic: every final field (108) and every field of A1.1 (72).
- Real: every real field-year of this study for which the project holds a cell table with the eight covariates (the released real-
  data covariate set), the applied rate and the yield. The list of field-years (names and cell counts only) is logged BEFORE any
  R^2 is computed; none is dropped afterwards. Missing covariate values are passed to the learner as they are.
- Reporting: R^2 per real field-year; mean and range per synthetic information level and size. Descriptive only. It is stated
  plainly if the real field-years fall below the low level.

## A1.4 Descriptive additions from the v1 run (no new computation of decisions)
- A figure of all 108 final fields: nitrogen saved by N-PACT against the known-truth reference, at eps = 0.20 (main paper) and 0.10
  (supplement), marked by response scenario and information level.
- The mean true yield loss of the cut cells (already scored under protocol v1) is quoted next to the share of cut cells that lose
  more than delta.

## Wording
Everything above is "post hoc" in the paper. "Separate" or "separately written", never "independent", for the second scorer.

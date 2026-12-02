# Ruling on the condition of validity of Y4_SPEC_AMENDMENT_5 (376db81f): the r6_y4_lastline_keys_mf exposure

Oracle, 2026-11-15 (UTC). It accompanies amendment 5 (376db81f, logged, unchanged) and is relayed with it. It edits no file.

## 1. The facts (Developer's log row; not re-derived)

- The PI's choice of the full 16 h budget (DEV-R6-76) was made from timing only, before any Y4 row was opened after the crash.
- r6_crash_counts_mc read counts of '_draw_done' lines only.
- r6_y4_lastline_keys_mf ran before the relaunch ruling (13:32:06Z). It was a scratch key check whose time-field filter matched
  "t_" inside field names. It printed n_cut_U, n_short_cut and n_std_short_cut for the last two per-draw rows of each of the two
  Y4 parts: 4 single draws out of 1,644 completed.
- No R, interval, U95, PASS/FAIL, non-empty share, NC outcome or aggregate of any kind was computed or displayed.

## 2. What the exposure contains

These are per-draw intermediates of four draws. From them one can read each draw's non-empty indicator (n_cut_U > 0) and an
upper bound on its R (R = n_short_cut/u_+ ≤ n_short_cut/n_cut_U when n_cut_U > 0); u_+ itself was not printed. Four draws, in
unknown units, arms and tables, of a unit's N = 2,000 draws per table say nothing usable about any unit's mean R, U95, PASS/FAIL
or NC result. They are nonetheless Y4 output values, so the claim "no Y4 result was seen before the resume" is false and must
not be made anywhere.

## 3. Ruling: the condition is MET IN SUBSTANCE for the purpose of amendment 5

The condition exists so that no choice in the resume can depend on a Y4 result. Every element decided after the exposure is
either fixed by a prior rule or cannot change any Y4 outcome:
1. **The draws.** Each draw is a deterministic function of its own (unit, t) stream. The resume skips done draws and re-runs an
   in-flight draw identically. No choice made after the exposure can change any draw value.
2. **The unit order, the spec and the runner** are those fixed before Y4 began (§5; e7df54c3; c258fefe). Nothing was reordered,
   added or dropped.
3. **The budget** is the PI's DEV-R6-76 choice, made before the exposure. The arithmetic of amendment 5 §2.2 is mechanical.
4. **The crash bound 05:00:00Z** follows from the last-alive row (04:29:41Z) rounded up to the next full half hour, the
   conservative direction. This rule is stated here and applies whatever the Y4 values are.
5. **The worker count (19).** It only changes how many units the 13.19 h reach. CONDITION: the Developer's log row states that
   19 was set by the resources available at the relaunch (cores under the affinity mask, with Y6b paused and the extraction on
   1 worker), not chosen with reference to any Y4 value.
Amendment 5 therefore stands and may be relayed, together with this ruling.

## 4. Consequences, binding on the text

- Any blindness wording for Y4 reads: "no Y4 summary (mean R, interval, PASS/FAIL, non-empty share or negative-control result)
  had been computed before the crash resume; a scratch key check displayed the cut counts of four single draws". It never reads
  "no Y4 result was seen".
- The evidence document records the exposure: the script, its sha, its output sha, the 4 (unit, arm, table, t) identities, and
  this ruling's sha. It records no values.
- The four printed values are not used anywhere. The Y4 clean room and summary treat those draws like every other draw.
- A scratch key filter must match whole field names, not substrings (the "t_" in n_cut_U). That is a lesson for every later
  check tool.

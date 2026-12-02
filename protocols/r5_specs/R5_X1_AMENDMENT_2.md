# X1 amendment 2: Stage 2 scope (Developer; logged BEFORE any Stage 1 result is read)

Context: Stage 1 runs slower than estimated (about 13.6 worker-s per refit, against 9.6 assumed); completion is expected about
15 h after launch. Stage 2 as logged (iid K=19 and perm K=19 on reps 1000-1149, only if Gate A passes and p_redraw > 0.05) would
add about 8-9 h at the observed rate.

Amendment (Stage 2 only; Stage 1, the decision rule and every other item unchanged):
- Stage 2 keeps the `iid` variant (K=19, reps 1000-1149), which carries the pre-stated M2 attribution criterion
  (M2 present if the iid mean's interval excludes 0; M1 present if mean(redraw) - mean(iid) excludes 0 on the positive side,
  with redraw restricted to the same reps).
- The `perm` variant, which the frozen spec reports only "beside iid" and which enters no criterion, is NOT run. This is
  disclosed with the result.
- Stage 2 still runs only if Gate A passed (it did) and p_redraw > 0.05, immediately after Stage 1.

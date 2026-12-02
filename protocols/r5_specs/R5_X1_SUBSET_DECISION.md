# X1 replication subset and staging (Developer; logged BEFORE any X1 run, per X1 spec c0109cde section (iii))

Inputs: Evaluation's cost estimate (one TS refit = one H2 task, about 9.6 worker-s; about 8,250 refits/h on 22 of 24 logical
CPUs; full spec R would be 308,000 refits, about 37 h) and the config-only fixture 06_evaluation/r5/X1_NC_CONFIG.json (ba74b546).

I2 fact recorded from the fixture: the frozen NC pairs TS with the T arm of the SAME rho_S = 0 world (identical proxy_key;
exporter l.203, l.210-213). The spec's Q4 gap does not apply to the frozen NC.

## Decision

- Stage 1 (primary exact test): variant `redraw`, K = 39, on the first R' = 250 reps of every NC configuration (reps
  1000-1249; 8 configs). About 78,000 refits, about 9.5 h. Gives p_redraw, the null mean and the guard false-alarm rate.
- Stage 2 (attribution, only if Gate A passes and p_redraw > 0.05, as decision rule 2 requires): variants `iid` and `perm`,
  K = 19 each, on reps 1000-1149 (R'' = 150). About 5.5 h. The M1/M2 attribution intervals compare iid/perm with `redraw`
  RESTRICTED to the same reps 1000-1149, so every comparison is on identical worlds.
- D_obs is recomputed on each subset from the frozen per-cluster rows (exploratory); the full-R D_obs (lo95 0.20) and the B6
  label stay on record unchanged.
- Order on the pool: X2/X3, X5(a), X5(b) first (short), then X1 Gate A, Stage 1, Stage 2, then DEV timing.

## Limits written now (printed with the result)

1. The rank test is exact for any R'; its resolution is 1/(K+1) = 0.025.
2. Power falls as R' shrinks: each D_k's sampling SD scales about as sqrt(500/R'). At R' = 250 an effect of the published size
   sits about 2.3 subset-SEs from a zero-mean null (about 3.3 at full R). "Consistent with the null" is therefore only moderately
   informative and supports no satellite claim.
3. The guard false-alarm rate is estimated AT R' = 250 (the guard's interval is wider than at R = 500), so it is reported as
   the subset rate, not as the full-R rate; with a positive null mean the full-R rate would be at least as high in expectation.
4. Stage 2 uses fewer reps (150) and K = 19; its attribution is descriptive.

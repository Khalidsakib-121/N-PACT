# X1 amendment 1: the I5 negative control must discriminate (Developer; logged BEFORE any Gate B / Stage 1 run)

Frozen X1 spec c0109cde, Gate A item I5: refit both arms on 10 DEV worlds with calibration yields permuted (predictions must be
byte-identical) and, as a negative control, with training yields permuted (predictions must change).

Run-mode result (GATE_A.json dbfcdf1a; diagnosis I5_DIAG.json ba421db1, DEV only): the outcome-isolation part PASSED in 10/10
worlds and both arms. The negative control did not change predictions in 4 sec1west_2019 D3 worlds with n_train 9, 9, 5, 8:
HGB min_samples_leaf = 5 cannot split below 10 rows, so every tree is a single leaf whose prediction depends only on the
multiset of training yields, which a permutation leaves unchanged. The control is therefore NON-DISCRIMINATING at n_train < 10;
it is not evidence of a defect (cf. the rule that an exact check must discriminate).

Amendment (I5 only; every other Gate A item, Gate B, the decision rule and the subset are unchanged):
- I5 is re-run on 10 DEV worlds that are asserted to have n_train >= 10 in both arms: sec1east_2017 D2 reps 0-4 and
  sec35middle_2018 D3 reps 0-4. Gate A passes iff I1-I4, I6 and the amended I5 pass (I1 via the Oracle's hash comparison).
- The original I5 output and its diagnosis stay on record and are disclosed in Supplement I.
- Added Gate A fact (generation only): the share of NC worlds in reps 1000-1249 with n_train < 10. In such worlds the TS and T
  learners are the same constant, so the world's NC contrast is exactly 0 by construction; this is reported beside D_obs and
  the null distribution as context, and changes no rule.

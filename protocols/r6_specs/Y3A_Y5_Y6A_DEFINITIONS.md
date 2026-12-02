# Y3a, Y5 and Y6a: full definitions for a spec-only recompute (Oracle, R6; DEV-R6-56 (1))

Oracle, 2026-11-15 (UTC). **Definitions only: no output value is given.** It is self-contained. The relayed specs
summarize these three analyses but do not fully define them:
- Y3_SPEC_FILLED_v1 4dd97373 (a) and amendment 3 113f0645 define Y3a's purpose and scope;
- Y6_SPEC_FILLED_v1 b7e23318 (a) defines Y6a's law and decision rule;
- Y5 has no relayed filled spec; its draft (Y5_Y6_Y7_SPEC ad40edff) was in 03_oracle only.

This file adds everything needed to recompute each output. Every input named is under shared/. The Oracle tools
(y3a_certifiability_exact 519e6717, y5_henrys_power_exact ddd5104a, y6a_uniform_acceptance eb38f37d) implement exactly what
is written here. Arithmetic is exact rational (Fractions) unless stated. ε ∈ {1/5, 1/10}; k* = ⌈1/ε⌉ − 1.

## Y3a: exact design-only certifiability (output Y3A_CERTIFIABILITY.json)

With zero observed failures, the criterion of rule (3) equals S = Σ_g (u_g/u₊)/(k_g + 1) at every λ, so a zero-failure cut is
certifiable iff S ≤ ε. Scope (amendment 3): the probabilities are exact for designs that fix balanced rate counts within the
calibration cells.

**Part A (one group of m calibration cells, all recommended one lower rate d, k observed at d, u = m − k ≥ 1)**, for ε in
{1/5, 1/10, 1/4, 1/20}:
- OPT_m_min = k* + 1.
- For R = 2..6: EQ{R}_m_min_sure = R·k*, the smallest m with ⌊m/R⌋ ≥ k*. EQ{R}_m_min_possible = R(k* − 1) + 1, the
  smallest m with ⌈m/R⌉ ≥ k*; it is 1 if k* = 0.

**Part B (G = 1..8 groups, pooled rule)**, for the same four ε and the allocations OPT and EQ2..EQ6:
- c(m) = min over allowed k of (m − k)(1/(k+1) − ε), with u = m − k ≥ 1. The allowed k are 0..m−1 under OPT, and only
  k = ⌊m/R⌋ under EQ{R}, which needs m − ⌊m/R⌋ ≥ 1. A size with no allowed k cannot be used.
- pooled_min_total = the smallest Σ_g m_g over vectors of G sizes m_g ≥ 1 with Σ_g c(m_g) ≤ 0, searched up to
  Σ m_g ≤ G·m1, where m1 = OPT_m_min (OPT) or EQ{R}_m_min_sure (EQ{R}). None if no vector qualifies.
- per_group_rule_min_total = G·m1; equal_groups_attain = (pooled_min_total == G·m1).

**Part C (design probability)**, for ε in {1/5, 1/10}, R in {2, 4, 6}, ρ in {1, 1/2, 1/4}, and n in
NGRID = 5..60, 62..200 (step 2), 205..400 (step 5):
- A stratum of n calibration cells is assigned by the Step-1 balanced rule: ⌊n/R⌋ per rate, and +1 on a uniformly random
  subset of n mod R rates.
- The count at d is n_d = ⌊n/R⌋ + 1 with probability (n mod R)/R, and ⌊n/R⌋ otherwise.
- The group is D = ⌊ρn⌋ of the n cells (D = n when ρ = 1), all recommended d. k ~ Hypergeometric(population n,
  successes n_d, draws D).
- p_cert(n) = Σ over the two n_d values of weight × P(k* ≤ k ≤ D − 1); it is 0 if D < 1.
- min_n at thresholds 1/2, 4/5 and 9/10 = the smallest n in NGRID with p_cert ≥ the threshold, or None.

**Part D (ARTIFICIAL planning model, one group)**, for ε in {1/5, 1/10}, r in {1/20, 1/10, 1/5}, and
m in {5, 10, 15, 20, 30, 40, 60, 80, 120, 160, 240}:
- f*(k) = max{f ≤ k : (f+1)/(k+1) ≤ ε}, or None. P_all(k) = P(Binomial(k, r) ≤ f*(k)), or 0 if f* is None.
- J(k) = P_all(k)(m − k) for k = 0..m−1. k_J = the smallest k attaining max J.
- Reported: P_all(k_J); share = P_all(k_J)(m − k_J)/m; the flag k_J == ⌈(f*(k_J)+1)/ε⌉ − 1; and, for R = 2..6,
  k = ⌊m/R⌋ with its share P_all(k)(m − k)/m.

## Y5: what the henrys 2018 trial would have needed (output Y5_HENRYS_POWER.json)

Inputs (shared, sha-asserted; ONLY these fields are read):
- shared/fixtures/r5/t3_facts/H18_GROUP_TABLE.json 1dfcfbe3: selections.{fold_a, fold_b, all_CAL}: n_cells,
  groups[].{recommended_rate, D, k, u}, count_only_bound and feasible_at_nf0. The S_* failure fields are NOT read.
- shared/fixtures/r5/H18_CAL_COUNTS.json b7ee8bc9: i_per_fold_x_rate (a, b), iii_whole_CAL.per_rate, a_std_kg_ha,
  lower_rates_kg_ha.

Design law: given the CAL rate counts n_r, the rates form a uniformly random arrangement over the CAL cells (one stratum).
The groups are fixed cell sets under (P).

Parts:
- **P1**, per selection and ε:
  - the realized zero-failure bound Σ_g (u_g/U)/(k_g+1) from the relayed (k, u). It must equal count_only_bound at
    ε = 1/5 within 1e-12, and the feasibility verdict must equal feasible_at_nf0;
  - the corollary rule-out: max over lower d of n_d + 1 < 1/ε;
  - k*.
- **P2**, per selection and ε:
  - P_feas = P(Σ_g (u_g/U)/(k_g+1) ≤ ε) under the joint law of (k_g), where k_g = the number of group-g cells assigned the
    group's rate d_g. The law is a sequential multivariate hypergeometric: the arrangement is uniform given the counts,
    with the groups as disjoint cell sets inside the selection's CAL cells;
  - E[k_g] and P(k_g ≥ k*).
- **P3**, replication t = 1..12 of the whole selection, with counts n_r·t and group sizes D_g·t:
  - P_feas(t), and the smallest t with P_feas ≥ 1/2, 4/5 and 9/10 (None if no t ≤ 12 qualifies);
  - the proportional bound Σ_g (u_g t/(U t))/(k_g t + 1), using the realized k_g and u_g scaled by t, and the smallest t
    with this bound ≤ ε;
  - the implied calibration size n_cells·t.
- **P4**, the same calibration size n under a certification-aware allocation (D6, one zone, lower rate = the rate of the
  largest group):
  - the design check 1/(k+1) ≤ ε at k = k*;
  - under the ARTIFICIAL planning model with r in {1/20, 1/10, 1/5, 3/10}: the J-maximizing k (exhaustive over 0..n−1,
    J = P_all(k)(n − k), P_all as in Y3a part D), its P_all and the share (n − k)/n.
  - These are planning numbers, not field results.

## Y6a: acceptance of the exactly uniform rejection sampler (outputs Y6A_ACCEPTANCE_prod1.json, Y6A_SUMMARY_prod1.json)

Inputs:
- shared/fixtures/r6/D5_SKELETONS.json adb3dae2: 240 skeletons (12 D5 configs × reps 1000–1019), each with G, pairs, R,
  jump, groups (stratum per cluster), exp (experimental set), b (base index) and no_equal.
- shared/fixtures/r5/oracle/X4_FIXTURES.json e3f2c810 (self-test fixtures).

Law:
- Counts per stratum follow the Step-1 rule.
- A uniformly random arrangement of the count multiset is drawn within each stratum, with the non-experimental clusters
  at b. It is accepted iff |A_u − A_v| ≤ jump on every pair (≥ 1 also, if no_equal).
- p = E_c[|L(c)|/|Ω(c)|].

Estimators per skeleton:
- **SIS (unbiased):** clusters in a fixed graph order. At each experimental cluster, Z_t = the share of the remaining count
  multiset whose rates are admissible against the neighbours already set. The cluster is then drawn from that restricted
  multiset in proportion to the remaining counts. W = Π Z_t, and W = 0 if at some cluster no rate is admissible or if a pair
  of two non-experimental clusters violates the constraint. Counts are drawn per draw by the Step-1 rule, so p̂ estimates
  E_c. Report p̂ = mean W, its SE, its
  ESS = (Σ W)²/Σ W², and log10 p̂. Use N_SIS = 20,000.
- **Direct rejection:** N_rej = 200,000 exact draws; x accepted; the one-sided 95% Clopper–Pearson upper bound p_U.
- **Cost:** CPU-seconds per accepted layout = 1/(p × rejection draws per CPU-second), at p̂ and at p_U.

Decision rule (Y6 spec (a)):
- Run the full rerun iff Σ_j 500·median_j(CPU-s per accepted layout at p̂) ≤ B6 = 432,000 CPU-s AND every skeleton has
  ESS ≥ 100. The median is over each config's 20 skeletons; the sum is over the 12 configs.

**Agreement rule for a recompute (pre-stated).** Y6a is stochastic, so an exact 0-mismatch match is impossible by design.
A separate implementation AGREES iff all of the following hold:
1. on X4_FIXTURES, its exact enumeration of p equals the Oracle's within 1e-12. Here p is the mean over the balanced count
   vectors, each equally likely, of |admissible|/|arrangements|, computed in floating point. The Oracle's self-test values
   are in Y6A_ACCEPTANCE_selftest.json, which the Developer compares;
2. its decision (run or NOT RUN) is the same;
3. its log10 of the summed cost at p̂ is within ±1 of the Oracle's;
4. the set of configs with any skeleton below ESS 100 is the same, or differs only in configs whose minimum ESS lies
   within a factor of 2 of 100 in either run.

Timing depends on the machine, so criterion 3 allows one order of magnitude.

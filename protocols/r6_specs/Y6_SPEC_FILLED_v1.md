# Y6 (FILLED v1): the D5 law (review A7). (a) exact-uniform acceptance, (b) partial exact-uniform rerun, (c) wording

Oracle, 2026-11-14 (UTC). **Self-contained.** Post hoc, exploratory. Theorem 2 and its weights are NOT changed. Rulings:
DEV-R6-9 (budget) and DEV-R6-12 (Y6b-partial GO, post hoc).

## (a) Acceptance rate of an exactly uniform rejection sampler (DONE; design-only)

- **Sampler definition.** Counts per stratum by the generator's Step-1 rule: ⌊|I_s|/R⌋ per rate, +1 on a uniformly random
  subset of |I_s| mod R rates. Then a uniformly random arrangement of the count multiset within each stratum, with the
  non-experimental clusters fixed at the base index. The layout is accepted iff every constrained pair (u, v) has
  |A_u − A_v| ≤ 2. Given the counts, an accepted layout is exactly uniform on the admissible layouts with those counts.
- **Run.** 240 design skeletons (the 12 H1 D5 configs × reps 1000–1019, year 0; relayed file D5_SKELETONS.json adb3dae2).
  Per skeleton: an unbiased sequential-importance estimate of the acceptance rate p, with its ESS, and 200,000 direct
  rejection draws.
- **Outputs:** Y6A_ACCEPTANCE_prod1.json 0b4649a5; per-config summary Y6A_SUMMARY_prod1.json 62e6a5d5.
- **Pre-stated rule for a full rerun:** run iff Σ_j 500·median_j(CPU-s per accepted layout at p̂) ≤ B6 and every skeleton
  has ESS ≥ 100. B6 = 432,000 CPU-s, fixed from the R6 compute schedule (DEV-R6-9).
- **Result: NOT RUN.**
  - The estimated cost exceeds B6 by about six orders of magnitude, and the ESS is far below 100 on 8 of 12 configs.
  - The bound computed from the rejection draws alone (the 95% lower cost bound) is below B6. So infeasibility at 95% is NOT
    proved by exact draws alone; the decision rests on the SIS estimate, which is unreliable where its ESS is low.
- **Disclosure:** the tool printed per-skeleton values before B6 was fixed, so the decision was not blind. B6 was fixed from
  the schedule, not from those values.

## (b) Y6b-partial: exact-uniform rerun of the D5 validity, post hoc (DEV-R6-12)

**Configs.** Chosen by design-only feasibility: exact uniform sampling is cheap there. No D5 validity endpoint was seen when
they were chosen.
- A-field:sec1west_2019|D5|K0_base
- A-field:sec1west_2019|D5|K10_binary_candidates
- A-field:sec35middle_2018|D5|K0_base
- A-field:sec35middle_2018|D5|K10_binary_candidates

**Worlds.** For each config, the 500 reps of the logged R5 D5 validity run; the module asserts the rep list against that
run. ε ∈ {0.10, 0.20}.

**Layout law (replaces only the design draw).** The exact sampler of (a), applied to each world's own design inputs: the
experimental set, the strata group_c, the constrained pairs, base index 4, R = 6, jump 2, no_equal False and D3 counts.
- Draws repeat until one is accepted, with a cap of 10^8 draws per world. A world that hits the cap is reported, not
  replaced.
- The number of draws used per world is recorded.
- The count law is the Step-1 law conditioned on acceptance. Theorem 2 conditions on the counts, so the count law does not
  affect validity. This differs from the generator's own count law, which is Step-1 conditioned on the annealer
  succeeding; that is said in the text.

**CRN.** Only the design stream is replaced, by `R6|Y6b|<config>|<rep>` with namespace 'R6' asserted. Every other stream
(truth, proxies, split, learner seeds) is the logged one. The layout covers TRAIN clusters too, so the learner is refit per
world. The module is new; no logged .py is edited.

**Analysis.** Exactly the logged D5 validity analysis:
- the certified D5 arm, rule (5) (V3-CRC-D5cert), with uniform-on-admissible swap weights (the admissibility indicator);
- rule (3) (V3-CRC) as the empirical arm;
- the same endpoints as the logged D5 validity rows (R, the shares, N saved);
- runtime recorded at run time.

**Validity check (rule (5), per config × ε).**
- The 95% t-interval upper bound of the MC mean R must be ≤ ε + 0.01 (V3P-slack). Clusters = (geometry, rep).
- This is the frozen validity rule (V3_amendment_A12 Sec. 8). Under the exact law Theorem 2 holds exactly, so a breach is
  treated as a possible implementation defect: STOP, investigate and report. The Oracle clean room decides whether it is a
  defect. It is never attributed to Monte Carlo noise without an explicit calculation.

**Negative control (same check, same worlds).**
- NC1: rule (5) WITHOUT its w_j term, i.e. λ̂_j = min{λ : Σ_{k∈O} w_k ℓ_k(λ) ≤ ε}. It must breach (lower bound > ε) in at
  least 1 config at either ε. Otherwise the check is reported as NON-DISCRIMINATING.
- Reported only: rule (3) under the exact law.

**Reporting.**
- Per config × ε: rule (5)'s mean R and interval under the exact law; P(non-empty); N saved.
- Beside these, the logged sampler-based R5 values for the same configs, quoted from logged outputs. These are not paired
  on A, so no paired difference is formed. The two means and intervals are shown side by side only.
- Label: "post hoc; on the layouts where exact uniform sampling is feasible".
- The 8 large configs keep wording (c).

**Clean-room relay (→ shared/fixtures/r6/y6b_cleanroom/).**
- Per (world, arm, ε) rows.
- For the first 50 reps of each config: the accepted layout A, the counts per stratum, the draws used, the world's skeleton
  (experimental set, group_c, pairs, b), and the per-cell rows needed for rule (5).
- The Oracle then checks each layout's admissibility and Step-1 count support, and recomputes the swap weights from
  admissibility, rule (5), NC1, R and N saved. Pass: 0 mismatches.

## (c) Wording (in any case)

- "The D5 simulation results are evidence of robustness relative to the implemented swap sampler, whose law is not the
  uniform law of Theorem 2; they are not a test of Theorem 2. On the four smaller restricted-design configurations, where
  exact uniform sampling is feasible, the post hoc rerun under the exact law gave [Y6b result]."
- If Y6b-partial STOPs or is not completed, the second sentence is omitted.

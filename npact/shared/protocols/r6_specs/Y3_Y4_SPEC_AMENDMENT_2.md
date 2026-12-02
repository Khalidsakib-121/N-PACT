# Y3/Y4 spec amendment 2 (Oracle, R6): three code readings made explicit

Oracle, 2026-11-14 (UTC). **Self-contained.** It amends Y4_SPEC_FILLED_v1 (c258fefe; with amendment 1 c906abb7) §3 and §5,
and Y3_SPEC_FILLED_v1 (4dd97373) (c). Neither file is edited. Readings relayed by the Developer from Evaluation's runners,
2026-11-14 ~20:15Z. No result had been seen.

**1. Y4 L2: the count in a small stratum (fills a gap; confirms Evaluation's reading).**
- Under L2 the count of each (stratum × {TRAIN, CAL}) is:
  - TRAIN: ⌊n_T,s/2⌋;
  - CAL: max(⌊n_C,s/2⌋, 9) if n_C,s ≥ 10; max(⌊n_C,s/2⌋, 4) if 5 ≤ n_C,s ≤ 9; ⌊n_C,s/2⌋ if n_C,s ≤ 4.
- "Infeasible by design" applies to the UNIT, not to a stratum. An L2 unit is feasible at ε = 0.10 iff some stratum has
  n_C,s ≥ 10, and at ε = 0.20 iff some stratum has n_C,s ≥ 5.
- Validity is unaffected: every count is fixed from n only, and Theorem 1 holds for any fixed counts. A small stratum's
  groups have k + 1 < 1/ε, so they enter the pooled sum and cannot be certified alone.

**2. Y4 wall rule (confirms Evaluation's reading, with one condition).**
- At the 8 h wall no new unit starts. A unit still running at the wall is stopped and reported "not run (budget)".
- **Condition:** its partial draws are stored, flagged and never summarized. No R̄, interval, PASS/FAIL, non-empty share or
  NC result is computed or printed for a partial unit; only the number of completed draws is reported.
- The fixed order stays. If throughput is slower (Developer: about 1/3 of Day-0), fewer units complete, and that is
  reported as such.

**3. Y3c streams (confirms that Evaluation's derivation realizes the spec's identity).**
- The spec asks for streams unique per (config, n_clusters_B, rep), disjoint from every R5 world.
- Evaluation sets v3gen_v12b.NS = v3gen.NS = 'R6|Y3c', asserted per task. Every generator stream is then derived as
  sha256('R6|Y3c|1.2b|cfg|<truth_key>|<rep>|<year>|<stream>'), where truth_key hashes the config including n_clusters_B. The
  B cluster geometry uses the tag 'R6|Y3c|Bclusters|<mine>|<n_clusters_B>'.
- This gives uniqueness per (config, size, rep) and disjointness from the 'V3'/'V4' namespaces, which is what the spec's
  tag `R6|Y3c|<config>|<n_clusters_B>|<rep>` was meant to fix. The literal string differs; the identity property holds and
  is accepted.
- The per-task namespace assert is required.

# Freeze log (EVID)

- 2026-12-02T18:00:01Z EVID_SPEC.md sha256 388dfb819f8bbe0bf366614e9167041f1b2e80fc0c7386691bbcece7d83f0df2. Frozen before any savings value was computed or read by group (no Task 2 script existed at this time).

- 2026-12-02T18:12:41Z (entry written after the runs; file times on disk show the order). The specification is unchanged: sha256 388dfb819f8bbe0bf366614e9167041f1b2e80fc0c7386691bbcece7d83f0df2. Scripts and outputs:
  - evid_budget.py 0535bdec7ba260d7bd582a9092fa01d367ca8f06438f832d5f34c863dcd13eb0
  - EVID_WORLDS.csv.gz 82f32fe58f039225c9cb742492a3cce1de96e1fac794e5c51368040ce184b83f
  - EVID_BUDGET.json 114735ba227d11abac473feca2b89b10ca24f01e1bd0491b8a72169aa7bec384
  - EVID_BUDGET_GROUPS.csv 2fa403e5aafe77f3100eb2d5f199060c148dac2292d378f87010aa58efb8f991
  - EVID_BUDGET_CONFIGS.csv 7a3d07e1a0e3bdf0fe714b61d49e253261963fd70095c5e3f758187f50c32fd9
  - evid_check.py 9adfaeae1d69a236433ff3a3a161fd2b0cc21eb6373d56c77760ce5cd8fbf475
  - EVID_CHECK.json 6d893090a5f4b833f27f5c89ac00deb3db61c7c45343f60e0f1f9f202a509506
  - t1_probe.py cbf28623cebb059d4f6d31b3df6d1881de98db41df4be04186b774da0b40bdde
  - T1_PROBE.json e06e9c1df941cf74c2178ac289e57e0895e32ea5df0d80a15395bdd5a591737f
  - t1_classify.py bbdfe9d1693f577de58d9ddecd5df7ce0e1178c9f58df3df57f1e052b8039bc5
  - T1_COVERAGE.csv 2906af1d280d0dca6c387f30625c6e32a7d430b26ea8e8fbcc12d7b3e87a8ad4
  - T1_COVERAGE_GEN2.csv cb8160940d9d1bd6005e8cb48c09bf9c571b21403cf80a90c1acb09cb91b91c7
  - T1_COVERAGE.json d77c1f44ce8604f2303ad0f5e4f4b35eed5a34f807ffb3a88b50f003d552d17d
  Task 1 (theorem coverage) is a classification from code and had no frozen specification.
- 2026-12-02T18:24:13Z Task 1 addition after the first report: Y2 factorial classified; T1_COVERAGE.csv unchanged. New hashes (replace the ones above):
  - t1_classify.py 1c2e71b27b75797451453ef4ca75d3311dd393274f71538b04381e3b5893e20d
  - T1_COVERAGE.json 7d1f208bcec10325f43d1d9b7bffba1f2bf5457a0cdde2acf45faccea39e231e
- 2026-12-02T18:55:00Z EVID_SPEC_T4.md sha256 12d67d4240c9517e84916ede51e0d09b020012a08ab621cdfcc495c4c83e06dd. Frozen before any Task 4 computation. At this time only t4_validate.py existed (rules (3) and (4); not yet run; no gated rule in it), sha256 6e717da8bb3293e4dba860237ad12e1dda991a6dda1a5927a6d6190bf513bf02.
- 2026-12-02T19:16:31Z t4_validate.py run complete (script sha256 6e717da8bb3293e4dba860237ad12e1dda991a6dda1a5927a6d6190bf513bf02); T4_VALIDATION.json sha256 eb6e9f80dcd92a68ffa02f0dec398b85cb768305d17f9fbb8b2b7c089b9b3efc. The gated stage has not started; no gated rule has been computed. It waits for the coordinator's decision on V4 (spec Section 5).
- 2026-12-02T19:18:08Z RELAXED VALIDATION CONDITION (Task 4). Decision of the coordinating agent, not of the author. The original condition was that rules (3) and (4) reproduce the stored arms' decisions cell by cell before any gated result is read. No per-cell decision or threshold of rule (4) was ever stored, so for rule (4) this is replaced by V4 (cell-by-cell comparison with the frozen function on verified inputs) plus the stored aggregates. Rule (3) was compared cell by cell with the stored thresholds. Results of T4_VALIDATION.json: 3,000 worlds, 6,000 world-level pairs, 420,000 cell rows, 84,000 aggregate comparisons, 0 mismatches in every check. The specification EVID_SPEC_T4.md (12d67d42...) is unchanged: one gate, k >= ceil(1/eps) - 1; same groups. At this time no gated code existed and no gated result had been computed.
- 2026-12-02T19:18:19Z evid_gate.py written after the decision above, sha256 2b979c342b6da32eec34ed88a4baacf226ba9e30541b9e1fe3111544bc6c8d3b; first run starts now.
- 2026-12-02T19:21:34Z Task 4 gated stage complete (entry written after the runs). EVID_SPEC_T4.md unchanged: 12d67d4240c9517e84916ede51e0d09b020012a08ab621cdfcc495c4c83e06dd. One run of evid_gate.py gave the reported results; no gate or group was changed. Files:
  - evid_gate.py 2b979c342b6da32eec34ed88a4baacf226ba9e30541b9e1fe3111544bc6c8d3b
  - EVID_T4_WORLDS.csv.gz a06c0ef4ac88487bfbadc2e0106c9b79dada517ae857b805a2c5f1dca0320b4d
  - EVID_T4.json b0a6bdda4ebb099fb77a40796a149c13818762f4368a6c394c0a5beb456f24e7
  - EVID_T4_GROUPS.csv 17816acd5913ad7eda89eeac09604ccba34fd66db2ef98c0450c2f5d5e8e9b0d
  - EVID_T4_CONFIGS.csv c7cedc34ecb6dc12a664e3758f1f2e5f2de9d8af43faeaf75f69a02edf9b05ed
  - evid_gate_check.py 2e52bcb0588cf047364fbf1ecc04d3d915abddefcf5316770d3553f186d5b0df
  - EVID_T4_CHECK.json 466e4b3da0015f63a5d4ce38988c242b2229deb2a4357dac870ef7fe1c209a00
  EVID_T4.json also holds three descriptive shares (worlds with recommended cells, worlds where the gate keeps eligible cells, worlds where it keeps some but not all groups) and worlds-more/less counts that the specification does not list.

## Editorial clarification (2026-12-07)

The attribution of the decision to relax the Task 4 validation condition in the original freeze log requires clarification. The authors report that they carried out the research and computational verification themselves. The specific decision-maker and the authors' approval of the revised validation condition remain to be confirmed against the contemporaneous records. This note does not alter the original chronology, validation conditions, numerical results, or recorded checksums.

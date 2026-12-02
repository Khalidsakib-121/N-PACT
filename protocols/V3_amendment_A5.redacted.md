# V3 amendment A5: comparator and transport rulings. Logged BEFORE any endpoint is computed.
- **A5.1 Transport demo (R16).** The design-stable core of sec1west 2019 is empty (0/29). R16 therefore uses its R1 region (29 F2 cells), labelled "R1 region; design-stable core empty; development data previously analysed in v2". It is reported as a demonstration only.
- **A5.2 P7 (the v2 M6 per-dose sets) is DROPPED from v3.**
  - Reason: M6 is defined through the v2 PROJ spatial reference law (deployable Schur law, KMB blocks, nuisance pools). Applying it to randomized-cell worlds would mean reimplementing a different method.
  - <redacted: one sentence on the citation of an earlier manuscript version>
- **A5.3 P9 in simulation (DEV-P9-S1).** 300 trees and no CV tuning grid, for cost: the full spec takes minutes per world across 192,500 worlds. On REAL data, P9 is exactly as specified.
- **A5.4 Literature's comparator specifications.** DEV-P9-1..8, DEV-P14-1 and CPL-sel-power, in 07_literature/V3_COMPARATOR_ALGOS.md (sha f1d91733b8a41850…), are adopted as written.
- **A5.5 P9-full** is already logged (A4.4) and IS implemented, as a secondary arm on real data and in the simulation (with the A5.3 settings).

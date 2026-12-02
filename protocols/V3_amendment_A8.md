# V3 amendment A8: learner leaf size. Logged BEFORE launch; no endpoint has been computed.
## The finding
The pre-launch mechanics check was simulation-only, with no endpoint. The protocol's learner leaves min_samples_leaf at the library default of 20. In the simulation the in-field TRAIN split has only about 18–34 clusters, so the trees cannot split. The fitted quantiles are then constant in both rate and U, and V3 defers everything for a MECHANICAL reason (the CRC correctly detects the failures).
This is a defect in the specification, found before any result. It is disclosed.

## A8.1 Rule
- min_samples_leaf = 5 for all three quantile learners (0.1, 0.5, 0.9), EVERYWHERE: simulation and real data, one rule. This matches grf's min.node.size 5 and the P9 specification.
- All other learner settings are unchanged.
- Every comparator that uses the shared learner (P1, P3–P6, P8, P13, P14) inherits it.
- The original setting is reported in one sentence as "degenerate at the in-field training sizes".

# PROJ v3 shared generator: specification (Oracle; V3 protocol §3 S; amendments V3-A1, V3-A1c)

> **V3-A1c (GEN_VERSION 1.1): agronomic realism of the standard rate.**
> - **Optimum dispersion.** The site-specific optimum a* is calibrated at the DESIGN-CELL level. The sd of the experimental cells' mean a* is `astar_cv`·`astar0` (default CV 0.30 across cells), and `astar_within_cv` = 0.10 adds variation inside a cell. The resulting cell-level EONR CV (cost ratio 0.004 t/kg) is 0.24–0.27 in every geometry.
> - **Standard rate (`astd_mode`).**
>   - Default `quantile`: a_std is the atom nearest the `astd_quantile` = 0.8 quantile of the experimental cells' mean a*, so the farmer's uniform rate sits above the optimum in low-response cells. Realized: a_std = 160 kg/ha, at about the 74th–82nd percentile of cell a*.
>   - `median` (grid knob K11, no-room): a_std is the atom nearest the median a*.
>   - `file`: the old behaviour.
> - **Room diagnostic** (`tests/calib_diag.py`): the share of experimental cells in which some lower atom loses less than 5% of the median yield. It is 0.89–1.00 under the default and 0.33–0.48 under K11.
>   - K11 is not zero, because the quadratic plateau is flat near a*: a 5% loss needs a deficit of about 32% of a*.
> - **D5 count law.** It is the D3 rule CONDITIONED on the counts admitting an admissible layout. Counts are redrawn when the annealer finds none, up to 50 draws, and `info.d5_count_redraws` records the redraws. Swaps preserve counts, so the exact v3_06 weights are unaffected.
> - **Literature check pending.** The defaults `astar_cv` = 0.30 and `astd_quantile` = 0.8 await Literature's values for the within-field EONR CV and the farmer rate's position. If Literature's values differ, they change by amendment before any run.

**Module:** `shared/fixtures/v3_generator/`
- `v3gen.py`: the generator.
- `make_grid.py` → `CONFIG_GRID.json`: the frozen grid.
- `tests/`: unit tests, a toy-field writer and a grid smoke test.
- **Dependencies:** numpy and scipy only. **Generator version:** `GEN_VERSION = "1.0"`.

**Data inputs (DATA ONLY; no code from any other workspace):**
- `mdb_graphs/`: the five MineDoseBench 180 m queen graphs (`MDB_GRAPHS_META.json`).
- `fields/`: four development field-years exported by Evaluation (`FIELDS_META.json`): sec1west_2016, sec35middle_2018, sec1west_2019, sec1east_2017.
  - **Included:** cell centroids, pass id and order, region label, experimental flag, base rate, terrain and pre-application NDVI covariates, rook adjacency.
  - **Excluded:** yield, as-applied rate, any outcome.

## 1. API
```python
import sys; sys.path.insert(0, r"<repo>/shared/fixtures")
from v3_generator import Config, generate, oracle_policy
w = generate(Config(geometry="A-field:sec1west_2016", design="D3"), rep=0, year=0)
```

**Cost.** Single-threaded, one world takes 0.1–4 s; D5 is the slowest because of its MCMC. When running many worker processes, set `OMP_NUM_THREADS = MKL_NUM_THREADS = OPENBLAS_NUM_THREADS = 1`. With 8 processes and default BLAS threading, the dense CAR factorizations of geometry B oversubscribe the cores (up to about 100 s per world in the smoke test).

**Freeze rule.** Any change to `v3gen.py` after the V3-A1 freeze requires a logged amendment and a `GEN_VERSION` bump. The version enters every seed, so changed code can never silently reuse the frozen streams.

**Inputs.** `rep` is the replication. `year` selects the year-specific response and noise; the field is the same across years.

**World fields.** All truth is exposed:

| field | meaning |
|---|---|
| `rates` | rate atoms (kg N/ha); default (0, 40, 80, 120, 160, 200) |
| `xy`, `cluster` | unit coordinates (m) and design cluster (randomization unit) of each unit |
| `group_c` | design strata (D2/D3/D5 and analysis) or prescription zones (D4), per cluster |
| `experimental`, `base_rate_index` | randomized clusters; standard rate a_std (non-experimental clusters are fixed at a_std) |
| `U`, `U_names` | observed pre-treatment covariates per unit (A-field: the exported `cov_*`; synthetic: elev, slope, ec, prev_ndvi) |
| `interior` | unit at least `buffer_cells` from a cluster boundary (all True for A-field, where unit = cell) |
| `train_c` | 30% of the EXPERIMENTAL clusters form TRAIN (protocol §1); the other experimental clusters are CAL |
| `P`, `astar` | true plateau (t/ha) and true optimum rate per unit |
| `Y_po[i, k]` | potential outcome of unit i under rate k with a field-wide constant assignment. This is the exact per-unit table when interference, lag and delivery noise are off. |
| `outcome_fn(A)` | exact outcomes for ANY cluster assignment `A` (rate indices), all knobs active. Use it for counterfactuals under interference. |
| `A`, `Y` | realized assignment and observed outcomes (`Y = outcome_fn(A)`) |
| `pi` | TRUE marginal design probabilities (cluster × rate). D5: count-design marginals unless `generate(..., d5_pi_draws>0)` gives Monte Carlo estimates. |
| `pi_analyst` | probabilities given to the analyst (= `pi`, or the wrong-π branch) |
| `admissible(A)` | exact indicator of positive design probability (needed for the exact T1/A3 weights) |
| `d_star(tau)` | smallest rate index with `Y_po ≥ tau` (len(rates) if none); `oracle_policy(w, tau)` is the same |
| `eonr_index(cost_ratio)` | argmax_k Y_po − cost_ratio · rate (yield outcome) |
| `info` | design details (counts, zones, D5 acceptance), `config_key`, `gen_version`, `candidate_rate_index` |

## 2. Geometries
- **A-synth:** a 360 × 810 m field; 30 m passes × 90 m segments, giving 108 plots (clusters); 10 m units (2,916). The driving direction is +y.
- **A-field:\<fy\>:** the real development-field layouts.
  - **Units and clusters:** one unit per reconstructed design cell.
  - **Base cells:** `is_experimental = 0` cells are fixed at the field's base rate, mapped to the nearest atom.
  - **Pass order:** along-pass edges define the D5 constraint and the lag order.
  - **Strata:** file zones are used as strata only if they split the EXPERIMENTAL cells into ≥ 2 groups. The exported labels separate only the randomized region from base blocks, so strata are computed (below).
- **B:\<mine\>:** a MineDoseBench graph (units = 180 m nodes).
  - **Clusters:** 60 design clusters by deterministic k-means on node coordinates. Seeded by (mine, number of clusters) only, so the clusters are a fixed geometry.
  - **D5:** the constraint runs along a serpentine route over cluster centroids, the applicator-route analogue. A constraint over all adjacent cluster pairs is infeasible with balanced counts on these graphs.
- **Computed strata (A-synth, B, A-field):** terciles of a cluster's mean standardized productivity proxy, × 2 zones (west/east halves of x). D4 uses the terciles alone, as prescription zones.

## 3. Response, noise and knobs
**Heterogeneity driver.** `het = √(1−f)·prod + √f·(√0.7·latent + √0.3·year_latent)`, with f = `frac_unexplained` = 0.4.
- `prod` is the standardized observed productivity proxy: the mean of the standardized covariates (A-field), or a combination of elev and ec (synthetic).
- `latent` is field-fixed and **not in U**; `year_latent` is year-specific.

**Plateau and optimum.** `P = year_factor·(6 + 1·het)` t/ha, with P ≥ 0.5. `a* = clip(130 + shift + 30·(−0.5·het + 0.5·slope), 30, 230)`. `b = 0.5·P/a*²`.

**Families (`family`):**
- `qp`: P − b(a* − min(a, a*))²;
- `lp`: linear-plateau;
- `mitscherlich`: P(1 − 0.5·e^{−ln10·a/a*});
- `qp_decline`: qp with −2e-5·(a − a*)₊².

**Noise.** `sd(a)·(√κ_s·ε_shared + √(1−κ_s)·ε_rate(a))`, with σ0 = 0.35 and nugget share 0.3.
- **Dependence (`dependence`):**
  - A: iid / Matérn(ν = 1.5) range 100 m / 300 m, via random Fourier features at arbitrary points;
  - B: CAR on the graph with ρ = 0 / 0.4 / 0.8.
- **`hetero`:** none; dose (×(1 + a/200)); plateau (×P/6).
- **Shared noise:** `shared_noise` = κ_s = 1 by default (rank invariance holds). Lower it to test T3.

**Assignment-level knobs.** These act through `outcome_fn` and leave `Y_po` as the constant-assignment table:
- **Interference (`spill_m`, `spill_w`):** a unit's effective rate is (1 − w)·own + w·mean(neighbours in other clusters), with w = 0.3·max(0, 1 − d/spill_m).
  - A-synth: d = distance to the plot edge.
  - A-field: each cell is a cluster, so every cell receives w = 0.3 from its neighbouring cells.
  - B: hop distance × 180 m.
- **Lag (`lag_m`):** exponential carry-over along the pass.
- **Delivery noise (`deliv_cv`).**

**Other knobs:**
- **Outcome:** `outcome = ndvi` applies a saturating NDVI transform plus noise.
- **Year shift:** `year_factor`, `year_astar_shift`.
- **Wrong π (`pi_analyst = pooled`):** the analyst's π ignores the strata and zones, using pooled experimental frequencies.
- **Binary candidate set:** `candidate_offsets = (0, −1)` reproduces the real-data binary candidate set, {a_std, one step lower}. It restricts the policy candidates only; the design is unchanged.

## 4. Designs
All designs randomize the experimental clusters only.

| | design | assignment | true π | admissible(A) |
|---|---|---|---|---|
| D1 | Bernoulli | i.i.d. over rates, p = `d1_pi` (uniform) | p | non-experimental at a_std |
| D2 | complete (field-wide) | balanced counts (floor(n/R) per rate; remainder to a uniformly random subset of rates), uniform permutation | 1/R | counts form a balanced vector |
| D3 | stratified, random count allocation | the D2 rule within each stratum | 1/R | balanced vector in every stratum |
| D4 | prescription mode with check cells | zone z gets its prescription rate (`d4_zone_rate_index`, zones by productivity rank); a SRSWOR of `d4_check_frac` = 25% of the zone's clusters are check cells with balanced random rates | (1−f) at the zone rate + f/R spread | implied check counts balanced in every zone |
| D5 | rate-jump restricted | D3 counts; \|rate-index jump\| ≤ 2 between consecutive clusters on a pass (A) or route (B), optionally no equal neighbours; uniform Metropolis over within-stratum transpositions (200 sweeps) from an annealed admissible start | count marginals (MC via `d5_pi_draws`) | counts and layout |

**D4 as a randomization law.** Given the per-zone rate counts, all D4 assignments are equiprobable. D4 is therefore a stratified complete randomization with skewed counts, and Theorem 1 / Cor. (D2) of `03_oracle/v3/math/v3_01` apply.

**D5 sampler caveat.** The chain is uniform on the class reachable from the start by admissible within-stratum transpositions. Irreducibility on the full admissible set is not proved. Exact T1 weights use `admissible()` only, and the weight-error statement for simulated marginals is in v3 math.

## 5. Seeds (namespace "V3", no hidden common random numbers)
- **Field streams:** `geometry` and `covariates` are keyed by (field key, rep), where the field key covers geometry, layout, covariate-field and stratum parameters. A field is therefore the same across designs, knobs and years for a given rep, as a real field would be.
- **All other streams:** `response`, `noise`, `design`, `split` and `delivery` are keyed by (full config key, rep, year, stream). They are independent across configurations, years and streams.
- **Hash:** SHA-256 of `"V3|<version>|<tag>"`, giving a 128-bit SeedSequence.

## 6. Frozen grid (`CONFIG_GRID.json`)
- **Geometries (7):**
  - A-synth;
  - B:B0CF and B:6D7C;
  - A-field: sec1west_2016, sec35middle_2018, sec1west_2019 and sec1east_2017.
- **Designs (5):** D1–D5.
- **Knob settings (11), one at a time around the base:**
  - K0 base;
  - K1 dependence iid; K2 dependence high;
  - K3 dose heteroscedasticity;
  - K4 linear-plateau; K5 Mitscherlich; K6 QP with decline;
  - K7 interference (15 m for A; 270 m for B);
  - K8 year shift (factor 0.85, a* + 20, evaluated in year 1; TRAIN/CAL on year 0 of the K0 config of the same geometry and design);
  - K9 wrong π;
  - K10 binary candidate set;
  - K11 no-room: a_std at the median optimum (V3-A1c).
- **Size and replication:** 420 configurations (7 geometries × 5 designs × 12 knob settings); R ≥ 500 per configuration.
- **Gate:** every entry is smoke-tested at rep 0 (`tests/smoke_grid.py`).

## 7. Validation (`tests/test_v3gen.py`)
The tests check:
- determinism and stream independence (same field across knobs and years);
- all five designs admit their own assignment, and π rows sum to 1;
- D2 counts are balanced;
- observed outcomes equal the table without knobs;
- the QP table is monotone in rate under shared noise;
- `d_star` is correct;
- interference changes the realized outcomes;
- the wrong-π branch works;
- geometry B loads.

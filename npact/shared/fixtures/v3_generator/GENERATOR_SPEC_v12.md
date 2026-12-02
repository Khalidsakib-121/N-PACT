# Generator v1.2 — specification (Oracle, round R4). Not yet calibrated and not yet run for endpoints.

Code: `v3gen_v12.py`, which imports `v3gen.py` v1.1 (3abf9512) unchanged. Tests: `tests/test_v12_pairing.py`.

## Why
In v1.1 the truth is built from the analyst's covariates:
- A-field: `prod = mean(standardized U_obs)` at v3gen.py:519, which includes the Sentinel-2 columns, and `slope_like` is a U column;
- A-synth: U contains the truth fields themselves.

A simulated satellite gain is therefore circular by construction. v1.1 stays frozen, and the paper's results remain v1.1 results.

## Truth (all geometries)
| Quantity | v1.2 | v1.1 |
|---|---|---|
| productivity driver | `L_prod`, a standardized latent Matérn(1.5) field (stream `latent`, field-fixed) | mean of observed U (A-field) / mixture of U fields (A-synth) |
| response driver | `L_resp`, a latent field orthogonalized to `L_prod` | a terrain U column |
| unexplained share | `frac_unexplained`, same form: `het = prod·√(1−fu) + (√.7·latent + √.3·yl)·√fu` | same |
| P, a\*, b, a_std, noise, D1–D5, knobs K0–K13 | v1.1 code path, unchanged | — |

Strata in D3/D4/D5 use terciles of `L_prod` (the v1.1 rule applied to the latent productivity).

## Analyst covariates: noisy proxies
There are three families: T (terrain), P (prior-season EO) and S (pre-application Sentinel-2). Each has `n_f` columns.

Each column is built as `Z_fj = ρ_f·sig_f + √(1−ρ_f²)·η_fj`, where:
- `sig_f = std(cos φ_f·L_prod + sin φ_f·L_resp)`;
- `η_fj` is an independent Matérn field with range `proxy_range_f`, orthogonalized in-sample to (1, L_prod, L_resp) and standardized.

As a result, **corr(Z_fj, sig_f) = ρ_f exactly in every world**. ρ_f = 0 makes the proxy exactly uninformative about both drivers, though it is still spatially structured. φ_f sets which driver the family mostly informs; terrain defaults toward the response driver.

**Calibration is PENDING.** The ρ_T, ρ_P, ρ_S and φ values in `Config12` are placeholders. The Developer relays the development-field estimates from Evaluation. The Oracle reads no 06_evaluation file.

**Value-of-imagery curve:** a ρ_S grid, e.g. {0, the calibrated value, a high value}.

## Pairing by construction
1. `generate(cfg, rep, year, arm)` computes the same world for every arm. `arm ∈ {T, TP, TPS, TS, none}` only selects which proxy columns become `w.U`; `w.U_full` keeps all of them.
2. Stream keys:
   - `latent` and `geometry` use (field key, rep);
   - `proxies` uses (field key, proxy key, rep);
   - `response`, `noise`, `design`, `split` and `delivery` use (`truth_key`, rep, year), where `truth_key` is the config key **without** the proxy parameters.
3. Consequently the truth, assignment, outcomes and split are byte-identical across arms, and also across any ρ/φ/n/range proxy grid.
4. Every family is always drawn, so arm-independent random draws are guaranteed.

## Tests (`tests/test_v12_pairing.py`, all PASS)
- **Arms identical:** Y_po, A, Y, P, a\*, train_c, group_c and pi are byte-identical across the T, TP and TPS arms, for D3, D2 (high dependence) and D5, at reps 0 and 1.
- **ρ_S grid paired:** the truth is identical at ρ_S ∈ {0.4, 0, 0.8}; only the proxies change.
- **Fidelity:** the realized in-sample corr(Z, sig) equals ρ to within 1e-9 for every column. At ρ_S = 0 the S columns are exactly uncorrelated with both latent drivers.
- **Keys:** `truth_key` is unchanged by ρ_S, n_S or φ_T, and `arm` is not a config field.
- **Smoke checks** (not endpoints): A-field sec1west_2016 and sec35middle_2018, and B mine 52D9 with D5, all pair across arms and show exact fidelity.

## Not done (pending the Developer and A12)
- The calibrated ρ/φ values.
- The ARMS used by A12. The default is T vs TP vs TPS, following review item 1.
- Any simulation run.
- A v1.2 configuration grid file, to be generated from A12 once it is frozen.

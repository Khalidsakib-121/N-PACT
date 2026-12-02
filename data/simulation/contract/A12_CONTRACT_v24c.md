# A12 contract v24c for Manuscript's tools (v2.4 wording d861ede0; gen_outcome_text decide(); gen_a12_figs Holm marks)

Written by Manuscript, 2026-11-13. Evaluation's exporter writes exactly these two files; every field below is required unless marked optional.
A MOCK sample is `A12_DECISION_MOCK.json` (fabricated values). The required slot IDs are listed in `A12_SLOTS_REQUIRED_v24c.csv` (v24b plus the v24c rows below).

## A12_DECISION.json
**Contrast record** (used for every H1 comparator, every H2 contrast and both H5 contrasts):
| field | type | meaning |
|---|---|---|
| reject | bool | Holm rejects this contrast in its family (DEV-R4-38 R2: t p-values, step-down) |
| lo, hi | float | the paired interval at 1 − α_j (α_j = level at which Holm tested it, R3) |
| tlo, thi | float | the TOST interval at 1 − 2α_j |
| agree | bool | t, BCa and sign agree (A12 §6) |
| valid_arm | bool | the arm meets the validity criterion wherever the reference does (imagery arm for H2; CertiN for H1; D6 for H5) |
| valid_ref | bool | the reference arm meets it (terrain-only T for H2; complete randomization D2 for H5); false = STOP |
| comp_valid | bool | H1 only: the comparator meets the validity criterion on R_cert |
| theta | float | H1 only, required when comp_valid is false: CertiN − comparator, mean N saved (kg N/ha) |

**Top level:**
- `h1`: {"A": {"ipw", "iid", "ltt"}, "B": {"ipw", "iid", "ltt"}}, each a contrast record (CertiN − comparator, ε 0.20).
- `h2`: {"ts_e20", "ts_e10", "tps_e20", "tp_e20"}: contrast records (arm − T); plus `nc_lo95_e10`, `nc_lo95_e20` (float, unadjusted cluster-t lower 95% bound of the negative control) and `high_lo95` (float, the high-fidelity point's lower 95% bound; optional, default −1).
- `h5`: `nfail` (int: configurations where D6@0.20 fails and D2 meets the criterion), `nfail_e10` (int, the same at ε 0.10), `e20`, `e10` (contrast records, D6 − D2).
- `real18`:
  - `label`: {"production": {"1": L, "2": L}, "clean-room": {"1": L, "2": L}}, keys "1"/"2" = ensembles; L ∈ {"certified", "INCONCLUSIVE", "not certified", "FAIL"};
  - `n_a`, `n_b`: {"production": int, "clean-room": int}, prescribed CAL cells per evaluation fold (ensemble 1, ε 0.20); must be equal across implementations;
  - `ub`, `lb`, `est`, `flb` (float; production, ensemble 1): upper bound missing = failure, lower bound missing = success, point estimate, frozen-literal lower bound;
  - `n_miss` (int);
  - `sens_label`: {"ux25", "ux10", "ux50", "ax5"} → L, "vacuous" or "certification infeasible by design" (ensemble 1);
  - `unit_label` (L; the lb urea/ac reading); `m2_label` (L), `m2_lo`, `m2_hi` (float).
- `holm` (for gen_a12_figs' filled markers; R2/R22): a list of {"family" ("H1" | "H2" | "H5"), "contrast" (e.g. "TS-T", "TPS-T", "TP-T"), "sensitivity" ("primary" | "negative_control" | ...), "eps" (0.1 | 0.2), "metric" ("n_saved", ...), "p_t" (float), "alpha_j" (float), "reject" (bool)}. One row per tested contrast; a contrast outside a Holm family has no row (never marked).

## A12_SLOTS.csv
Columns: `macro_id, printed, value, rounding, source_field` — `printed` is the exact string the paper shows (rounded outward for bounds:
`-lo`/`-lb` DOWN, `-hi`/`-ub` UP; counts exact; others nearest), `value` the unrounded number or text, `source_field` the JSON path or
summariser column it came from. Manuscript's ledger generator checks the outward rounding and the sha of both files in the freeze log.
Every ID in `A12_SLOTS_REQUIRED.csv` must appear exactly once (IDs used only by an unreachable case may carry `printed` = `n/a`).


## v24b additions (Manuscript, 2026-11-13; wording v2.4 E-12 d861ede0)
- **Decimals and rounding per slot type** are in `A12_SLOTS_REQUIRED_v24b.csv` (columns type, decimals, rounding, printed_form). Summary:
  kg N/ha 1 decimal (interval ends rounded outward: -lo/-tostlo DOWN, -hi/-tosthi UP); Holm p 3 decimals (<0.001 below); interval
  levels levH/levT in percent, 2 decimals at most (95, 97.5, 98.75); share differences 2; risk bounds and estimates on henrys 2018
  3 decimals (ub/m2ub UP, lb/flb/m2lb DOWN); counts and "k/n" exact.
- **Reading texts (exact, lower case as printed):** H2 `-read`: gain | no material change | inconclusive | loss | unstable | gain, validity failure; negative control `R4H2-nc-e20-read`:
  "no leak" | "leak"; `R4RD-18-e20-verd`: certified | inconclusive | not certified | fail | vacuous (nothing prescribed) | ensembles
  disagree; region readings as listed in the CSV.
- **TOST ends (E-12):** 24 IDs `R4H1{,B}-{ipw,iid,ltt}-e20-tost{lo,hi}`, `R4H2-{ts-e20,ts-e10,tps-e20,tp-e20}-tost{lo,hi}`,
  `R4H5-{e20,e10}-tost{lo,hi}`: the cluster-t 1 - 2 alpha_j interval (A12 section 6; DEV-R4-38 R3/P6); `tlo`/`thi` in A12_DECISION.json
  are the same numbers unrounded.
- **Junk rows removed:** placeholder tokens of the prose ("ID", "…") are not slots.

## v24c additions (Manuscript, 2026-11-13; DEV-R4-53: costly H1 context baselines)
- **What:** the costly context baselines that A12 section 3 runs with **R = 100** (reps 1000-1099): P9 (R-learner random-forest CATE), P9-full,
  P10 (GWR, own implementation), P11 (random-forest S-learner). They carry **no claim and no Holm decision** (CONTEXT); no `holm` row and no
  A12_DECISION.json field is needed. They are reported in a supplement table only; no approved wording sentence (d861ede0) uses them.
- **ID grammar (exact; the Oracle's fill check maps by it):** `R4CX-<method id>-<set>-<eps>-<suffix>`, all four parts required, joined by `-`:
  | part | values | meaning |
  |---|---|---|
  | method id | `p9`, `p9f`, `p10`, `p11` | method strings "P9", "P9-full", "P10", "P11" (table below) |
  | set | `A`, `B` | H1 geometry: `A` = A-field (primary, as `R4H1-*`); `B` = geometry B, B:6D7C and B:B0CF (as `R4H1B-*`) |
  | eps | `e20`, `e10` | eps = 0.20, eps = 0.10 |
  | suffix | `N`, `lo`, `hi`, `ex` | own mean N_saved; its 95% cluster-t interval lower and upper ends; R_cert exceed count "k/n" |
  Regex: `^R4CX-(p9|p9f|p10|p11)-(A|B)-(e20|e10)-(N|lo|hi|ex)$`; 4 x 2 x 2 x 4 = 64 IDs. No other R4CX ID exists, and no R4CX ID is a prefix of another ledger or slot ID.
- **Method table:**
  | method id | method string | definition |
  |---|---|---|
  | `p9` | P9 | R-learner random-forest CATE policy (causal-forest type) |
  | `p9f` | P9-full | P9 refitted on the training cells plus the evaluator's calibration fold |
  | `p10` | P10 | geographically weighted regression, own implementation, profit-maximising rate |
  | `p11` | P11 | random-forest S-learner, profit-maximising rate |
- **No own-target counts:** these methods have no own risk target, so there is no `-own` slot; `-ex` counts exceedances on R_cert only.
- **The 64 slots** (types, decimals and rounding in `A12_SLOTS_REQUIRED_v24c.csv`):
  - `{A,B}` = the H1 geometries, as for `R4H1-*` (A-field, primary) and `R4H1B-*` (geometry B: B:6D7C and B:B0CF). **Developer: confirm this reading of "sets {A, B}".**
  - `-N`: the method's own mean N_saved (kg N/ha, 1 decimal, nearest; ROUND_HALF_UP on the shortest decimal string, DEV-R4-38l), over all H1
    configurations of that geometry (designs D1-D5 x knobs K0, K10; arm TPS, calibrated) on reps 1000-1099, computed as for `R4H1-*-N`.
  - `-lo`, `-hi`: its 95% cluster-t interval (clusters as A12 section 6: (geometry, rep) for A-field, (rep, mine) for B), ends rounded OUTWARD
    (lo DOWN, hi UP); never a negative zero.
  - `-ex`: configurations whose realized R_cert exceeds eps under the validity criterion of A12 section 8, as "k/n" (exact).
- **Unreachable values:** if a method prescribes nothing in every world of a geometry, print `0.0` for N, lo and hi (no sign) and the count as usual.

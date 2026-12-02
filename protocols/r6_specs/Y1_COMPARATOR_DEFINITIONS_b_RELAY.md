# Y1 comparator definitions, appendix b, for the Oracle clean room (definitions only)

Evaluation, R6, 2026-11-15 (UTC). This is a new file. Y1_COMPARATOR_DEFINITIONS.md (725e7748) is unchanged.

These are definitions only, written from code reading of `06_evaluation/r6/r6_y1_ungated_v3.py` (34246468) and its imports. No run
row, output or value was read, and no code text is reproduced here.

Abbreviations for the cited files:
- **Y1** = r6_y1_ungated_v3.py
- **EP** = `06_evaluation/v3/v3_a12_endpoints.py` (fab503ab)
- **SD** = `06_evaluation/v3/v3_sim_driver.py` (3e381916)
- **VA** = `06_evaluation/v3/v3_analysis.py` (71cb093e)
- **K** = `06_evaluation/v3/v3_core.py` (8d22507c)
- **X** = `06_evaluation/v3/v3_a12_export.py`, cited for the cluster convention only

## F1. The arm endpoints (Y1 arm_endpoints, l.128–140; inputs set in arms_for_world, l.143–176)

### Inputs, per world, ε and arm
- **The map:** on (bool per cell) and the recommendation d.
  - For B0r, B0m, B0r+1, B0m+1, NP, CertiN, CertiN-V3-CRC and the four ungated comparators, d is the SHARED CertiN d̂ of the frozen
    δ = 5% (asserted for the comparators, Y1 l.162).
  - For the δ arms, d = d̂_δ from the recomputed τ_δ (Y1 l.168–176).
- **CAL** = F.cal. base = a_std (see F2).
- **U** = CAL ∩ {d ≠ base} ∩ {A ≠ d}.
  - Y1 l.151 gives this for the δ = 5% arms; the δ arms use their own U_δ, l.174.
  - u₊ = |U|.
- **Failure indicators** (truth, from the simulation's constant-assignment potential outcomes Ypo = cv["Ypo"][E]; Y1 l.145, l.152,
  l.174):
  - fail_d_i = 1{Ypo_i(d_i) < τ_i};
  - fail_std_i = 1{Ypo_i(base) < τ_i}.
- **P** = on ∩ U, the cuts in U.

### Definitions

| Field | Definition |
|---|---|
| `u_plus` | \|U\| |
| `R` | \|P ∩ fail_d\| / \|U\|, or 0 if \|U\| = 0 |
| `n_cut_U` | \|P\| |
| `n_short_cut` | \|P ∩ fail_d\| |
| `n_std_short_cut` | \|P ∩ fail_std\| |
| `n_std_short_U` | \|U ∩ fail_std\|: the standard-rate shortfall on the arm's own U, whether cut or not (spec v2 §3a) |
| `n_saved_U` | EP.n_saved_cert (EP l.10–16) = (1/\|CAL\|) · Σ over CAL ∩ {A ≠ d} ∩ on of (rates[base] − rates[d_i]) |
| `nonempty_U` | \|P\| ≥ 1 |
| `nonempty_cal` | \|on ∩ CAL\| ≥ 1 (any CAL cell prescribed, observed or not) |
| `prescribed_share_cal` | mean over CAL of on, denominator \|CAL\| |
| `deferred_share_cal` | 1 − mean of on over rec = CAL ∩ {d ≠ base}; null if rec is empty |
| `pool_loss_cal` | mean over ALL CAL cells of loss_i, denominator \|CAL\|, where loss_i = on_i · fail_d_i · 1{d_i ≠ base} |
| `cc_pool_loss` | mean of the same loss_i over cc = CAL ∩ ({A = d} ∪ {d = base}), the complete cases of P13; null if cc is empty |
| `pool_exceeds_eps` | pool_loss_cal > ε (strict) |

Notes on these definitions:
- **R** is the U-endpoint, from truth.
- **n_saved_U** has the units of F.rates: the generator's rate atoms (SD l.129), the same units as CertiN's U-endpoint.
  - The denominator is n_CAL = |CAL|, NOT |U|.
  - For every arm here, on implies d ≠ base. So the summed set is P, and n_saved_U = Σ_{i∈P} (rates[base] − rates[d_i]) / |CAL|.
  - The value is NaN if |CAL| = 0.

**Answer to "truth or observed Y?":**
- The own-target pool losses use **Ypo TRUTH** (fail_d = 1{Ypo(d) < τ}), not the observed Y.
  - `pool_loss_cal` is over ALL CAL cells, with denominator |CAL|.
  - `cc_pool_loss` is over the CAL complete cases ({A = d} ∪ {d = a_std}), with denominator |cc|.
  - `pool_exceeds_eps` is the indicator of the former above ε.
- These are the TRUE values of each comparator's own target, at the map the comparator chose.
- The comparators CHOOSE λ̂ from the OBSERVED Y (F.Y), as in note 725e7748 §G1–G3. Only the endpoints use Ypo.
- The cells with d = a_std have loss 0 by the factor 1{d ≠ base}.

## F2. a_std per world, and the cand_mask encoding

### a_std
- base = int(w.base_rate_index), a property of the generated world, read in SD.build_field (SD l.130). It is the INDEX of a_std in
  F.rates, one per world.
- It is **not a column** of Y1_ARM_CELLS or of the extraction (r6_y1_extract_cr de96b879).
- **How to recover it from the relay:** s_i = −∞ ⇔ d̂_i = base (K.prescribe, K l.175–176; q10 is finite). So base = the d_rec of any
  cell whose g is "-inf".
  - This needs at least one cell per world with d̂ = a_std.
  - If a world has none, base is not identified from the relay. A per-world column (e.g. base_index) would then be needed.
  - This note does not assert that base is constant across configs.
- **rates** (the atom values in F.rates, used by n_saved_U) are likewise **not relayed**. Recomputing n_saved_U needs a per-world
  rates_r0..5, or a statement that they are fixed per config. They are a world attribute (w.rates, SD l.129).

### cand_mask (Y1 l.186)
- One string per cell row, of length R = 6, made of the characters '1' and '0'. Character k (0-based) is '1' iff atom k (the index into
  F.rates) is a candidate in the mask that K.prescribe used for this world and ε. That mask comes from K.candidate_atoms: the full
  mask, or the fallback "a_std plus π̃ ≥ 0.1"; note 725e7748 §0.
- The string is the same on every cell of a world × ε.
- Read it as TEXT. A numeric CSV parser would drop leading zeros, e.g. "011111" → 11111.

### The π used everywhere
- F.pi = w.pi_analyst[E] (SD l.130): the ANALYST's design-probability array of the world.
- It is the π in IPW-CRC, LTT, GREG and π̃ (note 725e7748), in the relay column pi_d_ipw, and in the extraction's pi_r0..5.

## F3. Cluster ids

- **For inference** (the Y1 / Y2 / Y3c / Y7 summaries; A12 §6): the cluster key is (config.split('|')[0], rep).
  - For A-field configs that is ("A-field:<field-year>", rep): the field, i.e. (geometry, rep).
  - For B configs it is ("B:<layout id>", rep), e.g. ("B:6D7C", rep): (mine, rep). The mine id is the layout id, with one mine per B
    geometry (X l.129, R7).
  - Configs that share that string and rep (different designs or knobs on the same field or mine and rep) fall into ONE cluster, and
    the cluster mean averages them (CRN).
- **The relay column `cluster_id`** in Y1_ARM_CELLS (Y1 l.188) is a different object: the CELL's cluster index E[i] inside the world.
  `cell_id` is the same number as a string. It is not the inference cluster.

# Y1 addendum: arms B0 (budget rules, MR1) and NP (CertiN without the +1, MR2(b)). SPEC DRAFT

Oracle, 2026-11-14 (UTC). **Status: DRAFT, to be merged into the filled Y1 spec (new file name) before the Developer logs
it.** Post hoc, exploratory; analysis-only arms on the same regenerated Y1 worlds (H1_cheap, both ε). No confirmatory
comparison changes.

## 1. Arms

All arms use CertiN's recommendations, margins g, targets τ and groups for the world, so U, u_+ and the groups are those of
CertiN rule (3). b = ⌊ε u_+⌋.

- **B0r, random budget rule.** Prescribe a uniformly random b-subset of U, and nothing else.
  - Seed tag `R6|Y1|B0r|<truth_key>|<rep>|<eps>`, with namespace 'R6' asserted. It is an analysis stream and touches no
    world stream.
- **B0m, margin budget rule.** Prescribe the b cells of U with the largest margins g. Ties are broken by the smallest
  sha256("R6|Y1|B0m|<cell_id>"). The rule is outcome-free and uses pre-treatment margins only.
- **NP, CertiN without the +1.** λ̂ = min{λ ∈ Λ : Σ_{s,d} (u_{s,d}/u_+) R̂_{s,d}(λ) ≤ ε}, with R̂ = 0 when k = 0 (as in the
  text). The map is applied as for rule (3).
- B0r and B0m prescribe only within U. Their maps are not deployment maps, and they are reported as reference rules.

## 2. Endpoints (per world × arm × ε; CertiN from the identity-checked rows)

- R (realized share over U).
- N saved over U: the frozen N-saved definition applied to the arm's prescribed set within U, in the same units as
  CertiN's U-endpoint.
- The shortfall share among actual cuts: #{i ∈ P∩U : Y_i(d̂_i) < τ_i} / |P∩U|, undefined if P∩U = ∅. It is reported as
  the mean over worlds with cuts and as the pooled ratio.
- The standard-rate share on the same cut cells: #{i ∈ P∩U : Y_i(a_std) < τ_i} / |P∩U|.
- Non-empty: |P∩U| ≥ 1. For B0 this happens iff u_+ ≥ 1/ε, a design fact.
- Paired differences against CertiN rule (3) per world: N saved and non-empty.

## 3. Checks

- **B0 identity (implementation check; gating):** realized R ≤ ε on EVERY world and ε, exactly (Proposition S-prop:budget
  (a)). Any breach is a defect: STOP.
- **B0 negative control, same check:** the budget b+1 must give realized R > ε on at least 1 world per ε. If it does not,
  the identity check is reported as non-discriminating.
- **NP (MR2(b)), discriminating:**
  - NP is "breaching" in a configuration iff the lower end of the 95% interval of its MC mean R exceeds ε. This uses the
    Y1 interval method (cluster t interval; clusters (geometry, rep) for A and (rep, mine) for B).
  - The arm is DISCRIMINATING iff it breaches in at least 1 configuration at either ε. Otherwise it is reported as
    "NON-DISCRIMINATING: the no-+1 rule did not breach on these worlds".
  - Either way, the enumeration NCs (T8 (c2), X3-CE, A1b) remain the lead validity evidence (MR2(c)).

## 4. Reporting (fixed now; every result is reported)

- **Table (per config and pooled, both ε):** CertiN, B0r, B0m, NP. Columns: P(non-empty), mean N saved over U, the shortfall
  share among cuts, the standard-rate share among the same cuts, and mean R with its 95% interval.
- **Fixed sentences, chosen by the result:**
  - If B0m's pooled mean N saved interval lies above CertiN's paired difference 0 at an ε: "a data-free budget rule saved
    more nitrogen than \MethodName{} on these worlds at $\varepsilon=\dots$".
  - If the interval lies below 0, the reverse.
  - Otherwise: "not distinguishable".
- B0 is never called "certified by the design". It is "valid by construction (Proposition S-prop:budget)".

## 5. Clean room

- For any main-text B0/NP number, I recompute B0r/B0m/NP from the relayed per-cell rows of the Y1 clean-room subset (reps
  1000–1049; U membership, g, the failure indicators at d̂ and at a_std, the cell ids, and the B0r selection seed output).
- Pass: 0 mismatches.

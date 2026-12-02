# V3 amendment A6: the recommendation rule (smoke-test finding). Logged BEFORE any endpoint and before any real outcome is used.
## The finding
The smoke test was simulation-only, with no endpoint computed. Under §1's frozen rule (d̂ = the smallest atom with q̂_0.1(u, a) ≥ τ(u) = q̂_0.5(u, a_std) − δ), the prescription is EMPTY in every world tested.
- The predictive spread q̂_0.5 − q̂_0.1 is 5–10× δ, so no atom ever qualifies.
- Deferral therefore happens inside d̂, before the CRC threshold λ can act, which makes the certification step vacuous by construction.
This is a defect in the rule, found before any result. It is disclosed.

## A6.1 Replacement rule (PRIMARY)
- **Recommendation.** d̂(u) = the smallest atom a with q̂_0.5(u, a) ≥ τ(u); otherwise a_std. τ(u) = q̂_0.5(u, a_std) − δ, with δ unchanged at 5% of the TRAIN median.
- **Confidence score.** s(u) = q̂_0.1(u, d̂(u)) − τ(u), unchanged in form.
- **Threshold.** λ ranges over the whole real line, including negative values and +∞ (defer everything). CRC (V3-A1b rule) selects λ̂. The plug-in comparator P1 corresponds to λ = −∞.
- **Condition (P)** still holds: d̂, s and τ depend only on the TRAIN model and the pre-treatment U.
- The same recommendation rule applies to every comparator that uses this template: P3–P6, P8 and P13 use their own lower band in place of q̂_0.1 in s.
- The original rule is reported in one sentence as "degenerate by construction (defers everything)".

## A6.2 Generator agronomic realism (pending Oracle; to be logged as V3-A1c BEFORE any endpoint)
- **Smoke-test truth.** In the A-field worlds, a_std ≈ a* (the true optimum), so there is no true room to reduce N.
- **Oracle's task.** Review the agronomic calibration of the generator against the literature (Literature to supply typical within-field EONR variability and farmer-rate placement for Montana dryland wheat OFPE):
  - the within-field dispersion of the site-specific optimum and plateau;
  - the placement of a_std relative to the optimum's distribution, e.g. a farmer rate at a stated upper quantile.
- Any generator change is logged as V3-A1c, with new shas, before any endpoint.
- Worlds with no room to save N are kept, as a scenario, not removed.

## A6.3 Compute subset
Evaluation proposes a pre-stated subset fitting about 6 h on 20 cores, with the primary configurations at R = 500. It is logged before launch.

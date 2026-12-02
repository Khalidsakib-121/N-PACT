# V3 amendment A0. Logged BEFORE any simulation or real-data run, and before any reserved outcome is opened.
Source: Literature's source-level prior-art verdicts (07_literature/V3_NOVELTY_GAP_MAP.md, and the follow-up verdicts on the Oracle's L-marks and on the protocol). This amendment supersedes the conflicting parts of V3_protocol.md (9a6507a3).

## A0.1 Novelty wording (§0), corrected
- **Contribution 1, re-scoped.**
  - Design-based per-dose CP for the actual OFPE designs is an application of the general weighted-CP result for arbitrary joint laws (Prinster, Stanton, Liu & Saria 2024, Thm 4.1), with the design law as f, and of Wieczorek 2023 (SRSWOR). Both are CREDITED.
  - Claimed as new and small: (i) Prop 1, stratum identification under fixed-count designs, which forces Mondrian-by-stratum exactness; (ii) the computational construction, feasibility checks without enumerating layouts, plus exact BC-MCMC replay for restricted designs; (iii) its implementation for real OFPE designs.
  - The Monte Carlo design weights are credited to Aronow & Samii 2017.
- **Contribution 2 is the PRIMARY methodological contribution.** It is design-exact policy-risk certification for multi-dose prescriptions under FIXED-COUNT designs (complete and stratified randomization) and under Bernoulli designs. Claimed as new:
  - (a) an exact finite-sample CRC under fixed-count designs, closing the O(1/n) dependence gap of the i.i.d./Bernoulli argument. The Oracle is to prove it, by conditioning on the design-invariant set or a stratum-level split. If no exact result is proved, the protocol states the approximation bound instead, and "exact" is NOT claimed.
  - (b) the reachable-dose monotone envelope for dose-moving policy families, as an extension of CRC Corollary 1 (credited).
  - (c) LTT certification with design-valid p-values: without-replacement and negatively-associated concentration (Serfling; Bardenet–Maillard; Joag-Dev & Proschan), and betting CIs (Waudby-Smith & Ramdas).
- **Contribution 3, re-worded.** Classical design-based difference/GREG estimation (Cassel–Särndal–Wretman 1976; Breidt & Opsomer 2017; = PPI, Mozer 2026) inside the LTT certification, with satellite predictions as the auxiliary.
  - NOT "design-based PPI is new". Only the combination with certification is claimed.
  - A power-tuned (PPI++/GREG-optimal) coefficient makes the variant never worse than plain HT, asymptotically.
- **Contribution 4 is unchanged:** an EO validation protocol extending Imai & Li 2023.

## A0.2 Comparators: ADDED
- **P9:** causal-forest site-specific prescription (Kakimoto, Mieno & Tanaka 2022).
- **P10:** GWR site-specific EONR (Evans et al. 2020; Trevisan et al. 2021).
- **P11:** RF/GAM EONR (de Lara et al. 2023).
- **P12:** whole-field quadratic-plateau EONR, the agronomic uniform-rate baseline. This is distinct from P2, the farmer's standard rate.
- **P13:** the i.i.d. CRC/LTT that ignores the design (cell-level i.i.d.), showing what the design correction buys.
- **P14:** the Jin & Egami 2026 conformal policy learning, on the binary "reduce vs standard" decision only.
- P9–P11 are uncertified prescriptions. They are evaluated for risk and N saved exactly like P1. Agronomic prices: a fixed corn/wheat price ratio, from the OFPE literature defaults, stated in the code before any run.

## A0.3 Technical corrections
1. The §1 CRC claim under complete randomization uses the A0.1(a) result. Until it is proved, the label is "approximate (O(1/n), bound stated)".
2. The real-data design-based target is RESTRICTED to the RANDOMIZED experimental region of each field-year. The henrys 2016 west base block, and every contiguous base block, are excluded from calibration AND from the policy-risk target population. Prescriptions are still MAPPED over the whole field, but certification claims cover only the randomized region.
3. The henrys 2016 yield-window fallback: with no decodable date field, every yield point in the file for that field-year is used, after the frozen Y1 cleaning. The NDVI outcome uses the WP9 window.
4. Before extraction, Evaluation checks Planetary Computer L2A coverage for the henrys 2016 and sec35middle 2016 tiles in the pre-application window, and logs it. If there is no L2A, the fallback is L1C TOA with the same band rule; the label is stated.

# V3-A1d: exact CRC for restricted designs (D5). Logged BEFORE any D5 endpoint.
The Oracle has PROVED v3_06_restricted_crc.tex (71650d53349dae5b…) for ANY known design law.
- **Rule.** Each unobserved-at-recommendation cluster j gets a PER-CLUSTER threshold λ̂_j = min{λ : Σ_{k∈O} w_k^(j) ℓ_k(λ) + w_j^(j) ≤ ε}. The swap weights are w_k^(j) ∝ P_D(A^(k)); under D5 that is the admissibility indicator, with the law uniform on admissible layouts given the counts. Prescribe d to j only if g_j ≥ λ̂_j.
- **Guarantee.** EXACT: E[mean over unobserved-at-recommendation clusters of ℓ_j(λ̂_j)] ≤ ε. Under fixed counts it reduces to the per-cell corollary of v3_05.
- **Verification.** Exact enumeration over 35 D5 designs: 0 violations, max E/ε = 0.13 (valid, but conservative). Plain v3_05 applied to D5 gives 1 violation (E/ε = 1.25), which confirms that its D5 arm must stay labelled "not certified".
- **Binding.**
  - The D5 CERTIFIED arm uses the v3_06 per-cluster rule, with admissibility from the generator.
  - The v3_05 rule on D5 stays an EMPIRICAL arm.
  - The certificate is relative to the STATED law (uniform on admissible layouts given the counts). The generator's sampler targets that law on its reachable class, and irreducibility is not proved; this is stated.
  - Heavy deferral in D5 is reported as such.

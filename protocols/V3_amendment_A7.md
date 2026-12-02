# V3 amendment A7: simulation subset (A6.3) and A4.3 applicability. Logged BEFORE launch; no endpoint has been computed.
Grid: V3-A1c, CONFIG_GRID.json 72372dcc…, 420 configurations. Generator v1.1.

**Stage 1**, the cheap set (the V3 family, P1–P6, P8, P12, P13, P14), on ALL 420 configurations:
- PRIMARY K0 and K10 at R = 500 (reps 0–499): 70 configurations, 35,000 worlds;
- knob configurations K1–K9 and K11 at R = 200 (reps 0–199): 350 configurations, 70,000 worlds.

**Stage 2**, the costly comparators (P9, P9-full, P10, P11) plus the V3 family for pairing:
- PRIMARY K0 and K10 only, at R = 100 (reps 0–99): 70 configurations, 7,000 worlds;
- these are the same worlds as stage-1 reps 0–99 (identical seeds), paired by (config, rep).

**Execution:**
- 16 worker processes (16 physical cores), one BLAS/OMP thread each.
- Resumable by (config, rep).
- The driver refuses to run unless the generator and grid shas equal the logged V3-A1c values.

**Endpoints:** the pre-specified ones (protocol §4, A1b item 3, A2, A6).
- Primary claims use stage 1 for validity and N saved.
- The comparisons with P9–P11 use stage 2's paired worlds; their R = 100 is stated.

**A4.3** (D5 Monte Carlo variability) is NOT APPLICABLE to the v3 analysis, which has no Monte Carlo component:
- the certified D5 arm uses exact admissibility weights;
- the empirical and IPW arms use count marginals.
The only MCMC is the generator's own D5 design sampler, whose seeds are part of the frozen world definition.

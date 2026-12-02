# v3 frozen rules: design-cell reconstruction, finer interior rule, pre-treatment covariates (Evaluation)
Written 2026-11-11, BEFORE any cell-scale or covariate computation. The sha256 of this file is recorded in the outputs. All
rules use DOSE and GEOMETRY only (cells) or PRE-APPLICATION imagery / terrain / non-reserved previous-crop yield (covariates).
No outcome of sec35middle 2016, henrys 2016, henrys 2018 or sec1east 2019 is read.

## A. Design-cell reconstruction (all 9 OFPEDATA dose field-years)
1. Label raster: identical to `runs/WP9/staging_copy/scripts/wp9_units.py` (10 m, EPSG:32612; design rate = TargetRate
   where recorded, else as-applied snapped to the field-year atoms within max(1, 12%); pixel atom by >= 60% weighted vote;
   one-pass 3x3 majority fill). Atom sets as in `v3/v3_design_recon.py` FY.
2. Pass frame: bearing theta, along-pass and across-pass coordinates exactly as wp9_units.build (meta pass_bearing_deg).
3. Lattice: rectangles of L_cell (along) x W_cell (across), with L_cell and W_cell = the field-year's wp9_units meta values
   (median along/across extents of non-base components). Phase (a, c) chosen from {0, .2, .4, .6, .8} x (L, W) to MAXIMISE
   the mean majority-atom purity of covered cells (a dose-only criterion; 25 candidates).
4. A cell is VALID if covered fraction >= 0.5, its centroid lies >= 30 m from the covered-footprint edge (headland rule),
   and purity (majority-atom share of atom-labelled pixels) >= 0.6. Cell atom = majority atom. Non-valid cells are counted
   (mixed / edge / sparse) and excluded from tests.
5. Layout tests: same-atom join count among valid cells, rook (along/across neighbours) and queen lattice adjacency;
   5000 uniform label permutations among valid cells (complete randomization over the frame); all valid cells and the
   non-base valid cells; two-sided p.

## B. Finer cell-interior rule (geometry only; chosen before counts are seen)
- F1 (PRIMARY): a valid cell is KEPT if it contains >= 2 pixels that carry the cell's atom AND are interior to the cell's
  atom mask (3x3 erosion of cell-mask AND atom-mask).
- F2 (sensitivity): a valid cell is KEPT if the 10 m pixel containing the cell centroid carries the cell's atom.
- Units per cell: number of wp9_units units (v3_design_recon run) whose centroid falls inside the cell (sec35middle 2016,
  henrys 2016 and all others).
- Design probability (conditional complete-randomization reading, single stratum): pi(r) = n_r / N over KEPT cells.

## C. Power sketch (design parameters only)
- Cell-level conformal / IPW risk certification needs n >= 1 / (pi_min * eps) - 1 calibration cells; report for
  eps in {0.1, 0.2} with pi_min = min_r n_r / N over KEPT cells (F1), and per-atom feasibility n_r >= 1 / eps - 1.

## D. Pre-treatment EO covariates (all 9 field-years; per valid cell, F1 and all)
1. Sentinel-2 L2A, Microsoft Planetary Computer `sentinel-2-l2a`, items intersecting the field footprint bbox.
   Window: 1 March of the trial year to the day BEFORE the N application: 2016-04-20 (sec1west, sec35middle 2016),
   2017-04-17 (sec1east 2017), 2018-04-16 (sec35middle 2018), 2019-04-15 (sec1west, sec1east 2019), 2019-05-04 (millview
   2019 seeding); henrys 2016 and 2018 have no application date in the file -> window ends 2016-04-15 / 2018-04-15
   (the earliest FarmerB application minus one day, conservative).
   Valid pixel: SCL in {4, 5, 6, 7}, B04 > 0, B08 > 0; BOA offset -1000 for processing baseline >= 04.00.
   Covariates: (i) per-pixel MEDIAN NDVI over all valid observations in the window; (ii) per-pixel LATEST valid NDVI
   (latest date in the window); n_valid observations per pixel. Cell value = median over the cell's pixels.
2. Terrain: Copernicus DEM GLO-30 COG (AWS copernicus-dem-30m), the 1-degree tile containing the field centroid;
   elevation bilinear to 10 m; slope and aspect from central differences on a 30 m grid; northness = cos(aspect),
   eastness = sin(aspect). Cell value = median.
3. Previous-crop yield (NON-reserved layers only): sec1west 2016 <- sec1west 2014 file; sec1east 2017 <- sec1east 2015;
   sec1east 2019 <- sec1east 2017; sec1west 2019 <- 2016-dated records of the sec1west 2016 yield file; millview 2019 <-
   millview 2017 oats. NOT used: sec35middle 2016 (2014 part entangled in the reserved file), henrys 2016 (absent),
   sec35middle 2018 and henrys 2018 (the previous layer is a reserved outcome). Cleaning: positive values below the
   99.5th percentile of the file; cell value = median of points in the cell; n points recorded.
4. Outputs to `v3/runs/covariates/`, with a manifest of STAC item ids, URLs, and this file's sha256.

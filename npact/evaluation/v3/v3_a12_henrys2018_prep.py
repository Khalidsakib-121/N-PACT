"""R4 task (G): henrys 2018 OUTCOME-BLIND preparation. The 2018 yield file (FarmerI_YL18_YLD_2018_henrys.zip) is NEVER opened.
Inputs: the as-applied N file FarmerI_henrys_2018_AA_N.zip (dose, not an outcome), the v3 design-cell products (V3_CELLS,
cellid raster, V3_RANDOMIZED_REGION), COV_henrys_2018 (rule-D terrain), and the R11 Landsat pipeline (data download only).
Steps (each logged; outputs in runs/a12/henrys2018_prep/):
  unit        rate-unit evidence (internal stats + the OFPEDATA documentation quotes recorded in UNIT_EVIDENCE.json)
  unsnapped   characterise the records outside the frozen snap tolerance max(1, 12%): value class, along-path transition vs
              excursion, distance to the coverage edge, per-cell share for the valid / F2 cells; threshold table for a rule
  design      R7 (frozen v3_a2_checks.r7 on henrys_2018), the A3 design-stable core (v3_a2_r7_diag rule re-implemented here,
              seed 'V3-A2.5|henrys_2018'), R8 (frozen v3_a2_checks.r8), interior feasibility for R5 (3x3 / 5x5 / 5x3 / 3x1
              erosions of each cell mask on the 10 m grid)
  covariates  R11 (v3_landsat.run with its output folder redirected here; S2 pre-application status from COV_MANIFEST)
  r8b         R8 re-run on the core with terrain + Landsat (v3_r8b statistics)
  power       outcome-free feasibility under CertiN (= the A6 / A1b rule V3-CRC): pi per atom, need 1/(pi eps) - 1 per group at
              the fold size, R6(c) restriction; exact P(prescribe the group) = P(F <= eps (k + 1) - 1), F | k ~ Hypergeom(M, r M, k),
              k ~ Hypergeom(N, n_d, M), at r = 0 and r = eps / 2, group size M in {fold, fold / 2}."""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"
import hashlib  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import shutil  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
FY = "henrys_2018"; OUT = HERE / "runs" / "a12" / "henrys2018_prep"
RAW = HERE.parent.parent / "07_literature" / "open_db_sweep" / "raw_r2_ofpedata_20261110"
DOSE = RAW / "FarmerI_henrys_2018_AA_N.zip"; ATOMS = np.array([0.0, 17.8, 42.9, 75.2, 88.2]); BASE = 75.2
FORBIDDEN_FILE = "FarmerI_YL18_YLD_2018_henrys.zip"
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
wj = lambda name, obj: (OUT / name).write_text(json.dumps(obj, indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o)), encoding="utf-8")


def load_points():
    import geopandas as gpd
    g = gpd.read_file(f"zip://{DOSE}"); assert str(g.crs).endswith("32612") and set(g.columns) >= {"rate_appld", "x", "y"}
    v = g.rate_appld.to_numpy(float); k = np.abs(v[:, None] - ATOMS[None, :]).argmin(1)
    tol = np.maximum(1.0, 0.12 * ATOMS[k]); snapped = np.abs(ATOMS[k] - v) <= tol
    return g, v, np.where(snapped, k, -1)


def step_unit():
    g, v, k = load_points(); g16 = __import__("geopandas").read_file(f"zip://{RAW / 'FarmerI_AA16_AA_N_2016_henrys.zip'}")
    q = lambda s: {p: float(np.quantile(s, p)) for p in (0.05, 0.25, 0.5, 0.75, 0.95)}
    out = {"file": DOSE.name, "file_sha256": sha(DOSE), "columns": [c for c in g.columns if c != "geometry"], "n_records": int(len(g)),
           "product_or_unit_field_present": False,
           "rate_appld_quantiles": q(v), "atoms_native": ATOMS.tolist(), "base_native": BASE,
           "henrys_2016_reference": {"file": "FarmerI_AA16_AA_N_2016_henrys.zip", "product": sorted(g16["product"].unique().tolist()),
                                     "rt_apd_ms__quantiles_lb_urea": q(g16.rt_apd_ms_.to_numpy(float)),
                                     "rate__mass_over_rt_apd_ms_": float(np.nanmedian(g16.rate__mass / g16.rt_apd_ms_.replace(0, np.nan))),
                                     "base_atom_lb_urea": 188.7, "base_atom_lbs_N": round(188.7 * 0.46, 1),
                                     "atoms_lbs_N": [round(a * 0.46, 1) for a in (39.6, 66.7, 95.6, 148.4, 188.7)]},
           "reading_lbsN": {"atoms_lbs_N": ATOMS.tolist(), "base_lbs_N": BASE},
           "reading_lb_urea": {"atoms_lbs_N": [round(a * 0.46, 1) for a in ATOMS], "base_lbs_N": round(BASE * 0.46, 1)},
           "ofpedata_documentation": {
               "FarmerI_N_henrys_2018 (OFPEDATA src/R/FarmerI_N_henrys_2018.R; rdrr.io, built Sept 20 2020)": [
                   "rate_appld: \"As-applied variable rate (lbs N/ac).\"", "\"Product is Urea (46-0-0) applied in lbs/ac.\"",
                   "\"Use a conversion factor of 0.46 to convert to lbs N/acre.\"", "\"A data frame with 13990 rows and 8 variables\""],
               "FarmerI_N_henrys_2016": ["rt_apd_ms_: \"As-applied variable rate (lbs/ac).\"", "\"Product is Urea (46-0-0) applied in lbs/ac.\"",
                                         "\"Use a conversion factor of 0.46 to convert to lbs N/acre.\""],
               "FarmerB_N_sec35middle_2018 (same processed x/y format)": ["vrrtppl: \"As-applied variable rate (lbs N/ac).\"",
                                                                          "\"... however data is already in pounds of nitrogen per acre.\""],
               "urls": ["https://rdrr.io/github/paulhegedus/OFPEDATA/src/R/FarmerI_N_henrys_2018.R", "https://rdrr.io/github/paulhegedus/OFPEDATA2/man/FarmerI_N_2018.html",
                        "https://rdrr.io/github/paulhegedus/OFPEDATA/src/R/FarmerI_N_henrys_2016.R", "https://rdrr.io/github/paulhegedus/OFPEDATA/src/R/FarmerB_N_sec35middle_2018.R"]},
           "assessment": ("UNRESOLVED BY METADATA: the 2018 documentation is internally inconsistent (the variable is documented in lbs N/ac, the "
                          "product line and the 0.46 factor are the 2016 urea template). Internal evidence favours lbs N/ac: the 2018 base 75.2 is "
                          "close to the 2016 base in N (86.8 lbs N/ac) and the 2018 maximum (111.6) is close to the 2016 maximum in N (115.0); the urea "
                          "reading would put the 2018 farmer standard at 34.6 lbs N/ac (40% of 2016) and the top rate at 51 lbs N/ac. The unit does NOT "
                          "affect the certification itself if the learner uses henrys 2018 rows only (trees are invariant to a positive rescaling of the rate "
                          "column), but it DOES affect pooling with other fields' rows, N saved in kg/ha (x 0.46) and net return. Proposed pre-stated rule: "
                          "primary reading lbs N/ac; urea reading reported as a sensitivity for N saved; no cross-field pooling of rate (learner on henrys 2018 "
                          "TRAIN only, or pooled with rate standardised within field), so that the verdict is unit-invariant.")}
    wj("UNIT_EVIDENCE.json", out); print(out["assessment"])


def step_unsnapped():
    from scipy import ndimage as ndi
    g, v, k = load_points(); x, y = g.x.to_numpy(float), g.y.to_numpy(float); n = len(v); uns = k < 0
    lower = np.searchsorted(ATOMS, v, side="right") - 1
    cls = np.where(~uns, "snapped", np.where(v > ATOMS[-1] * 1.12, "above_top_atom", np.where(v < ATOMS[1] / 1.12, "between_0_and_17.8", "between_atoms")))
    pair = [f"{ATOMS[l]}-{ATOMS[l + 1]}" if 0 <= l < len(ATOMS) - 1 else "" for l in lower]
    step = np.r_[np.nan, np.hypot(np.diff(x), np.diff(y))]
    prev_k = np.full(n, -1); nxt_k = np.full(n, -1); last = -1
    for i in range(n):
        prev_k[i] = last
        if k[i] >= 0: last = k[i]
    last = -1
    for i in range(n - 1, -1, -1):
        nxt_k[i] = last
        if k[i] >= 0: last = k[i]
    trans = uns & (prev_k >= 0) & (nxt_k >= 0) & (prev_k != nxt_k); exc = uns & (prev_k >= 0) & (prev_k == nxt_k)
    z = np.load(HERE / "runs" / "design_cells" / f"cellid_{FY}.npz"); cid = z["cid"]; x0, y1, res = float(z["x0"]), float(z["y1"]), float(z["res"])
    col = np.floor((x - x0) / res).astype(int); row = np.floor((y1 - y) / res).astype(int); H, W = cid.shape
    ins = (row >= 0) & (row < H) & (col >= 0) & (col < W); cell = np.full(n, -1); cell[ins] = cid[row[ins], col[ins]]
    cov = np.zeros((H, W), bool); cov[row[ins], col[ins]] = True; foot = ndi.binary_closing(cov, structure=np.ones((3, 3))) | cov
    edge = ndi.distance_transform_edt(foot) * res; ed = np.full(n, np.nan); ed[ins] = edge[row[ins], col[ins]]
    C = pd.read_csv(HERE / "runs" / "design_cells" / "V3_CELLS.csv"); C = C[C.field_year == FY].copy(); C["cid"] = C.cell_id.str.rsplit("_c", n=1).str[1].astype(int)
    Rg = pd.read_csv(HERE / "runs" / "preextract" / "V3_RANDOMIZED_REGION.csv").set_index("cell_id").in_randomized_region
    C["in_R1"] = C.cell_id.map(Rg).fillna(False).astype(bool)
    P = pd.DataFrame({"cid": cell, "uns": uns}); P = P[P.cid >= 0]
    pc = P.groupby("cid").agg(n_rec=("uns", "size"), n_uns=("uns", "sum")); C = C.merge(pc, left_on="cid", right_index=True, how="left")
    C[["n_rec", "n_uns"]] = C[["n_rec", "n_uns"]].fillna(0); C["share_uns"] = np.where(C.n_rec > 0, C.n_uns / C.n_rec.clip(lower=1), np.nan)
    pool = C[C.keepF2 & C.in_R1]
    thr = {f"share_uns<={t}": {"F2_R1_cells_kept": int((pool.share_uns <= t).sum()), "of": int(len(pool)),
                               "by_atom": pool[pool.share_uns <= t].atom_native.value_counts().sort_index().to_dict()} for t in (0.0, 0.1, 0.2, 0.25, 0.3, 0.5, 1.0)}
    out = {"n_records": n, "n_unsnapped": int(uns.sum()), "share_unsnapped": float(uns.mean()), "snap_rule": "nearest atom within max(1, 12% of the atom)",
           "value_class_counts": pd.Series(cls[uns]).value_counts().to_dict(),
           "between_pair_counts": pd.Series(np.array(pair)[uns & (cls == "between_atoms")]).value_counts().to_dict(),
           "unsnapped_rate_quantiles": {p: float(np.quantile(v[uns], p)) for p in (0.05, 0.25, 0.5, 0.75, 0.95)},
           "along_path": {"median_step_m": float(np.nanmedian(step)), "transition_between_different_atoms": int(trans.sum()),
                          "excursion_within_same_atom_run": int(exc.sum()), "other_(path_ends)": int(uns.sum() - trans.sum() - exc.sum())},
           "edge_distance_m": {"unsnapped_median": float(np.nanmedian(ed[uns])), "snapped_median": float(np.nanmedian(ed[~uns])),
                               "unsnapped_share_within_20m_of_edge": float(np.nanmean(ed[uns] <= 20)), "snapped_share_within_20m": float(np.nanmean(ed[~uns] <= 20))},
           "in_valid_cells": {"unsnapped_records_in_valid_cells": int(((cell >= 0) & np.isin(cell, z["valid_ids"]) & uns).sum()),
                              "unsnapped_records_outside_valid_cells": int((uns & ~np.isin(cell, z["valid_ids"])).sum())},
           "F2_R1_cells": {"n": int(len(pool)), "share_uns_quantiles": {p: float(pool.share_uns.quantile(p)) for p in (0.25, 0.5, 0.75, 0.9)},
                           "records_per_cell_median": float(pool.n_rec.median()), "cells_with_no_record": int((pool.n_rec == 0).sum())},
           "threshold_table": thr,
           "proposed_rule": ("PRE-STATED, dose-only: (i) the frozen snapping rule is kept unchanged (atoms and tolerance); (ii) an F2 cell in the "
                             "analysis region is used only if at least 3 as-applied records fall in it and at most 25% of them are unsnapped "
                             "(transition / off-atom records); (iii) the rule is applied before any outcome is read and the excluded cells are counted "
                             "per atom; (iv) sensitivity: thresholds 10% and 50%."),
           "outcome_files_opened": []}
    C.drop(columns=["cid"]).to_csv(OUT / "UNSNAPPED_PER_CELL.csv", index=False); wj("UNSNAPPED.json", out)
    print(json.dumps({k_: out[k_] for k_ in ("share_unsnapped", "value_class_counts", "along_path", "edge_distance_m", "in_valid_cells", "F2_R1_cells")}, indent=1))
    print(json.dumps(thr, indent=1))


def core_h18(C, Rg):
    import v3_core as K
    from v3_a2_checks import lattice_morph, region_mask
    g = C[C.field_year == FY].merge(Rg, on="cell_id"); ia, ic = g.ia.to_numpy(), g.ic.to_numpy()
    atoms = g.atom_index.to_numpy(); base = int(g[g.is_base].atom_index.iloc[0]); real = g.in_randomized_region.to_numpy(); f2 = g.keepF2.to_numpy()
    rng = K.seed_of(f"V3-A2.5|{FY}"); ins = np.flatnonzero(real); inc = np.zeros(len(g))
    for _ in range(1000):
        a = atoms.copy(); a[ins] = a[ins][rng.permutation(len(ins))]; inc += region_mask(ia, ic, a != base); rng.permutation(len(atoms))
    inc /= 1000
    return pd.DataFrame({"cell_id": g.cell_id, "field_year": FY, "keepF2": f2, "in_R1": real, "inclusion_freq": inc, "in_design_stable_core": real & (inc >= 0.99),
                         "in_R1_dilated": lattice_morph(ia, ic, real, "dilate"), "in_R1_eroded": lattice_morph(ia, ic, real, "erode")})


def step_design():
    from scipy import ndimage as ndi
    import v3_a2_checks as A2
    A2.FYS = [FY]
    C = pd.read_csv(HERE / "runs" / "design_cells" / "V3_CELLS.csv"); Rg = pd.read_csv(HERE / "runs" / "preextract" / "V3_RANDOMIZED_REGION.csv")
    r7 = A2.r7(C, Rg)[FY]; core = core_h18(C, Rg); core.to_csv(OUT / "H18_ANALYSIS_REGION_A3.csv", index=False)
    r8 = A2.r8(C, Rg)[FY]
    z = np.load(HERE / "runs" / "design_cells" / f"cellid_{FY}.npz"); cid = z["cid"]
    g = C[(C.field_year == FY) & C.keepF2].merge(Rg, on="cell_id"); g = g[g.in_randomized_region]
    ids = [int(s.rsplit("_c", 1)[1]) for s in g.cell_id]; er = {"3x3": 0, "5x5": 0, "5along_x_3across": 0, "3along_x_1across": 0, "2along_x_1across": 0}
    st = {"3x3": np.ones((3, 3)), "5x5": np.ones((5, 5)), "5along_x_3across": np.ones((5, 3)), "3along_x_1across": np.ones((3, 1)), "2along_x_1across": np.ones((2, 1))}
    px = []
    for i in ids:
        m = cid == i; px.append(int(m.sum()))
        for kname, s in st.items():
            er[kname] += int(ndi.binary_erosion(m, structure=s).any())
    S = pd.read_csv(HERE / "runs" / "design_cells" / "V3_CELLS_SUMMARY.csv").set_index("field_year").loc[FY]
    out = {"R7_region_invariance": r7, "A3_core": {"n_R1": int(core.in_R1.sum()), "n_R1_F2": int((core.in_R1 & core.keepF2).sum()),
                                                "n_core_F2": int((core.in_design_stable_core & core.keepF2).sum()),
                                                "core_F2_by_atom": C.set_index("cell_id").loc[core[core.in_design_stable_core & core.keepF2].cell_id].atom_native.value_counts().sort_index().to_dict(),
                                                "inclusion_min_realized": float(core[core.in_R1].inclusion_freq.min())},
           "R8_design_checks_ruleD_terrain": r8,
           "interior_feasibility_R5": {"n_region_F2_cells": len(ids), "cell_pixels_median": float(np.median(px)), "nonempty_interior_by_erosion": er,
                                       "L_cell_m": float(S.L_cell_m), "W_cell_m": float(S.W_cell_m), "pass_bearing_deg": float(S.pass_bearing_deg),
                                       "note": "R5 takes the median of cleaned yield points inside the 3x3-eroded cell interior on the 10 m grid; a 50 x 20 m cell is 5 x 2 pixels"},
           "F1_kept_cells": int(C[(C.field_year == FY)].keepF1.sum()), "F2_kept_cells": int(C[(C.field_year == FY)].keepF2.sum())}
    wj("DESIGN_CHECKS.json", out); print(json.dumps({k_: out[k_] for k_ in ("A3_core", "interior_feasibility_R5", "F1_kept_cells", "F2_kept_cells")}, indent=1, default=str))
    print("R7", {k_: r7[k_] for k_ in ("invariance_within_region_primary", "invariance_whole_field_diagnostic", "R1_stands", "n_region_F2")})
    print("R8", {k_: r8[k_] for k_ in ("n_cells", "atom_counts", "U_used", "omnibus_p", "joincount_obs", "joincount_null_mean", "joincount_p", "REJECT", "label", "max_abs_SMD")})


def step_covariates():
    import v3_landsat as L
    shutil.copyfile(HERE / "runs" / "covariates" / f"COV_MANIFEST_{FY}.json", OUT / f"COV_MANIFEST_{FY}.json")
    L.OUT = OUT; L.run(FY)
    cm = json.loads((HERE / "runs" / "covariates" / f"COV_MANIFEST_{FY}.json").read_text(encoding="utf-8"))
    wj("S2_PRE_STATUS.json", {"window": cm["window"], "s2_items": len(cm["s2_items"]), "s2_dates_with_valid": cm["s2_dates_with_valid"],
                              "items": cm["s2_items"], "note": "rule-D S2 pre-application extraction (v3_covariates, 2026-11-11): no valid pixel in the window"})


def step_r8b():
    import v3_core as K
    from v3_a2_checks import kw_H
    C = pd.read_csv(HERE / "runs" / "design_cells" / "V3_CELLS.csv"); C = C[(C.field_year == FY) & C.keepF2]
    core = pd.read_csv(OUT / "H18_ANALYSIS_REGION_A3.csv")[["cell_id", "in_design_stable_core"]]
    g = C.merge(core, on="cell_id"); g = g[g.in_design_stable_core].reset_index(drop=True)
    cov = pd.read_csv(HERE / "runs" / "covariates" / f"COV_{FY}.csv").merge(pd.read_csv(OUT / f"LS_{FY}.csv"), on="cell_id", how="left")
    g = g.merge(cov, on="cell_id", how="left")
    U = [u for u in ("elev_m", "slope_deg", "northness", "eastness", "ls_ndvi_pre_median", "ls_ndvi_pre_latest", "ls_ndvi_pre_nvalid", "prevseason_peak_ndvi", "prevseason_nobs")
         if u in g and g[u].notna().any() and np.nanstd(g[u].to_numpy(float)) > 0]
    _, lab = np.unique(g.atom_index.to_numpy(), return_inverse=True); R = lab.max() + 1; B = 5000
    rng = K.seed_of(f"V3-A2.4b|{FY}"); perms = np.array([lab[rng.permutation(len(lab))] for _ in range(B)])
    Hobs, Hnull = 0.0, np.zeros(B)
    for u in U:
        v = g[u].to_numpy(float); ok = np.isfinite(v); rk = pd.Series(v[ok]).rank().to_numpy()
        Hobs += kw_H(rk, lab[ok], R); Hnull += np.array([kw_H(rk, p[ok], R) for p in perms])
    p_bal = float((1 + (Hnull >= Hobs - 1e-12).sum()) / (B + 1))
    pos = {(a, b): i for i, (a, b) in enumerate(zip(g.ia, g.ic))}
    E = np.array([(i, pos[(a + da, b + db)]) for (a, b), i in pos.items() for da, db in ((1, 0), (0, 1)) if (a + da, b + db) in pos]).reshape(-1, 2)
    jc = lambda L_: int((L_[E[:, 0]] == L_[E[:, 1]]).sum()) if len(E) else 0
    jo = jc(lab); jn = np.array([jc(p) for p in perms]); p_jc = float((1 + (np.abs(jn - jn.mean()) >= abs(jo - jn.mean()) - 1e-12).sum()) / (B + 1))
    rej = bool(p_bal < 0.05 or p_jc < 0.05)
    out = {"n_cells_core_F2": int(len(g)), "U_used": U, "omnibus_p": p_bal, "joincount_obs": jo, "joincount_null_mean": float(jn.mean()), "joincount_p": p_jc,
           "REJECT": rej, "label": "design-conditional; diagnostics adverse" if rej else "design checks pass", "statistics": "as v3_r8b (seed 'V3-A2.4b|henrys_2018', 5000 relabellings)"}
    wj("R8B.json", out); print(out)


def step_power():
    from scipy.stats import hypergeom
    core = pd.read_csv(OUT / "H18_ANALYSIS_REGION_A3.csv"); C = pd.read_csv(HERE / "runs" / "design_cells" / "V3_CELLS.csv"); C = C[C.field_year == FY]
    uc = pd.read_csv(OUT / "UNSNAPPED_PER_CELL.csv").set_index("cell_id")
    res = {"CertiN": "the A6 / A1b fixed-count rule (V3-CRC); single stratum; candidate atoms = atoms below a_std (75.2); R6 split 70% CAL, 2 folds",
           "populations": {}}
    pops = {"R1_F2": C[C.keepF2 & C.cell_id.isin(core[core.in_R1].cell_id)],
            "core_F2": C[C.keepF2 & C.cell_id.isin(core[core.in_design_stable_core].cell_id)]}
    pops["core_F2_unsnapped<=0.25"] = pops["core_F2"][pops["core_F2"].cell_id.map(uc.share_uns).fillna(1) <= 0.25]
    for nm, P in pops.items():
        N = len(P); n_cal = int(math.floor(0.7 * N)); fold = n_cal // 2; cnt = P.atom_native.value_counts().sort_index(); pi = (cnt / N).to_dict()
        rec = {"N": N, "n_cal": n_cal, "fold": fold, "atom_counts": cnt.to_dict(), "pi": pi, "per_eps": {}}
        for eps in (0.1, 0.2):
            atoms_lower = [a for a in ATOMS if a < BASE and pi.get(a, 0) > 0]
            need = {a: 1 / (pi[a] * eps) - 1 for a in atoms_lower}; restricted = [a for a in atoms_lower if pi[a] >= 0.1]
            feas_all = all(fold >= need[a] for a in atoms_lower); feas_r = bool(restricted) and all(fold >= need[a] for a in restricted)
            pp = {}
            for a in restricted or atoms_lower:
                n_d = int(cnt[a]); out_a = {}
                for Mlab, M in (("M=fold", fold), ("M=fold/2", fold // 2)):
                    for rlab, r in (("r=0", 0.0), ("r=eps/2", eps / 2)):
                        L_ = int(round(r * M)); tot = 0.0
                        for k in range(0, min(M, n_d) + 1):
                            pk = hypergeom.pmf(k, N, n_d, M)
                            if pk == 0:
                                continue
                            fmax = math.floor(eps * (k + 1) - 1 + 1e-12)
                            tot += pk * (float(hypergeom.cdf(fmax, M, L_, k)) if fmax >= 0 else 0.0)
                        out_a[f"{Mlab}|{rlab}"] = tot
                pp[str(a)] = out_a
            rec["per_eps"][str(eps)] = {"need_fold_cells_per_atom": need, "feasible_all_lower_atoms": feas_all, "restricted_pi>=0.1": restricted,
                                        "feasible_restricted": feas_r, "verdict": ("feasible (all lower atoms)" if feas_all else ("feasible (restricted pi>=0.1)" if feas_r else "INFEASIBLE BY DESIGN")),
                                        "P_prescribe_group": pp}
        res["populations"][nm] = rec
    res["formula"] = ("single recommendation group of M fold cells recommended atom d; k = observed at d ~ Hypergeom(N, n_d, M); true failure share r among "
                      "the M cells, F | k ~ Hypergeom(M, round(r M), k) observed failures; the group is prescribed in full iff (F + 1)/(k + 1) <= eps "
                      "(fixed-count bound, single group); P = sum_k P(k) P(F <= floor(eps (k + 1) - 1) | k). Missing yields would reduce N (unknown before extraction).")
    wj("POWER.json", res); print(json.dumps(res, indent=1, default=str))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    assert not any(FORBIDDEN_FILE in str(p) for p in OUT.glob("*"))
    step = sys.argv[1]
    {"unit": step_unit, "unsnapped": step_unsnapped, "design": step_design, "covariates": step_covariates, "r8b": step_r8b, "power": step_power}[step]()


if __name__ == "__main__":
    main()

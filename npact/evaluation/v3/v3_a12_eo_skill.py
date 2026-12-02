"""R4 task (E): DEVELOPMENT / DESCRIPTIVE real-data evidence on the satellite covariates, DEV field-years ONLY
(sec1west 2016, sec35middle 2018, sec1west 2019, sec1east 2017; never henrys 2016 / sec35middle 2016 / sec1east 2019 /
henrys 2018). Not confirmatory; calibrates the generator's satellite fidelity (v1.2). Design logged in V3_EVAL_LOG before running.
Data: v3_realdata.cell_table(fy, 'all') = V3_CELLS keepF2 cells with non-missing yield (the production learner's DEV rows).
Covariate levels (nested, as production's A10.3 ablation; + single-group additions):
  L0 terrain = elev_m, slope_deg, northness, eastness
  L1 = L0 + S2 pre-application (ndvi_pre_median, ndvi_pre_latest, ndvi_pre_nvalid, ndvi_pre_missing)
  L2 = L1 + Landsat pre-application (ls_ndvi_pre_median, ls_ndvi_pre_latest, ls_ndvi_pre_nvalid)
  L3 = L2 + prior season (prevseason_peak_ndvi, prevseason_nobs, prev_yield_median)
  S_LS = L0 + Landsat pre only; S_PR = L0 + prior season only
Learner: v3_core.QuantileModel unchanged (HGB quantile 0.1/0.5/0.9, A8, monotone envelope via predict_grid); prediction at
the cell's observed atom on the target field's atom grid.
(E1) production-structured skill: target-field TRAIN = 30% random split (seed 'V3-A12-E1|<fy>|<k>', k = 0..19) + ALL cells of
     the other 3 DEV field-years; evaluated on the target's other 70%.
(E2) pure leave-one-field-year-out transfer: learner on the other 3 DEV field-years only; evaluated on all target cells.
Metrics per held-out cell: pinball loss at 0.1 / 0.5 / 0.9; shortfall event at the FIXED model-free threshold
     tau0 = median(Y of the target's learner-TRAIN cells at a_std) - 0.05 * median(Y of those TRAIN cells)  [R14(i) tau0; E2:
     all target cells], probability p = v3_a12_cdf.shortfall_prob(Q at observed atom, tau0): Brier score and AUC;
     secondary: the model-tau event Y < q50(u, a_std) - delta (delta = 5% of the TRAIN median; level-specific event).
Paired comparison vs L0 on the same cells: per field, mean difference with a cell bootstrap 95% interval (2000 resamples,
     seed 'V3-A12-E-boot|...'); E1 averages over the 20 splits first (per cell where a cell is held out in several splits).
(E-b) partial correlation with yield at a_std conditional on terrain (OLS residuals; Fisher-z 95% CI with n - 3 - 4 df), per DEV
     field-year, for ndvi_pre_median, ndvi_pre_latest, ndvi_pre_nvalid, ls_ndvi_pre_median, ls_ndvi_pre_latest,
     prevseason_peak_ndvi, prev_yield_median; group Delta-R^2 (OLS) with the partial F-test p; also over ALL cells conditional
     on terrain + atom dummies. SIMULATION ANALOGUE (generator v1.1, for calibration): the same statistic on DEV-seed worlds of
     the 4 A-field geometries (D2, K0_base, reps 0-49 of namespace V3, already spent), cells assigned at a_std, for the
     S2 columns the generator carries (ndvi_pre_median / latest / nvalid).
Outputs: runs/a12/eo_skill/ (E1_CELLS.csv.gz, E_SKILL_SUMMARY.csv, E_PAIRED_VS_L0.csv, E_PARTIAL_CORR.csv, E_SIM_PARTIAL_CORR.csv,
EO_SKILL_META.json)."""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"
import hashlib  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
OUT = HERE / "runs" / "a12" / "eo_skill"
DEV = ["sec1west_2016", "sec35middle_2018", "sec1west_2019", "sec1east_2017"]
FORBIDDEN_FY = {"henrys_2016", "sec35middle_2016", "sec1east_2019", "henrys_2018"}
T = ["elev_m", "slope_deg", "northness", "eastness"]
S2 = ["ndvi_pre_median", "ndvi_pre_latest", "ndvi_pre_nvalid", "ndvi_pre_missing"]
LS = ["ls_ndvi_pre_median", "ls_ndvi_pre_latest", "ls_ndvi_pre_nvalid"]
PR = ["prevseason_peak_ndvi", "prevseason_nobs", "prev_yield_median"]
LEVELS = {"L0_terrain": T, "L1_+S2pre": T + S2, "L2_+S2pre+LSpre": T + S2 + LS, "L3_+pre+prior": T + S2 + LS + PR,
          "S_LS_terrain+LSpre": T + LS, "S_PR_terrain+prior": T + PR}
PCOLS = ["ndvi_pre_median", "ndvi_pre_latest", "ndvi_pre_nvalid", "ls_ndvi_pre_median", "ls_ndvi_pre_latest", "prevseason_peak_ndvi", "prev_yield_median"]
GROUPS = {"S2pre": ["ndvi_pre_median", "ndvi_pre_latest"], "LSpre": ["ls_ndvi_pre_median", "ls_ndvi_pre_latest"], "prior": ["prevseason_peak_ndvi", "prev_yield_median"]}
NSPLIT = 20; OUTC = "yield_bu_ac"; QS = (0.1, 0.5, 0.9)
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()


def load():
    import v3_realdata as RD
    assert not (set(DEV) & FORBIDDEN_FY)
    D = {}
    At = pd.read_csv(HERE / "runs" / "design_cells" / "V3_CELLS_ATOMS.csv")
    for fy in DEV:
        C, base_native = RD.cell_table(fy, "all", OUTC); C = C[C[OUTC].notna()].reset_index(drop=True)
        rates = np.array(sorted(C.rate_kg_ha.unique()), float); A = np.searchsorted(rates, C.rate_kg_ha.to_numpy())
        base = int(np.searchsorted(rates, float(C[C.atom_native == base_native].rate_kg_ha.iloc[0])))
        D[fy] = {"C": C, "rates": rates, "A": A, "base": base, "Y": C[OUTC].to_numpy(float), "r": C.rate_kg_ha.to_numpy(float)}
    return D


def pinball(y, q, a):
    d = y - q; return np.maximum(a * d, (a - 1) * d)


def auc(y, p):
    from scipy.stats import rankdata
    y = np.asarray(y, bool); n1, n0 = y.sum(), (~y).sum()
    if n1 == 0 or n0 == 0:
        return np.nan
    r = rankdata(p); return float((r[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def fit_predict(D, target, cols, tr_mask):
    """learner on target[tr_mask] + all cells of the other DEV fields; predictions on target ~tr_mask (Q at observed atom +
    Q at a_std). tr_mask None = pure transfer (no target rows; evaluated on all target cells)."""
    import v3_core as K
    Xs, rs, ys = [], [], []
    for fy, d in D.items():
        if fy == target:
            if tr_mask is not None:
                Xs.append(d["C"][cols].to_numpy(float)[tr_mask]); rs.append(d["r"][tr_mask]); ys.append(d["Y"][tr_mask])
        else:
            Xs.append(d["C"][cols].to_numpy(float)); rs.append(d["r"]); ys.append(d["Y"])
    M = K.QuantileModel(np.concatenate(Xs), np.concatenate(rs), np.concatenate(ys))
    d = D[target]; te = np.ones(len(d["Y"]), bool) if tr_mask is None else ~tr_mask
    Q = M.predict_grid(d["C"][cols].to_numpy(float)[te], d["rates"])
    idx = np.arange(te.sum()); Qo = Q[idx, d["A"][te]]; Qs = Q[idx, d["base"]]
    return te, Qo, Qs


def task(args):
    target, lvl, k = args
    import v3_core as K
    from v3_a12_cdf import shortfall_prob
    D = _D; d = D[target]; N = len(d["Y"]); cols = LEVELS[lvl]
    if k is None:
        tr = None; ref = np.ones(N, bool)
    else:
        rng = K.seed_of(f"V3-A12-E1|{target}|{k}"); perm = rng.permutation(N); tr = np.zeros(N, bool); tr[perm[:int(round(0.3 * N))]] = True; ref = tr
    te, Qo, Qs = fit_predict(D, target, cols, tr)
    Yr = d["Y"][ref]; Ar = d["A"][ref]; at_std = Ar == d["base"]
    med = float(np.median(Yr)); tau0 = float(np.median(Yr[at_std])) - 0.05 * med if at_std.any() else float(np.median(Yr)) - 0.05 * med
    y = d["Y"][te]; p0 = shortfall_prob(Qo, np.full(len(y), tau0)); tau_m = Qs[:, 1] - 0.05 * med; pm = shortfall_prob(Qo, tau_m)
    out = pd.DataFrame({"target": target, "level": lvl, "split": -1 if k is None else k, "cell_id": d["C"].cell_id.to_numpy()[te],
                        "y": y, "pin10": pinball(y, Qo[:, 0], 0.1), "pin50": pinball(y, Qo[:, 1], 0.5), "pin90": pinball(y, Qo[:, 2], 0.9),
                        "tau0": tau0, "short0": (y < tau0).astype(int), "p_short0": p0, "short_m": (y < tau_m).astype(int), "p_short_m": pm,
                        "at_astd": d["A"][te] == d["base"]})
    return out


_D = None


def _init():
    global _D
    _D = load()


def boot_ci(x, seed, B=2000):
    import v3_core as K
    x = np.asarray(x, float); x = x[np.isfinite(x)]
    if len(x) < 2:
        return (np.nan, np.nan)
    rng = K.seed_of(seed); m = np.array([x[rng.integers(0, len(x), len(x))].mean() for _ in range(B)])
    return float(np.quantile(m, 0.025)), float(np.quantile(m, 0.975))


def summarise(E):
    rows, prs = [], []
    for (design, tgt, lvl), g in E.groupby(["design", "target", "level"]):
        c = g.groupby("cell_id").agg(**{m: (m, "mean") for m in ("pin10", "pin50", "pin90")}, brier0=("b0", "mean"), brierm=("bm", "mean"))
        r = {"design": design, "target": tgt, "level": lvl, "n_cells": len(c), **{m: float(c[m].mean()) for m in c.columns},
             "auc0": float(np.nanmean([auc(s.short0, s.p_short0) for _, s in g.groupby("split")])),
             "aucm": float(np.nanmean([auc(s.short_m, s.p_short_m) for _, s in g.groupby("split")])),
             "share_short0": float(g.short0.mean()), "tau0_mean": float(g.tau0.mean())}
        rows.append(r)
    S = pd.DataFrame(rows)
    for (design, tgt), g in E.groupby(["design", "target"]):
        cm = {lvl: s.groupby("cell_id").agg(pin10=("pin10", "mean"), pin50=("pin50", "mean"), pin90=("pin90", "mean"), brier0=("b0", "mean")) for lvl, s in g.groupby("level")}
        base = cm["L0_terrain"]
        for lvl, c in cm.items():
            if lvl == "L0_terrain":
                continue
            j = c.join(base, rsuffix="_L0", how="inner")
            for m in ("pin10", "pin50", "pin90", "brier0"):
                dlt = (j[m] - j[m + "_L0"]).to_numpy(); lo, hi = boot_ci(dlt, f"V3-A12-E-boot|{design}|{tgt}|{lvl}|{m}")
                prs.append({"design": design, "target": tgt, "level": lvl, "metric": m, "n_cells": len(j), "mean_L0": float(j[m + "_L0"].mean()),
                            "mean_level": float(j[m].mean()), "diff_level_minus_L0": float(dlt.mean()), "boot95_lo": lo, "boot95_hi": hi,
                            "skill_vs_L0": float(1 - j[m].mean() / j[m + "_L0"].mean()) if j[m + "_L0"].mean() > 0 else np.nan})
    return S, pd.DataFrame(prs)


def partial_corr(y, Z, x):
    """partial correlation of y and x given Z (with intercept); returns (r, n, lo, hi)."""
    ok = np.isfinite(y) & np.isfinite(x) & np.isfinite(Z).all(1); n = int(ok.sum()); k = Z.shape[1]
    if n - k - 3 < 2 or np.nanstd(x[ok]) == 0:
        return np.nan, n, np.nan, np.nan
    Zi = np.c_[np.ones(n), Z[ok]]
    ry = y[ok] - Zi @ np.linalg.lstsq(Zi, y[ok], rcond=None)[0]; rx = x[ok] - Zi @ np.linalg.lstsq(Zi, x[ok], rcond=None)[0]
    if rx.std() == 0 or ry.std() == 0:
        return np.nan, n, np.nan, np.nan
    r = float(np.corrcoef(ry, rx)[0, 1]); z = math.atanh(max(min(r, 0.999999), -0.999999)); se = 1 / math.sqrt(n - k - 3)
    return r, n, math.tanh(z - 1.96 * se), math.tanh(z + 1.96 * se)


def group_dr2(y, Z, G):
    from scipy.stats import f as fdist
    ok = np.isfinite(y) & np.isfinite(Z).all(1) & np.isfinite(G).all(1); n = int(ok.sum()); k, g = Z.shape[1], G.shape[1]
    keep = [j for j in range(g) if np.nanstd(G[ok, j]) > 0]
    if not keep or n - k - len(keep) - 1 < 2:
        return np.nan, n, np.nan
    G = G[:, keep]; g = len(keep)
    Z0 = np.c_[np.ones(n), Z[ok]]; Z1 = np.c_[Z0, G[ok]]
    rss = lambda X: float(((y[ok] - X @ np.linalg.lstsq(X, y[ok], rcond=None)[0]) ** 2).sum())
    r0, r1 = rss(Z0), rss(Z1); tss = float(((y[ok] - y[ok].mean()) ** 2).sum())
    F = ((r0 - r1) / g) / (r1 / (n - k - g - 1)); return float((r0 - r1) / tss), n, float(fdist.sf(F, g, n - k - g - 1))


def real_partial(D):
    rows = []
    for fy, d in D.items():
        C = d["C"]; y = d["Y"]; Z = C[T].to_numpy(float)
        dums = np.eye(len(d["rates"]))[d["A"]][:, 1:]
        for scope, m, Zs in (("at_astd", d["A"] == d["base"], Z), ("all_cells|+atom", np.ones(len(y), bool), np.c_[Z, dums])):
            for x in PCOLS:
                r, n, lo, hi = partial_corr(y[m], Zs[m], C[x].to_numpy(float)[m])
                rows.append({"source": "real", "field_year": fy, "scope": scope, "covariate": x, "partial_r": r, "n": n, "ci95_lo": lo, "ci95_hi": hi})
            for gname, gc in GROUPS.items():
                dr2, n, p = group_dr2(y[m], Zs[m], C[gc].to_numpy(float)[m])
                rows.append({"source": "real", "field_year": fy, "scope": scope, "covariate": f"GROUP:{gname}", "delta_R2": dr2, "n": n, "F_p": p})
    return pd.DataFrame(rows)


def sim_partial(reps=range(50)):
    import v3_sim_driver as SD
    from v3_generator import generate
    grid = SD.load_grid(); rows = []
    for fy in DEV:
        cid = f"A-field:{fy}|D2|K0_base"; cfg = SD.make_cfg(grid[cid])
        for rep in reps:
            w = generate(cfg, rep, year=0); cv = SD.cluster_view(w); E = np.flatnonzero(w.experimental)
            U = cv["U"][E]; names = list(w.U_names); y = cv["Y"][E]; A = w.A[E]; m = A == w.base_rate_index
            Z = U[:, [names.index(t) for t in T]]
            for x in ("ndvi_pre_median", "ndvi_pre_latest", "ndvi_pre_nvalid"):
                r, n, _, _ = partial_corr(y[m], Z[m], U[m, names.index(x)])
                r2, n2, _, _ = partial_corr(cv["Ypo"][E][:, w.base_rate_index], Z, U[:, names.index(x)])
                rows.append({"source": "sim_v1.1", "field_year": fy, "rep": rep, "covariate": x, "partial_r_obs_at_astd": r, "n_obs_at_astd": n,
                             "partial_r_Ypo_astd_all_clusters": r2, "n_all": n2})
    S = pd.DataFrame(rows)
    agg = S.groupby(["field_year", "covariate"]).agg(reps=("rep", "nunique"), n_obs_at_astd=("n_obs_at_astd", "median"),
                                                    partial_r_obs_mean=("partial_r_obs_at_astd", "mean"),
                                                    partial_r_obs_p025=("partial_r_obs_at_astd", lambda v: np.nanquantile(v, 0.025)),
                                                    partial_r_obs_p975=("partial_r_obs_at_astd", lambda v: np.nanquantile(v, 0.975)),
                                                    partial_r_Ypo_mean=("partial_r_Ypo_astd_all_clusters", "mean")).reset_index()
    return S, agg


def main():
    import multiprocessing as mp
    OUT.mkdir(parents=True, exist_ok=True); t0 = time.time(); _init()
    tasks = [(fy, lvl, k) for fy in DEV for lvl in LEVELS for k in range(NSPLIT)] + [(fy, lvl, None) for fy in DEV for lvl in LEVELS]
    with mp.get_context("spawn").Pool(int(os.environ.get("A12_WORKERS", "20")), initializer=_init) as pool:
        parts = pool.map(task, tasks, chunksize=2)
    E = pd.concat(parts, ignore_index=True); E["design"] = np.where(E.split >= 0, "E1_production_structured", "E2_pure_transfer")
    E["b0"] = (E.p_short0 - E.short0) ** 2; E["bm"] = (E.p_short_m - E.short_m) ** 2
    E.drop(columns=["y"]).to_csv(OUT / "E1_CELLS.csv.gz", index=False)            # per-cell losses (no raw yield column)
    S, P = summarise(E); S.to_csv(OUT / "E_SKILL_SUMMARY.csv", index=False); P.to_csv(OUT / "E_PAIRED_VS_L0.csv", index=False)
    print("skill done", round(time.time() - t0), "s", flush=True)
    RP = real_partial(_D); RP.to_csv(OUT / "E_PARTIAL_CORR.csv", index=False)
    SS, SA = sim_partial(); SS.to_csv(OUT / "E_SIM_PARTIAL_CORR_REPS.csv", index=False); SA.to_csv(OUT / "E_SIM_PARTIAL_CORR.csv", index=False)
    meta = {"created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "wall_s": round(time.time() - t0, 1), "dev_field_years": DEV,
            "levels": LEVELS, "n_splits": NSPLIT, "n_fits": len(tasks), "label": "DEVELOPMENT / DESCRIPTIVE; DEV field-years only; not confirmatory",
            "code_sha256": {f: sha(HERE / f) for f in ("v3_a12_eo_skill.py", "v3_a12_cdf.py", "v3_core.py", "v3_realdata.py", "v3_sim_driver.py")},
            "outputs": {p.name: sha(p) for p in sorted(OUT.glob("E*")) if p.is_file()}}
    (OUT / "EO_SKILL_META.json").write_text(json.dumps(meta, indent=1), encoding="utf-8"); print(json.dumps(meta["outputs"], indent=1))


if __name__ == "__main__":
    main()

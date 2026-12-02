"""R4 DEV-R4-4 DEV TEST of the ORDER-SYMMETRISED learner (decision rules fixed by the Developer BEFORE this test, logged):
LEARNER: the frozen v3_core HGB quantile settings (_make_regressor; A8), fitted under P fixed column permutations of the base order
[rate] + covariates; the RAW predictions (q 0.1 / 0.5 / 0.9) are averaged across the P fits, THEN sorted and passed through the
existing monotone envelope (running max along the atom grid). Ensemble A = 'V4-perm': perm 0 = rate first (base order), perm 1 =
rate last, perms 2..P-1 = v3_core.seed_of('V4-perm|<j>').permutation; ensemble B (for test i) = P permutations from
seed_of('V4-perm-alt|<j>'), asserted DISJOINT from A. Monotone +1 constraint follows the rate column in every fit.
(i) ACCEPTANCE: per DEV field, mean over the E1 splits (and E2) of the held-out cell-decision disagreement (recommended_lower under
    the A6 rule, all atoms, tau = q50(u, a_std) - 5% of the TRAIN median) between ensembles A and B, R4SET9 covariates; accept iff
    <= 5% on every DEV field; else P = 16, re-tested once.
(ii) COVARIATE SET under ensemble A: R4SET9 vs PROD14 on E1 pinball-0.5 (cell bootstrap 95%, seeds as in E); R4SET9 frozen
    UNLESS worse on >= 3 of the 4 DEV fields (interval above 0). Brier and E2 reported.
(iii) prev_yield for sec35middle 2018 from its now-spent 2016 layer (rule D.3, v3_covariates helpers; vryieldvol, 2016-dated records).
Also: per-world runtime of the symmetrised learner vs a single fit on a simulated A-field world (v3 driver construction).
Usage: python -I v3_a12_symm.py test [P]   |   python -I v3_a12_symm.py prev_yield   |   python -I v3_a12_symm.py runtime [P]
Outputs: runs/a12/symm/ and runs/a12/covariates_r4/."""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ[_v] = "1"
import hashlib  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import zipfile  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
import v3_a12_eo_skill as E0  # noqa: E402

OUT = HERE / "runs" / "a12" / "symm"; OUTC = HERE / "runs" / "a12" / "covariates_r4"
R4COV = ["elev_m", "slope_deg", "northness", "eastness", "ndvi_pre_median", "ls_ndvi_pre_median", "prevseason_peak_ndvi", "prev_yield_median"]
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
P_ENS = int(os.environ.get("A12_P", "8"))


def perms(ncol, P, tag):
    import v3_core as K
    if tag == "V4-perm":
        out = [list(range(ncol)), list(range(1, ncol)) + [0]]
        out += [K.seed_of(f"V4-perm|{j}").permutation(ncol).tolist() for j in range(2, P)]
    else:
        out = [K.seed_of(f"{tag}|{j}").permutation(ncol).tolist() for j in range(P)]
    return out


class SymQM:
    """X0: (n, 1 + p) with rate in column 0 (base order). P fits; raw predictions averaged, then sort + monotone envelope."""

    def __init__(self, X0, y, plist):
        import v3_core as K
        ok = np.isfinite(y); self.plist, self.fits = plist, []
        for pm in plist:
            mono = [1 if c == 0 else 0 for c in pm]; Z = X0[ok][:, pm]; ms = []
            for q in K.QUANTILES:
                m, _ = K._make_regressor(q, mono); m.fit(Z, y[ok]); ms.append(m)
            self.fits.append(ms)

    def predict_grid(self, Xcov, rates):
        G, R = len(Xcov), len(rates); X0 = np.c_[np.tile(np.asarray(rates, float), G), np.repeat(Xcov, R, 0)]
        P = np.mean([np.stack([m.predict(X0[:, pm]) for m in ms], -1) for pm, ms in zip(self.plist, self.fits)], 0)
        return np.maximum.accumulate(np.sort(P, -1).reshape(G, R, 3), axis=1)


def _cols(setname):
    import v3_realdata as RD
    return R4COV if setname == "R4SET9" else list(RD.UCOLS) + ["ndvi_pre_missing"]


def task(args):
    target, setname, ens, k, P = args
    import v3_core as K
    from v3_a12_cdf import shortfall_prob
    D = E0._D; d = D[target]; N = len(d["Y"]); cols = _cols(setname)
    if k is None:
        tr = None; ref = np.ones(N, bool)
    else:
        rng = K.seed_of(f"V3-A12-E1|{target}|{k}"); pr = rng.permutation(N); tr = np.zeros(N, bool); tr[pr[:int(round(0.3 * N))]] = True; ref = tr
    Xs, ys = [], []
    for fy, dd in D.items():
        if fy == target and tr is None:
            continue
        X = np.c_[dd["r"], dd["C"][cols].to_numpy(float)]; y = dd["Y"]
        if fy == target:
            X, y = X[tr], y[tr]
        Xs.append(X); ys.append(y)
    pl = perms(1 + len(cols), P, "V4-perm" if ens == "A" else "V4-perm-alt")
    t0 = time.perf_counter(); M = SymQM(np.concatenate(Xs), np.concatenate(ys), pl); te = np.ones(N, bool) if tr is None else ~tr
    Qg = M.predict_grid(d["C"][cols].to_numpy(float)[te], d["rates"]); tfit = time.perf_counter() - t0
    idx = np.arange(te.sum()); Qo = Qg[idx, d["A"][te]]
    Yr = d["Y"][ref]; at = d["A"][ref] == d["base"]; med = float(np.median(Yr)); tau0 = (float(np.median(Yr[at])) if at.any() else med) - 0.05 * med
    y = d["Y"][te]; p0 = shortfall_prob(Qo, np.full(len(y), tau0))
    tau = Qg[:, d["base"], 1] - 0.05 * med; ok = Qg[..., 1] >= tau[:, None] - 1e-12; dh = np.where(ok.any(1), ok.argmax(1), d["base"])
    return pd.DataFrame({"target": target, "set": setname, "ens": ens, "split": -1 if k is None else k, "cell_id": d["C"].cell_id.to_numpy()[te],
                         "pin50": E0.pinball(y, Qo[:, 1], 0.5), "b0": (p0 - (y < tau0)) ** 2, "short0": (y < tau0).astype(int), "p_short0": p0,
                         "rec_lower": dh != d["base"], "t_fit_s": tfit})


def test(P):
    import multiprocessing as mp
    import v3_core as K
    OUT.mkdir(parents=True, exist_ok=True); t0 = time.time()
    A9 = perms(9, P, "V4-perm"); B9 = perms(9, P, "V4-perm-alt"); assert not ({tuple(p) for p in A9} & {tuple(p) for p in B9}), "ensembles not disjoint"
    ks = list(range(E0.NSPLIT)) + [None]
    tasks = [(fy, "R4SET9", e, k, P) for fy in E0.DEV for e in ("A", "B") for k in ks] + [(fy, "PROD14", "A", k, P) for fy in E0.DEV for k in ks]
    with mp.get_context("spawn").Pool(int(os.environ.get("A12_WORKERS", "20")), initializer=E0._init) as pool:
        parts = pool.map(task, tasks, chunksize=1)
    X = pd.concat(parts, ignore_index=True); X["design"] = np.where(X.split >= 0, "E1", "E2"); X.to_csv(OUT / f"SYMM_CELLS_P{P}.csv.gz", index=False)
    acc = []
    for (tg, dz), g in X[X.set == "R4SET9"].groupby(["target", "design"]):
        a = g[g.ens == "A"].set_index(["split", "cell_id"]).rec_lower; b = g[g.ens == "B"].set_index(["split", "cell_id"]).rec_lower.reindex(a.index)
        dis = (a != b).groupby(level=0).mean()
        acc.append({"target": tg, "design": dz, "mean_disagreement": float(dis.mean()), "max_disagreement": float(dis.max()),
                    "rec_lower_share_A": float(a.mean()), "rec_lower_share_B": float(b.mean())})
    ACC = pd.DataFrame(acc); e1 = ACC[ACC.design == "E1"]
    accept = bool((e1.mean_disagreement <= 0.05).all())
    cmp = []
    for (tg, dz), g in X[X.ens == "A"].groupby(["target", "design"]):
        c = {s: q.groupby("cell_id")[["pin50", "b0"]].mean() for s, q in g.groupby("set")}; j = c["R4SET9"].join(c["PROD14"], rsuffix="_P", how="inner")
        for m in ("pin50", "b0"):
            dl = (j[m] - j[m + "_P"]).to_numpy(); lo, hi = E0.boot_ci(dl, f"V3-A12-E-boot|symm|{dz}|{tg}|{m}")
            cmp.append({"target": tg, "design": dz, "metric": m, "n_cells": len(j), "R4SET9": float(j[m].mean()), "PROD14": float(j[m + "_P"].mean()),
                        "diff_R4SET9_minus_PROD14": float(dl.mean()), "boot95_lo": lo, "boot95_hi": hi, "worse": bool(lo > 0)})
    CMP = pd.DataFrame(cmp); worse_n = int(CMP[(CMP.design == "E1") & (CMP.metric == "pin50")].worse.sum())
    ACC.to_csv(OUT / f"SYMM_ACCEPTANCE_P{P}.csv", index=False); CMP.to_csv(OUT / f"SYMM_SET_COMPARISON_P{P}.csv", index=False)
    meta = {"created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "P": P, "wall_s": round(time.time() - t0, 1),
            "ensemble_A_R4SET9": [[(["rate_kg_ha"] + R4COV)[i] for i in p] for p in A9], "ensemble_B_R4SET9": [[(["rate_kg_ha"] + R4COV)[i] for i in p] for p in B9],
            "i_acceptance": {"rule": "mean E1 cell-decision disagreement A vs B <= 5% on every DEV field", "accept": accept,
                             "per_field_E1": e1.set_index("target").mean_disagreement.to_dict()},
            "ii_set_rule": {"rule": "R4SET9 frozen unless worse than PROD14 on E1 pinball-0.5 on >= 3 of 4 DEV fields (bootstrap interval above 0)",
                            "fields_worse": worse_n, "R4SET9_frozen": worse_n < 3},
            "t_fit_median_s_per_task": float(X.groupby(["target", "set", "ens", "split"]).t_fit_s.first().median()),
            "code_sha256": {f: sha(HERE / f) for f in ("v3_a12_symm.py", "v3_a12_eo_skill.py", "v3_a12_cdf.py", "v3_core.py")},
            "outputs": {p.name: sha(p) for p in sorted(OUT.glob(f"SYMM_*_P{P}.csv*"))}}
    (OUT / f"SYMM_META_P{P}.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
    pd.set_option("display.width", 220); print(ACC.round(4).to_string(index=False)); print(CMP.round(4).to_string(index=False)); print(json.dumps({k_: meta[k_] for k_ in ("i_acceptance", "ii_set_rule", "t_fit_median_s_per_task")}, indent=1))


def runtime(P):
    import v3_analysis as VA
    import v3_sim_driver as SD
    from v3_generator import generate
    grid = SD.load_grid(); res = []
    for cid in ("A-field:sec1west_2016|D2|K0_base", "B:6D7C|D2|K0_base", "B:B0CF|D2|K0_base"):
        if cid not in grid:
            continue
        cfg = SD.make_cfg(grid[cid]); w = generate(cfg, 0, year=0); cv = SD.cluster_view(w); F, E = SD.build_field(cfg, w, cv, f"sim|{cid}|0")
        t = time.perf_counter(); VA.fit(F); t1 = time.perf_counter() - t
        X0 = np.c_[F.rates[F.A[F.train]], F.X[F.train]]; t = time.perf_counter()
        M = SymQM(X0, F.Y[F.train], perms(X0.shape[1], P, "V4-perm")); M.predict_grid(F.X, F.rates); tp = time.perf_counter() - t
        res.append({"config": cid, "n_train": int(F.train.sum()), "n_cells": len(F.A), "single_fit_s": t1, f"symm_P{P}_s": tp, "ratio": tp / t1})
    OUT.mkdir(parents=True, exist_ok=True); (OUT / f"SYMM_RUNTIME_P{P}.json").write_text(json.dumps(res, indent=1), encoding="utf-8"); print(json.dumps(res, indent=1))


def prev_yield():
    import v3_covariates as V
    from pyproj import Transformer
    fy = "sec35middle_2018"; f = "FarmerB_YL_YLD_2016_FarmerBFarmsInFarmerBFamilyLLCsec35middleWheatHrdRdWtr.zip"; col, yr = "vryieldvol", 2016
    z = np.load(HERE / "runs" / "design_cells" / f"cellid_{fy}.npz"); cid = z["cid"]; valid = set(z["valid_ids"].tolist()); x0, y1, res = float(z["x0"]), float(z["y1"]), float(z["res"]); H, W = cid.shape
    zf = zipfile.ZipFile(V.RAWY / f); nm = [n for n in zf.namelist() if not n.startswith("__MACOSX")]
    rows = V.read_dbf(zf.read([n for n in nm if n.lower().endswith(".dbf")][0])); pts = V.read_pts(zf.read([n for n in nm if n.lower().endswith(".shp")][0]))
    prj = zf.read([n for n in nm if n.lower().endswith(".prj")][0]).decode("latin1"); geo = prj.startswith("GEOGCS"); tow = Transformer.from_crs("EPSG:4326", "EPSG:32612", always_xy=True)
    vals, X, Y = [], [], []
    for r, p in zip(rows, pts):                              # identical to v3_covariates.run (year filter on isotime / time)
        if p is None:
            continue
        t = r.get("isotime") or r.get("time") or ""
        if not t.startswith(str(yr)) and str(yr) not in t[-6:]:
            continue
        try:
            v = float(r[col])
        except (TypeError, ValueError, KeyError):
            continue
        x, y = tow.transform(*p) if geo else p; vals.append(v); X.append(x); Y.append(y)
    vals, X, Y = np.array(vals), np.array(X), np.array(Y); okv = (vals > 0) & (vals < np.percentile(vals[vals > 0], 99.5))
    ri = ((y1 - Y[okv]) // res).astype(int); ci = ((X[okv] - x0) // res).astype(int); ins = (ri >= 0) & (ri < H) & (ci >= 0) & (ci < W)
    dfy = pd.DataFrame({"cell": cid[ri[ins], ci[ins]], "y": vals[okv][ins]}); dfy = dfy[dfy.cell.isin(valid)]
    yc = dfy.groupby("cell").y.agg(prev_yield_median="median", prev_yield_npts="size").reset_index(); yc["cell_id"] = [f"{fy}_c{int(c):05d}" for c in yc.cell]
    C = pd.read_csv(HERE / "runs" / "design_cells" / "V3_CELLS.csv"); C = C[C.field_year == fy][["cell_id"]]; assert set(yc.cell_id) <= set(C.cell_id)
    out = C.merge(yc[["cell_id", "prev_yield_median", "prev_yield_npts"]], on="cell_id", how="left"); OUTC.mkdir(parents=True, exist_ok=True)
    fp = OUTC / f"PREV_YIELD_{fy}.csv"; out.to_csv(fp, index=False)
    man = {"field_year": fy, "source_file": f, "source_sha256": sha(V.RAWY / f), "column": col, "year_filter": yr, "status_of_source": "sec35middle 2016 outcome file, SPENT",
           "rule": "D.3 as v3_covariates.run", "n_points_used": int(okv.sum()), "n_points_in_grid": int(ins.sum()), "cells": len(out),
           "cells_with_value": int(out.prev_yield_median.notna().sum()), "output_sha256": sha(fp), "script_sha256": sha(Path(__file__))}
    (OUTC / f"PREV_YIELD_MANIFEST_{fy}.json").write_text(json.dumps(man, indent=1), encoding="utf-8"); print(json.dumps(man, indent=1))


if __name__ == "__main__":
    m = sys.argv[1]; Pn = int(sys.argv[2]) if len(sys.argv) > 2 else P_ENS
    {"test": lambda: test(Pn), "runtime": lambda: runtime(Pn), "prev_yield": prev_yield}[m]()

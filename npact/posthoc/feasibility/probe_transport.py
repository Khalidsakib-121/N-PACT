"""Read-only, OUTCOME-FREE (for the target year) probe of cross-season calibration: learner trained on the SOURCE year (all its
yield cells, observed rates) + the DEV pool minus both years; recommendation groups on ALL target-year region cells; count-only
zero-failure bound and its design probability under the reconstructed complete-randomization law (MC over permutations of the
target's realized rate multiset). Target yields are NOT read. Writes nothing."""
import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); import _paths as PP  # noqa: E402  [release] repository-relative paths
PP.redirect()   # [release] frozen modules read data/real (r6_y4_placebo_v3.SRC)
import numpy as np, pandas as pd
import r6_y4_placebo_v3 as Y
import v3_core as K
import v3_a12_symm as SY
SRC = Y.SRC; LB = 1.12085
PAIRS = [("henrys_2016", "henrys_2018"), ("sec1west_2016", "sec1west_2019"), ("sec1east_2017", "sec1east_2019"), ("sec35middle_2016", "sec35middle_2018")]
At = pd.read_csv(SRC / "runs/design_cells/V3_CELLS_ATOMS.csv"); C = pd.read_csv(SRC / "runs/design_cells/V3_CELLS.csv")
Pl = pd.read_csv(SRC / "runs/a12/v4_real_export/TRAIN_POOL_DEV_R4SET9.csv", na_values=["NaN"]).merge(
    pd.read_csv(SRC / "runs/a12/v4_real_export/TRAIN_POOL_DEV_YIELD.csv"), on=["field_year", "cell_id"])


def lbs_map(fy):
    if fy == "henrys_2018":
        return {a: a for a in Y.H18_ATOMS}, Y.H18_BASE
    a = At[At.field_year == fy]; return dict(zip(a.atom_native.astype(float), a.atom_lbsN.astype(float))), float(a[a.is_base.astype(bool)].atom_native.iloc[0])


def target_design(fy):
    if fy == "henrys_2018":
        R = pd.read_csv(SRC / "runs/a12/v4_real_export/H18_REGION_112.csv"); return R.cell_id.to_numpy(), R.assigned_atom_native.to_numpy(float)
    c = C[(C.field_year == fy) & C.keepF2.astype(bool)]; return c.cell_id.to_numpy(), c.atom_native.to_numpy(float)


rng = np.random.default_rng(7)
for src_fy, tgt in PAIRS:
    t0 = time.perf_counter()
    P = Y.population(src_fy, "B")                                   # source-year yield cells (its own observed rates below)
    lm_s, std_s = lbs_map(src_fy); lm_t, std_t = lbs_map(tgt)
    if src_fy == "henrys_2016":
        cc = C[C.field_year == src_fy].set_index("cell_id")
    else:
        cc = C[C.field_year == src_fy].set_index("cell_id")
    rate_s = cc.loc[P["ids"], "atom_native"].to_numpy(float)
    for mode in ("relative", "absolute"):
        if mode == "relative":
            xr = rate_s / std_s; pool_r = Pl.rate_std.to_numpy(float)
        else:                                                         # absolute kg N/ha / 100 (pool converted with its own std)
            xr = np.array([lm_s[a] for a in rate_s]) * LB / 100.0
            pool_r = None
        pl = Pl[~Pl.field_year.isin([src_fy, tgt])]
        if mode == "absolute":
            pr = []
            for fy, g in pl.groupby("field_year", sort=False):
                lm, sd = lbs_map(fy); pr.append(g.rate_std.to_numpy(float) * lm[sd] * LB / 100.0)
            pool_r = np.concatenate(pr)
        else:
            pool_r = pl.rate_std.to_numpy(float)
        Xp = pl[Y.COLS].to_numpy(float).copy(); Xp[:, 0] = pool_r
        Xtr = np.r_[np.c_[xr, P["X"]], Xp]; ytr = np.r_[P["y"], pl.yield_bu_ac.to_numpy(float)]
        ids_t, rate_t = target_design(tgt); Xt = Y.build_r4set9(tgt, ids_t)
        atoms = np.array(sorted(set(rate_t))); base = int(np.argmin(np.abs(atoms - std_t)))
        grid = atoms / std_t if mode == "relative" else np.array([lm_t[a] for a in atoms]) * LB / 100.0
        M = SY.SymQM(Xtr, ytr, SY.perms(9, 64, "V4-perm")[:16]); Q = M.predict_grid(Xt, grid)
        delta = K.DELTA_FRAC * float(np.median(P["y"]))             # 5% of the SOURCE-year median (no target yield)
        cand = np.ones(len(atoms), bool)
        tau, d, g = K.prescribe(Q, grid, base, delta, cand)
        A = np.searchsorted(atoms, rate_t)
        rec = d != base; grp = sorted(set(d[rec].tolist()))
        def bnd(Aa):
            ks = [(int(((d == r) & (Aa == r)).sum()), int(((d == r) & (Aa != r)).sum())) for r in grp]
            U = sum(u for _, u in ks); return None if U == 0 else sum(u / U / (k + 1) for k, u in ks)
        b = bnd(A); sims = [bnd(rng.permutation(A)) for _ in range(20000)]
        pf = {e: float(np.mean([s is not None and s <= e + 1e-12 for s in sims])) for e in (0.2, 0.1)}
        print(f"{src_fy}->{tgt} [{mode}] N_t {len(ids_t)} rates_t {dict(zip(atoms.tolist(), np.bincount(A).tolist()))} std {std_t} | "
              f"rec lower {int(rec.sum())} groups {[(atoms[r], int((d == r).sum()), int(((d == r) & (A == r)).sum())) for r in grp]} | "
              f"realized count-only bound {None if b is None else round(b, 3)} | P_feas eps.2 {pf[0.2]:.3f} eps.1 {pf[0.1]:.3f} | t {time.perf_counter() - t0:.0f}s", flush=True)
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

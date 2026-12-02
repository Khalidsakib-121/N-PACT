"""XS (cross-season henrys 2016 -> 2018) shared pipeline. Spec: XS_SPEC.md (sha256 595340c2...; freeze log row 2026-11-29T12:37:03Z).
Read-only use of production code. Contains NO henrys 2018 outcome access: the outcome loader lives in xs_stage2.py / xs_selfcheck.py.
Learner = v3_a12_symm.SymQM computed order-by-order in worker processes (<= 6), averaged in the frozen order with np.mean over the
list (arithmetically identical to SymQM.predict_grid)."""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import hashlib  # noqa: E402
import math  # noqa: E402
import sys  # noqa: E402
from pathlib import Path  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1])); import _paths as PP  # noqa: E402  [release] repository-relative paths
V3 = PP.V3; R6 = PP.R6   # [release] were absolute paths
for _p in (str(V3), str(R6)):
    if _p not in sys.path:
        sys.path.insert(0, _p)
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

HERE = Path(__file__).resolve().parent   # [release] code + spec folder (the original wrote its outputs here too)
OUT = PP.out_dir("crossseason")   # [release] output folder (was an absolute path)
FIX = PP.V4X; PREP = PP.PREP   # [release] data/real byte copies (were absolute paths)
PP.redirect()   # [release] the frozen modules read data/real
ATOMS = np.array([0.0, 17.8, 42.9, 75.2, 88.2]); BASE = 3; LB = 1.12085; UREA = 0.46
COUNTS = {0.0: 6, 17.8: 24, 42.9: 26, 75.2: 25, 88.2: 31}
COLS = ["rate_std", "elev_m", "slope_deg", "northness", "eastness", "ndvi_pre_median", "ls_ndvi_pre_median", "prevseason_peak_ndvi", "prev_yield_median"]
H16_STD_NATIVE = 188.7
PIN = {FIX / "H18_REGION_112.csv": "27208621cdf58cc2c41aaa0141f2d5f0bdcd80cba9dafcaeebbc92e1c4e574a6",
       FIX / "H18_COV_R4SET9.csv": "4b2bba3d92c77731005e7a64dc7bd00731f95ccdeffa17e60f029ee6240a7fcc",
       FIX / "TRAIN_POOL_DEV_R4SET9.csv": "3c701f27d1686f44e02bf9232205013afccc04dff37fd8a6db7e1f821cb40379",
       FIX / "TRAIN_POOL_DEV_YIELD.csv": "f51aead10b187e50e871f8ec8ea1e07de06893fe29b41081ffb2fad1c1439401",
       PP.MANIFEST: "f0c14a02b2a43fe54ffc90a77a1916650f4136e4416ead4b78a6148c9bde8feb",
       V3 / "v3_core.py": "4ef7c2b31679fc7a6e57461f535c0ebdd26b07669402c4f9d787cc87144f2653",   # [release 1.1.0] corrected module; archived original 8d22507c; its released copy npact/frozen/v3_core.py (08e6fe25) differs only in a redacted name
       V3 / "v3_a12_symm.py": "7a3b0834d9c3d6d97bfe4964ef8e9d37c50e1556ac9f9ec248b0097a79d775ac",
       V3 / "v3_a12_h18.py": "e3aa2a8861d7deea00d9d6e4eb060490296b97506fa50eb481cf72a1adcf3696",
       V3 / "v3_realdata.py": "11602eb1ceca6d107e8d2e04483282f16443754dc72d06a723655785cc35dea6",
       V3 / "v3_a12_split.py": "b8dfa2efb2c005ed6cc2a3e6b2e3b2ab54366c31c0369baf76b13ac46b9f6835",
       V3 / "v3_a12_endpoints.py": "fab503abc0447da857e4eea8aca4e77156bfaf512c64717f270457b091df9310",
       R6 / "r6_y4_placebo_v3.py": "e7df54c34cc2b049cd8aa683c8bddae387706a1b321435a66691e7a19275aef0"}
SPEC_SHA = "595340c252a4a840e4687202baf14964e55971f8aa2dfae11ba127334a875ac7"
SPEC_SHA_RELEASE = "22896b2808842302ecc934f527aa70f48a07c2f81784d8c53bed5d0ed224ac66"   # [release 1.1.0] the shipped spec differs from the logged one only in a project name removed for anonymous review
WORKERS = 6
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()


def check_pins():
    for p, h in PIN.items():
        assert sha(p) == h, f"pin {p}"
    assert sha(HERE / "XS_SPEC.md") == SPEC_SHA_RELEASE   # [release] spec next to the code, "XS_SPEC.md changed after freeze"
    return {str(p): h for p, h in PIN.items()}


# ------------------------------------------------------------------------------------------ design and covariates (no outcomes)
def load_h18_design():
    import v3_a12_split as SPL
    R = pd.read_csv(FIX / "H18_REGION_112.csv"); ids = R.cell_id.to_numpy()
    assert len(R) == 112 and "henrys_2018_c01291" not in set(ids)
    assert {float(k): int(v) for k, v in R.assigned_atom_native.value_counts().items()} == COUNTS
    A = np.searchsorted(ATOMS, R.assigned_atom_native.to_numpy()); assert np.allclose(ATOMS[A], R.assigned_atom_native)
    C = pd.read_csv(FIX / "H18_COV_R4SET9.csv", na_values=["NaN"]).set_index("cell_id").loc[ids]
    assert np.allclose(C.rate_std.to_numpy(), ATOMS[A] / ATOMS[BASE])
    tr0, fo = SPL.hash_split("henrys_2018", ids.tolist(), 0.0); assert not tr0.any()
    fa, fb = fo == "a", fo == "b"; assert int(fa.sum()) == 52 and int(fb.sum()) == 60
    return ids, A, C[COLS[1:]].to_numpy(float), fa, fb


def load_pool():
    """369 DEV pool rows (file order), R4SET9 with rate_std, yields from TRAIN_POOL_DEV_YIELD (asserted = production RD.cell_table)."""
    import v3_realdata as RD
    P = pd.read_csv(FIX / "TRAIN_POOL_DEV_R4SET9.csv", na_values=["NaN"]); assert len(P) == 369
    Yf = pd.read_csv(FIX / "TRAIN_POOL_DEV_YIELD.csv")
    y = P.merge(Yf, on=["field_year", "cell_id"], how="left").yield_bu_ac.to_numpy(float)
    ys = []
    for fy, g in P.groupby("field_year", sort=False):                   # production load_pool path
        Ct, _ = RD.cell_table(fy, "all", "yield_bu_ac"); ys.append(g.cell_id.map(Ct.set_index("cell_id").yield_bu_ac))
    y_prod = pd.concat(ys).loc[P.index].to_numpy(float)
    assert np.isfinite(y).all() and np.array_equal(y, y_prod), "pool yields != production"
    return P[COLS].to_numpy(float), y, P.field_year.value_counts().to_dict()


def load_h16():
    """henrys 2016 A3 design-stable core, non-missing yields, recorded rates (y4_source fixtures, sha-asserted)."""
    import r6_y4_placebo_v3 as Y
    P = Y.population("henrys_2016", "B")
    C = pd.read_csv(Y.src("runs/design_cells/V3_CELLS.csv")); C = C[C.field_year == "henrys_2016"].set_index("cell_id")
    at = pd.read_csv(Y.src("runs/design_cells/V3_CELLS_ATOMS.csv")); at = at[at.field_year == "henrys_2016"]
    assert float(at[at.is_base.astype(bool)].atom_native.iloc[0]) == H16_STD_NATIVE
    rate = C.loc[P["ids"], "atom_native"].to_numpy(float)
    X = np.c_[rate / H16_STD_NATIVE, P["X"]]; y = P["y"]; assert np.isfinite(y).all()
    return {"ids": P["ids"], "X": X, "y": y, "rate_native": rate}


# ------------------------------------------------------------------------------------------ learner (parallel by order)
def orders(which):
    import v3_core as K
    import v3_a12_symm as SY
    if which == 1:
        return SY.perms(9, 64, "V4-perm")
    return [K.seed_of(f"V4-perm|{j}").permutation(9).tolist() for j in range(64, 128)]


def _order_task(args):
    """one order of SymQM: three quantile fits on X0[:, pm], raw predictions on the grid rows (same code path as SymQM)."""
    import v3_core as K
    X0, y0, pm, Xgrid = args
    mono = [1 if c == 0 else 0 for c in pm]; Z = X0[:, pm]; ms = []
    for q in K.QUANTILES:
        m, _ = K._make_regressor(q, mono); m.fit(Z, y0); ms.append(m)
    return np.stack([m.predict(Xgrid[:, pm]) for m in ms], -1)


def fit_predict_many(jobs, pool):
    """jobs: dict name -> (Xtr, ytr, plist, Xcov, rates). Returns dict name -> Q (G, R, 3), identical to SymQM(Xtr, ytr, plist).predict_grid."""
    flat, meta = [], {}
    for name, (Xtr, ytr, plist, Xcov, rates) in jobs.items():
        ok = np.isfinite(ytr); G, R = len(Xcov), len(rates)
        Xg = np.c_[np.tile(np.asarray(rates, float), G), np.repeat(Xcov, R, 0)]
        meta[name] = (len(flat), len(plist), G, R)
        flat += [(Xtr[ok], ytr[ok], pm, Xg) for pm in plist]
    raws = pool.map(_order_task, flat, chunksize=1)
    out = {}
    for name, (i0, n, G, R) in meta.items():
        P = np.mean(raws[i0:i0 + n], 0)
        out[name] = np.maximum.accumulate(np.sort(P, -1).reshape(G, R, 3), axis=1)
    return out


def make_pool():
    import multiprocessing as mp
    return mp.get_context("spawn").Pool(WORKERS)


# ------------------------------------------------------------------------------------------ groups, bounds, design probability
def groups(d, A, sel, base=BASE):
    out = []
    for r in sorted(set(d[sel & (d != base)].tolist())):
        D = int((sel & (d == r)).sum()); k = int((sel & (d == r) & (A == r)).sum())
        out.append({"rate": float(ATOMS[r]), "idx": int(r), "D": D, "k": k, "u": D - k})
    return out


def count_bound(gr):
    U = sum(g["u"] for g in gr)
    return None if U == 0 else float(sum(g["u"] / U / (g["k"] + 1) for g in gr))


def exact_pfeas(n1, n2, eps, N=112, c1=24, c2=26):
    """P over complete randomization (counts fixed) that the zero-failure count-only bound is <= eps, given group sizes n1
    (recommended 17.8) and n2 (recommended 42.9); k1 = #G1 assigned 17.8, k2 = #G2 assigned 42.9. Exact (integer counts)."""
    from math import comb
    n0 = N - n1 - n2; tot = comb(N, c1) * comb(N - c1, c2); hit = 0
    for k1 in range(0, min(n1, c1) + 1):
        for i in range(0, min(n2, c1 - k1) + 1):
            r0 = c1 - k1 - i
            if r0 > n0:
                continue
            w1 = comb(n1, k1) * comb(n2, i) * comb(n0, r0)
            for k2 in range(0, min(n2 - i, c2) + 1):
                gr = [g for g in ({"k": k1, "u": n1 - k1, "D": n1}, {"k": k2, "u": n2 - k2, "D": n2}) if g["D"] > 0]
                b = count_bound(gr)
                if b is None or b > eps + 1e-12:
                    continue
                for j in range(0, min(n1 - k1, c2 - k2) + 1):
                    r2 = c2 - k2 - j
                    if r2 < 0 or r2 > n0 - r0:
                        continue
                    hit += w1 * comb(n2 - i, k2) * comb(n1 - k1, j) * comb(n0 - r0, r2)
    return hit / tot


def mc_pfeas(d, A, eps, rng, M=20000, base=BASE):
    sel = np.ones(len(d), bool); hits = 0
    for _ in range(M):
        b = count_bound(groups(d, rng.permutation(A), sel, base)); hits += (b is not None and b <= eps + 1e-12)
    return hits / M


def label_np(label, any_prescribed):
    if any_prescribed:
        return label
    return "vacuous (nothing prescribed)" if label == "certified" else f"{label} (nothing prescribed)"


def finite(x):
    return float(x) if np.isfinite(x) else "inf"
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

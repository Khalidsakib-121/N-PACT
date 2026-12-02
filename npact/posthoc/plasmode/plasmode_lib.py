r"""plasmode_lib.py  VERSION a  -- real-field plasmode of N-PACT (known-truth potential yields planted on real on-farm cells).

POST HOC, EXPLORATORY. Planted responses are artificial; the baseline equals each cell's observed yield; the design is declared.
Specification: PLASMODE_SPEC.md (sha256 logged in Updates/UPDATES_FREEZE_LOG.md before any planted outcome was generated).

Components
  fields        the 8 yield-bearing field-years, population "B" of the Y4 placebo (r6_y4_placebo_v3.population: analysis region,
                cells with a yield, R4SET9 covariates, elevation terciles, hash split 'V4-split' 30% training); centroids from V3_CELLS;
                historical applied rate in kg N/ha (atom_lbsN x 1.12085; henrys 2018 native lb N/ac x 1.12085) for the LOFO fit only.
  tables        Y_i(a) = Y_i^obs * g_i(a) / g_i(97.3): g = the generator_v7 per-cell response (soil N, response rate, plateau, penalty,
                dose-specific residuals; scenario shifts verbatim), latent surfaces = mix of a real-covariate index and a Gaussian
                random field on the real centroids; or the LOFO pooled quadratic-plateau fitted on the other 7 field-years.
  designs       CR5 (complete randomization, 5 rates), TWO (80 vs 97.3), STR (CR5 within elevation terciles).
  adapter       the released N-PACT path (v3_a12_runner._install(16) -> v3_analysis.fit = SymQM P=16; delta; candidate_atoms;
                v3_core.prescribe; v3_core.crc_fixedcount on the full calibration set), as npact_runner_a.py's direct-call checks.
  scorer        2,000 redraws of the calibration assignment (within strata), trained model fixed; rule (3), rule (3) without +1
                (r6_y4_rules.noplus1_lambda), uncertified; exact R_cert by a hypergeometric dynamic programme for single-group worlds.
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys  # noqa: E402

sys.dont_write_bytecode = True
import hashlib  # noqa: E402
import math  # noqa: E402
from math import comb  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1])); import _paths as PP  # noqa: E402  [release] repository-relative paths
V3 = PP.V3; R6 = PP.R6   # [release] were absolute paths
for _p in (str(R6), str(V3)):
    if _p not in sys.path:
        sys.path.insert(0, _p)
GEN_V7 = PP.GEN_V7   # [release] was an absolute path
PP.redirect()   # [release] r6_y4_placebo_v3 reads data/real
PIN = {   # production modules (identical to the V7 runner's released pins)
    V3 / "v3_core.py": "4ef7c2b31679fc7a6e57461f535c0ebdd26b07669402c4f9d787cc87144f2653",   # [release 1.1.0] corrected module; archived original 8d22507c; its released copy npact/frozen/v3_core.py (08e6fe25) differs only in a redacted name
    V3 / "v3_analysis.py": "71cb093e3b6a31ae2091acadb2b349eda3112da9f161ae9601733913c4ae489d",
    V3 / "v3_sim_driver.py": "3e381916de4a67d6fddde8e929a856ebc92dd5b1440d2a5d30731583a3f34c2f",
    V3 / "v3_a12_split.py": "b8dfa2efb2c005ed6cc2a3e6b2e3b2ab54366c31c0369baf76b13ac46b9f6835",
    V3 / "v3_a12_runner.py": "c38dec609fc4fbffc89737034b070cc257a7285d88b771609bdc3b98f5556664",
    V3 / "v3_a12_symm.py": "7a3b0834d9c3d6d97bfe4964ef8e9d37c50e1556ac9f9ec248b0097a79d775ac",
    R6 / "r6_y4_rules.py": None,          # prefix-checked below (Y4 pin c1660c7a)
    R6 / "r6_y4_placebo_v3.py": None,
}
FIELDS = ("henrys_2016", "henrys_2018", "sec35middle_2016", "sec35middle_2018", "sec1west_2016", "sec1west_2019",
          "sec1east_2017", "sec1east_2019")
RATES5 = np.array([20.4, 40.0, 60.0, 80.0, 97.3]); RATES2 = np.array([80.0, 97.3])
A_STD = 97.3
SCENARIOS = (("surplus", "cov"), ("surplus", "grf"), ("heterogeneous", "cov"), ("heterogeneous", "grf"),
             ("limited", "cov"), ("limited", "grf"), ("lofo", "-"))
DESIGNS = ("CR5", "TWO", "STR")
EPS = (0.10, 0.20)
RULES = ("R3", "NOPLUS1", "UNCERT")
INFO_W = {"cov": 0.8, "grf": 0.2}           # weight of the real-covariate index in each latent surface
SIGMA_M = {"s": 3 * 40.0, "w": 5 * 40.0, "t": 6 * 40.0}   # generator_v7 gaussian_filter sigmas (cells) x 40 m cells
# generator_v7 constants (verbatim; asserted against the file text below)
SOIL_SHIFT = {"surplus": 19.0, "heterogeneous": 0.0, "limited": -25.0}
K_FACTOR = {"surplus": 1.0, "heterogeneous": 1.0, "limited": 0.55}
PLATEAU_SHIFT = {"surplus": -8.0, "heterogeneous": 0.0, "limited": 25.0}
LB = 1.12085
TAG = "PLASMODE-v1"

sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()


def check_pins():
    for p, h in PIN.items():
        got = sha(p)
        if h is not None:
            assert got == h, f"pin {p.name}: {got}"
    assert sha(R6 / "r6_y4_rules.py").startswith("c1660c7a")
    txt = GEN_V7.read_text(encoding="utf-8")
    for line in ('SOIL_SHIFT = {"surplus": 19.0, "heterogeneous": 0.0, "limited": -25.0}',
                 'K_FACTOR = {"surplus": 1.0, "heterogeneous": 1.0, "limited": 0.55}',
                 'PLATEAU_SHIFT = {"surplus": -8.0, "heterogeneous": 0.0, "limited": 25.0}',
                 "soil = np.clip(45 + 13 * s + 5 * w + SOIL_SHIFT[sc], 4, 105)",
                 "moisture = np.clip(.55 + .12 * w + .035 * s, .2, .9)",
                 "ymax = np.clip(3.55 + 1.25 * moisture + .22 * s + .10 * t, 2.2, 5.3)",
                 "k = np.clip(.016 + .004 * moisture + .002 * s, .009, .029) * K_FACTOR[sc]",
                 "k = k * np.clip(1 + .28 * s, .55, 1.45)",
                 "plateau = np.clip(92 + 12 * w + 7 * s + PLATEAU_SHIFT[sc], 60, 125)",
                 "penalty = .00018 * np.maximum(a - plateau, 0.) * (.35 + .25 * np.maximum(s, -1))",
                 "soil = np.clip(soil + 15 * np.sin(4 * np.pi * x / side), 4, 105)"):
        assert line in txt, f"generator_v7 text changed: {line}"
    import importlib.util
    assert importlib.util.find_spec("lightgbm") is None, "lightgbm importable: learner backend would switch"
    return {str(p.name): sha(p) for p in PIN} | {"generator_v7.py": sha(GEN_V7)}


def rng_of(tag):
    h = hashlib.sha256(f"{TAG}|{tag}".encode()).digest()
    return np.random.default_rng(np.random.SeedSequence(int.from_bytes(h[:16], "little")))


# ------------------------------------------------------------------------------------------------ fields
_FIELDS = {}


def load_field(fy):
    if fy in _FIELDS:
        return _FIELDS[fy]
    import pandas as pd
    import r6_y4_placebo_v3 as Y
    P = Y.population(fy, "B")
    ids = np.array([str(i) for i in P["ids"]])
    C = pd.read_csv(Y.src("runs/design_cells/V3_CELLS.csv")).set_index("cell_id")
    c = C.reindex(ids); assert c.centroid_x.notna().all()
    xy = c[["centroid_x", "centroid_y"]].to_numpy(float)
    if fy == "henrys_2018":
        Rg = pd.read_csv(Y.src("runs/a12/v4_real_export/H18_REGION_112.csv")).set_index("cell_id")
        rate_kg = Rg.reindex(ids).assigned_atom_native.to_numpy(float) * LB
    else:
        At = pd.read_csv(Y.src("runs/design_cells/V3_CELLS_ATOMS.csv")); At = At[At.field_year == fy]
        lbs = dict(zip(At.atom_native.astype(float), At.atom_lbsN.astype(float)))
        rate_kg = np.array([lbs[float(a)] for a in c.atom_native.to_numpy(float)]) * LB
    assert np.isfinite(rate_kg).all() and np.isfinite(P["y"]).all()
    F = {"fy": fy, "ids": ids, "y": np.asarray(P["y"], float), "X": np.asarray(P["X"], float), "terc": np.asarray(P["terc"], int),
         "train": np.asarray(P["train"], bool), "xy": xy, "rate_kg_hist": rate_kg, "n": len(ids)}
    _FIELDS[fy] = F
    return F


# ------------------------------------------------------------------------------------------------ planted tables
def _z(v):
    v = np.asarray(v, float); m = np.isfinite(v)
    out = np.zeros(len(v))
    if m.sum() >= 2 and np.nanstd(v[m]) > 0:
        out[m] = (v[m] - v[m].mean()) / v[m].std()
    return out


def _index(X, cols):
    Z = np.column_stack([_z(X[:, c]) for c in cols if np.isfinite(X[:, c]).sum() >= 2])
    return _z(Z.mean(1)) if Z.size else np.zeros(len(X))


def grf(xy, sigma, rng):
    d2 = ((xy[:, None, :] - xy[None, :, :]) ** 2).sum(-1)
    Cm = np.exp(-d2 / (4 * sigma * sigma)) + 1e-6 * np.eye(len(xy))
    L = np.linalg.cholesky(Cm)
    return _z(L @ rng.standard_normal(len(xy)))


def v7_relative_table(F, sc, info, rep):
    """per-cell relative response g_i(a)/g_i(97.3) on RATES5 (generator_v7 formulas, noise_mult = 1 for the dose residuals)."""
    rg = rng_of(f"{F['fy']}|{sc}|{info}|r{rep:03d}|potential")
    X, n = F["X"], F["n"]; w8 = INFO_W[info]
    Zs = _index(X, [0, 7]); Zw = _index(X, [4, 5, 6])          # elev + previous yield;  S2 / Landsat / fallow-peak NDVI
    Gs, Gw, Gt = (grf(F["xy"], SIGMA_M[k], rg) for k in ("s", "w", "t"))
    mix = lambda Z, G: _z(math.sqrt(w8) * Z + math.sqrt(1 - w8) * G)
    s, w, t = mix(Zs, Gs), mix(Zw, Gw), mix(Zs, Gt)
    xf = (F["xy"][:, 0] - F["xy"][:, 0].min()) / max(np.ptp(F["xy"][:, 0]), 1e-9)   # x / side  in [0, 1]
    soil = np.clip(45 + 13 * s + 5 * w + SOIL_SHIFT[sc], 4, 105)
    if sc == "heterogeneous":
        soil = np.clip(soil + 15 * np.sin(4 * np.pi * xf), 4, 105)
    moisture = np.clip(.55 + .12 * w + .035 * s, .2, .9)
    ymax = np.clip(3.55 + 1.25 * moisture + .22 * s + .10 * t, 2.2, 5.3)
    k = np.clip(.016 + .004 * moisture + .002 * s, .009, .029) * K_FACTOR[sc]
    if sc == "heterogeneous":
        k = k * np.clip(1 + .28 * s, .55, 1.45)
    plateau = np.clip(92 + 12 * w + 7 * s + PLATEAU_SHIFT[sc], 60, 125)
    di, ds, dc = rg.normal(0, .018, n), rg.normal(0, .012, n), rg.normal(0, .006, n)
    cols = []
    for a in RATES5:
        ybase = ymax * (1 - np.exp(-k * (np.minimum(a, plateau) + soil)))
        z = (a - RATES5.mean()) / (RATES5.max() - RATES5.min())
        resid = di + ds * z + dc * (z * z - .08)
        pen = .00018 * np.maximum(a - plateau, 0.) * (.35 + .25 * np.maximum(s, -1))
        cols.append(np.maximum(.2, ybase + resid - pen))
    g = np.column_stack(cols)
    lat = {"soil_mean": float(soil.mean()), "plateau_mean": float(plateau.mean()), "k_mean": float(k.mean()),
           "corr_s_index": float(np.corrcoef(s, Zs)[0, 1]) if Zs.std() > 0 else float("nan")}
    return g / g[:, [4]], lat


def lofo_fit(target):
    """pooled quadratic-plateau on kg N/ha with field fixed effects, on the OTHER 7 field-years' observed (rate, yield):
    y_fi / median_f = alpha_f + b * h(x; x0), h = min(x, x0) - min(x, x0)^2 / (2 x0), b >= 0; x0 by grid search (20..250 by 1)."""
    others = [f for f in FIELDS if f != target]
    xs, ys, gs = [], [], []
    for j, f in enumerate(others):
        F = load_field(f); xs.append(F["rate_kg_hist"]); ys.append(F["y"] / np.median(F["y"])); gs.append(np.full(F["n"], j))
    x, y, g = np.concatenate(xs), np.concatenate(ys), np.concatenate(gs)
    Dm = np.eye(len(others))[g]; best = None
    for x0 in np.arange(20.0, 250.0 + 1e-9, 1.0):
        m = np.minimum(x, x0); h = m - m * m / (2 * x0)
        Z = np.c_[Dm, h]; coef, *_ = np.linalg.lstsq(Z, y, rcond=None)
        if coef[-1] < 0:
            coef = np.r_[np.linalg.lstsq(Dm, y, rcond=None)[0], 0.0]
        sse = float(((y - np.c_[Dm, h] @ coef) ** 2).sum())
        if best is None or sse < best[0] - 1e-12:
            best = (sse, float(x0), coef.copy())
    sse0 = float(((y - Dm @ np.linalg.lstsq(Dm, y, rcond=None)[0]) ** 2).sum())
    sse, x0, coef = best; b = float(coef[-1]); abar = float(coef[:-1].mean())
    hh = lambda a: np.minimum(a, x0) - np.minimum(a, x0) ** 2 / (2 * x0)
    rel = (abar + b * hh(RATES5)) / (abar + b * hh(A_STD))
    return {"target": target, "others": others, "n": int(len(y)), "x0": x0, "b": b, "abar": abar, "sse": sse, "sse_fe_only": sse0,
            "r2_vs_fe": 1 - sse / sse0, "rel_curve_rates5": rel.tolist(), "loss_at_80_pct": float(100 * (1 - rel[3]))}


def potential_table(F, sc, info, rep, lofo=None):
    """(n, 5) planted potential yields on RATES5 in bu/ac; column 4 (97.3) = observed yield."""
    if sc == "lofo":
        rel = np.tile(np.asarray(lofo["rel_curve_rates5"], float), (F["n"], 1)); lat = {}
    else:
        rel, lat = v7_relative_table(F, sc, info, rep)
    Yp = F["y"][:, None] * rel
    assert np.array_equal(Yp[:, 4], F["y"])
    return Yp, lat


# ------------------------------------------------------------------------------------------------ designs
def _counts(n, R, order):
    c = np.full(R, n // R);
    for j in order[: n % R]:
        c[j] += 1
    return c


def assign(F, design, rep):
    """declared fixed-count design; returns rates, base, A (index into rates), pi (n, R), strata (None or labels), col (into RATES5)."""
    rng = rng_of(f"{F['fy']}|{design}|r{rep:03d}|assignment"); n = F["n"]
    if design == "TWO":
        rates, col = RATES2, np.array([3, 4]); groups = [np.arange(n)]; strata = None
    else:
        rates, col = RATES5, np.arange(5)
        groups = [np.arange(n)] if design == "CR5" else [np.flatnonzero(F["terc"] == s) for s in (0, 1, 2)]
        strata = None if design == "CR5" else F["terc"].copy()
    R = len(rates); order = list(range(R - 1, -1, -1))          # remainder cells go to the standard rate first, then downwards
    A = np.full(n, -1); pi = np.zeros((n, R))
    for gidx in groups:
        c = _counts(len(gidx), R, order); lab = np.repeat(np.arange(R), c); A[gidx[rng.permutation(len(gidx))]] = lab
        pi[gidx] = c / len(gidx)
    assert (A >= 0).all()
    return rates, R - 1, A, pi, strata, col


# ------------------------------------------------------------------------------------------------ N-PACT adapter (released path)
_REL = {}


def released():
    if _REL:
        return _REL
    import v3_core as K
    import v3_analysis as VA
    import v3_a12_split as SPL
    import v3_a12_symm as SY
    import v3_a12_runner as RN
    import v3_sim_driver as SD
    import r6_y4_rules as RL
    for m in (K, VA, SPL, SY, RN, SD):
        assert Path(m.__file__).resolve().parent == V3.resolve(), m.__file__
    assert tuple(K.EPS) == EPS and K.DELTA_FRAC == 0.05 and tuple(K.QUANTILES) == (0.1, 0.5, 0.9) and SD.B_N == 0.0
    reg, label = K._make_regressor(0.5, [0] * 8 + [1]); assert label == "sklearn-HGB"
    RN._install(16)
    assert VA.fit.__name__ == "sym_fit" and K.eval_folds.__name__ == "hash_folds" and RN._CTX["P"] == 16
    _REL.update(K=K, VA=VA, SPL=SPL, SY=SY, RN=RN, SD=SD, RL=RL)
    return _REL


def npact_decide(key, ids, X, rates, A, Y, train, base, pi, strata, tag):
    """the released one-field path; returns tau, d, s, delta, lam {eps}, candidate labels; learner sees observed data only."""
    R = released(); K, VA, RN, SD, SY = R["K"], R["VA"], R["RN"], R["SD"], R["SY"]
    G = len(ids); RN._CTX["ids"] = np.asarray(ids); RN._CTX["key"] = key
    F = VA.FieldData(tag=tag, X=X, rates=np.asarray(rates, float), A=np.asarray(A, int), Y=np.asarray(Y, float), pi=pi,
                     train=np.asarray(train, bool).copy(), base=base, cost_ratio=K.COST_RATIO_T_HA_PER_KG_HA,
                     price_per_yield_unit=SD.USD_PER_T, group=None, crc_strata=strata, xy=None, N_pop=G)
    M, Q = VA.fit(F); cal = F.cal
    assert len(M.fits) == 16 and M.plist == SY.perms(1 + X.shape[1], 16, "V4-perm")
    for ms in M.fits:
        assert all(type(m).__name__ == "HistGradientBoostingRegressor" and int(m.n_iter_) == 300 for m in ms)
    delta = K.DELTA_FRAC * float(np.median(F.Y[F.train]))
    folds = K.eval_folds(cal, f"V3-evalfold|{F.tag}"); n_fold = int(min(folds[0].sum(), folds[1].sum()))
    piA = VA.pi_atoms(F, cal); out = {"delta": delta, "lam": {}, "cand_label": {}, "Q": Q}
    ref = None
    for e in EPS:
        cand, B, feas, label = K.candidate_atoms(piA, F.base, e - SD.B_N, n_fold, rates_ok=None)
        tau, d, s = K.prescribe(Q, F.rates, F.base, delta, cand)
        if ref is None:
            ref = (tau, d, s)
        else:
            assert all(np.array_equal(a, b) for a, b in zip(ref, (tau, d, s))), "tau/d/s differ across eps (candidate restriction)"
        out["lam"][e] = K.crc_fixedcount(s, d, F.A, F.Y, tau, cal, strata, F.base, e - SD.B_N)
        out["cand_label"][e] = label
    out["tau"], out["d"], out["s"] = ref
    return out


# ------------------------------------------------------------------------------------------------ scoring
def rule3_literal(margin, d, a, fail, strata, base, eps):
    """rule (3) written from the paper's text (independent of v3_core): groups = stratum x recommended lower rate."""
    rec = d != base; st = np.zeros(len(d), int) if strata is None else np.asarray(strata)
    groups = []; U = 0
    for key in sorted(set(zip(st[rec].tolist(), d[rec].tolist()))):
        Dg = rec & (st == key[0]) & (d == key[1]); O = Dg & (a == d); k = int(O.sum()); u = int(Dg.sum()) - k; U += u
        groups.append((k, u, margin[O & fail]))
    if U == 0:
        return math.inf
    Lam = np.unique(margin[rec & np.isfinite(margin)]); lhs = np.zeros(len(Lam))
    for k, u, fm in groups:
        nf = (fm[:, None] >= Lam[None, :]).sum(0) if len(fm) else np.zeros(len(Lam))
        lhs += (u / U) * (nf + 1) / (k + 1)
    ok = lhs <= eps + 1e-12
    return float(Lam[np.argmax(ok)]) if ok.any() else math.inf


def lam_rule(rule, s, d, A, Yobs, tau, strata, base, eps):
    R = released(); sel = np.ones(len(d), bool)
    if rule == "R3":
        return R["K"].crc_fixedcount(s, d, A, Yobs, tau, sel, strata, base, eps)
    if rule == "NOPLUS1":
        return R["RL"].noplus1_lambda(s, d, A, Yobs, tau, sel, strata, base, eps)
    return -math.inf                                                     # UNCERT: every recommended cell is cut


def exact_single_group(sD, failD, Ncal_s, m_d, eps):
    """exact E[R] of rule (3) for a world with ONE recommendation group (size D) inside its stratum: k ~ Hyp(Ncal_s, m_d, D) and,
    given k, the observed members are a uniform k-subset (Lemma S10). Ties in margins handled exactly (DP over margin levels)."""
    D = len(sD); vals = np.unique(sD)[::-1]
    levels = [(int((failD & (sD == v)).sum()), int((~failD & (sD == v)).sum())) for v in vals]
    ER = 0.0; tot_p = 0.0
    for k in range(0, min(D, m_d) + 1):
        pk = comb(m_d, k) * comb(Ncal_s - m_d, D - k) / comb(Ncal_s, D) if D - k <= Ncal_s - m_d else 0.0
        tot_p += pk
        if pk == 0 or k == D:
            continue
        fstar = max([f for f in range(k + 1) if (f + 1) / (k + 1) <= eps + 1e-12], default=-1)
        if fstar < 0:
            continue
        states = {(0, 0): (1, 0)}; acc = 0; rem = D
        for Fl, Nl in levels:
            rem -= Fl + Nl; new = {}
            for (j, c), (W, S) in states.items():
                for x in range(Fl + 1):
                    cx = comb(Fl, x); c2 = c + x
                    for y in range(Nl + 1):
                        j2 = j + x + y
                        if j2 > k:
                            break
                        cf = cx * comb(Nl, y)
                        if c2 <= fstar:
                            Wn, Sn = new.get((j2, c2), (0, 0)); new[(j2, c2)] = (Wn + W * cf, Sn + S * cf + W * cf * (Fl - x))
                        elif k - j2 <= rem:
                            acc += S * cf * comb(rem, k - j2)
            states = new
        acc += sum(S for (j, c), (W, S) in states.items() if j == k)
        ER += pk * (acc / comb(D, k)) / (D - k)
    assert abs(tot_p - 1) < 1e-9
    return ER


def exact_uncert_single_group(failD, Ncal_s, m_d):
    D = len(failD); Fn = int(failD.sum())
    pD = comb(m_d, D) * comb(Ncal_s - m_d, 0) / comb(Ncal_s, D) if D <= m_d else 0.0
    return (Fn / D) * (1 - pD)


def redraws(a, strata, rng, M):
    """M re-drawn calibration assignments: within each stratum (sorted labels) a uniform permutation of the realized rates.
    With one stratum this is exactly the V7 scorer's a[rng.permutation(n_cal)]."""
    if strata is None:
        for _ in range(M):
            yield a[rng.permutation(len(a))]
        return
    labs = sorted(set(strata.tolist())); idx = [np.flatnonzero(strata == l) for l in labs]
    for _ in range(M):
        am = a.copy()
        for ix in idx:
            am[ix] = a[ix][rng.permutation(len(ix))]
        yield am


def score_world(dec, Ypot, a, strata, rates, base, rng, M, n_literal=200):
    """dec: calibration-cell arrays (ordered by cell id): d, s, tau; Ypot (n_cal, R) planted yields on the design's rates; a: realized
    calibration rates. Returns per (rule, eps) dicts + eps-free truth context."""
    d, s, tau = dec["d"], dec["s"], dec["tau"]; nc = len(d); idx = np.arange(nc); rec = d != base
    delta = dec["delta"]
    fail = rec & (Ypot[idx, d] < tau)
    lossgt = rec & (Ypot[:, base] - Ypot[idx, d] > delta)
    saved_cell = np.where(rec, rates[base] - rates[d], 0.0)
    okr = Ypot >= (Ypot[:, base] - delta)[:, None]
    oracle = float((rates[base] - rates[okr.argmax(1)]).mean())
    st = np.zeros(nc, int) if strata is None else strata
    gkeys = sorted(set(zip(st[rec].tolist(), d[rec].tolist())))
    ctx = {"n_cal": nc, "n_rec_cal": int(rec.sum()), "n_groups": len(gkeys), "delta": delta, "oracle_saved_cal": oracle,
           "shortfall_at_std_cal": float((Ypot[:, base] < tau).mean()), "fail_share_rec": float(fail[rec].mean()) if rec.any() else float("nan"),
           "lossgt_share_rec": float(lossgt[rec].mean()) if rec.any() else float("nan"),
           "median_yobs_minus_tau": float(np.median(Ypot[idx, a] - tau)), "d_counts_cal": np.bincount(d, minlength=len(rates)).tolist()}
    # realized-assignment group counts and feasibility term
    U0 = 0; terms = []
    for key in gkeys:
        Dg = rec & (st == key[0]) & (d == key[1]); k = int((Dg & (a == d)).sum()); u = int(Dg.sum()) - k; U0 += u; terms.append((k, u))
    ctx["groups_realized"] = [list(map(int, g)) + list(t) for g, t in zip(gkeys, terms)]
    ctx["feas_term"] = float(sum((u / U0) / (k + 1) for k, u in terms)) if U0 else float("nan")
    acc = {(r, e): {"R": np.zeros(M), "ne": 0, "ncut": 0, "nfail_cut": 0, "nloss_cut": 0, "saved": np.zeros(M), "cutshare": np.zeros(M)}
           for r in RULES for e in EPS}
    lit_mis = 0
    out = {}

    def evaluate(am, lam):
        on = rec & (s >= lam); un = rec & (am != d); U = int(un.sum())
        R = float((on & un & fail).sum()) / U if U else 0.0
        return on, R
    # realized assignment
    Yo = Ypot[idx, a]
    for e in EPS:
        for r in RULES:
            lam = lam_rule(r, s, d, a, Yo, tau, strata, base, e); on, Rr = evaluate(a, lam)
            if r == "R3":
                lit_mis += int(rule3_literal(s, d, a, fail, strata, base, e) != lam)
                assert lam == dec["lam"][e], f"scorer lambda {lam} != adapter {dec['lam'][e]}"
            out[(r, e)] = {"lam": lam, "nonempty": int(on.any()), "R_realized": Rr, "u_plus": U0, "n_cut": int(on.sum()),
                           "cut_share": float(on.mean()), "n_saved_cal": float(saved_cell[on].sum() / nc),
                           "fail_among_cut": float(fail[on].mean()) if on.any() else float("nan"),
                           "lossgt_among_cut": float(lossgt[on].mean()) if on.any() else float("nan")}
    for m, am in enumerate(redraws(a, strata, rng, M)):
        Yo = Ypot[idx, am]
        for e in EPS:
            for r in RULES:
                lam = lam_rule(r, s, d, am, Yo, tau, strata, base, e); on, Rm = evaluate(am, lam)
                if r == "R3" and m < n_literal:
                    lit_mis += int(rule3_literal(s, d, am, fail, strata, base, e) != lam)
                A_ = acc[(r, e)]; A_["R"][m] = Rm; n_on = int(on.sum())
                A_["ne"] += int(n_on > 0); A_["ncut"] += n_on; A_["nfail_cut"] += int((on & fail).sum()); A_["nloss_cut"] += int((on & lossgt).sum())
                A_["saved"][m] = saved_cell[on].sum() / nc; A_["cutshare"][m] = n_on / nc
    for (r, e), A_ in acc.items():
        Rv = A_["R"]
        out[(r, e)].update({"R_cert_mc": float(Rv.mean()), "R_cert_mc_se": float(Rv.std(ddof=1) / math.sqrt(M)),
                            "share_draws_nonempty": A_["ne"] / M, "R_draws_max": float(Rv.max()), "R_draws_p95": float(np.quantile(Rv, .95)),
                            "share_draws_R_gt_eps": float((Rv > e).mean()), "n_saved_mc": float(A_["saved"].mean()),
                            "cut_share_mc": float(A_["cutshare"].mean()),
                            "fail_among_cut_mc": A_["nfail_cut"] / A_["ncut"] if A_["ncut"] else float("nan"),
                            "lossgt_among_cut_mc": A_["nloss_cut"] / A_["ncut"] if A_["ncut"] else float("nan"), "M": M})
    # exact R_cert for single-group worlds
    if len(gkeys) == 1:
        key = gkeys[0]; Dg = rec & (st == key[0]) & (d == key[1]); sm = st == key[0]
        Ns = int(sm.sum()); md = int((sm & (a == key[1])).sum())
        for e in EPS:
            out[("R3", e)]["R_cert_exact"] = exact_single_group(s[Dg], fail[Dg], Ns, md, e)
            out[("UNCERT", e)]["R_cert_exact"] = exact_uncert_single_group(fail[Dg], Ns, md)
    elif len(gkeys) == 0:
        for e in EPS:
            for r in RULES:
                out[(r, e)]["R_cert_exact"] = 0.0
    ctx["rule3_literal_mismatch"] = lit_mis
    return out, ctx
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

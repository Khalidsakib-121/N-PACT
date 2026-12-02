"""eff_common.py -- shared estimators for EFFECT_SPEC.md (sha256 8fdbe263...; freeze log 2026-11-29T19:02:25Z).
Neyman difference in means, Welch interval, exact / Monte Carlo randomization test, constant-effect randomization interval."""
import hashlib
import itertools
import math
from math import comb
from pathlib import Path

import numpy as np
from scipy import stats

SPEC_SHA = "8fdbe2633ef85d17b5f248d594c70957e85e61c487071c2fd682cc16fd96db98"
SPEC_SHA_RELEASE = "e5f411058abc2d9ea07f1dec5348dd8ec4d8e381aec5ee25b802d25bfafd41c0"   # [release] the shipped spec differs from the logged one only in one scrubbed interpreter path
import sys  # noqa: E402  [release]
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); import _paths as PP  # noqa: E402  [release] repository-relative paths
HERE = Path(__file__).resolve().parent   # [release] code + spec folder
OUT = PP.out_dir("effect")   # [release] output folder (outputs were written to the code folder)
Z975 = 1.959964
BU_AC_TO_T_HA = 60 * 0.45359237 / 1000 / 0.40468564224      # 0.0672511 t/ha per bu/ac (wheat, 60 lb bushel)
LB_AC_TO_KG_HA = 1.12085
UREA_N = 0.46
P_WHEAT, P_N = 227.8, 1.57                                   # US$/t, US$/kg N (C_practical_significance.md Sec. 1, US central)
P_WHEAT_RANGE, P_N_RANGE = (170.0, 227.8), (1.34, 1.68)
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()


def seed(tag):
    h = hashlib.sha256(f"EFFECT-v1|{tag}".encode()).digest()
    return np.random.default_rng(np.random.SeedSequence(int.from_bytes(h[:16], "little")))


def check_spec():
    assert sha(HERE / "EFFECT_SPEC.md") == SPEC_SHA_RELEASE, "EFFECT_SPEC.md changed after freeze"   # [release]
    log = PP.FREEZE_LOG.read_text(encoding="utf-8")   # [release]
    assert SPEC_SHA in log, "spec sha not in freeze log"


def neyman(yd, ys):
    """difference in means, conservative Neyman variance, normal and Welch 95% CIs. Requires >= 2 per arm."""
    yd, ys = np.asarray(yd, float), np.asarray(ys, float); nd, ns = len(yd), len(ys)
    est = float(yd.mean() - ys.mean())
    if nd < 2 or ns < 2:
        return {"n_d": nd, "n_std": ns, "est": est, "se": float("nan")}
    vd, vs = yd.var(ddof=1) / nd, ys.var(ddof=1) / ns; V = vd + vs; se = math.sqrt(V)
    df = V * V / ((vd * vd) / (nd - 1) + (vs * vs) / (ns - 1)) if V > 0 else float("inf")
    tq = float(stats.t.ppf(0.975, df)) if np.isfinite(df) else Z975
    return {"n_d": nd, "n_std": ns, "mean_d": float(yd.mean()), "mean_std": float(ys.mean()), "sd_d": float(yd.std(ddof=1)),
            "sd_std": float(ys.std(ddof=1)), "est": est, "se": se, "ci_lo": est - Z975 * se, "ci_hi": est + Z975 * se,
            "welch_df": float(df), "welch_lo": est - tq * se, "welch_hi": est + tq * se}


def _splits(n, k, tag, max_enum=2_000_000, M=200_000):
    """indicator matrix (S, n) of d-arm membership: all C(n,k) splits if <= max_enum, else M uniform random splits."""
    if comb(n, k) <= max_enum:
        S = np.zeros((comb(n, k), n), bool)
        for r, c in enumerate(itertools.combinations(range(n), k)):
            S[r, list(c)] = True
        return S, True
    rng = seed(tag); S = np.zeros((M, n), bool)
    for r in range(M):
        S[r, rng.choice(n, k, replace=False)] = True
    return S, False


def perm_test(yd, ys, tag, max_enum=2_000_000, M=200_000, theta_grid=None):
    """sharp-null randomization test (difference in means) and the constant-effect interval by test inversion."""
    yd, ys = np.asarray(yd, float), np.asarray(ys, float); nd, ns = len(yd), len(ys); n = nd + ns
    S, exact = _splits(n, nd, tag, max_enum, M)
    Sf = S.astype(float)
    # T_pi(theta) is linear in theta: shifted data w = y0 - theta * 1[originally d]; T_pi = T0_pi - theta * c_pi
    y0 = np.r_[yd, ys]; ind = np.r_[np.ones(nd), np.zeros(ns)]
    s0 = Sf @ y0; m = Sf @ ind
    T0 = s0 / nd - (y0.sum() - s0) / ns; c = m / nd - (nd - m) / ns

    def pvals_many(thetas):
        thetas = np.atleast_1d(np.asarray(thetas, float)); res = np.empty(len(thetas))
        for i in range(0, len(thetas), 64):
            th = thetas[i:i + 64][:, None]
            T = T0[None, :] - th * c[None, :]
            Tobs = (yd.mean() - th[:, 0]) - ys.mean()
            res[i:i + 64] = (np.abs(T) >= np.abs(Tobs)[:, None] - 1e-9).mean(1)
        return res
    Tobs0 = yd.mean() - ys.mean()
    p2 = float(pvals_many([0.0])[0]); p1 = float((T0 <= Tobs0 + 1e-9).mean())
    out = {"n_splits": int(len(S)), "exact": exact, "p_two_sided": p2, "p_one_sided_cut_lowers": p1, "min_attainable_p_two_sided": 2 / len(S) if exact else None}
    if theta_grid is not None:
        acc = pvals_many(theta_grid) > 0.05
        if acc.any():
            idx = np.flatnonzero(acc)
            out.update({"rand_ci_lo": float(theta_grid[idx[0]]), "rand_ci_hi": float(theta_grid[idx[-1]]),
                        "rand_ci_contiguous": bool(idx[-1] - idx[0] + 1 == len(idx)),
                        "rand_ci_hits_grid_edge": bool(idx[0] == 0 or idx[-1] == len(theta_grid) - 1)})
        else:
            out.update({"rand_ci_lo": None, "rand_ci_hi": None, "rand_ci_contiguous": None})
    return out


def net_return(theta_bu, lo_bu, hi_bu, dN_lb):
    """per-ha net-return effect of the cut: theta[t/ha]*P_w + N saved[kg N/ha]*P_N, both henrys 2018 unit readings."""
    res = {}
    for reading, f in (("lbN", LB_AC_TO_KG_HA), ("lb_urea", LB_AC_TO_KG_HA * UREA_N)):
        dN = dN_lb * f
        g = lambda th, pw=P_WHEAT, pn=P_N: th * BU_AC_TO_T_HA * pw + dN * pn
        res[reading] = {"N_saved_kg_ha": dN, "N_value_usd_ha": dN * P_N, "yield_value_usd_ha": theta_bu * BU_AC_TO_T_HA * P_WHEAT,
                        "net_usd_ha": g(theta_bu), "net_ci_lo": g(lo_bu) if lo_bu is not None else None,
                        "net_ci_hi": g(hi_bu) if hi_bu is not None else None,
                        "break_even_loss_bu_ac": dN * P_N / P_WHEAT / BU_AC_TO_T_HA,
                        "net_price_corners": {f"Pw{pw}_PN{pn}": g(theta_bu, pw, pn) for pw in P_WHEAT_RANGE for pn in P_N_RANGE}}
    return res
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

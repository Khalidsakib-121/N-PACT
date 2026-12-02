"""v3 comparators P1-P14 (protocol section 2, A0.2; P9 / P14 per 07_literature/V3_COMPARATOR_ALGOS.md, deviations
DEV-P9-1..8, DEV-P14-1). Every comparator returns a policy object evaluated by v3_analysis.evaluate exactly like V3
(R6 cross-fit, R13 betting CI, N saved, net return). Same learner Q, splits, tau and a_std where applicable.
P7 (v2 M6) is DROPPED (amendment A5.2). P9-full per A4.4 / A5.5. Simulation P9 settings per A5.3 (DEV-P9-S1): pass
cfg = {"p9_trees": 300, "p9_tune": False}; real data uses the defaults (2000 trees, tuning grid).
Substitutes stated: P9 R-learner RF (econml/grf unavailable); P10 own GWR implementation (mgwr unavailable); P11 RF
S-learner (pygam unavailable, so no GAM arm).
"""
from __future__ import annotations

import math

import numpy as np
from scipy import optimize

import v3_core as K
from v3_analysis import FixedPolicy, FoldPolicy, LamPolicy

Z90 = 1.6448536269514722          # two-sided 90% band (alpha 0.1): lower bound q50 - z sd


# --------------------------------------------------------------------------------- band comparators P3-P6, P8
def _band_policy(name, F, ctx, lower_fn):
    Q, delta, cand, base = ctx["Q"], ctx["delta"], ctx["cand"], F.base

    def fitfn(sel):                      # A6: shared d (q50 rule); prescribe iff the band's own lower bound clears tau
        lo = lower_fn(sel)
        tau, d, s = K.prescribe(Q, F.rates, base, delta, cand, lower=lo)
        return d, (d != base) & (s >= 0)
    return FoldPolicy(name, fitfn)


def p3_lower(F, Q):
    def f(sel):
        ok = sel & np.isfinite(F.Y); G = len(F.A)
        sc = np.abs(F.Y[ok] - Q[np.arange(G), F.A, 1][ok]); qh = K.conformal_quantile(sc)
        return Q[..., 1] - qh
    return f


def p4_lower(F, Q):
    return lambda sel: K.bands(Q, K.per_dose_cqr(Q, F.A, F.Y, sel, len(F.rates), None))[0]


def p5_lower(F, Q):
    def f(sel):
        ok = sel & np.isfinite(F.Y); qh = K.conformal_quantile(K.cqr_scores(Q, F.A, F.Y)[ok]); return Q[..., 0] - qh
    return f


def p8_lower(F, Q):
    R = len(F.rates)
    return lambda sel: K.bands(Q, K.per_dose_cqr(Q, F.A, F.Y, sel, R, F.group, alpha=K.ALPHA / R))[0]


def _exp_cov(D, sill, rng_, nug):
    return sill * np.exp(-D / rng_) + nug * (D == 0)


def p6_lower(F, Q):
    """Gaussian model-based band: residual e = Y - q50(u, A) on TRAIN + the calibration cells; exponential covariance
    (sill, range, nugget) by Gaussian ML (log-parameters, L-BFGS-B); simple kriging (mean 0) of the residual at every cell;
    lower = q50 + kriged mean - z90 sqrt(kriging variance + nugget)."""
    G = len(F.A); xy = F.xy; q50A = Q[np.arange(G), F.A, 1]

    def f(sel):
        S = np.flatnonzero((sel | F.train) & np.isfinite(F.Y)); e = (F.Y - q50A)[S]
        D = np.hypot(*(xy[S, None, :] - xy[None, S, :]).transpose(2, 0, 1)); v0 = max(float(e.var()), 1e-6)
        dmed = float(np.median(D[D > 0])) if (D > 0).any() else 1.0

        def nll(th):
            sill, rg, nug = np.exp(th); C = _exp_cov(D, sill, rg, nug) + 1e-9 * np.eye(len(S))
            try:
                L = np.linalg.cholesky(C)
            except np.linalg.LinAlgError:
                return 1e12
            a = np.linalg.solve(L, e); return float(a @ a / 2 + np.log(np.diag(L)).sum())
        th0 = np.log([v0 / 2, dmed, v0 / 2])
        r = optimize.minimize(nll, th0, method="L-BFGS-B", bounds=[(np.log(v0 * 1e-3), np.log(v0 * 10)), (np.log(dmed * 0.05), np.log(dmed * 20)),
                                                                   (np.log(v0 * 1e-3), np.log(v0 * 10))])
        sill, rg, nug = np.exp(r.x)
        C = _exp_cov(D, sill, rg, nug) + 1e-9 * np.eye(len(S)); Dx = np.hypot(*(xy[:, None, :] - xy[None, S, :]).transpose(2, 0, 1))
        k = sill * np.exp(-Dx / rg); W = np.linalg.solve(C, k.T)
        mu = W.T @ e; var = np.maximum(sill + nug - np.einsum("ij,ji->i", k, W), 1e-12)
        return Q[..., 1] + mu[:, None] - Z90 * np.sqrt(var)[:, None]
    return f


# --------------------------------------------------------------------------------- EONR comparators P9-P12
def _rf(n_estimators, rs, **kw):
    from sklearn.ensemble import RandomForestRegressor
    return RandomForestRegressor(n_estimators=n_estimators, random_state=rs, n_jobs=1, **kw)


def p9_policy(F, cfg, fitmask=None, name="P9"):
    """P9 Kakimoto et al. 2022 CF_base via the R-learner RF substitute (V3_COMPARATOR_ALGOS.md P9.2). TRAIN only by default;
    fitmask = TRAIN | CAL fold for P9-full (A4.4)."""
    base = F.base; tr = np.flatnonzero(F.train if fitmask is None else fitmask); X = F.X; R = len(F.rates); c = F.cost_ratio
    nt, tune = cfg.get("p9_trees", 2000), cfg.get("p9_tune", True)
    gain = np.zeros((len(F.A), R)); kept = []
    rs = int(K.seed_of(f"V3-P9|{F.tag}").integers(2 ** 31))
    Xf = np.nan_to_num(X, nan=np.nanmedian(X[tr], 0) if len(tr) else 0.0)
    for j in range(R):
        if j == base:
            continue
        Dj = tr[np.isin(F.A[tr], (j, base))]
        if (F.A[Dj] == j).sum() < 5 or (F.A[Dj] == base).sum() < 2:       # DEV-P9-2
            gain[:, j] = -np.inf; continue
        kept.append(j); Xj, Yj, Wj = Xf[Dj], F.Y[Dj], (F.A[Dj] == j).astype(float)
        common = dict(max_samples=0.5, bootstrap=True, oob_score=True)       # DEV-P9-5
        m = _rf(nt, rs, max_features=1.0, min_samples_leaf=5, **common).fit(Xj, Yj); mh = m.oob_prediction_
        e = _rf(nt, rs + 1, max_features=1.0, min_samples_leaf=5, **common).fit(Xj, Wj); eh = np.clip(e.oob_prediction_, 0.05, 0.95)   # DEV-P9-3
        Yt, Wt = Yj - mh, Wj - eh
        leaf, mf = 5, 1.0
        if tune and len(Dj) >= 50:                                           # DEV-P9-7
            best = (np.inf, 5, 1.0); fold = np.arange(len(Dj)) % 5; K.seed_of(f"V3-P9cv|{F.tag}|{j}").shuffle(fold)
            for lf in (5, 10, 20):
                for mfv in (1 / 3, 2 / 3, 1.0):
                    loss = 0.0
                    for k in range(5):
                        a, b = fold != k, fold == k
                        t = _rf(max(200, nt // 10), rs + 2, max_features=mfv, min_samples_leaf=lf, max_samples=0.5, bootstrap=True).fit(
                            Xj[a], Yt[a] / Wt[a], sample_weight=Wt[a] ** 2)
                        loss += float(((Yt[b] - t.predict(Xj[b]) * Wt[b]) ** 2).sum())
                    if loss < best[0]:
                        best = (loss, lf, mfv)
            leaf, mf = best[1], best[2]
        t = _rf(nt, rs + 3, max_features=mf, min_samples_leaf=leaf, max_samples=0.5, bootstrap=True).fit(Xj, Yt / Wt, sample_weight=Wt ** 2)   # DEV-P9-4
        gain[:, j] = t.predict(Xf) - c * (F.rates[j] - F.rates[base])
    order = sorted(range(R), key=lambda a: (abs(a - base), a))                # DEV-P9-8 tie rule
    best = np.full(len(F.A), base); bv = np.zeros(len(F.A))
    for a in order:
        if a == base:
            continue
        better = gain[:, a] > bv + 1e-12; best[better] = a; bv[better] = gain[better, a]
    pol = FixedPolicy(name, best, base); pol.info = {"atoms_kept": kept, "trees": nt, "tuned": tune}
    return pol


def p9_full_policy(F, cfg, cache):
    """P9-full (A4.4 / A5.5): P9 fitted on TRAIN U the calibration set passed by the evaluator (a CAL fold in the R6
    cross-fit; all CAL for the deployed map); evaluated on the held-out fold like every policy."""
    def fitfn(sel):
        key = sel.tobytes()
        if key not in cache:
            cache[key] = p9_policy(F, cfg, fitmask=F.train | sel, name="P9-full").d
        d = cache[key]
        return d, d != F.base
    return FoldPolicy("P9-full", fitfn)


def _argmax_profit(yhat, rates, c, base):
    """yhat (G,R) predicted yield; argmax over atoms of yhat - c*rate; ties -> closest to a_std, then lower."""
    prof = yhat - c * rates[None, :]; R = len(rates)
    order = sorted(range(R), key=lambda a: (abs(a - base), a))
    best = np.full(len(yhat), base); bv = prof[:, base].copy()
    for a in order:
        better = prof[:, a] > bv + 1e-12; best[better] = a; bv[better] = prof[better, a]
    return best


def p10_policy(F):
    """P10 GWR site-specific EONR (Evans et al. 2020; Trevisan et al. 2021), own implementation: at each cell a locally
    weighted quadratic Y = b0 + b1 r + b2 r^2 on the TRAIN cells, adaptive bisquare kernel with k nearest TRAIN cells,
    k chosen by leave-one-out CV over {10, 15, 20, 30, 50, all}; EONR = argmax over atoms of the local fit - c r."""
    tr = np.flatnonzero(F.train); xy = F.xy; r = F.rates[F.A[tr]]; y = F.Y[tr]; n = len(tr)
    Xd = np.c_[np.ones(n), r, r ** 2]

    def local_fit(p, k, exclude=None):
        dd = np.hypot(*(xy[tr] - xy[p]).T)
        if exclude is not None:
            dd = dd.copy(); dd[exclude] = np.inf
        kk = min(k, int(np.isfinite(dd).sum())); hb = np.sort(dd)[kk - 1] + 1e-9
        w = np.where(dd < hb, (1 - (dd / hb) ** 2) ** 2, 0.0)
        A = Xd * w[:, None]; M = Xd.T @ A + 1e-8 * np.eye(3)
        return np.linalg.solve(M, A.T @ y)
    ks = [k for k in (10, 15, 20, 30, 50) if k < n] + [n]
    cv = []
    for k in ks:
        err = 0.0
        for i in range(n):
            b = local_fit(tr[i], k if k < n else n - 1, exclude=i); err += (y[i] - Xd[i] @ b) ** 2
        cv.append(err)
    kbest = ks[int(np.argmin(cv))]
    rr = F.rates; yhat = np.zeros((len(F.A), len(rr)))
    for p in range(len(F.A)):
        b = local_fit(p, kbest); yhat[p] = b[0] + b[1] * rr + b[2] * rr ** 2
    pol = FixedPolicy("P10", _argmax_profit(yhat, rr, F.cost_ratio, F.base), F.base); pol.info = {"k": kbest}
    return pol


def p11_policy(F, cfg):
    """P11 RF EONR (de Lara et al. 2023), RF S-learner on [U, rate] over TRAIN (GAM arm unavailable: pygam missing)."""
    tr = np.flatnonzero(F.train); Xf = np.nan_to_num(F.X, nan=np.nanmedian(F.X[tr], 0))
    m = _rf(cfg.get("p11_trees", 500), int(K.seed_of(f"V3-P11|{F.tag}").integers(2 ** 31)), min_samples_leaf=5).fit(
        np.c_[Xf[tr], F.rates[F.A[tr]]], F.Y[tr])
    G, R = len(F.A), len(F.rates)
    yhat = m.predict(np.c_[np.repeat(Xf, R, 0), np.tile(F.rates, G)]).reshape(G, R)
    return FixedPolicy("P11", _argmax_profit(yhat, F.rates, F.cost_ratio, F.base), F.base)


def p12_policy(F):
    """P12 whole-field quadratic-plateau EONR on TRAIN: Y = a + b min(r, r0) + c min(r, r0)^2 with r0 = -b/(2c) (c < 0),
    least squares; uniform EONR = argmax over atoms of QP(r) - cost r (falls back to the quadratic if no plateau)."""
    tr = np.flatnonzero(F.train); r = F.rates[F.A[tr]]; y = F.Y[tr]
    b0 = np.polyfit(r, y, 2)[::-1]

    def qp(p, x):
        a, b, c = p
        if c < 0:
            x = np.minimum(x, -b / (2 * c))
        return a + b * x + c * x ** 2
    res = optimize.least_squares(lambda p: qp(p, r) - y, b0, method="lm") if len(tr) > 3 else None
    p = res.x if res is not None and res.success else b0
    prof = qp(p, F.rates) - F.cost_ratio * F.rates
    order = sorted(range(len(F.rates)), key=lambda a: (abs(a - F.base), a)); best = F.base
    for a in order:
        if prof[a] > prof[best] + 1e-12:
            best = a
    pol = FixedPolicy("P12", np.full(len(F.A), best), F.base); pol.info = {"qp_params": p.tolist(), "atom": int(best)}
    return pol


# --------------------------------------------------------------------------------- P13, P14
def p13_policy(F, ctx):
    """P13 i.i.d. CRC ignoring the design: unweighted 0/1 losses on the complete cases (A = d or d = a_std), B = 1."""
    d, s, tau, base = ctx["d"], ctx["s"], ctx["tau"], F.base
    obs = (F.A == d) | (d == base)
    h13 = np.where((d != base) & (F.A == d), (F.Y < tau).astype(float), 0.0)
    ch = lambda sel, ok=ctx["feasible"]: K.crc(s, h13, sel & obs, 1.0, ctx["eps_prime"]) if ok else K.INF
    return LamPolicy("P13", d, s, ch, base)


def p14_policy(F, ctx):
    """P14 Jin & Egami (arXiv:2609.17296v1) CPL-sel-power (eq. A.2), binary r vs a_std, known design propensity."""
    Q, tau, base, cand = ctx["Q"], ctx["tau"], F.base, ctx["cand"]
    below = [a for a in range(base) if cand[a]]
    if "p14_r" in F.extra:
        r = F.extra["p14_r"]
    else:
        piA = np.array([np.nanmin(np.where(F.pi[F.cal, a] > 0, F.pi[F.cal, a], np.nan)) if (F.pi[F.cal, a] > 0).any() else 0 for a in range(len(F.rates))])
        ok = [a for a in below if piA[a] >= K.PI_RESTRICT]
        r = min(ok) if ok else (max(below) if below else None)
    G = len(F.A); idx = np.arange(G)
    if r is None:
        return FixedPolicy("P14", np.full(G, base), base)
    mu1 = np.clip(1 - K.fan_cdf(Q[:, r], tau), 0.01, 0.99); mu0 = np.clip(1 - K.fan_cdf(Q[:, base], tau), 0.01, 0.99)   # DEV-P14-1
    gam = np.minimum(1 - mu1, mu0); sel1 = (1 - mu1) <= mu0
    e_cell = F.pi[:, r] / np.where(F.pi[:, r] + F.pi[:, base] > 0, F.pi[:, r] + F.pi[:, base], 1)
    alpha = ctx["eps"]

    def fitfn(sel):
        calc = sel & np.isin(F.A, (r, base)); T = (F.A == r).astype(int); Yb = (F.Y >= tau).astype(int)
        e = e_cell.copy()
        if F.group is None:   # complete randomization: e = n_r / (n_r + n_std) on the calibration cells (a constant)
            nr, ns = int((calc & (T == 1)).sum()), int((calc & (T == 0)).sum()); e[:] = nr / max(nr + ns, 1)
        e = np.clip(e, 1e-6, 1 - 1e-6)
        Yd = T * Yb + (1 - T) * (1 - Yb)
        Gi = np.where(T == 1, sel1, ~sel1)
        w = np.where(sel1, 1 / e, 1 / (1 - e))
        ci = np.flatnonzero(calc & Gi); wi, gi, bad = w[ci], gam[ci], (Yd[ci] == 0)
        den0 = wi.sum()
        order = np.argsort(gi); gs = gi[order]; cw_bad = np.r_[0.0, np.cumsum((wi * bad)[order])]
        k = np.searchsorted(gs, gam, side="right")
        num = w + cw_bad[k]; p = num / (w + den0)
        if den0 == 0:
            p = np.ones(G)
        d = np.where(p <= alpha, r, base)
        return d, d != base
    pol = FoldPolicy("P14", fitfn); pol.info = {"r": int(r)}
    return pol


# --------------------------------------------------------------------------------- registry
def make_comparators(cfg=None):
    cfg = cfg or {}
    skip = set(cfg.get("skip", ()))
    cache = {}

    def comparators(F, ctx):
        Q, base = ctx["Q"], F.base
        out = []
        if "P1" not in skip:
            out.append(FixedPolicy("P1", ctx["d"], base))
        if "P2" not in skip:
            out.append(FixedPolicy("P2", np.full(len(F.A), base), base))
        for nm, fn in (("P3", p3_lower), ("P4", p4_lower), ("P5", p5_lower), ("P8", p8_lower)):
            if nm not in skip:
                out.append(_band_policy(nm, F, ctx, fn(F, Q)))
        if "P6" not in skip and F.xy is not None:
            out.append(_band_policy("P6", F, ctx, p6_lower(F, Q)))
        for nm, fn in (("P9", lambda: p9_policy(F, cfg)), ("P10", lambda: p10_policy(F)), ("P11", lambda: p11_policy(F, cfg)), ("P12", lambda: p12_policy(F))):
            if nm in skip or (nm == "P10" and F.xy is None):
                continue
            if nm not in cache:          # eps-independent (TRAIN-only fits): fitted once per field
                cache[nm] = fn()
            out.append(cache[nm])
        if "P9-full" not in skip:
            out.append(p9_full_policy(F, cfg, cache.setdefault("P9-full", {})))
        if "P13" not in skip:
            out.append(p13_policy(F, ctx))
        if "P14" not in skip:
            out.append(p14_policy(F, ctx))
        return out
    return comparators

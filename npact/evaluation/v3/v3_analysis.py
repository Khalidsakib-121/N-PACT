"""v3 field-level analysis on one field (real or simulated): the primary method (selective prescription + CRC at
eps' = eps - b_n, R12) with its secondaries (LTT, GREG/PPI LTT), comparators, and the evaluation rules:
R6 (2-fold cross-fit within CAL; deployed map from full CAL, in-sample "selection-affected"), R13 (stratified WoR betting
verdict CI), R14 (a_std failure rate, excess risk + LTT-excess), R15 (frontier, net return), R17 (Gamma-sensitivity).
Policies: objects with .name and .fit(sel) -> (d, on); d (G,) atom index, on (G,) bool prescribed (d != a_std).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

import v3_core as K

GAMMAS = (1.25, 1.5)
EPS_EXCESS = (0.05, 0.10)


@dataclass
class FieldData:
    tag: str
    X: np.ndarray                  # (G,p) covariates of the analysis population (randomized-region cells)
    rates: np.ndarray              # (R,) kg N/ha ascending
    A: np.ndarray                  # (G,) assigned atom index
    Y: np.ndarray                  # (G,) outcome (finite)
    pi: np.ndarray                 # (G,R) analyst design probabilities
    train: np.ndarray              # (G,) bool
    base: int
    cost_ratio: float              # yield units per kg N/ha (v3_core.COST_RATIO_*)
    price_per_yield_unit: float    # USD per yield unit (real: 4.06 USD/bu; sim: USD/t)
    group: np.ndarray | None = None          # per-dose Mondrian strata (design-based per-dose layer)
    crc_strata: np.ndarray | None = None     # V3-A1b strata of the analyst (None = one stratum: D2 / real data)
    xy: np.ndarray | None = None
    X_ext: np.ndarray | None = None
    r_ext: np.ndarray | None = None
    y_ext: np.ndarray | None = None
    N_pop: int | None = None
    extra: dict = field(default_factory=dict)

    @property
    def cal(self):
        return ~self.train


class LamPolicy:
    """selective policy with a threshold family: on = (s >= lambda) & (d != a_std), lambda = choose(sel)."""

    def __init__(self, name, d, s, choose, base):
        self.name, self.d, self.s, self.choose, self.base = name, d, s, choose, base

    def fit(self, sel):
        lam = self.choose(sel); self.last_lambda = lam
        return self.d, (self.s >= lam) & (self.d != self.base)


class FixedPolicy:
    def __init__(self, name, d, base):
        self.name, self.d, self.base = name, d, base

    def fit(self, sel):
        return self.d, self.d != self.base


class FoldPolicy:
    def __init__(self, name, fitfn):
        self.name, self.fitfn = name, fitfn

    def fit(self, sel):
        return self.fitfn(sel)


def fit(F: FieldData):
    X, r, y = F.X[F.train], F.rates[F.A[F.train]], F.Y[F.train]
    if F.X_ext is not None and len(F.X_ext):
        X, r, y = np.r_[X, F.X_ext], np.r_[r, F.r_ext], np.r_[y, F.y_ext]
    M = K.QuantileModel(X, r, y)
    return M, M.predict_grid(F.X, F.rates)


def pi_atoms(F: FieldData, sel):
    P = np.where(F.pi[sel] > 0, F.pi[sel], np.nan)
    with np.errstate(all="ignore"):
        return np.nan_to_num(np.nanmin(P, 0), nan=0.0)


def loss_terms(F, d, on, tau):
    """per-cell observed shortfall loss (0/1, valid where observed), observed flag, HT term, and the excess HT term."""
    G = len(d); idx = np.arange(G); pd_ = F.pi[idx, d]; ps = F.pi[:, F.base]
    obs = on & (F.A == d) & (pd_ > 0)
    short = (F.Y < tau).astype(float)
    h = np.where(obs, short / np.where(pd_ > 0, pd_, 1), 0.0)
    std_obs = on & (F.A == F.base) & (ps > 0)
    ex = h - np.where(std_obs, short / np.where(ps > 0, ps, 1), 0.0)
    return short, obs, h, ex


def nr_terms(F, d, on):
    """HT net-return difference vs a_std (yield units): on * [Z_d Y/pi_d - Z_std Y/pi_std - c (r_d - r_std)]."""
    G = len(d); idx = np.arange(G); pd_ = F.pi[idx, d]; ps = F.pi[:, F.base]
    t1 = np.where(on & (F.A == d) & (pd_ > 0), F.Y / np.where(pd_ > 0, pd_, 1), 0.0)
    t0 = np.where(on & (F.A == F.base) & (ps > 0), F.Y / np.where(ps > 0, ps, 1), 0.0)
    return t1 - t0 - np.where(on, F.cost_ratio * (F.rates[d] - F.rates[F.base]), 0.0)


def strata_of(F, d, on):
    g = np.zeros(len(d), int) if F.group is None else np.unique(np.asarray(F.group).astype(str), return_inverse=True)[1]
    return np.where(on, g * 1000 + d, -1)


def evaluate(F, pol, tau, folds, cal, eps, rng_tag):
    G = len(F.A); allc = np.ones(G, bool)
    d, on = pol.fit(cal)
    short, obs, h, ex = loss_terms(F, d, on, tau); nr = nr_terms(F, d, on)
    mean_se = lambda v, sel: (float(v[sel].mean()), float(v[sel].std(ddof=1) / math.sqrt(sel.sum())) if sel.sum() > 1 else K.INF)
    e_in, se_in = mean_se(h, cal)
    sav = np.where(on, F.rates[F.base] - F.rates[d], 0.0)
    elig_share = float(on.mean())
    row = {"policy": pol.name, "eps": eps, "lambda_hat": getattr(pol, "last_lambda", None),
           "risk_insample_selection_affected": e_in, "risk_insample_se": se_in,
           "n_saved_kg_ha_all": float(sav.mean()), "prescribed_share_all": elig_share,
           "excess_insample": mean_se(ex, cal)[0], "netreturn_insample_yield_units": mean_se(nr, cal)[0]}
    # R6 cross-fit + R13 betting CI
    ests, ses, los, his, pts, exs, nrs, savs, lams = [], [], [], [], [], [], [], [], []
    rng = K.seed_of(f"V3-betting|{rng_tag}|{pol.name}|{eps}")
    for tr, te in ((folds[0], folds[1]), (folds[1], folds[0])):
        dk, onk = pol.fit(tr); lams.append(getattr(pol, "last_lambda", None))
        sk, obk, hk, exk = loss_terms(F, dk, onk, tau)
        e, se = mean_se(hk, te); ests.append(e); ses.append(se)
        pt, lo, hi, _ = K.strat_betting_ci(sk, obk, strata_of(F, dk, onk), te, 0.05 / 2, rng)
        pts.append(pt); los.append(lo); his.append(hi)
        exs.append(mean_se(exk, te)[0]); nrs.append(mean_se(nr_terms(F, dk, onk), te)[0])
        savs.append(float(np.where(onk, F.rates[F.base] - F.rates[dk], 0.0)[te].mean()))
    se_cf = math.sqrt(ses[0] ** 2 + ses[1] ** 2) / 2 if all(np.isfinite(ses)) else K.INF
    e_cf = float(np.mean(ests)); lo, hi, pt = float(np.mean(los)), float(np.mean(his)), float(np.mean(pts))
    row.update({"risk_cf": e_cf, "risk_cf_se": se_cf, "risk_cf_normal_lo": e_cf - 1.96 * se_cf, "risk_cf_normal_hi": e_cf + 1.96 * se_cf,
                "risk_cf_poststrat": pt, "risk_cf_betting_lo": lo, "risk_cf_betting_hi": hi, "verdict": K.verdict(lo, hi, pt, eps),
                "lambda_fold_a": lams[0], "lambda_fold_b": lams[1], "excess_cf": float(np.mean(exs)),
                "netreturn_cf_yield_units": float(np.mean(nrs)), "netreturn_cf_usd": float(np.mean(nrs)) * F.price_per_yield_unit,
                "n_saved_kg_ha_cf": float(np.mean(savs))})
    return row, (d, on)


def analyse(F: FieldData, b_n, eps_list=K.EPS, comparators=None, tau_override=None, want_cov=True, want_frontier=True):
    """b_n: the V3-A1b fixed-count correction (R12), REQUIRED. tau_override: R14(i) tau0 sensitivity (scalar)."""
    if b_n is None:
        raise ValueError("b_n (V3-A1b) is required (R12)")
    M, Q = fit(F)
    cal = F.cal; G, R = Q.shape[:2]
    delta = K.DELTA_FRAC * float(np.median(F.Y[F.train]))
    folds = K.eval_folds(cal, f"V3-evalfold|{F.tag}")
    n_fold = int(min(folds[0].sum(), folds[1].sum()))
    piA = pi_atoms(F, cal); N_pop = F.N_pop or G
    rows, art = [], {"delta": delta, "backend": M.backend, "n_train_learner": M.n_train, "b_n": b_n, "per_eps": {}}
    for eps in eps_list:
        epsp = eps - b_n
        cand, B, feas, clabel = K.candidate_atoms(piA, F.base, epsp, n_fold, rates_ok=F.extra.get("cand_mask"))
        if tau_override is None:
            tau, d, s = K.prescribe(Q, F.rates, F.base, delta, cand)
        else:
            Q0 = Q.copy(); Q0[:, F.base, 1] = tau_override + delta
            tau, d, s = K.prescribe(Q0, F.rates, F.base, delta, cand)
        h = K.ht_terms(d, tau, F.A, F.Y, F.pi, F.base)
        f, g = K.ppi_terms(Q, d, tau, F.A, F.pi, F.base)
        common = {"eps": eps, "eps_prime": epsp, "candidate_set": clabel, "feasible": feas, "B": B, "n_cal": int(cal.sum()),
                  "n_fold": n_fold, "delta": delta, "N_pop": N_pop, "tau_mode": "tau(u)" if tau_override is None else "tau0"}
        crc_ch = lambda sel, s=s, h=h, B=B, e=epsp, ok=feas: K.crc(s, h, sel, B, e) if ok else K.INF
        fc_ch = lambda sel, s=s, d=d, tau=tau, e=epsp: K.crc_fixedcount(s, d, F.A, F.Y, tau, sel, F.crc_strata, F.base, e)

        def percell_fit(sel, s=s, d=d, tau=tau, e=epsp):
            st, lam = K.crc_fixedcount_percell(s, d, F.A, F.Y, tau, sel, F.crc_strata, F.base, e)
            thr = np.array([lam.get((int(a), int(b)), K.INF) for a, b in zip(st, d)])
            return d, (s >= thr) & (d != F.base)
        pols = [LamPolicy("V3-CRC", d, s, fc_ch, F.base),                       # PRIMARY (V3-A1b, exact, b_n = 0)
                FoldPolicy("V3-CRC-percell", percell_fit),
                LamPolicy("IPW-CRC", d, s, crc_ch, F.base),                     # original section-1 HT rule, secondary
                LamPolicy("V3-LTT", d, s, lambda sel, s=s, h=h, B=B, ok=feas: K.ltt(s, h, sel, B, eps, N_pop) if ok else K.INF, F.base),
                LamPolicy("V3-LTT-GREG", d, s, lambda sel, s=s, h=h, f=f, g=g, ok=feas: K.ltt_ppi(s, h, f, g, sel, eps) if ok else K.INF, F.base)]
        ctx = {"Q": Q, "M": M, "delta": delta, "cand": cand, "eps": eps, "eps_prime": epsp, "B": B, "tau": tau, "d": d, "s": s,
               "feasible": feas}
        if F.extra.get("law_weight") is not None:      # V3-A1d certified arm for restricted designs (D5)
            lw = F.extra["law_weight"]
            pols.append(FoldPolicy("V3-CRC-D5cert", lambda sel, s=s, d=d, tau=tau, e=epsp: (
                d, K.crc_restricted(s, d, F.A, F.Y, tau, sel, F.crc_strata, F.base, e, lw) & (d != F.base))))
        if comparators is not None:
            pols += comparators(F, ctx)
        deployed = {}
        for pol in pols:
            row, (dd, on) = evaluate(F, pol, tau, folds, cal, eps, F.tag)
            deployed[pol.name] = (dd.copy(), on.copy())
            row.update(common)
            if F.extra.get("pi_hat") is not None:                              # A4.1 estimated-propensity sensitivity
                _, _, h_hat, _ = loss_terms(FieldData(**{**F.__dict__, "pi": F.extra["pi_hat"]}), dd, on, tau)
                row["risk_insample_pihat"] = float(h_hat[cal].mean())
            if isinstance(pol, LamPolicy) and (pol.name.startswith("V3") or pol.name == "IPW-CRC"):
                fg = K.ppi_terms(Q, dd, tau, F.A, F.pi, F.base); lam = pol.last_lambda
                est, se, th = K.greg_risk(pol.s, h, fg[0], fg[1], cal, lam)
                row.update({"risk_greg_insample": est, "risk_greg_se": se, "greg_theta": th})
            rows.append(row)
        # R17 Gamma-sensitivity: IPW-CRC as pre-stated (h x Gamma, B x Gamma); the primary fixed-count rule with the observed
        # failures inflated by Gamma (worst-case odds), and the verdict-CI upper bound x Gamma (capped at 1)
        for Gm in GAMMAS:
            hG = h * Gm
            chs = {"IPW-CRC": lambda sel, s=s, hG=hG, B=B * Gm, e=epsp, ok=feas: K.crc(s, hG, sel, B, e) if ok else K.INF,
                   "V3-CRC": lambda sel, s=s, d=d, tau=tau, e=epsp, Gm=Gm: _fc_gamma(s, d, F, tau, sel, e, Gm)}
            for nm, ch in chs.items():
                r = evaluate(F, LamPolicy(f"{nm}|Gamma{Gm}", d, s, ch, F.base), tau, folds, cal, eps, F.tag)[0]
                r.update(common)
                for k in ("risk_cf", "risk_cf_normal_hi", "risk_insample_selection_affected"):
                    r[k] = r[k] * Gm
                r["risk_cf_betting_hi"] = min(1.0, r["risk_cf_betting_hi"] * Gm)
                r["verdict"] = K.verdict(r["risk_cf_betting_lo"], r["risk_cf_betting_hi"], r["risk_cf_poststrat"] * Gm, eps); rows.append(r)
        # R14(iii) LTT on the excess risk (V3 family), Hoeffding on [-1/pi_std, 1/pi_d]
        _, _, _, ex_all = loss_terms(F, d, d != F.base, tau)
        pstd = float(piA[F.base]) if piA[F.base] > 0 else K.INF
        rng_ex = B + 1 / pstd
        for ee in EPS_EXCESS:
            lam = ltt_excess(s, ex_all, cal, rng_ex, ee)
            rows.append({**common, "policy": f"V3-LTT-excess|{ee}", "lambda_hat": lam,
                         "excess_insample": float((((s >= lam) & (d != F.base)) * ex_all)[cal].mean()),
                         "n_saved_kg_ha_all": float(np.where((s >= lam) & (d != F.base), F.rates[F.base] - F.rates[d], 0.0).mean())})
        art["per_eps"][eps] = {"tau": tau, "d": d, "s": s, "cand": cand, "deployed": deployed}
        if want_frontier:
            art["per_eps"][eps]["frontier"] = frontier(F, d, s, tau, cal)
    # R14(ii) a_std failure rate over CAL (tau of the first eps; tau does not depend on eps)
    tau = art["per_eps"][eps_list[0]]["tau"]; ps = F.pi[:, F.base]
    zs = (F.A == F.base) & cal
    ht_std = float(np.where(zs, (F.Y < tau) / np.where(ps > 0, ps, 1), 0.0)[cal].mean())
    lo, hi = K.wor_betting_ci((F.Y[zs] < tau[zs]).astype(float), int(cal.sum()), 0.05, K.seed_of(f"V3-betting|{F.tag}|astd"))
    art["astd_failure"] = {"ht": ht_std, "betting_lo": lo, "betting_hi": hi, "n_obs": int(zs.sum()), "n_cal": int(cal.sum())}
    if want_cov:
        art["coverage"] = per_dose_coverage(F, Q, folds)
    art["Q"] = Q
    return rows, art


def _fc_gamma(s, d, F, tau, sel, eps, Gm):
    """fixed-count bound with the observed failure counts multiplied by Gamma (R17 analogue for the primary rule)."""
    cells, _ = K._fc_cells(s, d, F.A, F.Y, tau, sel, F.crc_strata, F.base)
    U = sum(c["u"] for c in cells)
    if U == 0 or not cells:
        return K.INF
    grid = np.unique(np.concatenate([c["s"] for c in cells])); grid = grid[np.isfinite(grid)]; bound = np.zeros(len(grid))
    for c in cells:
        nf = len(c["fail_s"]) - np.searchsorted(c["fail_s"], grid, side="left")
        bound += (c["u"] / U) * (Gm * nf + 1) / (c["k"] + 1)
    ok = bound <= eps
    return float(grid[np.argmax(ok)]) if ok.any() else K.INF


def ltt_excess(s, ex, sel, rng_width, eps, delta=K.DELTA_CONF):
    grid = K.lam_grid(s, sel); n = int(sel.sum()); lam = K.INF
    for j in range(len(grid) - 1, -1, -1):
        if grid[j] == K.INF:
            continue
        m = float(((s >= grid[j]) * ex)[sel].mean()); gap = eps - m
        p = 1.0 if gap <= 0 else math.exp(-2 * n * gap * gap / (rng_width ** 2))
        if p <= delta:
            lam = float(grid[j])
        else:
            break
    return lam


def frontier(F, d, s, tau, cal):
    """R15(i): in-sample HT risk on CAL vs N saved (all cells) along the lambda grid of the V3 family."""
    grid = K.lam_grid(s, cal); _, _, h, _ = loss_terms(F, d, d != F.base, tau)
    Rh, _ = K.risk_curve(s, h, cal, grid)
    sav = np.array([np.where((s >= l) & (d != F.base), F.rates[F.base] - F.rates[d], 0.0).mean() for l in grid])
    return {"lambda": grid.tolist(), "risk_ht_cal": Rh.tolist(), "n_saved_kg_ha_all": sav.tolist()}


def per_dose_coverage(F, Q, folds):
    """Per-dose CQR coverage at the assigned rates, 2-fold within CAL (calibrate on one fold, cover the other)."""
    R = len(F.rates); hit = np.zeros(R); cnt = np.zeros(R); width = np.zeros(R); nfin = np.zeros(R)
    for tr, te in ((folds[0], folds[1]), (folds[1], folds[0])):
        Qh = K.per_dose_cqr(Q, F.A, F.Y, tr, R, F.group)
        lo, hi = K.bands(Q, Qh); G = len(F.A); li, hi_ = lo[np.arange(G), F.A], hi[np.arange(G), F.A]
        for a in range(R):
            m = te & (F.A == a)
            hit[a] += ((F.Y[m] >= li[m]) & (F.Y[m] <= hi_[m])).sum(); cnt[a] += m.sum()
            fin = m & np.isfinite(hi_ - li); width[a] += (hi_ - li)[fin].sum() if fin.any() else 0; nfin[a] += fin.sum()
    return {"n": cnt.tolist(), "coverage": [float(h / c) if c else None for h, c in zip(hit, cnt)],
            "share_finite": [float(f / c) if c else None for f, c in zip(nfin, cnt)],
            "mean_width_finite": [float(w / f) if f else None for w, f in zip(width, nfin)]}

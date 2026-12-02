"""PROJ v3 core method (protocol shared/protocols/V3_protocol.md 9a6507a3 + amendment A0 51b2a49f; Evaluation rules
R1-R6 in v3/V3_EVAL_LOG.md). Pure functions on CELL-level arrays, shared by the real-data runner and the simulation driver.

Notation (G cells, R rate atoms, p covariates):
  X (G,p) covariates U;  rates (R,) kg N/ha;  A (G,) assigned atom index;  Y (G,) cell outcome (nan = missing);
  pi (G,R) design probabilities used by the analyst;  train / cal (G,) bool;  base = a_std index;  group (G,) strata.
Learner (protocol section 1, frozen): LightGBM if importable, else sklearn HistGradientBoostingRegressor; 300 trees, depth 4,
  learning rate 0.05, monotone non-decreasing in rate, quantile loss at 0.1 / 0.5 / 0.9, rate as a feature. Unstated
  hyperparameters are left at the library defaults, except early stopping OFF (so that exactly 300 trees are fitted) and
  random_state 0. Quantile crossing is removed by sorting the three predictions per (cell, atom) (rearrangement).
Prescription (selective family): tau(u) = q50(u, a_std) - delta, delta = 5% of the field's TRAIN median outcome;
  d(u) = smallest candidate atom with q10(u, a) >= tau(u), else a_std;  s(u) = q10(u, d) - tau(u);  prescribe iff s >= lambda.
HT loss: l_i(lambda) = 1{s_i >= lambda, d_i != a_std} 1{A_i = d_i} 1{Y_i < tau_i} / pi_i(d_i).
CRC (label "approximate (O(1/n))" until the Oracle's fixed-count result): lambda-hat = smallest grid lambda with
  (n Rhat(lambda) + B) / (n + 1) <= eps; grid = {s_j : CAL cell j with d_j != a_std and pi_j(d_j) > 0} U {+inf}.
"""
from __future__ import annotations

import hashlib
import math

import numpy as np
from scipy import stats

QUANTILES = (0.1, 0.5, 0.9)
ALPHA = 0.10
DELTA_FRAC = 0.05
DELTA_CONF = 0.10
EPS = (0.10, 0.20)
PI_RESTRICT = 0.10            # R6(c)
INF = math.inf

# ---- agronomic prices (A0.2; P10-P12 only). Source: OFPE R package (Hegedus & Maxwell), github paulhegedus/OFPE commit
# 766679d8bac9b56416766477f78f30095ff9805e, data/MT_Organic_vs_Conv_wheat_N_prices.rda, 2016 conventional HRWW rows
# (07_literature/V3_PRICE_SOURCE.md; bib hegedus2022ofpe): Bp = 4.06 USD/bu (mean of 4.23, 3.71, 4.23), CEXP = 0.34 USD/lb N.
PRICE_BP_USD_PER_BU = 4.06
PRICE_CEXP_USD_PER_LBN = 0.34
LB_AC_PER_KG_HA = 1 / 1.12085
COST_RATIO_BU_AC_PER_KG_HA = PRICE_CEXP_USD_PER_LBN / PRICE_BP_USD_PER_BU * LB_AC_PER_KG_HA   # 0.074714 bu/ac per kg N/ha
COST_RATIO_T_HA_PER_KG_HA = (PRICE_CEXP_USD_PER_LBN / 0.453592) / (PRICE_BP_USD_PER_BU / (60 * 0.453592) * 1000)  # 0.005027


def seed_of(tag: str) -> np.random.Generator:
    h = hashlib.sha256(tag.encode()).digest()
    return np.random.default_rng(np.random.SeedSequence(int.from_bytes(h[:16], "little")))


# ------------------------------------------------------------------------------------------------ learner
def _make_regressor(q, mono):
    try:
        import lightgbm as lgb   # noqa: F401
        return lgb.LGBMRegressor(objective="quantile", alpha=q, n_estimators=300, max_depth=4, learning_rate=0.05, min_child_samples=5,
                                 monotone_constraints=list(mono), random_state=0, verbose=-1), "lightgbm"
    except ImportError:
        from sklearn.ensemble import HistGradientBoostingRegressor
        # amendment A8 (3a72c7ec...): min_samples_leaf = 5 for all three quantile learners, everywhere
        return HistGradientBoostingRegressor(loss="quantile", quantile=q, max_iter=300, max_depth=4, learning_rate=0.05, min_samples_leaf=5,
                                             monotonic_cst=list(mono), early_stopping=False, random_state=0), "sklearn-HGB"


class QuantileModel:
    """Three quantile regressors on [X, rate]; predict_grid returns Q (G, R, 3) sorted along the last axis."""

    def __init__(self, X, r, y):
        ok = np.isfinite(y) & np.isfinite(r)
        Z = np.c_[X[ok], r[ok]]
        mono = [0] * X.shape[1] + [1]
        self.models, self.backend = [], None
        for q in QUANTILES:
            m, self.backend = _make_regressor(q, mono)
            m.fit(Z, y[ok]); self.models.append(m)
        self.n_train = int(ok.sum())

    def predict(self, X, r):
        Z = np.c_[X, r]
        P = np.stack([m.predict(Z) for m in self.models], -1)
        return np.sort(P, -1)

    def predict_grid(self, X, rates):
        """Q (G, R, 3), rates ascending. sklearn HGB does not honour monotonic_cst exactly under the quantile loss (leaf
        values are re-estimated as residual quantiles after the constrained split; unit test: 0.2-6% of steps violate,
        max 0.024): the frozen "monotone non-decreasing in rate" is enforced by a running maximum along the rate axis
        (isotonic upper envelope on the atom grid), applied after the quantile sort; both orders are preserved."""
        G, R = len(X), len(rates)
        assert np.all(np.diff(rates) > 0), "rates must be ascending"
        Xr = np.repeat(X, R, 0); rr = np.tile(np.asarray(rates, float), G)
        Q = self.predict(Xr, rr).reshape(G, R, 3)
        return np.maximum.accumulate(Q, axis=1)


# ------------------------------------------------------------------------------------------------ per-dose CQR
def conformal_quantile(scores, alpha=ALPHA):
    """ceil((n+1)(1-alpha))-th smallest score; +inf if that exceeds n (vacuous)."""
    s = np.sort(np.asarray(scores, float)); n = len(s); k = math.ceil((n + 1) * (1 - alpha) - 1e-9)   # DEV-E3 float guard
    return INF if k > n else float(s[max(k, 1) - 1])


def t1_query(S_a, A, J, a, law_p, q, alpha):
    """Theorem 1 design-weighted split CP query (test cluster J, rate a) under an explicit design law.
    T = clusters c != J with A[c] = a (increasing), then J. w_k ~ q_k P_D(A^(k,b)), A^(k,b) = A with dose b = A[J] given to k
    and dose a to every other member of T (so A^(J,b) = A); normalised. q_hat = smallest score of the weighted distribution
    sum_{k != J} w_k delta_{S_a[k]} + w_J delta_{+inf} with cumulative weight >= 1 - alpha (1e-12 slack); +inf otherwise.
    law_p: dict tuple(A) -> probability. Returns (T, w, q_hat)."""
    A = np.asarray(A); b = int(A[J])
    T = [int(c) for c in range(len(A)) if c != J and A[c] == a] + [int(J)]
    raw = []
    for k in T:
        Ak = A.copy(); Ak[T] = a; Ak[k] = b
        raw.append(q[k] * float(law_p.get(tuple(int(x) for x in Ak), 0.0)))
    raw = np.array(raw); tot = raw.sum()
    w = raw / tot if tot > 0 else np.full(len(T), 1 / len(T))
    sc = np.array([S_a[k] for k in T[:-1]] + [INF]); o = np.argsort(sc, kind="stable"); cw = np.cumsum(w[o])
    hit = np.flatnonzero(cw >= 1 - alpha - 1e-12)
    qh = float(sc[o][hit[0]]) if len(hit) else INF
    return T, w, qh


def naive_query(S_a, A, J, a, alpha):
    """naive split CP: uniform weights 1/(n+1) on the dose-a clusters != J and on +inf (cumulative rule, 1e-12 slack)."""
    sc = np.sort([S_a[c] for c in range(len(A)) if c != J and A[c] == a]); n = len(sc)
    cw = np.arange(1, n + 2) / (n + 1); vals = np.r_[sc, INF]; hit = np.flatnonzero(cw >= 1 - alpha - 1e-12)
    return float(vals[hit[0]])


def cqr_scores(Q, A, Y):
    G = len(A); q = Q[np.arange(G), A]
    return np.maximum(q[:, 0] - Y, Y - q[:, 2])


def per_dose_cqr(Q, A, Y, cal, R, group=None, alpha=ALPHA):
    """Design-based split CP per rate atom (Mondrian by (group, atom) when group is given: the fixed-count stratified
    construction). Returns Qhat (G, R): the CQR margin applicable to cell i at atom a."""
    E = cqr_scores(Q, A, Y); ok = cal & np.isfinite(Y)
    G = len(A); out = np.full((G, R), INF)
    gr = np.zeros(G, int) if group is None else np.asarray(group)
    for g in np.unique(gr):
        for a in range(R):
            sel = ok & (gr == g) & (A == a)
            out[gr == g, a] = conformal_quantile(E[sel], alpha)
    return out


def bands(Q, Qhat):
    return Q[..., 0] - Qhat, Q[..., 2] + Qhat


# ------------------------------------------------------------------------------------------------ prescription
def candidate_atoms(pi_cal, base, eps, n_fold, rates_ok=None):
    """R6(c): all atoms unless CRC is infeasible at the fold size; then a_std plus atoms with pi >= 0.1 (pi_cal: (R,)
    population design probabilities, complete-randomization reading). Returns (bool mask (R,), B, feasible, label)."""
    R = len(pi_cal); allm = np.ones(R, bool) if rates_ok is None else rates_ok.copy()

    def bound(m):
        nb = [a for a in range(R) if m[a] and a != base and pi_cal[a] > 0]
        return (max(1 / pi_cal[a] for a in nb) if nb else 0.0), nb
    B, nb = bound(allm)
    if not nb or n_fold >= B / eps - 1:
        return allm, B, True, "all atoms"
    m2 = allm & ((pi_cal >= PI_RESTRICT) | (np.arange(R) == base))
    B2, nb2 = bound(m2)
    if nb2 and n_fold >= B2 / eps - 1:
        return m2, B2, True, "restricted pi>=0.1"
    return m2, B2, False, "certification infeasible by design"


def prescribe(Q, rates, base, delta, cand, lower=None):
    """Amendment A6 (ea1c77f7...; replaces the degenerate section-1 rule): tau = q50(u, a_std) - delta;
    d = smallest candidate atom with q50(u, a) >= tau (else a_std); s = lower(u, d) - tau with lower = q10 (V3) or the
    comparator's own lower band (P3-P8); s = -inf where d = a_std. lambda ranges over the real line (CRC grid = s values)."""
    G, R = Q.shape[:2]
    lo = Q[..., 0] if lower is None else lower
    tau = Q[:, base, 1] - delta
    ok = (Q[..., 1] >= tau[:, None] - 1e-12) & cand[None, :]
    d = np.where(ok.any(1), ok.argmax(1), base)
    s = lo[np.arange(G), d] - tau
    s = np.where(d == base, -INF, s)            # a_std: no prescription, loss 0
    return tau, d, s


def ht_terms(d, tau, A, Y, pi, base):
    """h_i = 1{d_i != a_std} 1{A_i = d_i} 1{Y_i < tau_i} / pi_i(d_i); losses at lambda are 1{s_i >= lambda} h_i."""
    G = len(d); p = pi[np.arange(G), d]
    hit = (d != base) & (A == d) & np.isfinite(Y) & (p > 0)
    h = np.zeros(G); h[hit] = (Y[hit] < tau[hit]).astype(float) / p[hit]
    return h


def lam_grid(s, sel):
    v = np.unique(s[sel & np.isfinite(s)])
    return np.r_[v, INF]


def risk_curve(s, h, sel, grid):
    """Rhat(lambda) = mean over sel of 1{s >= lambda} h, for each lambda in grid (vectorised, non-increasing)."""
    ss, hh = s[sel], h[sel]; n = len(ss)
    o = np.argsort(ss); ss, hh = ss[o], hh[o]
    cum = np.r_[np.cumsum(hh[::-1])[::-1], 0.0]          # sum of h over s >= ss[k]
    k = np.searchsorted(ss, grid, side="left")
    return cum[k] / max(n, 1), n


def crc(s, h, sel, B, eps, grid=None):
    """Conformal risk control (IPW-CRC, secondary): smallest grid lambda with (n Rhat + B)/(n+1) <= eps; +inf if none."""
    grid = lam_grid(s, sel) if grid is None else np.asarray(list(grid), float)
    Rh, n = risk_curve(s, h, sel, grid)
    ok = (n * Rh + B) / (n + 1) <= eps + 1e-12
    return float(grid[np.argmax(ok)]) if ok.any() else INF


def _fc_cells(s, d, A, Y, tau, sel, strata, base):
    """V3-A1b cells = (stratum x recommended rate d != a_std) over sel. Per cell: sorted s of the OBSERVED failures (A = d, Y < tau or
    Y missing: Prop. S32; corrected in release 1.1.0, see CHANGELOG.md), k = |observed| (A = d), u = |unobserved| (A != d)."""
    st = np.zeros(len(d), int) if strata is None else np.unique(np.asarray(strata).astype(str), return_inverse=True)[1]
    m = sel & (d != base); out = []
    for key in sorted(set(zip(st[m].tolist(), d[m].tolist()))):
        c = m & (st == key[0]) & (d == key[1]); O = c & (A == d)
        fail = O & ~(np.isfinite(Y) & (Y >= tau))      # [release 1.1.0] missing (NaN or -inf) = failure; was O & np.isfinite(Y) & (Y < tau)
        out.append({"key": key, "k": int(O.sum()), "u": int((c & (A != d)).sum()), "fail_s": np.sort(s[fail]), "s": s[c]})
    return out, st


def crc_fixedcount(s, d, A, Y, tau, sel, strata, base, eps, grid=None):
    """PRIMARY CRC, V3-A1b item 2 (exact under fixed-count designs, b_n = 0):
    lambda-hat = min{lambda : sum_cells (u_cell / sum u) (k_cell Rhat_cell(lambda) + 1) / (k_cell + 1) <= eps}, Rhat the plain
    observed failure rate on O (no IPW, B = 1); grid = s values of recommended cells in sel, plus +inf (defer all, always
    admissible). If no cell has an unobserved member (sum u = 0) the rule returns +inf."""
    cells, _ = _fc_cells(s, d, A, Y, tau, sel, strata, base)
    U = sum(c["u"] for c in cells)
    if U == 0:
        return INF
    if grid is None:
        grid = np.unique(np.concatenate([c["s"] for c in cells])) if cells else np.zeros(0)
    grid = np.asarray([g for g in grid if np.isfinite(g)], float)
    bound = np.zeros(len(grid))
    for c in cells:
        nf = len(c["fail_s"]) - np.searchsorted(c["fail_s"], grid, side="left")     # observed failures with s >= lambda
        bound += (c["u"] / U) * (nf + 1) / (c["k"] + 1)
    ok = bound <= eps + 1e-12
    return float(grid[np.argmax(ok)]) if ok.any() else INF


def crc_fixedcount_percell(s, d, A, Y, tau, sel, strata, base, eps):
    """Per-cell-threshold variant (V3-A1b item 2, secondary): lambda_cell = min{lambda : (k Rhat_cell + 1)/(k + 1) <= eps}
    over the cell's own s values plus +inf. Returns (strata codes, {(stratum, d): lambda})."""
    cells, st = _fc_cells(s, d, A, Y, tau, sel, strata, base); lam = {}
    for c in cells:
        g = np.unique(c["s"][np.isfinite(c["s"])])
        nf = len(c["fail_s"]) - np.searchsorted(c["fail_s"], g, side="left")
        ok = (nf + 1) / (c["k"] + 1) <= eps
        lam[c["key"]] = float(g[np.argmax(ok)]) if ok.any() else INF
    return st, lam


def crc_restricted(s, d, A, Y, tau, sel, strata, base, eps, law_weight, grid=None, return_lambda=False):
    """V3-A1d (v3_06) per-cluster rule, CERTIFIED arm for restricted designs (D5) under a KNOWN design law.
    For each cluster j with d_j != a_std: cell = (stratum_j, d_j); O = members of the cell in sel with A = d (j excluded);
    T_j = O U {j}; swap A^(k): k gets j's dose A_j, every other member of T_j gets d (A^(j) = A when j is unobserved);
    w_k ~ law_weight(A^(k)) (D5: the admissibility indicator), normalised over T_j;
    lambda_j = smallest grid lambda with sum_{k in O} w_k 1{s_k >= lambda} 1{Y_k < tau_k or Y_k missing} + w_j <= eps,
    grid = s of the cell's members in sel, s_j, and +inf (or the given grid). Returns on (G,) bool: prescribe d_j iff
    s_j >= lambda_j; with return_lambda also {j: lambda_j}."""
    G = len(d); st = np.zeros(G, int) if strata is None else np.unique(np.asarray(strata).astype(str), return_inverse=True)[1]
    on = np.zeros(G, bool); A = np.asarray(A); lams = {}
    fixed_grid = None if grid is None else np.asarray([g for g in grid if np.isfinite(g)], float)
    for j in np.flatnonzero(d != base):
        cellm = sel & (st == st[j]) & (d == d[j]); O = np.flatnonzero(cellm & (A == d[j])); O = O[O != j]
        T = list(O) + [j]; b = A[j]; wr = []
        for k in T:
            Ak = A.copy(); Ak[T] = d[j]; Ak[k] = b
            wr.append(float(law_weight(Ak)))
        wr = np.array(wr); tot = wr.sum()
        lams[int(j)] = INF
        if tot <= 0:
            continue                                      # defer (no admissible swap; cannot happen for j's own layout)
        w = wr / tot; fail = ~(np.isfinite(Y[O]) & (Y[O] >= tau[O]))    # [release 1.1.0] missing = failure; was np.isfinite(Y[O]) & (Y[O] < tau[O])
        if fixed_grid is None:
            gj = np.unique(np.r_[s[cellm], s[j]]); gj = gj[np.isfinite(gj)]
        else:
            gj = fixed_grid
        for lam in gj:                                    # ascending: the first satisfying lambda is the minimum
            if float((w[:-1] * (fail & (s[O] >= lam))).sum()) + w[-1] <= eps + 1e-12:
                on[j] = s[j] >= lam; lams[int(j)] = float(lam); break
    return (on, lams) if return_lambda else on


def ltt(s, h, sel, B, eps, N_pop, delta=DELTA_CONF, bound="bm"):
    """Learn-then-Test, fixed-sequence from lambda = +inf downward. H0(lambda): R(lambda) > eps. p-value
    exp(-2 n (eps - Rhat)_+^2 / (rho B^2)); rho = 1 (Hoeffding), 1-(n-1)/N (Serfling), or Bardenet-Maillard
    min(1-(n-1)/N, (1-n/N)(1+1/n)). Returns the smallest lambda reached before the first non-rejection."""
    grid = lam_grid(s, sel); Rh, n = risk_curve(s, h, sel, grid)
    if bound == "hoeffding" or N_pop is None:
        rho = 1.0
    elif bound == "serfling":
        rho = 1 - (n - 1) / N_pop
    else:
        rho = min(1 - (n - 1) / N_pop, (1 - n / N_pop) * (1 + 1 / n))
    rho = max(rho, 1e-12)
    lam = INF
    for j in range(len(grid) - 1, -1, -1):
        if grid[j] == INF:
            continue
        gap = eps - Rh[j]
        p = 1.0 if gap <= 0 or B == 0 else math.exp(-2 * n * gap * gap / (rho * B * B))
        if p <= delta:
            lam = float(grid[j])
        else:
            break
    return lam


# ------------------------------------------------------------------------------------------------ PPI / GREG
def fan_cdf(q, t):
    """P(Y < t) from the (q10, q50, q90) fan: piecewise linear through (q_k, k) with linear tails, clipped to [0, 1]."""
    q10, q50, q90 = q[..., 0], q[..., 1], q[..., 2]
    eps_ = 1e-9
    lo = 0.1 + 0.4 * (t - q10) / np.maximum(q50 - q10, eps_)
    hi = 0.5 + 0.4 * (t - q50) / np.maximum(q90 - q50, eps_)
    return np.clip(np.where(t <= q50, lo, hi), 0.0, 1.0)


def ppi_terms(Q, d, tau, A, pi, base):
    """surrogate f_i = 1{d_i != a_std} Fhat_i(tau_i) (known for every cell) and its HT twin g_i = 1{A_i=d_i} f_i/pi_i(d_i)."""
    G = len(d); f = np.where(d != base, fan_cdf(Q[np.arange(G), d], tau), 0.0)
    p = pi[np.arange(G), d]; g = np.where((A == d) & (p > 0), f / np.where(p > 0, p, 1), 0.0)
    return f, g


def greg_risk(s, h, f, g, sel, lam):
    """Difference/GREG estimator with power-tuned coefficient theta = cov(w, g)/var(g) (PPI++ / GREG-optimal):
    Rhat = mean(w) - theta (mean(g) - mean(f)), w = 1{s>=lam} h; SE = sd(w - theta g)/sqrt(n). Returns (est, se, theta)."""
    on = (s >= lam)[sel]; w = on * h[sel]; gg = on * g[sel]; ff = on * f[sel]; n = len(w)
    if n < 2:
        return float(w.mean()) if n else 0.0, INF, 0.0
    vg = gg.var(ddof=1); th = float(np.cov(w, gg, ddof=1)[0, 1] / vg) if vg > 0 else 0.0
    est = float(w.mean() - th * (gg.mean() - ff.mean()))
    se = float(np.std(w - th * gg, ddof=1) / math.sqrt(n))
    return est, se, th


def ltt_ppi(s, h, f, g, sel, eps, delta=DELTA_CONF):
    """LTT with the GREG estimator and an asymptotic normal p-value Phi((est - eps)/se) (label: asymptotic)."""
    grid = lam_grid(s, sel); lam = INF
    for j in range(len(grid) - 1, -1, -1):
        if grid[j] == INF:
            continue
        est, se, _ = greg_risk(s, h, f, g, sel, grid[j])
        p = 1.0 if not np.isfinite(se) else (float(stats.norm.cdf((est - eps) / se)) if se > 0 else float(est >= eps))
        if p <= delta:
            lam = float(grid[j])
        else:
            break
    return lam


# ------------------------------------------------------------------------------------------------ WoR betting CI (R13)
_MGRID = np.linspace(0.0, 1.0, 1001)


def wor_betting_ci(x, N, alpha, rng=None, c=0.5):
    """Two-sided (1 - alpha) CI for the mean of a finite population of size N with values in [0, 1], from a without-
    replacement sample x (Waudby-Smith & Ramdas, betting CS for sampling WoR; hedged capital theta = 1/2; predictable plug-in
    lambda_t = sqrt(2 log(2/alpha) / (n sigma2_(t-1))) truncated at c times the admissible range). m is rejected iff
    max_t K_t(m) >= 1/alpha, or the WoR-implied remaining mean leaves [0, 1]. Returns (lo, hi) over the 1e-3 m grid."""
    x = np.asarray(x, float); n = len(x)
    if n == 0:
        return 0.0, 1.0
    assert np.all((x >= 0) & (x <= 1)) and n <= N
    if rng is not None:
        x = x[rng.permutation(n)]
    binary = bool(np.all((x == 0) | (x == 1)))
    grid = np.arange(N + 1) / N if binary else _MGRID          # 0/1 population: the mean lies on {j/N} exactly
    tol = 1e-12 if binary else 1e-3 * N
    m = grid[:, None]
    t = np.arange(1, n + 1)[None, :]
    S_prev = np.r_[0.0, np.cumsum(x)[:-1]][None, :]
    mu_t = (N * m - S_prev) / (N - t + 1)                       # WoR mean of the not-yet-sampled units, given m
    impossible = np.any((mu_t < -tol / (N - t + 1)) | (mu_t > 1 + tol / (N - t + 1)), axis=1)
    mu_t = np.clip(mu_t, 0.0, 1.0)
    i1 = np.arange(1, n + 1)
    muhat = (0.5 + np.cumsum(x)) / (i1 + 1)                     # mu-hat_i = (1/2 + sum_{j<=i} x_j)/(i+1)
    cd = np.r_[0.0, np.cumsum((x - muhat) ** 2)[:-1]]           # sum_{i<=t-1} (x_i - mu-hat_i)^2
    sig2 = (0.25 + cd) / i1                                     # sigma2-hat_(t-1)
    lam = np.sqrt(2 * math.log(2 / alpha) / (n * sig2))[None, :]
    with np.errstate(divide="ignore", invalid="ignore"):
        lp = np.minimum(lam, c / np.maximum(mu_t, 1e-12)); lm = np.minimum(lam, c / np.maximum(1 - mu_t, 1e-12))
    Kp = np.cumprod(1 + lp * (x[None, :] - mu_t), axis=1); Km = np.cumprod(1 - lm * (x[None, :] - mu_t), axis=1)
    K = np.maximum(0.5 * Kp, 0.5 * Km)
    rej = impossible | (K.max(1) >= 1 / alpha)
    keep = grid[~rej]
    if keep.size == 0:      # cannot happen for a valid sample; return the sample mean degenerate interval
        mu = float(x.mean()); return mu, mu
    return float(keep.min()), float(keep.max())


def strat_betting_ci(loss, observed, stratum, sel, alpha, rng=None):
    """R13 fold-level CI of the mean over sel of the per-cell loss. loss: (G,) 0/1 loss where observed, any where not;
    observed: (G,) bool cell's loss is observed (A = d); stratum: (G,) int key, -1 = known-zero cell (deferred or d = a_std).
    Returns (point, lo, hi, K)."""
    S = np.flatnonzero(sel); n = len(S)
    keys = [k for k in np.unique(stratum[S]) if k >= 0]; Kn = max(len(keys), 1)
    pt = lo = hi = 0.0
    for k in keys:
        mem = S[stratum[S] == k]; w = len(mem) / n; ob = mem[observed[mem]]
        if len(ob) == 0:
            hi += w; pt += w * 0.5; continue
        l, h = wor_betting_ci(loss[ob].astype(float), len(mem), alpha / Kn, rng)
        lo += w * l; hi += w * h; pt += w * float(loss[ob].mean())
    return pt, lo, hi, len(keys)


def verdict(lo, hi, pt, eps):
    if hi <= eps:
        return "certified"
    if lo > eps:
        return "FAIL"
    if pt <= eps + 0.05:
        return "INCONCLUSIVE"
    return "not certified"


# ------------------------------------------------------------------------------------------------ evaluation
def ht_risk(s, h, sel, lam):
    """HT policy risk on sel at lambda, with the conservative design SE sd/sqrt(n) (no FPC). Returns (est, se, n)."""
    w = ((s >= lam) * h)[sel]; n = len(w)
    return (float(w.mean()) if n else 0.0), (float(w.std(ddof=1) / math.sqrt(n)) if n > 1 else INF), n


def n_saved(d, s, lam, rates, base, sel):
    """mean over sel of (a_std - a_d) 1{prescribed} (kg N/ha), deferred share among cells with d != a_std."""
    on = (s >= lam) & (d != base)
    sav = np.where(on, rates[base] - rates[d], 0.0)[sel]
    elig = (d != base)[sel]
    return float(sav.mean()) if sel.any() else 0.0, (float(1 - on[sel][elig].mean()) if elig.any() else 1.0), float(on[sel].mean()) if sel.any() else 0.0


def eval_folds(cal, tag):
    """R6(a): 2-fold random split of the CAL cells (seed tag, e.g. 'V3-evalfold|<field>')."""
    idx = np.flatnonzero(cal); rng = seed_of(tag); p = rng.permutation(idx); h = len(p) // 2
    fa = np.zeros_like(cal); fb = np.zeros_like(cal); fa[p[:h]] = True; fb[p[h:]] = True
    return fa, fb


def crossfit_risk(choose, s, h, folds):
    """R6(a): choose(sel) -> lambda on one fold, HT risk on the other; mean of the two; SE sqrt(se_a^2+se_b^2)/2."""
    fa, fb = folds; ests, ses, lams = [], [], []
    for tr, te in ((fa, fb), (fb, fa)):
        lam = choose(tr); e, se, _ = ht_risk(s, h, te, lam); ests.append(e); ses.append(se); lams.append(lam)
    se = math.sqrt(ses[0] ** 2 + ses[1] ** 2) / 2 if all(np.isfinite(ses)) else INF
    return float(np.mean(ests)), se, lams

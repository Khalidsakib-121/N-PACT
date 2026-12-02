"""v3 real-data runner (protocol section 3 R/D; A0, A2-A9; Evaluation rules R5, R6, R13, R14, R16; A3 analysis region).
New module (the production modules v3_core / v3_analysis / v3_comparators are imported read-only; a simulation run is live).
Adds: the A9.2 PRIMARY real-data verdict for the A1b rule (cross-fit; per-cell observed-at-recommendation failure; per-cell WoR
betting CIs converted to the unobserved-cluster mean; u-weighted Bonferroni union), the A4.1 estimated-propensity sensitivity,
the A4.2 timing, and the R16 transport demonstration.
Field-year inputs: V3_CELLS (F2), the A3 design-stable core (V3_ANALYSIS_REGION_A3.csv; R1 for the R16 2019 target per A5.1),
outcomes OUT_<fy>.csv (R5), covariates COV_<fy>.csv (rule D) + LS_<fy>.csv (R11/A2.2) + an NDVI_pre missing indicator.
Reserved field-years run ONLY after the extraction log holds their outcome files (v3_cell_outcomes.py refuses otherwise).
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import v3_core as K  # noqa: E402
import v3_analysis as VA  # noqa: E402
import v3_comparators as VC  # noqa: E402

RUNS = HERE / "runs"
DEV = ["sec1west_2016", "sec35middle_2018", "sec1west_2019", "sec1east_2017"]
CONFIRM = ["henrys_2016", "sec35middle_2016", "sec1east_2019"]
UCOLS = ["elev_m", "slope_deg", "northness", "eastness", "ndvi_pre_median", "ndvi_pre_latest", "ndvi_pre_nvalid", "prev_yield_median",
         "ls_ndvi_pre_median", "ls_ndvi_pre_latest", "ls_ndvi_pre_nvalid", "prevseason_peak_ndvi", "prevseason_nobs"]
LB_TO_KG = 1.12085


# --------------------------------------------------------------------------------- data assembly
def cell_table(fy, region="A3", outcome="yield_bu_ac"):
    C = pd.read_csv(RUNS / "design_cells" / "V3_CELLS.csv"); C = C[(C.field_year == fy) & C.keepF2]
    Rg = pd.read_csv(RUNS / "a2_checks" / "V3_ANALYSIS_REGION_A3.csv")[["cell_id", "in_R1", "in_design_stable_core"]]
    C = C.merge(Rg, on="cell_id", how="left")
    if region == "A3":
        C = C[C.in_design_stable_core.fillna(False).astype(bool)]
    elif region == "R1":
        C = C[C.in_R1.fillna(False).astype(bool)]
    elif region != "all":
        raise ValueError(region)
    cov = pd.read_csv(RUNS / "covariates" / f"COV_{fy}.csv")
    ls = RUNS / "covariates" / f"LS_{fy}.csv"
    if ls.exists():
        cov = cov.merge(pd.read_csv(ls), on="cell_id", how="left")
    C = C.merge(cov, on="cell_id", how="left")
    for u in UCOLS:
        if u not in C:
            C[u] = np.nan
    C["ndvi_pre_missing"] = C["ndvi_pre_median"].isna().astype(float)
    out = RUNS / "outcomes" / f"OUT_{fy}.csv"
    if out.exists():
        C = C.merge(pd.read_csv(out)[["cell_id", outcome]], on="cell_id", how="left")
    else:
        C[outcome] = np.nan
    At = pd.read_csv(RUNS / "design_cells" / "V3_CELLS_ATOMS.csv"); At = At[At.field_year == fy].sort_values("atom_lbsN")
    C["rate_kg_ha"] = C.atom_native.map(dict(zip(At.atom_native, At.atom_lbsN * LB_TO_KG)))
    base_native = float(At[At.is_base].atom_native.iloc[0])
    return C, base_native


def build_field(fy, region="A3", outcome="yield_bu_ac", ext=(), tag=None, ucols=None):
    ucols = list(ucols) if ucols is not None else UCOLS + ["ndvi_pre_missing"]
    C, base_native = cell_table(fy, region, outcome)
    n_missing = int(C[outcome].isna().sum())
    C = C[C[outcome].notna()].reset_index(drop=True)                      # R5: missing outcomes dropped and counted
    rates = np.array(sorted(C.rate_kg_ha.unique()), float)
    A = np.searchsorted(rates, C.rate_kg_ha.to_numpy()); base = int(np.searchsorted(rates, C[C.atom_native == base_native].rate_kg_ha.iloc[0]))
    N = len(C); cnt = np.bincount(A, minlength=len(rates)); pi = np.tile(cnt / N, (N, 1))       # complete-randomization reading
    strata = None
    if fy == "sec1east_2019":   # prescription mode: randomized checks within the THREE zone strata (A11 item 2; D4 equivalence)
        stc = pd.read_csv(RUNS / "preextract" / "V3_SEC1EAST2019_STRATA3.csv").set_index("cell_id").stratum3
        strata = C.cell_id.map(stc).astype(str).to_numpy()
        for s_ in np.unique(strata):
            m_ = strata == s_; pi[m_] = np.bincount(A[m_], minlength=len(rates)) / m_.sum()
    rng = K.seed_of(f"V3-split|{fy}"); perm = rng.permutation(N); n_cal = int(np.floor(0.7 * N))
    train = np.zeros(N, bool); train[perm[:N - n_cal]] = True
    X = C[ucols].to_numpy(float)
    Xe, re_, ye = [], [], []
    for e in ext:
        Ce, _ = cell_table(e, "all", outcome); Ce = Ce[Ce[outcome].notna()]
        Xe.append(Ce[ucols].to_numpy(float)); re_.append(Ce.rate_kg_ha.to_numpy(float)); ye.append(Ce[outcome].to_numpy(float))
    unit = "bu/ac" if outcome == "yield_bu_ac" else "ndvi"
    F = VA.FieldData(tag=tag or f"real|{fy}|{region}|{outcome}", X=X, rates=rates, A=A, Y=C[outcome].to_numpy(float), pi=pi, train=train, base=base,
                     cost_ratio=K.COST_RATIO_BU_AC_PER_KG_HA if unit == "bu/ac" else 0.0,
                     price_per_yield_unit=K.PRICE_BP_USD_PER_BU if unit == "bu/ac" else 0.0,
                     xy=C[["centroid_x", "centroid_y"]].to_numpy(float),
                     X_ext=np.concatenate(Xe) if Xe else None, r_ext=np.concatenate(re_) if re_ else None, y_ext=np.concatenate(ye) if ye else None,
                     N_pop=N, group=strata, crc_strata=strata)
    meta = {"field_year": fy, "region": region, "outcome": outcome, "N": N, "n_missing_dropped": n_missing, "n_cal": n_cal, "n_train": int(train.sum()),
            "rates_kg_ha": rates.tolist(), "base_index": base, "atom_counts": cnt.tolist(), "ext_field_years": list(ext),
            "n_ext": int(sum(len(y) for y in ye)), "covariates": ucols,
            "covariates_all_missing": [u for u in ucols if C[u].isna().all()],
            "missing_by_atom": {}}
    Call, _ = cell_table(fy, region, outcome)
    miss = Call[Call[outcome].isna()]
    meta["missing_by_atom"] = {str(k): int(v) for k, v in miss.atom_native.value_counts().sort_index().items()}
    F.extra["missing_X"] = miss[ucols].to_numpy(float) if len(miss) else None
    F.extra["missing_rate"] = miss.rate_kg_ha.to_numpy(float) if len(miss) else None
    return F, C, meta


# --------------------------------------------------------------------------------- A4.1 estimated propensity
def estimated_pi(F, folds=5):
    """cross-fitted multinomial logit of the atom on pre-treatment U within the analysis region (A4.1 sensitivity)."""
    from sklearn.linear_model import LogisticRegression
    X = F.X.copy(); med = np.nanmedian(X, 0); med = np.where(np.isfinite(med), med, 0.0); X = np.where(np.isfinite(X), X, med)
    sd = X.std(0); X = (X - X.mean(0)) / np.where(sd > 0, sd, 1)
    G, R = len(F.A), len(F.rates); P = np.zeros((G, R)); fold = np.arange(G) % folds; K.seed_of(f"V3-A4.1|{F.tag}").shuffle(fold)
    for k in range(folds):
        tr, te = fold != k, fold == k
        present = np.unique(F.A[tr])
        m = LogisticRegression(max_iter=2000, C=1.0).fit(X[tr], F.A[tr])
        P[np.ix_(te, present)] = m.predict_proba(X[te])
    P = np.clip(P, 1e-3, 1); P /= P.sum(1, keepdims=True)
    werr = 0.5 * float(np.mean(np.abs(P[np.arange(G), F.A] / F.pi[np.arange(G), F.A] - 1)))
    return P, werr


# --------------------------------------------------------------------------------- A9.2 verdict
GAMMAS = (1.25, 1.5)
h_gamma = lambda r, G: G * r / (1 + (G - 1) * r)            # A9.4: worst-case unobserved risk under a within-cell tilt <= Gamma
eps_gamma = lambda e, G: e / (G - (G - 1) * e)               # A9.4: level at which the A1b rule certifies e for every tilt <= Gamma
assert abs(h_gamma(0.1, 1.25) - 0.1220) < 1e-4 and abs(eps_gamma(0.2, 1.5) - 0.1429) < 1e-4


CI_METHOD = "hyper"          # A11 item 1 (7a1a2eb9...): exact hypergeometric WoR inversion for binary losses; betting otherwise


@__import__("functools").lru_cache(maxsize=None)
def hyper_unobs_ci(S, k, N, a):
    """exact WoR CI for the UNOBSERVED members' mean of a 0/1 population of size N from k draws with S ones:
    S ~ Hypergeom(N, L, k); L_hi = max{L : P(X <= S | L) >= a}, L_lo = min{L : P(X >= S | L) >= a}; returns ((L_lo-S)/u, (L_hi-S)/u).
    (vectorised over L; cached)"""
    from scipy.stats import hypergeom
    S, k, N = int(S), int(k), int(N); u = N - k; Ls = np.arange(S, S + u + 1)
    hi = Ls[hypergeom.cdf(S, N, Ls, k) >= a].max(); lo = Ls[hypergeom.sf(S - 1, N, Ls, k) >= a].min()
    return (lo - S) / u, (hi - S) / u


def a92_fold(loss, obs, d, strata, base, te, alpha, rng, gamma=None, ci=None):
    """A9.2: fold-level estimate of the A1b target (mean over the fold's unobserved-at-recommendation clusters of the policy
    loss) = u-weighted per-cell mean of the OBSERVED loss (no IPW); CI: per-cell WoR betting CI for the cell mean (observed =
    WoR sample of the cell), converted to the unobserved members' mean ((N_c m - S_obs)/u), combined by a u-weighted
    Bonferroni union (alpha / K per cell). Returns (point, lo, hi, U, K)."""
    st = np.zeros(len(d), int) if strata is None else np.unique(np.asarray(strata).astype(str), return_inverse=True)[1]
    m = te & (d != base); keys = sorted(set(zip(st[m].tolist(), d[m].tolist())))
    cells = []
    for key in keys:
        M = np.flatnonzero(m & (st == key[0]) & (d == key[1])); O = M[obs[M]]; u = len(M) - len(O)
        if u > 0:
            cells.append((M, O, u))
    U = sum(c[2] for c in cells); Kc = max(len(cells), 1)
    if U == 0:
        return 0.0, 0.0, 0.0, 0, 0
    pt = lo = hi = 0.0
    for M, O, u in cells:
        w = u / U
        if len(O) == 0:
            pt += w * 0.5; hi += w; continue
        x = loss[O].astype(float); S = x.sum()
        if (ci or CI_METHOD) == "hyper":
            lu, hu = hyper_unobs_ci(int(S), len(O), len(M), alpha / (2 * Kc))      # two one-sided tails at alpha/(2K) each
        else:
            l, h = K.wor_betting_ci(x, len(M), alpha / Kc, rng)
            lu, hu = min(1.0, max(0.0, (len(M) * l - S) / u)), min(1.0, max(0.0, (len(M) * h - S) / u))
        lo += w * lu; hi += w * (h_gamma(hu, gamma) if gamma else hu); pt += w * float(x.mean())
    return pt, lo, hi, U, len(cells)


def a92_crossfit(F, pol, tau, folds, eps, tag, gamma=None):
    rng = K.seed_of(f"V3-A9.2|{tag}|{pol.name}|{eps}"); res = []
    for tr, te in ((folds[0], folds[1]), (folds[1], folds[0])):
        d, on = pol.fit(tr); obs = (F.A == d)
        loss = (on & (F.Y < tau)).astype(float)
        res.append(a92_fold(loss, obs, d, F.crc_strata, F.base, te, 0.05 / 2, rng, gamma))
    pt, lo, hi = (float(np.mean([r[i] for r in res])) for i in range(3))
    return {"a92_point": pt, "a92_lo": lo, "a92_hi": hi, "a92_U": [r[3] for r in res], "a92_cells": [r[4] for r in res],
            "a92_verdict": K.verdict(lo, hi, pt, eps)}


# --------------------------------------------------------------------------------- run
def run_field(fy, region="A3", outcome="yield_bu_ac", ext=None, cmp_cfg=None, est_pi=True, ucols=None, comparators_on=True):
    t0 = time.perf_counter()
    ext = [e for e in DEV if e != fy] if ext is None else ext
    F, C, meta = build_field(fy, region, outcome, ext, ucols=ucols)
    if est_pi:
        F.extra["pi_hat"], meta["A4.1_weight_error"] = estimated_pi(F)
    captured = {}
    base_cmp = VC.make_comparators(cmp_cfg or {}) if comparators_on else None

    def comparators(F_, ctx):
        pols = base_cmp(F_, ctx) if base_cmp else []; captured[ctx["eps"]] = (ctx, pols); return pols
    t1 = time.perf_counter()
    rows, art = VA.analyse(F, 0.0, comparators=comparators)
    t_an = time.perf_counter() - t1
    folds = K.eval_folds(F.cal, f"V3-evalfold|{F.tag}")
    for eps, (ctx, cpols) in captured.items():
        d, s, tau = ctx["d"], ctx["s"], ctx["tau"]
        v3 = [VA.LamPolicy("V3-CRC", d, s, lambda sel, e=ctx["eps_prime"]: K.crc_fixedcount(s, d, F.A, F.Y, tau, sel, F.crc_strata, F.base, e), F.base)]

        def percell(sel, e=ctx["eps_prime"]):
            st, lam = K.crc_fixedcount_percell(s, d, F.A, F.Y, tau, sel, F.crc_strata, F.base, e)
            thr = np.array([lam.get((int(a), int(b)), K.INF) for a, b in zip(st, d)]); return d, (s >= thr) & (d != F.base)
        v3.append(VA.FoldPolicy("V3-CRC-percell", percell))
        for pol in v3 + list(cpols):
            extra = a92_crossfit(F, pol, tau, folds, eps, F.tag)
            for r in rows:
                if r["policy"] == pol.name and r["eps"] == eps:
                    r.update(extra)
        # A9.4: (a) the primary verdict with the per-cell upper bound mapped by h_Gamma; (b) the Gamma-robust arm at eps_Gamma
        for Gm in GAMMAS:
            ra = a92_crossfit(F, v3[0], tau, folds, eps, F.tag, gamma=Gm)
            rows.append({"policy": f"V3-CRC|A9.4a|Gamma{Gm}", "eps": eps, "h_gamma_eps": h_gamma(eps, Gm), **ra})
            eg = eps_gamma(eps, Gm)
            rob = VA.LamPolicy(f"V3-CRC|A9.4b|Gamma{Gm}", d, s, lambda sel, e=eg: K.crc_fixedcount(s, d, F.A, F.Y, tau, sel, F.crc_strata, F.base, e), F.base)
            dd, on = rob.fit(F.cal)
            rows.append({"policy": rob.name, "eps": eps, "eps_gamma": eg, "lambda_hat": rob.last_lambda,
                         "n_saved_kg_ha_all": float(np.where(on, F.rates[F.base] - F.rates[dd], 0.0).mean()), "prescribed_share_all": float(on.mean()),
                         **a92_crossfit(F, rob, tau, folds, eps, F.tag)})
    meta.update({"t_total_s": time.perf_counter() - t0, "t_analyse_s": t_an, "n_map_cells": int(len(F.A)),
                 "t_per_1000_cells_s": 1000 * t_an / max(len(F.A), 1), "backend": art["backend"], "delta": art["delta"],
                 "astd_failure": art["astd_failure"], "coverage": art["coverage"]})
    meta["_captured"] = captured
    return rows, art, meta, F, C


def _js(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating, float)):
        return float(o) if math.isfinite(o) else str(float(o))
    if isinstance(o, np.ndarray):
        return o.tolist()
    return str(o)


def main():
    import argparse
    ap = argparse.ArgumentParser(); ap.add_argument("--fy", nargs="+", required=True); ap.add_argument("--region", default="A3")
    ap.add_argument("--outcome", default="yield_bu_ac"); ap.add_argument("--out", default=str(RUNS / "realdata_dev"))
    ap.add_argument("--p9-sim-settings", action="store_true", help="development test only: P9 at the simulation settings (fast)")
    a = ap.parse_args()
    for fy in a.fy:
        if fy in CONFIRM and not (RUNS / "outcomes" / f"OUT_{fy}.csv").exists():
            sys.exit(f"{fy}: no extracted outcome file (extraction log first)")
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    cfg = {"p9_trees": 300, "p9_tune": False} if a.p9_sim_settings else {}
    for fy in a.fy:
        rows, art, meta, F, C = run_field(fy, a.region, a.outcome, cmp_cfg=cfg)
        meta["p9_settings"] = cfg or "real-data spec (2000 trees, tuning grid)"
        (out / f"ROWS_{fy}_{a.region}_{a.outcome}.json").write_text(json.dumps(rows, default=_js, indent=0), encoding="utf-8")
        (out / f"META_{fy}_{a.region}_{a.outcome}.json").write_text(json.dumps(meta, default=_js, indent=1), encoding="utf-8")
        print(fy, a.region, a.outcome, "N", meta["N"], "t %.1fs" % meta["t_total_s"], flush=True)


if __name__ == "__main__":
    main()

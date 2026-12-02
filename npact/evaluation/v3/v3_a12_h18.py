"""R4 henrys 2018 PRODUCTION ANALYSIS (A12 section 9.4 / 9.4.0; DEV-R4-23 / 24 / 26). NEW module; no frozen module edited.
Logged and pinned BEFORE step 5 (the first henrys 2018 outcome read). Inputs (all frozen, sha-asserted by the caller / gate):
  region   runs/a12/v4_real_export/H18_REGION_112.csv (112 cells; c01291 dropped)   split runs/a12/henrys2018_prep/H18_SPLIT_112.csv
  covariates runs/a12/v4_real_export/H18_COV_R4SET9.csv (R4SET9 order, rate_std first) pool runs/a12/v4_real_export/TRAIN_POOL_DEV_R4SET9.csv
  outcomes  --outcomes <CSV cell_id, yield_bu_ac> (the R5 extraction with the A12 interior; produced AFTER step 5; NOT read here before)
Rules:
  region / design  N = 112, atom counts {0: 6, 17.8: 24, 42.9: 26, 75.2: 25, 88.2: 31}, complete randomization, ONE stratum, pi = n_a / N;
                   split = DEV-R4-16 hash (key 'henrys_2018', train_frac 0.3) re-derived and asserted equal to H18_SPLIT_112 (TRAIN 38,
                   CAL 74, folds a 34 / b 40).
  learner          order-symmetrised HGB (v3_core settings) on [rate_std] + R4SET9 covariates; P = 64: ENSEMBLE 1 = orders 0..63 ('V4-perm':
                   identity, rate last, seed_of('V4-perm|j') j = 2..63) DECIDES; ENSEMBLE 2 = orders 64..127 (seed_of('V4-perm|j'), j =
                   64..127) for the disagreement report. Training = henrys TRAIN cells with NON-MISSING yield + the 369 DEV pool cells
                   (their own yields, rate_std = atom / field a_std). Prediction grid = the 5 henrys atoms in rate_std.
  delta            0.05 x median(henrys 2018 NON-MISSING TRAIN yields) (DEV-R4-24 r3 / r5; pool excluded; NaN-safe).
  A6 + candidates  tau = q50(u, a_std) - delta; d-hat = smallest candidate atom with q50 >= tau; s = q10(u, d-hat) - tau; candidates by
                   v3_core.candidate_atoms at the SMALLER fold (R6(c)); eps 0.10 'certification infeasible by design' (NOT analysed:
                   asserted infeasible from the design alone); eps 0.20 confirmatory with lower candidates asserted {17.8, 42.9}.
  CertiN lambda    v3_core.crc_fixedcount (Lambda = CAL margins + inf), single stratum, with MISSING CAL yields of observed members imputed
                   as FAILURES (Prop. missing; conservative) for every lambda (deployed on full CAL; fold lambdas for the cross-fit).
  verdict          A9.2 cross-fit (lambda from one fold applied to the other) with the A11 exact hypergeometric intervals, two one-sided
                   tails at alpha / (2K) per cell, alpha = 0.05 / 2 per fold, lo / hi / point = mean of the two folds (DEV-R4-24 r2).
                   DEV-R4-26: hi from missing-as-FAILURE imputation; lo from missing-as-SUCCESS imputation at the SAME lambda-hat;
                   labels: certified iff hi <= eps; FAIL iff lo_success > eps; else INCONCLUSIVE iff point <= eps + 0.05, otherwise
                   'not certified' (A2.6 / A11 / R13); the literal reading (lo from the failure-imputed counts) is reported separately.
                   Ensemble 1 decides; if ensembles 1 and 2 give different labels, no certification is claimed and both are reported.
  M-loc            descriptive: missing-yield counts by role / fold and by assigned atom.
  N saved          deployed map (full-CAL lambda-hat): mean over the 112 cells and over CAL of (atom[a_std] - atom[d]) 1{prescribed}, in kg
                   N/ha under the lb N/ac reading (x 1.12085) and the urea reading (x 0.46 x 1.12085); N_saved_cert (v3_a12_endpoints).
Self-test (FABRICATED yields only): python -I v3_a12_h18.py selftest"""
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
X_DIR = HERE / "runs" / "a12" / "v4_real_export"; P_DIR = HERE / "runs" / "a12" / "henrys2018_prep"
ATOMS = np.array([0.0, 17.8, 42.9, 75.2, 88.2]); BASE = 3; LB = 1.12085; UREA = 0.46
COUNTS = {0.0: 6, 17.8: 24, 42.9: 26, 75.2: 25, 88.2: 31}
COLS = ["rate_std", "elev_m", "slope_deg", "northness", "eastness", "ndvi_pre_median", "ls_ndvi_pre_median", "prevseason_peak_ndvi", "prev_yield_median"]
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()


# ------------------------------------------------------------------------------------------ inputs and design assertions
def load_design():
    import v3_a12_split as SPL
    R = pd.read_csv(X_DIR / "H18_REGION_112.csv"); S = pd.read_csv(P_DIR / "H18_SPLIT_112.csv")
    assert len(R) == 112 and "henrys_2018_c01291" not in set(R.cell_id) and (S.cell_id.tolist() == R.cell_id.tolist())
    assert {float(k): int(v) for k, v in R.assigned_atom_native.value_counts().items()} == COUNTS, "atom counts"
    tr, fo = SPL.hash_split("henrys_2018", R.cell_id.tolist(), 0.3)
    assert (np.where(tr, "TRAIN", "CAL") == S.role.to_numpy()).all() and (fo == S.fold.to_numpy()).all(), "split != frozen H18_SPLIT_112"
    assert int(tr.sum()) == 38 and int((~tr).sum()) == 74 and int((fo == "a").sum()) == 34 and int((fo == "b").sum()) == 40, "split sizes"
    C = pd.read_csv(X_DIR / "H18_COV_R4SET9.csv", na_values=["NaN"]).set_index("cell_id").loc[R.cell_id]
    A = np.searchsorted(ATOMS, R.assigned_atom_native.to_numpy()); assert np.allclose(ATOMS[A], R.assigned_atom_native)
    assert np.allclose(C.rate_std.to_numpy(), ATOMS[A] / ATOMS[BASE])
    return R.cell_id.to_numpy(), A, C[COLS[1:]].to_numpy(float), tr, fo


def load_pool(pool_y=None):
    import v3_realdata as RD
    P = pd.read_csv(X_DIR / "TRAIN_POOL_DEV_R4SET9.csv", na_values=["NaN"]); assert len(P) == 369
    if pool_y is None:
        ys = []
        for fy, g in P.groupby("field_year", sort=False):
            Ct, _ = RD.cell_table(fy, "all", "yield_bu_ac"); ys.append(g.cell_id.map(Ct.set_index("cell_id").yield_bu_ac))
        y = pd.concat(ys).loc[P.index].to_numpy(float)
    else:
        y = np.asarray(pool_y, float)
    assert np.isfinite(y).all() and len(y) == 369
    return P[COLS].to_numpy(float), y


# ------------------------------------------------------------------------------------------ learner (P = 64, two ensembles)
def orders(ncol, which):
    import v3_core as K
    import v3_a12_symm as SY
    if which == 1:
        return SY.perms(ncol, 64, "V4-perm")
    return [K.seed_of(f"V4-perm|{j}").permutation(ncol).tolist() for j in range(64, 128)]


def fit_predict(Xh, rate_h_std, yh, train_ok, Xp_pool, yp, which, P_override=None):
    import v3_a12_symm as SY
    Xtr = np.r_[np.c_[rate_h_std[train_ok], Xh[train_ok]], Xp_pool]; ytr = np.r_[yh[train_ok], yp]
    od = orders(Xtr.shape[1], which)
    if P_override:
        od = od[:P_override]
    M = SY.SymQM(Xtr, ytr, od)
    return M.predict_grid(Xh, ATOMS / ATOMS[BASE])                      # (112, 5, 3) on the rate_std grid


# ------------------------------------------------------------------------------------------ verdict (pure; unit-tested)
def fold_bounds(loss, obs, d, te, rng):
    import v3_realdata as RD
    pt, lo, hi, U, Kc = RD.a92_fold(loss, obs, d, None, BASE, te, 0.05 / 2, rng, ci="hyper"); return pt, lo, hi, U, Kc


def verdict_from(on_by_fold, d, A, short_fail, short_succ, folds, eps, rng_tag="V4-h18"):
    """on_by_fold: prescribed flags per evaluation fold (lambda from the OTHER fold), short_*: 1{Y(d) < tau} with missing observed
    members imputed as failure / success. Returns hi (failure), lo (success), lo_literal (failure-imputed), points, label."""
    import v3_core as K
    obs = A == d; res = {"fail": [], "succ": []}
    for (te, on) in zip(folds, on_by_fold):
        for nm, sh in (("fail", short_fail), ("succ", short_succ)):
            loss = (on & sh).astype(float); res[nm].append(fold_bounds(loss, obs, d, te, K.seed_of(f"{rng_tag}|{nm}")))
    m = lambda key, i: float(np.mean([r[i] for r in res[key]]))
    hi, lo_succ, lo_lit, pt_fail, pt_succ = m("fail", 2), m("succ", 1), m("fail", 1), m("fail", 0), m("succ", 0)
    if hi <= eps:
        lab = "certified"
    elif lo_succ > eps:
        lab = "FAIL"
    elif pt_fail <= eps + 0.05:
        lab = "INCONCLUSIVE"
    else:
        lab = "not certified"
    return {"hi_missing_as_failure": hi, "lo_missing_as_success": lo_succ, "lo_literal_failure_imputed": lo_lit, "point_failure_imputed": pt_fail,
            "point_success_imputed": pt_succ, "label": lab, "U_per_fold": [r[3] for r in res["fail"]], "cells_per_fold": [r[4] for r in res["fail"]]}


# ------------------------------------------------------------------------------------------ analysis
def analyse(y, eps_list=(0.1, 0.2), pool_y=None, P_override=None):
    import v3_core as K
    import v3_a12_endpoints as EP
    cells, A, Xh, tr, fo = load_design(); Xp, yp = load_pool(pool_y); y = np.asarray(y, float); assert len(y) == 112
    miss = ~np.isfinite(y); train_ok = tr & ~miss; assert train_ok.any()
    delta = 0.05 * float(np.median(y[train_ok]))                                  # DEV-R4-24 r3 / r5 (NaN-safe; pool excluded)
    cal = ~tr; fa, fb = cal & (fo == "a"), cal & (fo == "b"); n_fold = int(min(fa.sum(), fb.sum())); N = 112
    pi_atoms = np.array([COUNTS[a] / N for a in ATOMS]); rate_std = ATOMS[A] / ATOMS[BASE]
    out = {"N": N, "n_train": int(tr.sum()), "n_cal": int(cal.sum()), "folds": [int(fa.sum()), int(fb.sum())], "delta": delta,
           "missing": {"total": int(miss.sum()), "by_role_fold": {"TRAIN": int((miss & tr).sum()), "CAL_a": int((miss & fa).sum()), "CAL_b": int((miss & fb).sum())},
                       "by_assigned_atom": {str(a): int((miss & (A == i)).sum()) for i, a in enumerate(ATOMS)}}, "per_eps": {}}
    Qs = {1: fit_predict(Xh, rate_std, y, train_ok, Xp, yp, 1, P_override), 2: fit_predict(Xh, rate_std, y, train_ok, Xp, yp, 2, P_override)}
    for eps in eps_list:
        cand, B, feas, clabel = K.candidate_atoms(pi_atoms, BASE, eps, n_fold)
        if not feas or eps == 0.1:
            assert not feas or eps != 0.1, "eps 0.10 must be infeasible by design on this split"
            out["per_eps"][str(eps)] = {"label": "certification infeasible by design", "candidate_set": clabel, "analysed": False}; continue
        assert [float(a) for a in ATOMS[cand] if a < ATOMS[BASE]] == [17.8, 42.9], ATOMS[cand]
        rec = {"candidate_set": clabel, "candidates_lower": [17.8, 42.9], "ensembles": {}}
        for e, Q in Qs.items():
            tau, d, s = K.prescribe(Q, ATOMS / ATOMS[BASE], BASE, delta, cand)
            y_fail = np.where(miss, -np.inf, y)                                   # Prop. missing: failure for every missing outcome
            sf = (y_fail < tau); ss = np.where(miss, False, y < tau)               # missing-as-failure / missing-as-success shortfall
            lam_cal = K.crc_fixedcount(s, d, A, y_fail, tau, cal, None, BASE, eps); on = (s >= lam_cal) & (d != BASE)
            la = K.crc_fixedcount(s, d, A, y_fail, tau, fa, None, BASE, eps); lb = K.crc_fixedcount(s, d, A, y_fail, tau, fb, None, BASE, eps)
            on_a_eval = (s >= lb) & (d != BASE); on_b_eval = (s >= la) & (d != BASE)        # fold a evaluated with the fold-b lambda, and v.v.
            v = verdict_from([on_a_eval, on_b_eval], d, A, sf, ss, [fa, fb], eps)
            sav = np.where(on, ATOMS[BASE] - ATOMS[d], 0.0)
            rec["ensembles"][str(e)] = {**v, "lambda_hat_deployed": (float(lam_cal) if np.isfinite(lam_cal) else "inf"),
                                        "lambda_fold_a": (float(la) if np.isfinite(la) else "inf"), "lambda_fold_b": (float(lb) if np.isfinite(lb) else "inf"),
                                        "recommended_share_cal": float((d != BASE)[cal].mean()), "prescribed_share_all": float(on.mean()),
                                        "prescribed_share_cal": float(on[cal].mean()),
                                        "n_saved_kg_ha_all_lbN": float(sav.mean() * LB), "n_saved_kg_ha_all_urea": float(sav.mean() * UREA * LB),
                                        "n_saved_kg_ha_cal_lbN": float(sav[cal].mean() * LB), "n_saved_kg_ha_cal_urea": float(sav[cal].mean() * UREA * LB),
                                        "n_saved_cert_kg_ha_lbN": EP.n_saved_cert(ATOMS * LB, BASE, A, d, on, cal),
                                        "n_saved_cert_kg_ha_urea": EP.n_saved_cert(ATOMS * UREA * LB, BASE, A, d, on, cal)}
        l1, l2 = rec["ensembles"]["1"]["label"], rec["ensembles"]["2"]["label"]
        rec["primary_label"] = l1 if l1 == l2 or l1 != "certified" else "no certification claimed (ensembles disagree)"
        rec["ensembles_agree"] = l1 == l2
        out["per_eps"][str(eps)] = rec
    return out


def _fabricate(seed=0, miss_frac=0.05):
    cells, A, Xh, tr, fo = load_design(); rng = np.random.default_rng(seed)
    y = 60 + 8 * np.tanh((ATOMS[A] - 40) / 30) + rng.normal(0, 4, 112); m = rng.random(112) < miss_frac; y[m] = np.nan
    return y, A, tr, fo


def _selftest():
    import v3_core as K
    # (1) pure verdict function: a case where ONLY the failure imputation creates a FAIL
    G = 400; A = np.zeros(G, int); d = np.ones(G, int); A[:200] = 1; A[200:] = 3            # 200 observed at d = 1, 200 at a_std
    fa = np.zeros(G, bool); fb = np.zeros(G, bool); fa[::2] = True; fb[1::2] = True; on = np.ones(G, bool)
    sh_true = np.zeros(G, bool)                                      # no observed failure at all ...
    missing_obs = np.zeros(G, bool); missing_obs[:120] = True        # ... but 120 of the 200 observed members have a missing yield (60%)
    sf = sh_true | missing_obs; ss = sh_true.copy()
    v = verdict_from([on, on], d, A, sf, ss, [fa, fb], 0.2, rng_tag="selftest")
    assert v["lo_literal_failure_imputed"] > 0.2 and v["lo_missing_as_success"] <= 0.2 and v["label"] != "FAIL", v       # DEV-R4-26
    # (2) a genuine FAIL: observed failures without missingness
    v2 = verdict_from([on, on], d, A, missing_obs, missing_obs, [fa, fb], 0.2, rng_tag="selftest2")
    assert v2["label"] == "FAIL", v2
    # (3) nothing missing, no failure, fully observed groups -> certified possible
    v3 = verdict_from([on, on], d, A, sh_true, sh_true, [fa, fb], 0.2, rng_tag="selftest3"); assert v3["hi_missing_as_failure"] <= v2["hi_missing_as_failure"]
    # (4) full pipeline on FABRICATED yields (small P for speed; real P = 64 in production): asserts, NaN-safe delta, labels present
    y, A112, tr, fo = _fabricate(seed=1, miss_frac=0.08); y[np.flatnonzero(tr)[:3]] = np.nan               # force missing TRAIN yields
    pool_fake = np.random.default_rng(2).normal(60, 6, 369)
    out = analyse(y, pool_y=pool_fake, P_override=4)
    assert math.isfinite(out["delta"]) and out["missing"]["by_role_fold"]["TRAIN"] >= 3
    assert out["per_eps"]["0.1"]["label"] == "certification infeasible by design" and out["per_eps"]["0.1"]["analysed"] is False
    r = out["per_eps"]["0.2"]; assert set(r["ensembles"]) == {"1", "2"} and "primary_label" in r
    for e in ("1", "2"):
        x = r["ensembles"][e]; assert x["label"] in ("certified", "FAIL", "INCONCLUSIVE", "not certified")
        assert x["lo_missing_as_success"] <= x["hi_missing_as_failure"] + 1e-12 and x["n_saved_kg_ha_all_urea"] <= x["n_saved_kg_ha_all_lbN"] + 1e-12
    print("v3_a12_h18 self-test OK on FABRICATED yields: imputation-only FAIL prevented (literal lo %.3f > 0.2, success lo %.3f, label %s); "
          "genuine FAIL detected; design / split asserts; NaN-safe delta with %d missing TRAIN yields; eps 0.10 infeasible by design; "
          "both ensembles + labels present" % (v["lo_literal_failure_imputed"], v["lo_missing_as_success"], v["label"], out["missing"]["by_role_fold"]["TRAIN"]))


def main():
    import argparse
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=("selftest", "run")); ap.add_argument("--outcomes", default=None); ap.add_argument("--out", default=None)
    a = ap.parse_args()
    if a.mode == "selftest":
        return _selftest()
    assert a.outcomes and a.out, "run needs --outcomes (post step 5) and --out"
    cells, *_ = load_design(); O = pd.read_csv(a.outcomes).set_index("cell_id")
    y = O.reindex(cells).yield_bu_ac.to_numpy(float); t0 = time.time(); out = analyse(y)
    out.update({"outcomes_file": a.outcomes, "outcomes_sha256": sha(a.outcomes), "wall_s": round(time.time() - t0, 1), "code_sha256": sha(Path(__file__)),
                "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())})
    Path(a.out).write_text(json.dumps(out, indent=1, default=str), encoding="utf-8"); print("written", a.out, sha(a.out))


if __name__ == "__main__":
    main()

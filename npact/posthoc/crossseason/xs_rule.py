"""XS rule application (shared by xs_selfcheck.py and xs_stage2.py). Rule (3) = v3_core.crc_fixedcount on the deployment set, cross-fit
= production v3_a12_h18.verdict_from; missing yields: failure in the rule / hi / point, success in lo. XS_SPEC.md Sec. 8, 10.
[release 1.1.0] The archived run used the frozen v3_core (npact/frozen/v3_core.py), whose rule scored a missing observed yield as a SUCCESS,
so this docstring was wrong for that run; no observed member had a missing yield, so no result changed. It is true of the corrected module."""
import numpy as np

import xs_common as X


def apply_rule(Q, delta, A, y, deploy, fa, fb, eps, cand):
    import v3_core as K
    import v3_a12_endpoints as EP
    import v3_a12_h18 as H
    B = X.BASE; AT = X.ATOMS
    tau, d, s = K.prescribe(Q, AT / AT[B], B, delta, cand)
    miss = ~np.isfinite(y)
    y_fail = np.where(miss, -np.inf, y)
    sf = y_fail < tau; ss = np.where(miss, False, y < tau)
    lam = K.crc_fixedcount(s, d, A, y_fail, tau, deploy, None, B, eps); on = (s >= lam) & (d != B)
    la = K.crc_fixedcount(s, d, A, y_fail, tau, fa, None, B, eps); lb = K.crc_fixedcount(s, d, A, y_fail, tau, fb, None, B, eps)
    on_a_eval = (s >= lb) & (d != B); on_b_eval = (s >= la) & (d != B)
    v = H.verdict_from([on_a_eval, on_b_eval], d, A, sf, ss, [fa, fb], eps)
    any_cf = bool((on_a_eval & fa).any() or (on_b_eval & fb).any())
    sav = np.where(on, AT[B] - AT[d], 0.0)
    rec = {**v, "label_reported": X.label_np(v["label"], any_cf), "crossfit_any_prescribed": any_cf,
           "lambda_hat_deployed": X.finite(lam), "lambda_fold_a": X.finite(la), "lambda_fold_b": X.finite(lb),
           "recommended_share_cal": float((d != B)[deploy].mean()), "prescribed_share_all": float(on.mean()),
           "prescribed_share_cal": float(on[deploy].mean()),
           "n_saved_kg_ha_all_lbN": float(sav.mean() * X.LB), "n_saved_kg_ha_all_urea": float(sav.mean() * X.UREA * X.LB),
           "n_saved_kg_ha_cal_lbN": float(sav[deploy].mean() * X.LB), "n_saved_kg_ha_cal_urea": float(sav[deploy].mean() * X.UREA * X.LB),
           "n_saved_cert_kg_ha_lbN": EP.n_saved_cert(AT * X.LB, B, A, d, on, deploy),
           "n_saved_cert_kg_ha_urea": EP.n_saved_cert(AT * X.UREA * X.LB, B, A, d, on, deploy)}
    # groups on the deployment set with observed failures (Sec. 10 (a), (c))
    grp = []
    for g in X.groups(d, A, deploy):
        r = g["idx"]; mem = deploy & (d == r); obs = mem & (A == r); elig = mem & (A != r)
        grp.append({**g, "S_observed_failures": int((obs & sf).sum()), "S_over_k": (float((obs & sf).sum() / g["k"]) if g["k"] else None),
                    "k_with_s_ge_lambda": int((obs & (s >= lam)).sum()), "S_with_s_ge_lambda": int((obs & sf & (s >= lam)).sum()),
                    "cut_total": int((mem & on).sum()), "cut_eligible": int((elig & on).sum()), "cut_observed_at_rec": int((obs & on).sum()),
                    "missing_observed_members": int((obs & miss).sum())})
    U = sum(g["u"] for g in grp)
    if U and np.isfinite(lam):
        rec["bound_at_lambda_hat"] = float(sum(g["u"] / U * (g["S_with_s_ge_lambda"] + 1) / (g["k"] + 1) for g in grp))
    rec["groups_deploy"] = grp
    obs_all = deploy & (d != B) & (A == d)
    rec["observed_failure_rate_all_observed_members"] = (float((obs_all & sf).sum() / obs_all.sum()) if obs_all.any() else None)
    obs_cut = obs_all & on
    rec["observed_failure_rate_cut_observed_members"] = (float((obs_cut & sf).sum() / obs_cut.sum()) if obs_cut.any() else None)
    rec["n_cut"] = int((on & deploy).sum()); rec["n_cut_eligible"] = int((on & deploy & (A != d)).sum())
    rec["n_cut_observed_at_rec"] = int((on & deploy & (A == d)).sum())
    return rec, {"tau": tau, "d": d, "s": s, "on": on, "sf": sf, "miss": miss}

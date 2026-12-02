"""XS stage 1 (OUTCOME-FREE for henrys 2018). Spec XS_SPEC.md Sec. 9 item 1. An audit hook refuses to open any henrys 2018
outcome-bearing file. Fits both ensembles (P = 64) on henrys 2016 (A3 core, yields) + DEV pool; recommendations, groups on all 112
cells and per fold, count-only bound, exact design probability of feasibility (+ MC check). Writes XS_STAGE1.json / _Q.npz / _CELLS.csv.
Usage: python -I -B xs_stage1.py"""
import os
import sys

BLOCK = ("H18_OUT", "OUT_henrys_2018", "H18_VERDICT", "H18_CELLS", "H18_COUNTS")
_opened = []


def _hook(event, args):
    if event == "open" and args and isinstance(args[0], (str, bytes, os.PathLike)):
        p = os.fsdecode(args[0]) if not isinstance(args[0], str) else args[0]
        if any(b in p for b in BLOCK):
            raise PermissionError(f"XS stage 1 audit hook: outcome file blocked: {p}")
        _opened.append(p)


if __name__ == "__main__":
    sys.addaudithook(_hook)
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))   # [release] was an absolute path
import json  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import xs_common as X  # noqa: E402


def main():
    import v3_core as K
    t0 = time.time()
    try:                                                    # hook self-test: the audit event fires BEFORE the file is opened
        open(X.PREP / "H18_OUT_112.csv", "rb"); hook_ok = False
    except PermissionError:
        hook_ok = True
    assert hook_ok, "audit hook not active"
    pins = X.check_pins()
    ids, A, Xh, fa, fb = X.load_h18_design()
    Xp, yp, pool_by = X.load_pool(); H = X.load_h16()
    Xtr = np.r_[H["X"], Xp]; ytr = np.r_[H["y"], yp]
    delta = 0.05 * float(np.median(H["y"]))
    grid = X.ATOMS / X.ATOMS[X.BASE]
    cand = np.array([False, True, True, True, True])
    with X.make_pool() as pool:
        Q = X.fit_predict_many({e: (Xtr, ytr, X.orders(e), Xh, grid) for e in (1, 2)}, pool)
    allc = np.ones(112, bool); res = {}; cells = pd.DataFrame({"cell_id": ids, "assigned_rate": X.ATOMS[A], "fold": np.where(fa, "a", "b")})
    rng = K.seed_of("XS|stage1|mc"); tmp = {}
    for e in (1, 2):
        tau, d, s = K.prescribe(Q[e], grid, X.BASE, delta, cand)
        g_all = X.groups(d, A, allc); g_a = X.groups(d, A, fa); g_b = X.groups(d, A, fb)
        n1 = int((d == 1).sum()); n2 = int((d == 2).sum())
        r = {"recommended_lower_all": int((d != X.BASE).sum()), "recommended_by_rate": {str(a): int((d == i).sum()) for i, a in enumerate(X.ATOMS)},
             "groups_all": g_all, "groups_fold_a": g_a, "groups_fold_b": g_b,
             "count_bound_all": X.count_bound(g_all), "count_bound_fold_a": X.count_bound(g_a), "count_bound_fold_b": X.count_bound(g_b),
             "median_q50_std": float(np.median(Q[e][:, X.BASE, 1])), "median_tau": float(np.median(tau)),
             "margin_s_recommended": sorted(float(v) for v in s[d != X.BASE])}
        for eps in (0.2, 0.1):
            b = r["count_bound_all"]
            r[f"feasible_all_eps{eps}"] = bool(b is not None and b <= eps + 1e-12)
            r[f"feasible_fold_a_eps{eps}"] = bool(r["count_bound_fold_a"] is not None and r["count_bound_fold_a"] <= eps + 1e-12)
            r[f"feasible_fold_b_eps{eps}"] = bool(r["count_bound_fold_b"] is not None and r["count_bound_fold_b"] <= eps + 1e-12)
            r[f"P_feas_exact_eps{eps}"] = X.exact_pfeas(n1, n2, eps)
            if e == 1:
                r[f"P_feas_mc20000_eps{eps}"] = X.mc_pfeas(d, A, eps, rng)
        res[str(e)] = r
        cells[f"tau_e{e}"] = tau; cells[f"dhat_rate_e{e}"] = X.ATOMS[d]; cells[f"margin_s_e{e}"] = s
        cells[f"eligible_e{e}"] = (d != X.BASE) & (A != d); cells[f"observed_at_rec_e{e}"] = (d != X.BASE) & (A == d)
        tmp[e] = (tau, d, s)
    d1, d2 = tmp[1][1], tmp[2][1]
    np.savez_compressed(X.OUT / "XS_STAGE1_Q.npz", Q1=Q[1], Q2=Q[2], tau1=tmp[1][0], d1=tmp[1][1], s1=tmp[1][2],
                        tau2=tmp[2][0], d2=tmp[2][1], s2=tmp[2][2], A=A, ids=ids.astype(str), fold_a=fa, fold_b=fb, delta=delta)
    cells.to_csv(X.OUT / "XS_STAGE1_CELLS.csv", index=False)
    out = {"stage": "1 (outcome-free for henrys 2018)", "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "spec_sha256": X.SPEC_SHA,
           "pins": pins, "n_train_h16": int(len(H["y"])), "h16_rate_counts_native": pd.Series(H["rate_native"]).value_counts().sort_index().to_dict(),
           "pool_by_field": pool_by, "n_train_total": int(len(ytr)), "delta_h16": delta, "median_h16_yield": float(np.median(H["y"])),
           "candidates_lower": [17.8, 42.9], "fold_sizes": [int(fa.sum()), int(fb.sum())],
           "fold_rate_counts": {"a": pd.Series(X.ATOMS[A[fa]]).value_counts().sort_index().to_dict(), "b": pd.Series(X.ATOMS[A[fb]]).value_counts().sort_index().to_dict()},
           "ensembles": res, "ensemble_dhat_agreement_share": float((d1 == d2).mean()),
           "ensemble_recommended_lower_agreement_share": float(((d1 != X.BASE) == (d2 != X.BASE)).mean()),
           "audit_hook_blocked_tokens": list(BLOCK), "audit_hook_selftest_refused_H18_OUT_112": hook_ok, "audit_any_blocked_path_opened": any(any(b in p for b in BLOCK) for p in _opened),
           "files_opened_n": len(_opened), "wall_s": round(time.time() - t0, 1), "code_sha256": {f: X.sha(X.HERE / f) for f in ("xs_common.py", "xs_stage1.py")}}
    (X.OUT / "XS_STAGE1.json").write_text(json.dumps(out, indent=1, default=str), encoding="utf-8")
    for f in ("XS_STAGE1.json", "XS_STAGE1_Q.npz", "XS_STAGE1_CELLS.csv"):
        print(f, X.sha(X.OUT / f))
    print(json.dumps({k: out[k] for k in ("n_train_h16", "delta_h16", "fold_sizes", "ensemble_dhat_agreement_share", "wall_s")}, indent=1))
    for e in ("1", "2"):
        r = res[e]; print("ensemble", e, {k: v for k, v in r.items() if k != "margin_s_recommended"})


if __name__ == "__main__":
    main()
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

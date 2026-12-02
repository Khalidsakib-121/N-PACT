"""XS self-check (XS_SPEC.md Sec. 9 item 2; reads henrys 2018 yields): reproduce the confirmatory production result (H18_VERDICT.json,
code v3_a12_h18.py e3aa2a88) with the XS pipeline (parallel-by-order SymQM + xs_rule.apply_rule) on the ORIGINAL split (38 TRAIN / 74 CAL,
folds 34 / 40). Loaders are the production ones (v3_a12_h18.load_design / load_pool). Also compares per-cell d_hat, g, tau with the
production ensemble-1 cell file H18_CELLS_E1.csv. Usage: python -I -B xs_selfcheck.py"""
import sys

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))   # [release] was an absolute path
import json  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import xs_common as X  # noqa: E402
import xs_rule as XR  # noqa: E402

OUTF = X.PREP / "H18_OUT_112.csv"; OUT_SHA = "b152cbd67d16c9289a3083f486fb896b82b0f09a37d04b9cf095666c9f4e908d"
VERD = X.PP.FROZEN_IN / "henrys2018" / "H18_VERDICT.json"; VERD_SHA = "39629c0c569acf6d841ca08f10f87031c6e7e4c40e20739083b3d26f37bf2acf"   # [release] production verdict with its one absolute path (outcomes_file) scrubbed; original sha 37fb255b9f4407f4...
NUM = ("hi_missing_as_failure", "lo_missing_as_success", "lo_literal_failure_imputed", "point_failure_imputed", "point_success_imputed",
       "recommended_share_cal", "prescribed_share_all", "prescribed_share_cal", "n_saved_kg_ha_all_lbN", "n_saved_kg_ha_cal_lbN", "n_saved_cert_kg_ha_lbN")
EXACT = ("label", "U_per_fold", "cells_per_fold", "lambda_hat_deployed", "lambda_fold_a", "lambda_fold_b")


def main():
    import v3_core as K
    import v3_a12_h18 as H
    t0 = time.time(); X.check_pins(); assert X.sha(OUTF) == OUT_SHA and X.sha(VERD) == VERD_SHA
    cells, A, Xh, tr, fo = H.load_design(); Xp, yp = H.load_pool()
    O = pd.read_csv(OUTF).set_index("cell_id"); y = O.reindex(cells).yield_bu_ac.to_numpy(float)     # production main(): yield column only
    miss = ~np.isfinite(y); train_ok = tr & ~miss
    delta = 0.05 * float(np.median(y[train_ok]))
    cal = ~tr; fa, fb = cal & (fo == "a"), cal & (fo == "b"); n_fold = int(min(fa.sum(), fb.sum()))
    pi_atoms = np.array([X.COUNTS[a] / 112 for a in X.ATOMS]); rate_std = X.ATOMS[A] / X.ATOMS[X.BASE]
    Xtr = np.r_[np.c_[rate_std[train_ok], Xh[train_ok]], Xp]; ytr = np.r_[y[train_ok], yp]
    with X.make_pool() as pool:
        Q = X.fit_predict_many({e: (Xtr, ytr, X.orders(e), Xh, X.ATOMS / X.ATOMS[X.BASE]) for e in (1, 2)}, pool)
    P = json.loads(VERD.read_text(encoding="utf-8")); checks = {"delta": abs(delta - P["delta"]) < 1e-9}
    out = {"N": 112, "n_train": int(tr.sum()), "n_cal": int(cal.sum()), "folds": [int(fa.sum()), int(fb.sum())], "delta": delta, "missing_total": int(miss.sum()), "per_eps": {}}
    checks["sizes"] = out["n_train"] == P["n_train"] and out["n_cal"] == P["n_cal"] and out["folds"] == P["folds"]
    for eps in (0.1, 0.2):
        cand, B_, feas, clabel = K.candidate_atoms(pi_atoms, X.BASE, eps, n_fold)
        if not feas or eps == 0.1:
            out["per_eps"][str(eps)] = {"label": "certification infeasible by design", "candidate_set": clabel, "analysed": False}
            checks["eps0.1_infeasible"] = (not feas) and P["per_eps"]["0.1"]["label"] == "certification infeasible by design"; continue
        assert [float(a) for a in X.ATOMS[cand] if a < X.ATOMS[X.BASE]] == [17.8, 42.9]
        rec = {"candidate_set": clabel, "ensembles": {}}
        for e in (1, 2):
            r, aux = XR.apply_rule(Q[e], delta, A, y, cal, fa, fb, eps, cand); rec["ensembles"][str(e)] = r
            pe = P["per_eps"]["0.2"]["ensembles"][str(e)]
            for k in NUM:
                checks[f"e{e}_{k}"] = abs(float(r[k]) - float(pe[k])) < 1e-9
            for k in EXACT:
                checks[f"e{e}_{k}"] = r[k] == pe[k]
            if e == 1:
                C = pd.read_csv(X.PREP / "H18_CELLS_E1.csv").set_index("cell_id").loc[cells]
                checks["e1_cells_dhat"] = bool(np.allclose(C.d_hat.to_numpy(float), X.ATOMS[aux["d"]]) or np.array_equal(C.d_hat.to_numpy(), aux["d"]))
                g_ok = np.where(np.isfinite(C.g.to_numpy(float)) | np.isfinite(aux["s"]), np.isclose(C.g.to_numpy(float), aux["s"], atol=1e-9, rtol=0), True)
                checks["e1_cells_g"] = bool(g_ok.all() and np.array_equal(np.isfinite(C.g.to_numpy(float)), np.isfinite(aux["s"])))
                checks["e1_cells_tau"] = bool(np.allclose(C.tau.to_numpy(float), aux["tau"], atol=1e-9, rtol=0))
                out["e1_cells_max_abs_diff_tau"] = float(np.max(np.abs(C.tau.to_numpy(float) - aux["tau"])))
                out["e1_cells_dhat_column_sample"] = C.d_hat.head(3).tolist()
        rec["primary_label"] = rec["ensembles"]["1"]["label"]; checks["primary_label"] = rec["primary_label"] == P["per_eps"]["0.2"]["primary_label"]
        out["per_eps"][str(eps)] = rec
    out["checks"] = checks; out["PASS"] = bool(all(checks.values()))
    out.update({"created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "wall_s": round(time.time() - t0, 1), "spec_sha256": X.SPEC_SHA,
                "production_verdict_sha256": VERD_SHA, "outcomes_sha256": OUT_SHA,
                "code_sha256": {f: X.sha(X.HERE / f) for f in ("xs_common.py", "xs_rule.py", "xs_selfcheck.py")}})
    (X.OUT / "XS_SELFCHECK.json").write_text(json.dumps(out, indent=1, default=str), encoding="utf-8")
    print("PASS" if out["PASS"] else "FAIL", {k: v for k, v in checks.items() if not v}, "wall", out["wall_s"])
    r1 = out["per_eps"]["0.2"]["ensembles"]["1"]
    print({k: r1[k] for k in ("label", "lambda_hat_deployed", "lambda_fold_a", "lambda_fold_b", "hi_missing_as_failure", "lo_missing_as_success",
                              "point_failure_imputed", "U_per_fold", "cells_per_fold", "recommended_share_cal")}, "delta", delta)
    print("groups (CAL 74):", r1["groups_deploy"])


if __name__ == "__main__":
    main()
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

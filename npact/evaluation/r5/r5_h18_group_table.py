"""R5 T3 fact request (1): henrys 2018 recommendation-group table from the LOGGED R4 step-5 outputs only (no new yield read).
NEW module (R5). Source: runs/a12/henrys2018_prep/H18_CELLS_E1.csv (2b187a49; written by v3_a12_h18_cells.py l.66: g = s = q10(u, d_hat) - tau,
A and d_hat in native rate units, yield NaN if missing) + H18_CELLS_E1_PROVENANCE.json (eps 0.2, ensemble 1, lambda deployed inf) +
H18_COUNTS_E1.json. The CertiN rule at step 5 (v3_a12_h18.py l.149-154): single stratum (strata None), y_fail = -inf for a missing outcome
(missing = failure, l.150), lambda = v3_core.crc_fixedcount(s, d, A, y_fail, tau, sel, None, BASE, eps) with sel = fold a, fold b or all CAL.
Per selection and per group (single stratum x recommended lower rate): |D|, k (A = d_hat), u (A != d_hat), S (observed failures incl. missing),
the count-only bound sum_g (u_g/U)/(k_g + 1) (the bound at nf = 0; a finite lambda needs it <= eps), lambda re-derived with the frozen
crc_fixedcount and asserted equal to the logged value, and the reason for lambda = inf. Output: 06_evaluation/r5/H18_GROUP_TABLE.json (new)."""
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; V3 = HERE.parent / "v3"; sys.path.insert(0, str(V3))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

P = V3 / "runs" / "a12" / "henrys2018_prep"; CELLS = P / "H18_CELLS_E1.csv"; PROV = P / "H18_CELLS_E1_PROVENANCE.json"; CNT = P / "H18_COUNTS_E1.json"
OUT = HERE / "H18_GROUP_TABLE.json"; ATOMS = [0.0, 17.8, 42.9, 75.2, 88.2]; BASE = 3; EPS = 0.2
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    assert sha(CELLS).startswith("2b187a49") and sha(V3 / "v3_a12_h18.py").startswith("e3aa2a88") and not OUT.exists()
    import v3_core as K
    pv = json.loads(PROV.read_text(encoding="utf-8")); cn = json.loads(CNT.read_text(encoding="utf-8")); assert pv["eps"] == EPS and pv["ensemble"] == 1
    T = pd.read_csv(CELLS); assert len(T) == 112
    idx = lambda v: int(np.argmin(np.abs(np.asarray(ATOMS) - float(v))))
    A = np.array([idx(v) for v in T.A]); d = np.array([idx(v) for v in T.d_hat]); s = T.g.to_numpy(float); tau = T.tau.to_numpy(float)
    miss = T.missing.astype(str).str.lower().isin(["true", "1"]).to_numpy(); y = T["yield"].to_numpy(float); y_fail = np.where(miss, -np.inf, y)
    cal = (T.role == "CAL").to_numpy(); fa = cal & (T.fold == "a").to_numpy(); fb = cal & (T.fold == "b").to_numpy()
    s = np.where(d == BASE, -np.inf, s)
    logged = {"fold_a": cn["ensemble_1"]["lambda_hat_selected_on_fold_a"], "fold_b": cn["ensemble_1"]["lambda_hat_selected_on_fold_b"], "all_CAL": cn["ensemble_1"]["lambda_hat_deployed"]}
    res = {"source": {"cells": f"{CELLS.name} {sha(CELLS)}", "provenance": f"{PROV.name} {sha(PROV)}", "counts": f"{CNT.name} {sha(CNT)}",
                      "rule": "v3_a12_h18.py l.149-154 (crc_fixedcount, strata None, missing = failure l.150); bound v3_core.py l.222-239; cells l.210-219"},
           "eps": EPS, "a_std_rate": ATOMS[BASE], "lower_rates": ATOMS[:BASE], "ensemble": 1, "selections": {}}
    for nm, sel in (("fold_a", fa), ("fold_b", fb), ("all_CAL", cal)):
        groups = []
        for g in sorted(set(d[sel & (d != BASE)].tolist())):
            m = sel & (d == g); O = m & (A == d); S = int((O & (y_fail < tau)).sum())
            groups.append({"stratum": "single", "recommended_rate": ATOMS[g], "D": int(m.sum()), "k": int(O.sum()), "u": int((m & (A != d)).sum()),
                           "S_observed_failures": S, "S_of_which_missing": int((O & miss).sum())})
        U = sum(x["u"] for x in groups); bound0 = sum((x["u"] / U) / (x["k"] + 1) for x in groups) if U else None
        lam = K.crc_fixedcount(s, d, A, y_fail, tau, sel, None, BASE, EPS); lam_s = "inf" if not np.isfinite(lam) else float(lam)
        assert lam_s == logged[nm], f"{nm}: re-derived lambda {lam_s} != logged {logged[nm]}"
        if U == 0:
            reason = "no recommended-lower calibration cell is unobserved (sum u = 0): crc_fixedcount returns +inf (v3_core.py l.228-230)"
        elif bound0 > EPS + 1e-12:
            reason = "count-driven: even with zero observed failures the bound sum (u/U)/(k+1) exceeds eps, so no finite lambda can satisfy it (design + recommendation groups, outcome-free given the groups)"
        else:
            reason = "failure-driven: the count-only bound is <= eps, but at every finite grid lambda the observed failures with s >= lambda push the bound above eps"
        res["selections"][nm] = {"n_cells": int(sel.sum()), "groups": groups, "U": U, "count_only_bound": bound0,
                                 "feasible_at_nf0": (bound0 is not None and bound0 <= EPS + 1e-12), "lambda_rederived": lam_s, "lambda_logged": logged[nm], "reason_lambda_inf": reason}
        print(nm, "| groups", len(groups), "| lambda re-derived == logged:", lam_s, "| reason:", reason.split(":")[0], flush=True)
    res["eps_0.10_note"] = "eps 0.10 was not analysed: design-only infeasible (v3_a12_h18.py l.142-145; candidate_atoms v3_core.py l.148-163)"
    res["code_sha256"] = sha(Path(__file__)); OUT.write_text(json.dumps(res, indent=1), encoding="utf-8"); print("H18_GROUP_TABLE.json", sha(OUT)); return 0


if __name__ == "__main__":
    sys.exit(main())

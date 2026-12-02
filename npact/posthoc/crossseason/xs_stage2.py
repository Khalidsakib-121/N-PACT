"""XS stage 2 (XS_SPEC.md Sec. 9 item 3; reads henrys 2018 yields). Loads the stage-1 predictions (sha-asserted against the freeze-log
value), re-derives tau / d-hat / s and asserts equality with stage 1, then applies rule (3) to ALL 112 cells (eps 0.20 primary, 0.10
secondary) and the 2-fold cross-fit (folds a 52 / b 60), both ensembles. Writes XS_STAGE2.json and XS_STAGE2_CELLS.csv.
Usage: python -I -B xs_stage2.py"""
import sys

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))   # [release] was an absolute path
import os  # noqa: E402  [release]
from pathlib import Path  # noqa: E402  [release]
import json  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import xs_common as X  # noqa: E402
import xs_rule as XR  # noqa: E402

Q_SHA = "ee3bf1e99c878c407ded2771216c5eb40f484f5e8141c48909341af1907df887"       # freeze log 2026-11-29T12:40:26Z
S1_SHA = "745fd03944f9be7c03574fbda5342c97ca4374f79e1ce9f51e7d0a9feca753ff"
OUTF = X.PREP / "H18_OUT_112.csv"; OUT_SHA = "b152cbd67d16c9289a3083f486fb896b82b0f09a37d04b9cf095666c9f4e908d"


def main():
    import v3_core as K
    t0 = time.time(); X.check_pins()
    S1D = Path(os.environ.get("NPACT_XS_STAGE1") or (X.PP.FROZEN_IN / "crossseason"))   # [release] stage-1 files: the frozen, logged ones by default
    assert X.sha(S1D / "XS_STAGE1_Q.npz") == Q_SHA and X.sha(OUTF) == OUT_SHA   # [release] S1_SHA (XS_STAGE1.json) not checked: the shipped copy is path-scrubbed and stage 2 does not read it
    Z = np.load(S1D / "XS_STAGE1_Q.npz"); ids, A, Xh, fa, fb = X.load_h18_design()
    assert (Z["ids"] == ids.astype(str)).all() and (Z["A"] == A).all() and (Z["fold_a"] == fa).all() and (Z["fold_b"] == fb).all()
    delta = float(Z["delta"]); cand = np.array([False, True, True, True, True]); allc = np.ones(112, bool)
    O = pd.read_csv(OUTF).set_index("cell_id").reindex(ids); y = O.yield_bu_ac.to_numpy(float)
    miss_flag = O.missing.fillna(True).astype(bool).to_numpy(); assert np.array_equal(miss_flag, ~np.isfinite(y)), "missing flag != NaN pattern"
    out = {"stage": "2 (outcome stage)", "spec_sha256": X.SPEC_SHA, "stage1_Q_sha256": Q_SHA, "outcomes_sha256": OUT_SHA, "delta_h16": delta,
           "missing_total": int((~np.isfinite(y)).sum()), "per_eps": {}}
    cells = pd.DataFrame({"cell_id": ids, "assigned_rate": X.ATOMS[A], "fold": np.where(fa, "a", "b"), "yield_bu_ac": y})
    aux_keep = {}
    for eps in (0.2, 0.1):
        rec = {"role": "primary" if eps == 0.2 else "secondary", "ensembles": {}}
        for e in (1, 2):
            Q = Z[f"Q{e}"]
            r, aux = XR.apply_rule(Q, delta, A, y, allc, fa, fb, eps, cand)
            assert np.array_equal(aux["d"], Z[f"d{e}"]) and np.array_equal(aux["tau"], Z[f"tau{e}"]) and np.array_equal(aux["s"], Z[f"s{e}"]), "stage-1 mismatch"
            if e == 1:
                cut_ids = ids[aux["on"]].tolist()
                r["cut_cell_ids"] = cut_ids
                r["cut_eligible_cell_ids"] = ids[aux["on"] & (A != aux["d"])].tolist()
            r["guarantee_statement"] = ("R_cert <= %.2f under (P) and (F), conditionally on the training information (henrys 2016 A3 core + DEV pool; "
                                        "no 2018 data) and the 2018 rate counts (Theorem 1)" % eps) if r["lambda_hat_deployed"] != "inf" else \
                "nothing prescribed (lambda-hat = inf); the guarantee holds vacuously"
            r["realized_share_R_eligible"] = "UNOBSERVABLE (eligible cells were not observed at their recommended rate)"
            rec["ensembles"][str(e)] = r; aux_keep[(eps, e)] = aux
        r1, r2 = rec["ensembles"]["1"], rec["ensembles"]["2"]
        on1, on2 = aux_keep[(eps, 1)]["on"], aux_keep[(eps, 2)]["on"]
        rec["deployed_cut_sets"] = {"n_e1": int(on1.sum()), "n_e2": int(on2.sum()), "n_both": int((on1 & on2).sum()),
                                    "jaccard": (float((on1 & on2).sum() / (on1 | on2).sum()) if (on1 | on2).any() else None)}
        rec["crossfit_primary_label"] = r1["label_reported"] if (r1["label"] == r2["label"] or r1["label"] != "certified") else \
            "no certification claimed (ensembles disagree)"
        rec["crossfit_ensembles_agree"] = r1["label"] == r2["label"]
        out["per_eps"][str(eps)] = rec
        cells[f"cut_eps{eps}_e1"] = on1; cells[f"cut_eps{eps}_e2"] = on2
    a1 = aux_keep[(0.2, 1)]; tau = a1["tau"]
    cells["tau_e1"] = tau; cells["dhat_rate_e1"] = X.ATOMS[a1["d"]]; cells["margin_s_e1"] = a1["s"]
    cells["eligible_e1"] = (a1["d"] != X.BASE) & (A != a1["d"]); cells["observed_at_rec_e1"] = (a1["d"] != X.BASE) & (A == a1["d"])
    cells["short_vs_tau_e1"] = y < tau
    std = A == X.BASE
    out["descriptives_e1"] = {"std_rate_shortfall_share": float((y[std] < tau[std]).mean()), "n_std": int(std.sum()),
                              "median_Y_minus_tau_by_assigned_rate": {str(a): float(np.median((y - tau)[A == i])) for i, a in enumerate(X.ATOMS)},
                              "median_tau": float(np.median(tau))}
    cells.to_csv(X.OUT / "XS_STAGE2_CELLS.csv", index=False)
    out.update({"created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "wall_s": round(time.time() - t0, 1),
                "code_sha256": {f: X.sha(X.HERE / f) for f in ("xs_common.py", "xs_rule.py", "xs_stage2.py")}})
    (X.OUT / "XS_STAGE2.json").write_text(json.dumps(out, indent=1, default=str), encoding="utf-8")
    for eps in ("0.2", "0.1"):
        rec = out["per_eps"][eps]
        for e in ("1", "2"):
            r = rec["ensembles"][e]
            print(f"eps {eps} e{e}: lambda {r['lambda_hat_deployed']} cut {r['n_cut']} (elig {r['n_cut_eligible']}, obs {r['n_cut_observed_at_rec']}) "
                  f"Nsaved_all_lbN {r['n_saved_kg_ha_all_lbN']:.3f} cert {r['n_saved_cert_kg_ha_lbN']:.3f} | groups {r['groups_deploy']} | "
                  f"bound@lam {r.get('bound_at_lambda_hat')} | CF {r['label_reported']} hi {r['hi_missing_as_failure']:.3f} lo {r['lo_missing_as_success']:.3f} "
                  f"pt {r['point_failure_imputed']:.3f} U {r['U_per_fold']} lam_a {r['lambda_fold_a']} lam_b {r['lambda_fold_b']}")
        print("  sets", rec["deployed_cut_sets"], "CF label", rec["crossfit_primary_label"])
    print(json.dumps(out["descriptives_e1"], indent=1))
    print("XS_STAGE2.json", X.sha(X.OUT / "XS_STAGE2.json"))


if __name__ == "__main__":
    main()
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

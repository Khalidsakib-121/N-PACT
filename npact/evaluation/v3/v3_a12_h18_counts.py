"""R4 henrys 2018 PRESCRIBED-COUNT export for DEV-R4-32 (the nothing-prescribed reporting rule). NEW module: the pinned v3_a12_h18_cells
(d47166a3), v3_a12_h18 (e3aa2a88) and v3_a12_h18_extract (4c4364d1) are imported unchanged.
For ENSEMBLE 1 AND ENSEMBLE 2 at eps 0.20 (same fit_predict call as v3_a12_h18.analyse, deterministic), per evaluation direction:
  fold a evaluated with the lambda SELECTED ON fold b: n_fold, n_recommended_lower (d-hat != a_std), n_prescribed;
  fold b evaluated with the lambda selected on fold a: the same;
  plus prescribed_share_cal (deployed full-CAL lambda) and n_prescribed_cal.
CONSISTENCY (asserted, exact): the fold lambdas, the deployed lambda and prescribed_share_cal equal that ensemble's values in the verdict
JSON. Output H18_COUNTS_<tag>.json (tag E1 = primary, E1_5M = the 5 m-interior run). Gate: --go AND 'GO henrys_2018' (as extract / cells).
Modes: run --go --outcomes <OUT csv> --verdict <v3_a12_h18 JSON> --tag E1|E1_5M ;  selftest (DRY outputs only, open-guard active)."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
import v3_a12_h18 as H18  # noqa: E402
import v3_a12_h18_extract as X  # noqa: E402

P_DIR = HERE / "runs" / "a12" / "henrys2018_prep"; DRY = HERE / "runs" / "a12" / "h18_dryrun"; EPS = 0.2
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
fin = lambda v: float(v) if np.isfinite(v) else "inf"


def counts(y, per_eps02):
    import v3_core as K
    cells, A, Xh, tr, fo = H18.load_design(); Xp, yp = H18.load_pool(); y = np.asarray(y, float)
    miss = ~np.isfinite(y); train_ok = tr & ~miss; delta = 0.05 * float(np.median(y[train_ok]))
    cal = ~tr; fa, fb = cal & (fo == "a"), cal & (fo == "b"); n_fold = int(min(fa.sum(), fb.sum()))
    pi_atoms = np.array([H18.COUNTS[a] / 112 for a in H18.ATOMS]); rate_std = H18.ATOMS[A] / H18.ATOMS[H18.BASE]
    cand, B, feas, clabel = K.candidate_atoms(pi_atoms, H18.BASE, EPS, n_fold); out = {}
    for e in (1, 2):
        Q = H18.fit_predict(Xh, rate_std, y, train_ok, Xp, yp, e); tau, d, s = K.prescribe(Q, H18.ATOMS / H18.ATOMS[H18.BASE], H18.BASE, delta, cand)
        y_fail = np.where(miss, -np.inf, y); rec = d != H18.BASE
        lam = K.crc_fixedcount(s, d, A, y_fail, tau, cal, None, H18.BASE, EPS)
        sel_a = K.crc_fixedcount(s, d, A, y_fail, tau, fa, None, H18.BASE, EPS); sel_b = K.crc_fixedcount(s, d, A, y_fail, tau, fb, None, H18.BASE, EPS)
        on_dep = (s >= lam) & rec; on_a = (s >= sel_b) & rec; on_b = (s >= sel_a) & rec
        J = per_eps02["ensembles"][str(e)]
        for k, mine in (("lambda_hat_deployed", fin(lam)), ("lambda_fold_a", fin(sel_a)), ("lambda_fold_b", fin(sel_b))):
            assert J[k] == mine, (e, k, mine, J[k])
        assert J["prescribed_share_cal"] == float(on_dep[cal].mean()), (e, "prescribed_share_cal")
        out[f"ensemble_{e}"] = {"fold_a_evaluated_with_lambda_selected_on_b": {"n_fold": int(fa.sum()), "n_recommended_lower": int((rec & fa).sum()), "n_prescribed": int((on_a & fa).sum())},
                                "fold_b_evaluated_with_lambda_selected_on_a": {"n_fold": int(fb.sum()), "n_recommended_lower": int((rec & fb).sum()), "n_prescribed": int((on_b & fb).sum())},
                                "deployed_full_CAL": {"n_cal": int(cal.sum()), "n_prescribed_cal": int(on_dep[cal].sum()), "prescribed_share_cal": float(on_dep[cal].mean())},
                                "lambda_hat_selected_on_fold_a": fin(sel_a), "lambda_hat_selected_on_fold_b": fin(sel_b), "lambda_hat_deployed": fin(lam), "label": J["label"]}
    out["ensembles_agree"] = bool(per_eps02["ensembles_agree"]); out["consistency_with_verdict_json"] = "EXACT (asserted, both ensembles)"
    return out


def export(outcomes, verdict, tag, out_dir):
    cells, *_ = H18.load_design(); y = pd.read_csv(outcomes).set_index("cell_id").reindex(cells).yield_bu_ac.to_numpy(float)
    J = json.loads(Path(verdict).read_text(encoding="utf-8")); per = J["per_eps"] if "per_eps" in J and "0.2" in J["per_eps"] else J["sensitivity_5m_interior"]["per_eps"]
    if tag == "E1_5M" and "sensitivity_5m_interior" in J:
        per = J["sensitivity_5m_interior"]["per_eps"]
    res = counts(y, per["0.2"]); res.update({"tag": tag, "h18_out_sha256": sha(outcomes), "verdict_sha256": sha(verdict),
                                             "code_sha256": {f: sha(HERE / f) for f in ("v3_a12_h18_counts.py", "v3_a12_h18.py", "v3_a12_h18_cells.py")}})
    fp = Path(out_dir) / f"{'DRY_' if 'dryrun' in str(out_dir) else ''}H18_COUNTS_{tag}.json"; fp.write_text(json.dumps(res, indent=1), encoding="utf-8"); return fp, res


def _selftest():
    with X._Guard():
        f1, r1 = export(DRY / "DRY_H18_OUT_112.csv", DRY / "DRY_H18_VERDICT.json", "E1", DRY)
        f5, r5 = export(DRY / "DRY_H18_OUT_112_5M.csv", DRY / "DRY_H18_VERDICT_5M.json", "E1_5M", DRY)
        f5n, r5n = export(DRY / "DRY_H18_OUT_112_5M.csv", DRY / "DRY_H18_VERDICT.json", "E1_5M", DRY)      # nested (dry-run) format: same values
    strip = lambda r: {k: v for k, v in r.items() if k not in ("verdict_sha256", "code_sha256")}
    assert strip(r5) == strip(r5n), "5 m counts differ between verdict formats"
    for r in (r1, r5):
        for e in ("ensemble_1", "ensemble_2"):
            x = r[e]; assert x["fold_a_evaluated_with_lambda_selected_on_b"]["n_fold"] == 34 and x["fold_b_evaluated_with_lambda_selected_on_a"]["n_fold"] == 40
            assert 0 <= x["fold_a_evaluated_with_lambda_selected_on_b"]["n_prescribed"] <= x["fold_a_evaluated_with_lambda_selected_on_b"]["n_recommended_lower"] <= 34
    print("v3_a12_h18_counts self-test OK on DRY outputs (open-guard active): both ensembles; per-direction prescribed counts on folds 34 / 40; "
          "fold / deployed lambdas and prescribed_share_cal == verdict JSON EXACTLY; 5 m counts identical across the nested and top-level verdict formats")


def main():
    import argparse
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=("selftest", "run")); ap.add_argument("--go", action="store_true")
    ap.add_argument("--outcomes"); ap.add_argument("--verdict"); ap.add_argument("--tag", default="E1"); a = ap.parse_args()
    if a.mode == "selftest":
        return _selftest()
    assert a.go, "--go required"; txt = X.EXTLOG.read_text(encoding="utf-8") if X.EXTLOG.exists() else ""; assert f"GO {X.FY}" in txt, "no GO line"
    fp, res = export(a.outcomes, a.verdict, a.tag, P_DIR); print("written", fp, sha(fp))


if __name__ == "__main__":
    main()

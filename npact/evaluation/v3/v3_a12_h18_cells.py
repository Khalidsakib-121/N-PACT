"""R4 henrys 2018 PER-CELL EXPORT of the PRIMARY analysis, ENSEMBLE 1, eps 0.20 (Developer, before step 5). NEW module; the pinned
v3_a12_h18 (e3aa2a88) and v3_a12_h18_extract (4c4364d1) are IMPORTED unchanged and their functions are called: load_design, load_pool,
fit_predict(..., which=1) (deterministic: same inputs, same orders 0..63, random_state 0), v3_core.candidate_atoms / prescribe /
crc_fixedcount and v3_a12_h18.verdict_from, exactly as v3_a12_h18.analyse does for ensemble 1.
INPUT CONTRACT of the frozen secondary-reading runner (Developer; EXACT columns / keys):
  H18_CELLS_<tag>.csv (112 rows, H18_REGION_112 order): cell_id, role ("TRAIN" / "CAL"), fold ("a" / "b"; EMPTY for TRAIN), A (assigned atom,
  NATIVE units of the trial file, e.g. 17.8), d_hat (recommended atom, native), g (margin = q10(u, d_hat) - tau), tau, yield (NaN if
  missing), missing (True / False).
  H18_CELLS_<tag>_META.json, EXACTLY these keys: lambda_hat_selected_on_fold_a, lambda_hat_selected_on_fold_b, primary_label, primary_lo,
  primary_hi, primary_point, primary_ensembles_agree, h18_out_sha256. lambda values are numbers or "inf".
FOLD-NAME MAPPING (asserted): in v3_a12_h18.analyse, 'lambda_fold_a' = crc_fixedcount(..., fa, ...) = the lambda-hat SELECTED ON fold a
  (missing = failure), which is applied to EVALUATE fold b (on_b_eval = s >= la); likewise 'lambda_fold_b' = selected on b, evaluating a.
  So lambda_hat_selected_on_fold_a := JSON lambda_fold_a and lambda_hat_selected_on_fold_b := JSON lambda_fold_b. The assert recomputes
  the verdict with exactly that pairing ([fold a evaluated with lambda_b, fold b evaluated with lambda_a]) and requires hi / lo / literal
  lo / points / label to equal the verdict JSON exactly, so a swap fails loudly.
  primary_label / lo / hi / point = ENSEMBLE 1 at eps 0.20: its own label, lo = missing-as-SUCCESS, hi = missing-as-FAILURE, point =
  point_failure_imputed; primary_ensembles_agree = the verdict JSON's ensembles_agree.
Provenance (deployed lambda-hat, delta, candidate set, verdict / code shas) goes to a SEPARATE H18_CELLS_<tag>_PROVENANCE.json, so the META
  key set stays exactly the contract.
Modes:  derive5m --outcomes H18_OUT_112.csv --out H18_OUT_112_5M.csv   (column copy: yield_bu_ac := yield_5m_axis, missing / n_points
        from the 5 m columns; the input file v3_a12_h18 needs for the 5 m-interior sensitivity verdict)
        run --go --outcomes <OUT csv> --verdict <v3_a12_h18 JSON> --tag E1|E1_5M      (gated: --go AND 'GO henrys_2018' in the log)
        selftest   (DRY outputs only, open-guard active)"""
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


def cells_e1(y, ens1_json):
    import v3_core as K
    cells, A, Xh, tr, fo = H18.load_design(); Xp, yp = H18.load_pool(); y = np.asarray(y, float)
    miss = ~np.isfinite(y); train_ok = tr & ~miss; delta = 0.05 * float(np.median(y[train_ok]))
    cal = ~tr; fa, fb = cal & (fo == "a"), cal & (fo == "b"); n_fold = int(min(fa.sum(), fb.sum()))
    pi_atoms = np.array([H18.COUNTS[a] / 112 for a in H18.ATOMS]); rate_std = H18.ATOMS[A] / H18.ATOMS[H18.BASE]
    Q = H18.fit_predict(Xh, rate_std, y, train_ok, Xp, yp, 1)                         # ensemble 1, identical call to analyse
    cand, B, feas, clabel = K.candidate_atoms(pi_atoms, H18.BASE, EPS, n_fold)
    tau, d, s = K.prescribe(Q, H18.ATOMS / H18.ATOMS[H18.BASE], H18.BASE, delta, cand)
    y_fail = np.where(miss, -np.inf, y); sf = (y_fail < tau); ss = np.where(miss, False, y < tau)
    lam = K.crc_fixedcount(s, d, A, y_fail, tau, cal, None, H18.BASE, EPS)
    la = K.crc_fixedcount(s, d, A, y_fail, tau, fa, None, H18.BASE, EPS); lb = K.crc_fixedcount(s, d, A, y_fail, tau, fb, None, H18.BASE, EPS)
    sel_a, sel_b = la, lb                                               # SELECTED on fold a / fold b
    v = H18.verdict_from([(s >= sel_b) & (d != H18.BASE), (s >= sel_a) & (d != H18.BASE)], d, A, sf, ss, [fa, fb], EPS)   # [a eval by sel_b, b eval by sel_a]
    # CONSISTENCY with the verdict JSON (ensemble 1, eps 0.20): exact; the JSON's 'lambda_fold_a' is the lambda SELECTED ON fold a
    for k, mine in (("lambda_hat_deployed", fin(lam)), ("lambda_fold_a", fin(sel_a)), ("lambda_fold_b", fin(sel_b))):
        assert ens1_json[k] == mine, f"{k}: cells {mine} != verdict {ens1_json[k]}"
    for k in ("hi_missing_as_failure", "lo_missing_as_success", "lo_literal_failure_imputed", "point_failure_imputed", "point_success_imputed", "label"):
        assert ens1_json[k] == v[k], f"{k}: cells {v[k]} != verdict {ens1_json[k]} (fold pairing or recomputation mismatch)"
    if fin(sel_a) != fin(sel_b):                                        # a swapped pairing must NOT reproduce the verdict (when the lambdas differ)
        vs = H18.verdict_from([(s >= sel_a) & (d != H18.BASE), (s >= sel_b) & (d != H18.BASE)], d, A, sf, ss, [fa, fb], EPS)
        swap_differs = any(vs[k] != v[k] for k in ("hi_missing_as_failure", "lo_missing_as_success", "point_failure_imputed"))
    else:
        swap_differs = None
    T = pd.DataFrame({"cell_id": cells, "role": np.where(tr, "TRAIN", "CAL"), "fold": np.where(tr, "", fo), "A": H18.ATOMS[A],
                      "d_hat": H18.ATOMS[d], "g": s, "tau": tau, "yield": y, "missing": miss})
    meta = {"lambda_hat_selected_on_fold_a": fin(sel_a), "lambda_hat_selected_on_fold_b": fin(sel_b), "primary_label": v["label"],
            "primary_lo": v["lo_missing_as_success"], "primary_hi": v["hi_missing_as_failure"], "primary_point": v["point_failure_imputed"]}
    prov = {"eps": EPS, "ensemble": 1, "orders": "0..63 ('V4-perm')", "lambda_hat_deployed": fin(lam), "delta": delta, "candidate_set": clabel,
            "fold_mapping": "lambda_hat_selected_on_fold_a = JSON lambda_fold_a (selected on a, evaluates b); asserted via exact verdict reproduction",
            "swapped_pairing_changes_verdict": swap_differs, "consistency_with_verdict_json": "EXACT (asserted)"}
    return T, meta, prov


def derive5m(src, dst):
    O = pd.read_csv(src); D = pd.DataFrame({"cell_id": O.cell_id, "yield_bu_ac": O.yield_5m_axis, "missing": ~np.isfinite(O.yield_5m_axis.to_numpy(float)),
                                           "n_points": O.n_points_5m_axis}); D.to_csv(dst, index=False); return sha(dst)


def export(outcomes, verdict, tag, out_dir, sens=False):
    cells, *_ = H18.load_design(); O = pd.read_csv(outcomes).set_index("cell_id"); y = O.reindex(cells).yield_bu_ac.to_numpy(float)
    J = json.loads(Path(verdict).read_text(encoding="utf-8"))
    # the real step-5 sequence runs v3_a12_h18 separately on the derived 5 m file, so its per_eps is TOP-LEVEL; the dry-run JSON nests it
    per = J["sensitivity_5m_interior"]["per_eps"] if (sens and "sensitivity_5m_interior" in J) else J["per_eps"]
    T, meta, prov = cells_e1(y, per["0.2"]["ensembles"]["1"])
    meta["primary_ensembles_agree"] = bool(per["0.2"]["ensembles_agree"]); meta["h18_out_sha256"] = sha(outcomes)
    assert list(meta) == ["lambda_hat_selected_on_fold_a", "lambda_hat_selected_on_fold_b", "primary_label", "primary_lo", "primary_hi", "primary_point",
                          "primary_ensembles_agree", "h18_out_sha256"], list(meta)
    fc = Path(out_dir) / f"{'DRY_' if 'dryrun' in str(out_dir) else ''}H18_CELLS_{tag}.csv"; T.to_csv(fc, index=False, float_format=None)
    assert list(pd.read_csv(fc).columns) == ["cell_id", "role", "fold", "A", "d_hat", "g", "tau", "yield", "missing"]
    fm = fc.with_name(fc.stem + "_META.json"); fm.write_text(json.dumps(meta, indent=1), encoding="utf-8")
    prov.update({"outcomes_file": str(Path(outcomes).name), "verdict_file": str(Path(verdict).name), "verdict_sha256": sha(verdict), "cells_file": fc.name,
                 "cells_sha256": sha(fc), "meta_sha256": sha(fm), "code_sha256": {f: sha(HERE / f) for f in ("v3_a12_h18_cells.py", "v3_a12_h18.py", "v3_a12_h18_extract.py")}})
    fc.with_name(fc.stem + "_PROVENANCE.json").write_text(json.dumps(prov, indent=1, default=str), encoding="utf-8")
    return fc, fm, {**meta, "verdict_label": meta["primary_label"]}


def _mapping_toy():
    """fold-mapping discrimination on a hand-built toy where the two folds SELECT different lambdas: the correct pairing (a evaluated with
    the lambda selected on b, b evaluated with the lambda selected on a) and the swapped pairing must give different bounds."""
    import v3_core as K
    G = 400; idx = np.arange(G); d = np.ones(G, int); A = np.where(idx % 2 == 0, 1, 3); s = np.linspace(-2, 2, G)[np.random.default_rng(3).permutation(G)]
    fa = idx < 200; fb = ~fa; tau = np.zeros(G); y = np.ones(G)                       # y >= tau: success by default
    y[fa & (A == 1) & (s < 0.5)] = -1.0                                                # fold a: observed failures at low margins -> high lambda on a
    la = K.crc_fixedcount(s, d, A, y, tau, fa, None, 3, 0.2); lb = K.crc_fixedcount(s, d, A, y, tau, fb, None, 3, 0.2); assert la != lb, (la, lb)
    sh = y < tau; good = H18.verdict_from([(s >= lb) & (d != 3), (s >= la) & (d != 3)], d, A, sh, sh, [fa, fb], 0.2, rng_tag="map")
    bad = H18.verdict_from([(s >= la) & (d != 3), (s >= lb) & (d != 3)], d, A, sh, sh, [fa, fb], 0.2, rng_tag="map")
    assert any(good[k] != bad[k] for k in ("hi_missing_as_failure", "lo_missing_as_success", "point_failure_imputed")), "pairing not discriminated"
    return la, lb


def _selftest():
    la_t, lb_t = _mapping_toy()
    with X._Guard():
        out = DRY / "DRY_H18_OUT_112.csv"; ver = DRY / "DRY_H18_VERDICT.json"; assert out.exists() and ver.exists(), "run v3_a12_h18_dryrun first"
        fc, fm, meta = export(out, ver, "E1", DRY)
        T = pd.read_csv(fc, keep_default_na=False, na_values=["NaN", "nan", ""]); raw = pd.read_csv(fc, dtype=str, keep_default_na=False)
        assert len(T) == 112 and list(T.columns) == ["cell_id", "role", "fold", "A", "d_hat", "g", "tau", "yield", "missing"]
        assert (raw.role == "TRAIN").sum() == 38 and raw[raw.role == "CAL"].fold.isin(["a", "b"]).all() and (raw[raw.role == "TRAIN"].fold == "").all()
        assert set(raw.missing) <= {"True", "False"} and set(T.A.astype(float)) <= {0.0, 17.8, 42.9, 75.2, 88.2}
        M = json.loads(fm.read_text(encoding="utf-8")); assert list(M) == ["lambda_hat_selected_on_fold_a", "lambda_hat_selected_on_fold_b", "primary_label",
                                                                          "primary_lo", "primary_hi", "primary_point", "primary_ensembles_agree", "h18_out_sha256"]
        J = json.loads(ver.read_text(encoding="utf-8"))["per_eps"]["0.2"]["ensembles"]["1"]
        assert M["lambda_hat_selected_on_fold_a"] == J["lambda_fold_a"] and M["lambda_hat_selected_on_fold_b"] == J["lambda_fold_b"]
        assert M["primary_hi"] == J["hi_missing_as_failure"] and M["primary_lo"] == J["lo_missing_as_success"] and M["primary_point"] == J["point_failure_imputed"]
        o5 = DRY / "DRY_H18_OUT_112_5M.csv"; derive5m(out, o5)
        fc5, fm5, meta5 = export(o5, ver, "E1_5M", DRY, sens=True)
        # the REAL-sequence format: a separate verdict JSON for the 5 m file with per_eps at the top level
        J = json.loads(ver.read_text(encoding="utf-8")); v5 = DRY / "DRY_H18_VERDICT_5M.json"
        v5.write_text(json.dumps({"per_eps": J["sensitivity_5m_interior"]["per_eps"], "missing": J["sensitivity_5m_interior"]["missing"]}, default=str), encoding="utf-8")
        fc5b, _, meta5b = export(o5, v5, "E1_5M_realformat", DRY, sens=True)
        assert sha(fc5b) == sha(fc5), "5 m export differs between the nested and the top-level verdict formats"
    print("v3_a12_h18_cells self-test OK on DRY outputs (open-guard active): 112 rows, columns as specified, TRAIN 38 / CAL folds a, b; "
          "lambda_hat / fold lambdas and hi / lo / literal lo / points recomputed from the cells == DRY verdict JSON ensemble 1 EXACTLY, for the "
          "primary and the 5 m-interior sensitivity (labels %s / %s); exact META key set / CSV columns; fold mapping discriminated on a toy with "
          "distinct fold lambdas (%.3f vs %.3f): swapped pairing changes the bounds" % (meta["verdict_label"], meta5["verdict_label"], la_t, lb_t))


def main():
    import argparse
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=("selftest", "derive5m", "run")); ap.add_argument("--go", action="store_true")
    ap.add_argument("--outcomes"); ap.add_argument("--verdict"); ap.add_argument("--out"); ap.add_argument("--tag", default="E1"); a = ap.parse_args()
    if a.mode == "selftest":
        return _selftest()
    if a.mode == "derive5m":
        print("derived", a.out, derive5m(a.outcomes, a.out)); return
    assert a.go, "--go required"; txt = X.EXTLOG.read_text(encoding="utf-8") if X.EXTLOG.exists() else ""; assert f"GO {X.FY}" in txt, "no GO line"
    fc, fm, meta = export(a.outcomes, a.verdict, a.tag, P_DIR, sens=(a.tag == "E1_5M")); print("written", fc, meta["cells_sha256"], fm)


if __name__ == "__main__":
    main()

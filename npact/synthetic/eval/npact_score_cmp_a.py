r"""npact_score_cmp_a.py  VERSION a   (N-PACT V7 synthetic benchmark, Amendment 1 A1.2; EVALUATION agent)

Official scorer of the three fixed risk-control alternatives (INTERFACE_v2): joins DECISIONS_CMP.csv / FIELDS_CMP.csv with the
hidden potential yields and scores each method x eps with the SAME risk quantity and the SAME 2,000 re-draws as N-PACT
(INTERFACE_v1 sections 5-6: calibration cells ordered by design_cell_id; rng seeded by sha256(field_year + ":redraw:v1");
perm = rng.permutation(n_cal); assignment a[perm]; the trained model, d, tau, margin are fixed).

What is recomputed in EVERY re-draw, with the released functions (modules sha256-pinned, imported from --released):
  A' = a[perm], Y' = Y_i(A'_i) (potential yield at the re-drawn rate)                      -- the re-drawn calibration data
  h  = v3_core.ht_terms(d, tau, A', Y', pi, 4)            (pi = 0.2 everywhere)             -- IPW loss terms
  IPWCRC   lambda = v3_core.crc(margin, h, cal, B, eps)                                    (as v3_analysis.py l.167)
  IIDCRC   lambda = v3_comparators.p13_policy(F', ctx).choose(cal), F' = (A', Y', base 4), ctx = (d, margin, tau, feasible,
           eps): the released function rebuilds its complete-case set and unweighted losses from A', Y'  (l.225-231)
  LTTGREG  f, g = v3_core.ppi_terms(Q, d, tau, A', pi, 4); lambda = v3_core.ltt_ppi(margin, h, f, g, cal, eps)  (l.178);
           Q holds the model's (q10, q50, q90) at each cell's recommended rate (columns q10_d, q50_d, q90_d of DECISIONS_CMP;
           ppi_terms reads Q nowhere else); f does not change with the assignment, g does.
NOT recomputed per draw because it does not depend on the calibration assignment: the design-only candidate check
  cand, B, feasible, label = v3_core.candidate_atoms(pi = 0.2 x 5, 4, eps, n_fold), n_fold = the smaller evaluation fold of the
  calibration cells under the released identity hash (v3_a12_split._u('V4-fold', field_year, cell id) < 0.5). It is computed
  once per field and eps by the released function and asserted equal to the runner's value; when it fails, the released rule
  returns lambda = +inf for all three methods in every draw (R = 0, empty map), so no draw is evaluated for them.
The arrays passed to the released functions hold the calibration cells only (cal = all True on that subset).
Checks written to every row: lam_check_equal (threshold recomputed on the realized assignment == runner's lambda),
presc_check_equal (DECISIONS_CMP presc column == (d != 4) & (margin >= lambda) on all cells), npact_control_equal (N-PACT's
own R_cert_mc recomputed here with v3_core.crc_fixedcount on the same draws == the frozen SCORES.csv text: the draws are
the same ones).
Scores per field x method x eps (INTERFACE_v2): nonempty, share_cut_cal, n_saved_cal, R_realized, u_plus, R_cert_mc,
R_cert_mc_se (sd ddof 1 / sqrt(M)), share_draws_nonempty, mean_true_loss, share_true_loss_gt_delta, oracle_saved_cal, delta;
R = among calibration cells recommended a lower rate and not observed at it, the share prescribed by the method and with
Y_i(d_i) < tau_i (0 if there is no such cell). Extra columns: lam, the three checks, candidate_check_passed, n_presc_cal,
share_draws_R_gt_eps, R_draws_max, M.

Usage: python -I npact_score_cmp_a.py --decisions-cmp <csv> --fields-cmp <csv> --fields <frozen FIELDS.csv>
         --scores-npact <frozen SCORES.csv> --truth <csv> --manifest <json> --out <SCORES_CMP.csv> [--workers 1..6] [--M 2000]
Resumable: score_parts_cmp/SCMP_<field>.json next to --out (reused only for the same scorer / input shas and M).
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys  # noqa: E402

sys.dont_write_bytecode = True
import argparse  # noqa: E402
import csv  # noqa: E402
import hashlib  # noqa: E402
import io  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402
from types import SimpleNamespace  # noqa: E402

import numpy as np  # noqa: E402

VERSION = "a"
RATES = np.array([20.4, 40.0, 60.0, 80.0, 97.3]); BASE = 4; PI = 0.2
EPS = ((0.10, "e10"), (0.20, "e20"))
METHODS = ("IPWCRC", "IIDCRC", "LTTGREG")
RELEASED_DEFAULT = str(__import__("pathlib").Path(__file__).resolve().parents[2] / "evaluation" / "v3")   # [release] was an absolute path
PIN = {"v3_core.py": "4ef7c2b31679fc7a6e57461f535c0ebdd26b07669402c4f9d787cc87144f2653",   # [release 1.1.0] corrected module; archived original 8d22507c; its released copy npact/frozen/v3_core.py (08e6fe25) differs only in a redacted name
       "v3_analysis.py": "71cb093e3b6a31ae2091acadb2b349eda3112da9f161ae9601733913c4ae489d",
       "v3_comparators.py": "641760dfc513675cfc82efba304eb453536e5e3453a3ba9a4cb9ae0017fc4706",
       "v3_a12_split.py": "b8dfa2efb2c005ed6cc2a3e6b2e3b2ab54366c31c0369baf76b13ac46b9f6835"}
YCOLS = [f"Y_potential_rate_{k}_t_ha" for k in range(5)]
COLS = ["field_year", "scenario", "n", "n_cal", "method", "eps", "nonempty", "share_cut_cal", "n_saved_cal", "R_realized", "u_plus",
        "R_cert_mc", "R_cert_mc_se", "share_draws_nonempty", "mean_true_loss", "share_true_loss_gt_delta", "oracle_saved_cal", "delta",
        "lam", "lam_check_equal", "presc_check_equal", "npact_control_equal", "candidate_check_passed", "n_presc_cal",
        "share_draws_R_gt_eps", "R_draws_max", "M"]


def _sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def _f(x):
    return repr(float(x))


def _atomic_write(path, text):
    tmp = Path(str(path) + ".tmp")
    with open(tmp, "w", encoding="utf-8", newline="") as fh:
        fh.write(text)
    os.replace(tmp, path)


def _read(path):
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


_REL = None


def released(rel_dir):
    global _REL
    if _REL is None:
        rel = Path(rel_dir).resolve()
        for f, h in PIN.items():
            got = _sha(rel / f); assert got == h, f"released {f} sha256 {got} != pinned {h}"
        sys.path.insert(0, str(rel))
        import v3_core as K
        import v3_analysis as VA  # noqa: F401  (imported by v3_comparators)
        import v3_comparators as VC
        import v3_a12_split as SPL
        for m in (K, VA, VC, SPL):
            assert Path(m.__file__).resolve().parent == rel, m.__file__
        _REL = (K, VC, SPL)
    return _REL


def R_of(margin, rec, un, fail, lam):
    U = int(un.sum()); on = rec & (margin >= lam)
    return (float((un & on & fail).sum()) / U if U else 0.0), bool(on.any())


def score_field(task):
    rel_dir, fy, scen, T = task
    K, VC, SPL = released(rel_dir); M = T["M"]; t0 = time.perf_counter()
    calr = sorted((r for r in T["rows"] if r["split"] == "calibration"), key=lambda r: r["design_cell_id"]); nc = len(calr)
    assert nc == T["n_cal"] and len(T["rows"]) == T["n"], (fy, nc, len(T["rows"]))
    ids = [r["design_cell_id"] for r in calr]
    a = np.array([int(r["a_index"]) for r in calr]); d = np.array([int(r["d_index_cmp"]) for r in calr])
    tau = np.array([float(r["tau"]) for r in calr]); margin = np.array([float(r["margin_cmp"]) for r in calr])
    q3 = np.array([[float(r["q10_d"]), float(r["q50_d"]), float(r["q90_d"])] for r in calr])
    Ypo = np.array([T["truth"][c] for c in ids], float); assert Ypo.shape == (nc, 5) and np.isfinite(Ypo).all()
    rec = d != BASE; assert np.array_equal(np.isneginf(margin), ~rec)
    idx = np.arange(nc); sel = np.ones(nc, bool); pi = np.full((nc, 5), PI); delta = T["delta"]
    Qf = np.zeros((nc, 5, 3)); Qf[idx, d] = q3                                # ppi_terms reads Q only at [i, d_i]
    fail = rec & (Ypo[idx, d] < tau)
    fa = np.array([SPL._u("V4-fold", fy, c) < 0.5 for c in ids]); n_fold = int(min(fa.sum(), nc - fa.sum()))
    assert n_fold == T["n_fold"], (fy, n_fold, T["n_fold"])
    chk = {}
    for eps, tag in EPS:
        cand, B, feas, label = K.candidate_atoms(np.full(5, PI), BASE, eps, n_fold)
        assert cand.all() and B == T["B"][tag] and int(feas) == T["chk"][tag], (fy, eps, B, feas)
        chk[tag] = (bool(feas), float(B))

    def thresholds(A, Y):
        """the three released threshold calls on one (re-drawn) calibration assignment; {(method, tag): lambda}."""
        out = {}; h = K.ht_terms(d, tau, A, Y, pi, BASE); fg = None
        for eps, tag in EPS:
            feas, B = chk[tag]
            if not feas:
                out[("IPWCRC", tag)] = out[("IIDCRC", tag)] = out[("LTTGREG", tag)] = K.INF; continue
            out[("IPWCRC", tag)] = K.crc(margin, h, sel, B, eps)
            out[("IIDCRC", tag)] = VC.p13_policy(SimpleNamespace(A=A, Y=Y, base=BASE),
                                                 {"d": d, "s": margin, "tau": tau, "feasible": feas, "eps_prime": eps}).choose(sel)
            if fg is None:
                fg = K.ppi_terms(Qf, d, tau, A, pi, BASE)
            out[("LTTGREG", tag)] = K.ltt_ppi(margin, h, fg[0], fg[1], sel, eps)
        return out
    lam_re = thresholds(a, Ypo[idx, a])
    seed = int.from_bytes(hashlib.sha256((fy + ":redraw:v1").encode()).digest()[:8], "big")
    rng = np.random.default_rng(seed); perms = [rng.permutation(nc) for _ in range(M)]
    keys = [(m, tag) for m in METHODS for _, tag in EPS]; any_feas = any(chk[tag][0] for _, tag in EPS)
    Rm = {k: np.zeros(M) for k in keys}; ne = {k: 0 for k in keys}; Rc = {tag: np.zeros(M) for _, tag in EPS}
    for m, pm in enumerate(perms):
        am = a[pm]; Ym = Ypo[idx, am]; un = rec & (am != d)
        for eps, tag in EPS:                                                  # control: N-PACT's own rule on the same draws
            Rc[tag][m], _ = R_of(margin, rec, un, fail, K.crc_fixedcount(margin, d, am, Ym, tau, sel, None, BASE, eps))
        if any_feas:
            L = thresholds(am, Ym)
            for k in keys:
                Rm[k][m], o = R_of(margin, rec, un, fail, L[k]); ne[k] += int(o)
    un0 = rec & (a != d); U0 = int(un0.sum()); loss = Ypo[:, BASE] - Ypo[idx, d]
    okr = Ypo >= (Ypo[:, BASE] - delta)[:, None]; oracle = float((RATES[BASE] - RATES[okr.argmax(1)]).mean())
    rows = []
    for mth in METHODS:
        for eps, tag in EPS:
            k = (mth, tag); lam = float(T["lam"][k]); on = rec & (margin >= lam); R0, _ = R_of(margin, rec, un0, fail, lam)
            presc_eq = int(all(int(r[f"presc_{mth}_{tag}"]) == int((int(r["d_index_cmp"]) != BASE) and (float(r["margin_cmp"]) >= lam)) for r in T["rows"]))
            rows.append({"field_year": fy, "scenario": scen, "n": T["n"], "n_cal": nc, "method": mth, "eps": _f(eps), "nonempty": int(on.any()),
                         "share_cut_cal": _f(on.mean()), "n_saved_cal": _f(np.where(on, RATES[BASE] - RATES[d], 0.0).mean()),
                         "R_realized": _f(R0), "u_plus": U0, "R_cert_mc": _f(Rm[k].mean()), "R_cert_mc_se": _f(Rm[k].std(ddof=1) / math.sqrt(M)),
                         "share_draws_nonempty": _f(ne[k] / M), "mean_true_loss": _f(loss[on].mean()) if on.any() else "nan",
                         "share_true_loss_gt_delta": _f((loss[on] > delta).mean()) if on.any() else "nan",
                         "oracle_saved_cal": _f(oracle), "delta": _f(delta), "lam": _f(lam), "lam_check_equal": int(lam_re[k] == lam),
                         "presc_check_equal": presc_eq, "npact_control_equal": int(_f(Rc[tag].mean()) == T["npact_rcert"][tag]),
                         "candidate_check_passed": int(chk[tag][0]), "n_presc_cal": int(on.sum()),
                         "share_draws_R_gt_eps": _f((Rm[k] > eps).mean()), "R_draws_max": _f(Rm[k].max()), "M": M})
            assert rows[-1]["n_presc_cal"] == T["n_presc"][k], (fy, k)
    return fy, rows, round(time.perf_counter() - t0, 1)


def do_field(task):
    fy, rows, t = score_field(task[:4]); pp, prov = task[4], task[5]
    _atomic_write(pp, json.dumps({"prov": prov, "rows": rows, "t_s": t}, indent=1))
    return fy, rows, t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--decisions-cmp", required=True); ap.add_argument("--fields-cmp", required=True); ap.add_argument("--fields", required=True)
    ap.add_argument("--scores-npact", required=True); ap.add_argument("--truth", required=True); ap.add_argument("--manifest", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--M", type=int, default=2000); ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--released", default=RELEASED_DEFAULT); a = ap.parse_args(); t0 = time.time()
    assert 1 <= a.workers <= 6
    root = Path(__file__).resolve().parents[1]; out = Path(a.out).resolve()
    # [release] the original restriction of --out to the benchmark work folders is lifted
    released(a.released)
    prov = {"scorer_sha256": _sha(__file__), "decisions_cmp_sha256": _sha(a.decisions_cmp), "fields_cmp_sha256": _sha(a.fields_cmp),
            "fields_sha256": _sha(a.fields), "scores_npact_sha256": _sha(a.scores_npact), "truth_sha256": _sha(a.truth),
            "manifest_sha256": _sha(a.manifest), "released_sha256": PIN, "M": a.M}
    F = _read(a.fields); order = [r["field_year"] for r in F]; fld = {r["field_year"]: r for r in F}
    dec = {}
    for r in _read(a.decisions_cmp):
        dec.setdefault(r["field_year"], []).append(r)
    order = [fy for fy in order if fy in dec]                                 # a field subset is allowed (smoke test)
    fc = {}
    for r in _read(a.fields_cmp):
        fc.setdefault(r["field_year"], []).append(r)
    assert set(fc) == set(dec)
    sn = {}
    for r in _read(a.scores_npact):
        sn.setdefault(r["field_year"], {})["e10" if float(r["eps"]) == 0.1 else "e20"] = r["R_cert_mc"]
    man = json.loads(Path(a.manifest).read_text(encoding="utf-8"))["primary"]; scen = {m["field_year"]: m["scenario_label"] for m in man}
    truth = {fy: {} for fy in order}
    with open(a.truth, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["field_year"] in truth:
                truth[r["field_year"]][r["design_cell_id"]] = [float(r[c]) for c in YCOLS]
    tagof = {"0.1": "e10", "0.2": "e20"}
    parts = out.parent / "score_parts_cmp"; parts.mkdir(parents=True, exist_ok=True); res = {}; tasks = []
    for fy in order:
        pp = parts / f"SCMP_{fy}.json"
        if pp.is_file():
            try:
                j = json.loads(pp.read_text(encoding="utf-8"))
                if j.get("prov") == prov:
                    res[fy] = (j["rows"], j.get("t_s")); continue
            except ValueError:
                pass
        rr = fc[fy]; assert len(rr) == 6 and len({r["n_fold"] for r in rr}) == 1, (fy, len(rr))
        T = {"rows": dec[fy], "truth": {c: truth[fy][c] for c in (r["design_cell_id"] for r in dec[fy]) if c in truth[fy]},
             "n": int(fld[fy]["n"]), "n_cal": int(fld[fy]["n_cal"]), "delta": float(fld[fy]["delta"]), "M": a.M,
             "lam": {(r["method"], tagof[r["eps"]]): r["lam"] for r in rr}, "n_presc": {(r["method"], tagof[r["eps"]]): int(r["n_presc_cal"]) for r in rr},
             "chk": {tagof[r["eps"]]: int(r["candidate_check_passed"]) for r in rr}, "B": {tagof[r["eps"]]: float(r["B_ipw"]) for r in rr},
             "n_fold": int(rr[0]["n_fold"]), "npact_rcert": sn[fy]}
        assert len(T["truth"]) == T["n"], f"{fy}: truth table lacks cells"
        tasks.append((a.released, fy, scen[fy], T, str(pp), prov))
    tasks.sort(key=lambda t: -t[3]["n"])                                      # large fields first
    print(f"fields {len(order)} (parts reused {len(res)}, to score {len(tasks)}); workers {a.workers}; M {a.M}", flush=True)
    if a.workers <= 1 or len(tasks) <= 1:
        it = map(do_field, tasks); pool = None
    else:
        import multiprocessing as mp
        pool = mp.get_context("spawn").Pool(min(a.workers, len(tasks))); it = pool.imap_unordered(do_field, tasks, chunksize=1)
    for k, (fy, rows, t) in enumerate(it, 1):
        res[fy] = (rows, t)
        print(f"{k}/{len(tasks)} {fy} {scen[fy]} n {rows[0]['n']} cal {rows[0]['n_cal']} " + " ".join(
            f"[{r['method']} {float(r['eps']):.2f} presc {r['n_presc_cal']} Rcert {float(r['R_cert_mc']):.4f} se {float(r['R_cert_mc_se']):.4f}]" for r in rows)
            + f" t {t}s", flush=True)
    if pool is not None:
        pool.close(); pool.join()
    allrows = [r for fy in order for r in res[fy][0]]
    buf = io.StringIO(); w = csv.writer(buf, lineterminator="\n"); w.writerow(COLS); w.writerows([[r[c] for c in COLS] for r in allrows])
    _atomic_write(out, buf.getvalue())

    def z(r):
        se = float(r["R_cert_mc_se"]); dlt = float(r["R_cert_mc"]) - float(r["eps"])
        return dlt / se if se > 0 else (math.inf if dlt > 0 else -math.inf)
    viol = [{"field_year": r["field_year"], "scenario": r["scenario"], "n": r["n"], "method": r["method"], "eps": r["eps"],
             "R_cert_mc": r["R_cert_mc"], "R_cert_mc_se": r["R_cert_mc_se"], "z": _f(z(r))} for r in allrows if z(r) > 3]
    meta = {"scorer": Path(__file__).name, "version": VERSION, "finished_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_s": round(time.time() - t0, 1), "workers": a.workers, "prov": prov, "n_rows": len(allrows), "se_convention": "sd(ddof=1)/sqrt(M)",
            "t_field_s_sum": round(sum(v[1] or 0 for v in res.values()), 1),
            "all_lam_check_equal": all(r["lam_check_equal"] == 1 for r in allrows), "all_presc_check_equal": all(r["presc_check_equal"] == 1 for r in allrows),
            "all_npact_control_equal": all(r["npact_control_equal"] == 1 for r in allrows),
            "by_method": {m: {tag: {"rows": sum(1 for r in allrows if r["method"] == m and float(r["eps"]) == e),
                                    "nonempty": sum(r["nonempty"] for r in allrows if r["method"] == m and float(r["eps"]) == e),
                                    "above_eps": sum(1 for r in allrows if r["method"] == m and float(r["eps"]) == e and float(r["R_cert_mc"]) > e),
                                    "above_eps_by_3se": sum(1 for r in allrows if r["method"] == m and float(r["eps"]) == e and z(r) > 3),
                                    "max_R_cert_mc": _f(max(float(r["R_cert_mc"]) for r in allrows if r["method"] == m and float(r["eps"]) == e))}
                              for e, tag in EPS} for m in METHODS},
            "rows_above_eps_by_3se": viol, "SCORES_CMP_sha256": _sha(out)}
    _atomic_write(out.parent / "SCORE_CMP_META.json", json.dumps(meta, indent=1))
    print(f"DONE rows {len(allrows)} wall {meta['wall_s']}s; lam_check all equal {meta['all_lam_check_equal']}; presc check {meta['all_presc_check_equal']}; "
          f"N-PACT control equal to frozen SCORES {meta['all_npact_control_equal']}; rows above eps by more than 3 s.e.: {len(viol)}")
    print(json.dumps(meta["by_method"])); print("SCORES_CMP.csv", meta["SCORES_CMP_sha256"])


if __name__ == "__main__":
    main()
# [N-PACT code release] edited only where marked [release]: absolute paths replaced by repository-relative ones.

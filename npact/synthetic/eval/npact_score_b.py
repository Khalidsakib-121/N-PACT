r"""npact_score_a.py  VERSION a   (N-PACT V7 synthetic validation; EVALUATION agent)  --  the OFFICIAL scorer

Joins the runner's DECISIONS.csv / FIELDS.csv with the hidden potential yields (truth table) and computes every quantity of
protocol/INTERFACE_v1.md section 5, with the re-draw of the calibration assignment of section 6 (M = 2000).
This is the ONLY program of the evaluation that opens the truth table; nothing it computes flows back to the runner.

lambda-hat in every re-draw (and in the check on the realized assignment) is computed by the RELEASED function
v3_core.crc_fixedcount (module sha256-pinned, imported from --released via sys.path; never copied or edited), called with the
released default grid, one stratum (strata=None), base = 4, on the calibration cells only (sel = all True on that subset),
with Y = the potential yield of each cell at its (re-drawn) assigned rate. A literal, independently written version of
rule (3) is evaluated next to it on the realized assignment and on every draw; mismatches are counted (expected: 0).

Per field and eps (definitions: INTERFACE_v1 section 5; C = calibration cells by the METHOD's split in DECISIONS.csv):
  lam                 the runner's lambda-hat;  lam_check_equal = 1 iff crc_fixedcount on the realized assignment returns
                      exactly the same value (both +inf, or the same float)
  nonempty            1 iff at least one calibration cell is prescribed (d != 4 and margin >= lam)
  share_cut_cal       share of calibration cells prescribed;  n_saved_cal = mean over ALL calibration cells of
                      (97.3 - prescribed rate), kg N/ha (deferred cells contribute 0)
  u_plus, R_realized  realized assignment: u+ = #{i in C: d_i != 4, A_i != d_i};
                      R = #{those with margin_i >= lam and fail_i = 1} / u+  (0 if u+ = 0); fail_i = 1{Y_i(d_i) < tau_i}
  R_cert_mc           mean over the M re-draws of R (lambda-hat recomputed in each draw; the model is NOT refitted);
                      R_cert_mc_se = sd (ddof = 1) / sqrt(M); share_draws_nonempty = share of draws with a non-empty map
  mean_true_loss      among prescribed calibration cells, mean of Y_i(4) - Y_i(d_i) (t/ha); share_true_loss_gt_delta = share
                      of them with Y_i(4) - Y_i(d_i) > delta (both 'nan' when no calibration cell is prescribed)
  shortfall_at_std_cal  share of calibration cells with Y_i(4) < tau_i
  oracle_saved_cal    mean over calibration cells of 97.3 - (lowest rate a with Y_i(a) >= Y_i(4) - delta)
  n_recommended_cal, n_rec_d0..3   calibration cells with d != 4, and their counts by recommended rate index
Extra diagnostic columns (not in the interface; used by the pilot summary): lam_check, n_presc_cal, presc_check_equal
(DECISIONS presc_* column = rule on all cells), k_d0..3 / u_d0..3 (realized group counts), feas_term =
sum_d (u_d/u+)/(k_d+1) (the necessary condition of the paper: prescription is possible only if feas_term <= eps),
min_bound (rule-(3) left-hand side at the largest finite margin = its minimum over Lambda), share_fail_recommended_cal
(share of recommended calibration cells with fail_i = 1), rule3_indep_mismatch (draws + realized where the literal rule
disagrees with the released function), M, y_obs_check_maxabs (max |Y_i(A_i) - observed yield| if --observed is given),
and the spread of R over the re-draws: share_draws_R_ge_realized (share of draws with R >= R_realized: where the realized
assignment sits in its own randomization distribution), R_draws_p95, R_draws_max, share_draws_R_gt_eps.
(Edit history: the four re-draw spread columns were added after the first pilot scoring; no other column changed.)

Re-draw (section 6): calibration cells ordered by design_cell_id (ascending string order), a = realized a_index;
rng = numpy.random.default_rng(int.from_bytes(sha256(field_year + ":redraw:v1").digest()[:8], "big")); for m = 1..M:
perm = rng.permutation(n_cal), assignment a[perm]. The same M draws serve both eps values.

Usage: python -I npact_score_a.py --decisions <DECISIONS.csv> --fields <FIELDS.csv> --truth <EVALUATOR_ONLY...csv>
                                  --manifest <design_manifest.json> --out <SCORES.csv> [--observed <observed.csv>] [--M 2000]
Resumable: one part file per field under <out dir>/score_parts (reused only for the same scorer / input shas and M).
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys  # noqa: E402

sys.dont_write_bytecode = True                 # the released folder is READ-ONLY: no __pycache__ may appear there
import argparse  # noqa: E402
import csv  # noqa: E402
import hashlib  # noqa: E402
import io  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

VERSION = "a"
RATES = np.array([20.4, 40.0, 60.0, 80.0, 97.3]); BASE = 4
EPS = ((0.10, "e10"), (0.20, "e20"))
RELEASED_DEFAULT = str(__import__("pathlib").Path(__file__).resolve().parents[2] / "evaluation" / "v3")   # [release] was an absolute path
PIN_CORE = "4ef7c2b31679fc7a6e57461f535c0ebdd26b07669402c4f9d787cc87144f2653"      # v3_core.py; [release 1.1.0] corrected module; archived original 8d22507c; its released copy npact/frozen/v3_core.py (08e6fe25) differs only in a redacted name
YCOLS = [f"Y_potential_rate_{k}_t_ha" for k in range(5)]
COLS = ["field_year", "scenario", "n", "n_cal", "eps", "lam", "lam_check_equal", "nonempty", "share_cut_cal", "n_saved_cal",
        "R_realized", "u_plus", "R_cert_mc", "R_cert_mc_se", "share_draws_nonempty", "mean_true_loss", "share_true_loss_gt_delta",
        "shortfall_at_std_cal", "oracle_saved_cal", "delta", "n_recommended_cal", "n_rec_d0", "n_rec_d1", "n_rec_d2", "n_rec_d3",
        "lam_check", "n_presc_cal", "presc_check_equal", "k_d0", "k_d1", "k_d2", "k_d3", "u_d0", "u_d1", "u_d2", "u_d3",
        "feas_term", "min_bound", "share_fail_recommended_cal", "rule3_indep_mismatch", "M", "y_obs_check_maxabs",
        "share_draws_R_ge_realized", "R_draws_p95", "R_draws_max", "share_draws_R_gt_eps"]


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


def load_core(rel_dir):
    rel = Path(rel_dir).resolve(); got = _sha(rel / "v3_core.py")
    assert got == PIN_CORE, f"released v3_core.py sha256 {got} != pinned {PIN_CORE}"
    sys.path.insert(0, str(rel))
    import v3_core as K
    assert Path(K.__file__).resolve() == rel / "v3_core.py", K.__file__
    return K


def rule3_indep(margin, d, a, fail, eps):
    """INTERFACE_v1 section 5, rule (3), written from the text (direct comparisons; no shared code with the release)."""
    rec = d != BASE; groups = []; U = 0
    for dd in range(BASE):
        D = rec & (d == dd)
        if not D.any():
            continue
        O = D & (a == dd); k = int(O.sum()); u = int(D.sum()) - k; U += u
        groups.append((k, u, margin[O & fail]))
    if U == 0:
        return math.inf
    Lam = np.unique(margin[rec & np.isfinite(margin)]); lhs = np.zeros(len(Lam))
    for k, u, fm in groups:
        nf = (fm[:, None] >= Lam[None, :]).sum(0) if len(fm) else np.zeros(len(Lam))
        lhs += (u / U) * (nf + 1) / (k + 1)
    ok = lhs <= eps + 1e-12
    return float(Lam[np.argmax(ok)]) if ok.any() else math.inf


def R_of(margin, d, a, fail, lam):
    un = (d != BASE) & (a != d); U = int(un.sum())
    return (float((un & (margin >= lam) & fail).sum()) / U if U else 0.0), U


def score_field(K, fy, dec, fld, truth, scenario, M, yobs):
    n = len(dec); assert n == int(fld["n"]), (fy, n, fld["n"])
    assert len({r["design_cell_id"] for r in dec}) == n, f"{fy}: duplicate cells in DECISIONS"
    calr = sorted((r for r in dec if r["split"] == "calibration"), key=lambda r: r["design_cell_id"])   # ascending string order
    assert all(r["split"] in ("training", "calibration") for r in dec)
    nc = len(calr); assert nc == int(fld["n_cal"]) and n - nc == int(fld["n_train"]), (fy, nc, fld["n_cal"])
    ids = [r["design_cell_id"] for r in calr]
    a = np.array([int(r["a_index"]) for r in calr]); d = np.array([int(r["d_index"]) for r in calr])
    tau = np.array([float(r["tau"]) for r in calr]); margin = np.array([float(r["margin"]) for r in calr])
    Ypo = np.array([truth[(fy, c)] for c in ids], float); assert Ypo.shape == (nc, 5) and np.isfinite(Ypo).all()
    assert ((a >= 0) & (a <= 4) & (d >= 0) & (d <= 4)).all() and np.isfinite(tau).all()
    rec = d != BASE; assert np.array_equal(np.isneginf(margin), ~rec) and np.isfinite(margin[rec]).all(), f"{fy}: margin / d_index"
    idx = np.arange(nc); delta = float(fld["delta"]); sel = np.ones(nc, bool)
    fail = rec & (Ypo[idx, d] < tau)                                   # fail_i = 1{Y_i(d_i) < tau_i}, d_i != 4
    ychk = float("nan")
    if yobs is not None:
        ychk = float(np.max(np.abs(Ypo[idx, a] - np.array([yobs[(fy, c)][1] for c in ids]))))
        assert all(yobs[(fy, c)][0] == RATES[a[i]] for i, c in enumerate(ids)), f"{fy}: a_index != observed assigned rate"
    # truth-side context (eps-free)
    short_std = float((Ypo[:, BASE] < tau).mean())
    okr = Ypo >= (Ypo[:, BASE] - delta)[:, None]; assert okr[:, BASE].all()
    oracle = float((RATES[BASE] - RATES[okr.argmax(1)]).mean())
    loss = Ypo[:, BASE] - Ypo[idx, d]
    nrec = [int((d == k).sum()) for k in range(4)]
    kd = [int(((d == k) & (a == k)).sum()) for k in range(4)]; ud = [nrec[k] - kd[k] for k in range(4)]; U0 = sum(ud)
    feas = sum((ud[k] / U0) / (kd[k] + 1) for k in range(4) if nrec[k]) if U0 else float("nan")
    if U0:
        mx = float(margin[rec].max())
        minb = sum((ud[k] / U0) * (int(((d == k) & (a == k) & fail & (margin >= mx)).sum()) + 1) / (kd[k] + 1) for k in range(4) if nrec[k])
    else:
        minb = float("nan")
    # the M re-draws (section 6); the same draws for both eps
    seed = int.from_bytes(hashlib.sha256((fy + ":redraw:v1").encode()).digest()[:8], "big")
    rng = np.random.default_rng(seed); perms = [rng.permutation(nc) for _ in range(M)]
    rows = []
    for eps, tag in EPS:
        lam_txt = {r["lam_" + tag] for r in dec}; assert len(lam_txt) == 1 and lam_txt == {fld["lam_" + tag]}, f"{fy}: lam_{tag} not constant"
        lam = float(fld["lam_" + tag])
        on_all = [(int(r["d_index"]) != BASE) and (float(r["margin"]) >= lam) for r in dec]
        presc_eq = int(all(int(r["presc_" + tag]) == int(o) for r, o in zip(dec, on_all)))
        lam_chk = K.crc_fixedcount(margin, d, a, Ypo[idx, a], tau, sel, None, BASE, eps)
        mism = int(rule3_indep(margin, d, a, fail, eps) != lam_chk)
        on = rec & (margin >= lam); R_real, U = R_of(margin, d, a, fail, lam); assert U == U0
        Rm = np.zeros(M); ne = 0
        for m, pm in enumerate(perms):
            am = a[pm]
            lm = K.crc_fixedcount(margin, d, am, Ypo[idx, am], tau, sel, None, BASE, eps)       # RELEASED rule, re-drawn assignment
            mism += int(rule3_indep(margin, d, am, fail, eps) != lm)
            Rm[m], _ = R_of(margin, d, am, fail, lm); ne += int((rec & (margin >= lm)).any())
        row = {"field_year": fy, "scenario": scenario, "n": n, "n_cal": nc, "eps": _f(eps), "lam": _f(lam),
               "lam_check_equal": int(lam_chk == lam), "nonempty": int(on.any()), "share_cut_cal": _f(on.mean()),
               "n_saved_cal": _f(np.where(on, RATES[BASE] - RATES[d], 0.0).mean()), "R_realized": _f(R_real), "u_plus": U,
               "R_cert_mc": _f(Rm.mean()), "R_cert_mc_se": _f(Rm.std(ddof=1) / math.sqrt(M)), "share_draws_nonempty": _f(ne / M),
               "mean_true_loss": _f(loss[on].mean()) if on.any() else "nan",
               "share_true_loss_gt_delta": _f((loss[on] > delta).mean()) if on.any() else "nan",
               "shortfall_at_std_cal": _f(short_std), "oracle_saved_cal": _f(oracle), "delta": _f(delta),
               "n_recommended_cal": int(rec.sum()), **{f"n_rec_d{k}": nrec[k] for k in range(4)},
               "lam_check": _f(lam_chk), "n_presc_cal": int(on.sum()), "presc_check_equal": presc_eq,
               **{f"k_d{k}": kd[k] for k in range(4)}, **{f"u_d{k}": ud[k] for k in range(4)},
               "feas_term": _f(feas), "min_bound": _f(minb),
               "share_fail_recommended_cal": _f(fail[rec].mean()) if rec.any() else "nan",
               "rule3_indep_mismatch": mism, "M": M, "y_obs_check_maxabs": _f(ychk),
               "share_draws_R_ge_realized": _f((Rm >= R_real).mean()), "R_draws_p95": _f(np.quantile(Rm, 0.95)),
               "R_draws_max": _f(Rm.max()), "share_draws_R_gt_eps": _f((Rm > eps).mean())}
        assert int(fld["n_recommended_cal"]) == row["n_recommended_cal"], f"{fy}: n_recommended_cal"
        rows.append(row)
    return rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--decisions", required=True); ap.add_argument("--fields", required=True); ap.add_argument("--truth", required=True)
    ap.add_argument("--manifest", required=True); ap.add_argument("--out", required=True); ap.add_argument("--observed", default=None)
    ap.add_argument("--M", type=int, default=2000); ap.add_argument("--released", default=RELEASED_DEFAULT)
    a = ap.parse_args(); t0 = time.time()
    root = Path(__file__).resolve().parents[1]; out = Path(a.out).resolve()
    # [release] the original restriction of --out to the benchmark work folders is lifted
    K = load_core(a.released)
    prov = {"scorer_sha256": _sha(__file__), "decisions_sha256": _sha(a.decisions), "fields_sha256": _sha(a.fields),
            "truth_sha256": _sha(a.truth), "manifest_sha256": _sha(a.manifest), "v3_core_sha256": PIN_CORE, "M": a.M,
            "observed_sha256": _sha(a.observed) if a.observed else None}
    F = _read(a.fields); order = [r["field_year"] for r in F]; fld = {r["field_year"]: r for r in F}; assert len(fld) == len(F)
    dec = {}
    for r in _read(a.decisions):
        dec.setdefault(r["field_year"], []).append(r)
    assert set(dec) == set(fld), "DECISIONS and FIELDS list different fields"
    man = json.loads(Path(a.manifest).read_text(encoding="utf-8"))["primary"]
    scen = {m["field_year"]: m["scenario_label"] for m in man}; nman = {m["field_year"]: int(m["n"]) for m in man}
    assert all(fy in scen and nman[fy] == int(fld[fy]["n"]) for fy in order), "manifest / FIELDS mismatch"
    truth = {}
    with open(a.truth, newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["field_year"] in fld:
                key = (r["field_year"], r["design_cell_id"]); assert key not in truth, key
                truth[key] = [float(r[c]) for c in YCOLS]
    assert all((fy, r["design_cell_id"]) in truth for fy in order for r in dec[fy]), "truth table lacks a decision cell"
    yobs = None
    if a.observed:
        yobs = {(r["field_year"], r["design_cell_id"]): (float(r["assigned_n_kg_ha"]), float(r["observed_yield_t_ha"]))
                for r in _read(a.observed) if r["field_year"] in fld}
    parts = out.parent / "score_parts"; parts.mkdir(parents=True, exist_ok=True); allrows = []
    for k, fy in enumerate(order, 1):
        pp = parts / f"SCORE_{fy}.json"; rows = None
        if pp.is_file():
            try:
                j = json.loads(pp.read_text(encoding="utf-8")); rows = j["rows"] if j.get("prov") == prov else None
            except ValueError:
                rows = None
        t1 = time.time(); reused = rows is not None
        if rows is None:
            rows = score_field(K, fy, dec[fy], fld[fy], truth, scen[fy], a.M, yobs)
            _atomic_write(pp, json.dumps({"prov": prov, "rows": rows}, indent=1))
        allrows += rows
        print(f"{k}/{len(order)} {fy} {scen[fy]} n {rows[0]['n']} cal {rows[0]['n_cal']} " + " ".join(
            f"[eps {float(r['eps']):.2f} lam_eq {r['lam_check_equal']} presc {r['n_presc_cal']} R {float(r['R_realized']):.4f} "
            f"Rcert {float(r['R_cert_mc']):.4f} se {float(r['R_cert_mc_se']):.4f}]" for r in rows)
            + (" (part reused)" if reused else f" t {time.time() - t1:.1f}s"), flush=True)
    buf = io.StringIO(); w = csv.writer(buf, lineterminator="\n"); w.writerow(COLS)
    w.writerows([[r[c] for c in COLS] for r in allrows]); _atomic_write(out, buf.getvalue())
    z = [(float(r["R_cert_mc"]) - float(r["eps"])) / float(r["R_cert_mc_se"]) if float(r["R_cert_mc_se"]) > 0 else
         (math.inf if float(r["R_cert_mc"]) > float(r["eps"]) else -math.inf) for r in allrows]
    meta = {"scorer": Path(__file__).name, "version": VERSION, "finished_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_s": round(time.time() - t0, 1), "prov": prov, "n_rows": len(allrows), "numpy": np.__version__,
            "python": sys.version.split()[0], "se_convention": "sd(ddof=1)/sqrt(M)",
            "all_lam_check_equal": all(r["lam_check_equal"] == 1 for r in allrows),
            "all_presc_check_equal": all(r["presc_check_equal"] == 1 for r in allrows),
            "rule3_indep_mismatch_total": int(sum(r["rule3_indep_mismatch"] for r in allrows)),
            "max_y_obs_check_maxabs": max((float(r["y_obs_check_maxabs"]) for r in allrows), default=float("nan")) if a.observed else None,
            "n_rows_R_cert_mc_above_eps": int(sum(float(r["R_cert_mc"]) > float(r["eps"]) for r in allrows)),
            "n_rows_R_cert_mc_above_eps_by_3se": int(sum(v > 3 for v in z)), "max_z_R_cert_mc_vs_eps": _f(max(z)),
            "SCORES_sha256": _sha(out)}
    _atomic_write(out.parent / "SCORE_META.json", json.dumps(meta, indent=1))
    print(f"DONE rows {len(allrows)} wall {meta['wall_s']}s; lam_check all equal {meta['all_lam_check_equal']}; presc check "
          f"{meta['all_presc_check_equal']}; literal-rule mismatches {meta['rule3_indep_mismatch_total']}; max |Y(A) - Y_obs| "
          f"{meta['max_y_obs_check_maxabs']}; rows with R_cert_mc > eps {meta['n_rows_R_cert_mc_above_eps']}, by more than 3 s.e. "
          f"{meta['n_rows_R_cert_mc_above_eps_by_3se']}; max z {max(z):.2f}")
    print("SCORES.csv", meta["SCORES_sha256"])


if __name__ == "__main__":
    main()
# VERSION b: derived from npact_score_a.py (0804d4b6) by tools/make_eval_b.py; 1 asserted replacement(s); see that tool's docstring.
# [N-PACT code release] edited only where marked [release]: absolute paths replaced by repository-relative ones.

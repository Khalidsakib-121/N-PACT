"""R4 / A12 CONFIRMATORY RUNNER (prepared before the A12 freeze; NOT run on confirmatory seeds before the freeze row).
Writes RAW rows only (endpoints are computed by the A12 summariser). Every R4 rule is injected by in-memory wrappers; no frozen
module is edited:
  generator   v1.2b (shared/fixtures/v3_generator/v3gen_v12b.py), Config12 from CONFIG_GRID (72372dcc) entries + per-geometry
              proxy parameters from the calibration JSON (--calib; A-field) and (--calib-b; B geometries); n_S = n_P = 1 set and
              ASSERTED for every config (R4_RUNNER_REQUIREMENTS 1).
  seeds       V4 reps = --reps (REQUIRED; A12 fixes the range; must be disjoint from 0-499 unless --dev); worlds are keyed by v1.2b
              streams (GEN_VERSION '1.2b').
  split       DEV-R4-16 cell-identity hash: TRAIN iff u('V4-split', '<truth_key>|<rep>', cluster id) < train_frac; evaluation folds by
              'V4-fold' on the same key (wrapper around v3_core.eval_folds).
  learner     DEV-R4-4b / DEV-R4-7: order-symmetrised HGB, P = --P (16 for simulations), seed 'V4-perm', raw predictions averaged then
              sorted + monotone envelope (v3_a12_symm.SymQM), installed as v3_analysis.fit, so CertiN and every comparator that
              consumes the quantile predictions use the SAME model; comparators with their own models keep theirs.
  endpoints   per policy and eps: truth via v3_sim_driver.truth_rows (fail_unobs, risk_cal, risk_cal_deploy, n_saved_cal, shares),
              PLUS n_saved_cert (v3_a12_endpoints, DEV-R4-14/15) for every policy.
Hypotheses:
  H1  arm TPS, all K0 / K10 configs of the 6 H1 geometries (4 A-field + B:6D7C + B:B0CF) x D1-D5; comparators: cheap set
      (stage 'cheap', R from --reps) or costly set P9 / P9-full / P10 / P11 (stage 'costly').
  H2  A-field x D2 / D3 x K0; arms T / TS / TP / TPS / S at each rho_S of --rho-grid (labels: zero / calibrated / v11like); CertiN only.
  H5  D6 (M1): v3_a12_d6b.run_world (D2-paired); its hooks must be released first (DEV-R4-13).
Modes: run (writes rows to --out, resumable by (hyp, config, rep, arm, rho)); timing (2 DEV worlds; writes timing only, NO endpoint).
Usage: python -I v3_a12_runner.py timing --calib <A.json> --calib-b <B.json>
       python -I v3_a12_runner.py run --hyp H1 --stage cheap --reps 1000-1499 --calib ... --calib-b ... --workers 22"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import argparse  # noqa: E402
import gzip  # noqa: E402
import json  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
FIX = HERE.parent.parent / "shared" / "fixtures"; sys.path.insert(0, str(FIX / "v3_generator")); sys.path.insert(0, str(FIX))
H1_GEOM = ("A-field:sec1east_2017", "A-field:sec1west_2016", "A-field:sec1west_2019", "A-field:sec35middle_2018", "B:6D7C", "B:B0CF")
CHEAP_SKIP = ("P9", "P9-full", "P10", "P11"); COSTLY_SKIP = ("P1", "P2", "P3", "P4", "P5", "P6", "P8", "P12", "P13", "P14")
ARMS_H2 = ("T", "TS", "TP", "TPS", "S")
_CTX = {"ids": None, "key": None, "P": 16}


# ------------------------------------------------------------------ R4 wrappers (installed in every worker)
def _install(P):
    import v3_analysis as VA
    import v3_core as K
    import v3_a12_split as SPL
    import v3_a12_symm as SY
    _CTX["P"] = P

    def sym_fit(F):
        X, r, y = F.X[F.train], F.rates[F.A[F.train]], F.Y[F.train]
        if F.X_ext is not None and len(F.X_ext):
            X, r, y = np.r_[X, F.X_ext], np.r_[r, F.r_ext], np.r_[y, F.y_ext]
        X0 = np.c_[r, X]; M = SY.SymQM(X0, y, SY.perms(X0.shape[1], _CTX["P"], "V4-perm"))
        M.backend = f"sklearn-HGB symmetrised P={_CTX['P']}"; M.n_train = int(np.isfinite(y).sum())
        return M, M.predict_grid(F.X, F.rates)

    def hash_folds(cal, tag):
        ids = np.asarray(_CTX["ids"]); key = _CTX["key"]; fa = np.zeros_like(cal); fb = np.zeros_like(cal)
        for i in np.flatnonzero(cal):
            (fa if SPL._u("V4-fold", key, str(ids[i])) < 0.5 else fb)[i] = True
        return fa, fb
    VA.fit = sym_fit; K.eval_folds = hash_folds


RHO_KEYS = {"zero": "rho_S_zero", "calibrated": "rho_S", "v11like": "rho_S_v11_like", "pureS2": "rho_S_pure_S2"}   # DEV-R4-18


def calib_params(calib, geometry):
    """DEV-R4-18: A-field keys are field names without the 'A-field:' prefix (every A-field geometry MUST match one); B uses _default."""
    if geometry.startswith("A-field:"):
        k = geometry.split(":", 1)[1]; assert k in calib, f"no calibration entry for {geometry}"
        return dict(calib[k])
    assert "_default" in calib, "calibration file lacks _default (B transfer rule)"
    return dict(calib["_default"])


def make_cfg(entry, calib, calib_b=None, rho_label="calibrated"):
    import dataclasses
    import v3gen_v12b as G12
    import v3_sim_driver as SD
    b = SD.make_cfg(entry); kw = {**b.__dict__}; cp = calib_params(calib, b.geometry) if calib else {}
    fields = {f.name for f in dataclasses.fields(G12.Config12)}
    if cp:
        kw.update({k: v for k, v in cp.items() if k in fields})                     # non-Config keys (rho_S_* grid values) stripped
        kw["rho_S"] = float(cp[RHO_KEYS[rho_label]])
    kw["n_S"] = 1; kw["n_P"] = 1
    cfg = G12.Config12(**kw); assert cfg.n_S == 1 and cfg.n_P == 1, "R4: n_S = n_P = 1"
    return cfg


def world_and_field(cid, rep, entry, calib, calib_b, arm, rho_label="calibrated"):
    import v3gen_v12b as G12
    import v3_sim_driver as SD
    import v3_a12_split as SPL
    cfg = make_cfg(entry, calib, calib_b, rho_label); w = G12.generate(cfg, rep, year=0, arm=arm); E = np.flatnonzero(w.experimental)
    key = f"{cfg.truth_key()}|{rep}"; trE, _ = SPL.hash_split(key, E.tolist(), cfg.train_frac)
    w.train_c = np.zeros(w.n_clusters, bool); w.train_c[E[trE]] = True
    _CTX["ids"] = E; _CTX["key"] = key
    cv = SD.cluster_view(w); F, E2 = SD.build_field(cfg, w, cv, f"v4|{cid}|{rep}|{arm}|{rho_label}")
    return cfg, w, cv, F, E2


def analyse_world(F, E, w, cv, comparators, cfg):
    import v3_analysis as VA
    import v3_sim_driver as SD
    import v3_a12_endpoints as EP
    rows, art = VA.analyse(F, 0.0, comparators=comparators, want_cov=False, want_frontier=False); out = []
    # DEV-R4-19 (a): prediction skill on CAL cells at their ASSIGNED rate (secondary, descriptive): pinball loss of q50; Brier of the
    # shortfall event at the FIXED model-free tau0 = median(TRAIN Y at a_std) - delta (R14(i); same event for every arm), and at the
    # model tau(u) = q50(u, a_std) - delta (reported, level-specific)
    from v3_a12_cdf import shortfall_prob
    Q = art["Q"]; cal = F.cal; idx = np.flatnonzero(cal); Qa = Q[idx, F.A[idx]]; y = F.Y[idx]; delta = art["delta"]
    trs = F.train & (F.A == F.base); tau0 = (float(np.median(F.Y[trs])) if trs.any() else float(np.median(F.Y[F.train]))) - delta
    taum = Q[idx, F.base, 1] - delta
    skill = {"pinball50_cal": float(np.mean(np.maximum(0.5 * (y - Qa[:, 1]), -0.5 * (y - Qa[:, 1])))),
             "brier_cal": float(np.mean((shortfall_prob(Qa, np.full(len(y), tau0)) - (y < tau0)) ** 2)),
             "brier_taum_cal": float(np.mean((shortfall_prob(Qa, taum) - (y < taum)) ** 2)), "tau0": tau0}
    for eps in sorted(art["per_eps"]):
        pe = art["per_eps"][eps]; tr = SD.truth_rows(F, E, w, cv, pe["tau"], pe["deployed"], F.cal)
        for r in rows:
            if r["eps"] != eps:
                continue
            dd = pe["deployed"].get(r["policy"]); extra = {}
            if dd is not None:
                extra = {"n_saved_cert": EP.n_saved_cert(F.rates, F.base, F.A, dd[0], dd[1], F.cal), "n_saved_all_cal": EP.n_saved_all(F.rates, F.base, dd[0], dd[1], F.cal)}
            out.append({**{k: v for k, v in r.items() if not isinstance(v, (list, dict))}, **{f"true_{k}": v for k, v in tr.get(r["policy"], {}).items()}, **extra, **skill})
    return out


def task(args):
    hyp, stage, cid, rep, entry, arm, rho, rho_label, calib, calib_b, P, timing = args
    import v3_comparators as VC
    _install(P); t0 = time.perf_counter()
    try:
        cfg, w, cv, F, E = world_and_field(cid, rep, entry, calib, calib_b, arm, rho_label); rho = float(cfg.rho_S)
        t_gen = time.perf_counter() - t0
        comps = None
        if hyp == "H1":
            comps = VC.make_comparators({"p9_trees": 300, "p9_tune": False, "skip": CHEAP_SKIP if stage == "cheap" else COSTLY_SKIP})
        t1 = time.perf_counter(); rows = analyse_world(F, E, w, cv, comps, cfg); t_an = time.perf_counter() - t1
        meta = {"hyp": hyp, "stage": stage, "config": cid, "rep": rep, "arm": arm, "rho_S": rho, "rho_label": rho_label, "truth_key": cfg.truth_key(),
                "proxy_key": cfg.proxy_key(), "gen_version": w.info.get("gen_version"), "n_cal": int(F.cal.sum()), "n_train": int(F.train.sum()),
                "P": P, "t_generate_s": t_gen, "t_analyse_s": t_an, "t_total_s": time.perf_counter() - t0}
        if timing:
            return meta, None, None
        for r in rows:
            r.update({k: meta[k] for k in ("hyp", "stage", "config", "rep", "arm", "rho_S", "rho_label")})
        return meta, rows, None
    except Exception:
        return {"hyp": hyp, "config": cid, "rep": rep, "arm": arm, "rho_S": rho}, None, traceback.format_exc()


def build_tasks(hyp, stage, reps, calib, calib_b, P, rho_grid, timing):
    import v3_sim_driver as SD
    grid = SD.load_grid(); T = []
    if hyp == "H1":
        cids = sorted(c for c, e in grid.items() if e["knob"] in ("K0_base", "K10_binary_candidates") and c.split("|")[0] in H1_GEOM)
        T = [(hyp, stage, c, r, grid[c], "TPS", None, "calibrated", calib, calib_b, P, timing) for c in cids for r in reps]
    elif hyp == "H2":
        cids = sorted(c for c, e in grid.items() if e["knob"] == "K0_base" and c.startswith("A-field:") and c.split("|")[1] in ("D2", "D3"))
        for lab in rho_grid:                                 # DEV-R4-18: labels; per-geometry values from the calibration file
            arms = ("T", "S") if lab == "pureS2" else ("T", "TS", "TP", "TPS")
            T += [(hyp, stage, c, r, grid[c], arm, None, lab, calib, calib_b, P, timing) for c in cids for r in reps for arm in arms]
    else:
        raise SystemExit("H5 (D6) is run through v3_a12_d6b once its hooks are released (DEV-R4-13)")
    return T


def main():
    import multiprocessing as mp
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=("run", "timing")); ap.add_argument("--hyp", default="H1", choices=("H1", "H2", "H5"))
    ap.add_argument("--stage", default="cheap", choices=("cheap", "costly")); ap.add_argument("--reps", default=None)
    ap.add_argument("--calib", default=None); ap.add_argument("--calib-b", default=None); ap.add_argument("--P", type=int, default=16)
    ap.add_argument("--rho-grid", default="zero,calibrated,v11like,pureS2", help="comma list of labels (DEV-R4-18): zero, calibrated, v11like, pureS2")
    ap.add_argument("--workers", type=int, default=22); ap.add_argument("--out", default=str(HERE / "runs" / "a12" / "v4"))
    ap.add_argument("--dev", action="store_true", help="allow DEV reps (0-499) in run mode (DEV-only use)"); a = ap.parse_args()
    calib = json.loads(Path(a.calib).read_text(encoding="utf-8")) if a.calib else {}; calib_b = None   # DEV-R4-18: one file (A keys + _default)
    rho_grid = [s.strip() for s in a.rho_grid.split(",")]; assert all(s in RHO_KEYS for s in rho_grid), rho_grid
    if calib:
        import v3_sim_driver as SD
        ageos = {c.split("|")[0] for c in SD.load_grid() if c.startswith("A-field:")}
        assert all(g.split(":", 1)[1] in calib for g in ageos), f"A-field geometries without calibration: {[g for g in ageos if g.split(':', 1)[1] not in calib]}"
        assert "_default" in calib
    if a.mode == "timing":
        reps = [0]                                                           # DEV rep (spent v3 namespace index; v1.2b streams)
        T = build_tasks(a.hyp, a.stage, reps, calib, calib_b, a.P, rho_grid, True)
        pick = [t for t in T if t[2].startswith("A-field:sec1west_2016|D2")][:1] + [t for t in T if t[2].startswith(("B:6D7C|D2", "A-field:sec1east_2017|D2"))][:1]
        res = [task(t) for t in pick[:2]]
        out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
        rec = [{"meta": m, "error": e} for m, _, e in res]
        (out / f"TIMING_{a.hyp}_{a.stage}_P{a.P}.json").write_text(json.dumps({"label": "runtime only; NO endpoint", "calib": a.calib, "calib_b": a.calib_b, "worlds": rec}, indent=1, default=str), encoding="utf-8")
        for m, _, e in res:
            print(json.dumps({k: m.get(k) for k in ("config", "arm", "rho_S", "t_generate_s", "t_analyse_s", "t_total_s", "n_cal", "n_train")}), ("ERROR\n" + e) if e else "")
        return
    assert a.reps, "--reps is REQUIRED (A12 fixes the V4 range)"; lo, hi = map(int, a.reps.split("-")); reps = list(range(lo, hi + 1))
    assert a.dev or lo >= 500, "confirmatory reps must be disjoint from 0-499 (spent); use --dev for DEV runs"
    assert a.calib, "--calib is required for runs (shared/fixtures/v4_calib/V4_CALIB_RUNNER.json)"
    out = Path(a.out) / f"{a.hyp}_{a.stage}"; out.mkdir(parents=True, exist_ok=True); done = set()
    for p in out.glob("rows_*.jsonl.gz"):
        try:
            with gzip.open(p, "rt", encoding="utf-8") as fh:
                for line in fh:
                    r = json.loads(line)
                    if r.get("_meta"):
                        done.add((r["config"], r["rep"], r["arm"], str(r["rho_label"])))
        except (EOFError, OSError):
            pass
    T = [t for t in build_tasks(a.hyp, a.stage, reps, calib, calib_b, a.P, rho_grid, False) if (t[2], t[3], t[5], str(t[7])) not in done]
    print(f"tasks {len(T)} (done {len(done)})", flush=True)
    part = out / f"rows_{os.getpid()}_{int(time.time())}.jsonl.gz"; t0 = time.time(); n = 0
    with gzip.open(part, "at", encoding="utf-8") as fh, mp.get_context("spawn").Pool(a.workers, maxtasksperchild=100) as pool:
        for meta, rows, err in pool.imap_unordered(task, T, chunksize=1):
            n += 1
            if err:
                with open(out / "ERRORS.log", "a", encoding="utf-8") as ef:
                    ef.write(json.dumps(meta) + "\n" + err + "\n")
                continue
            for r in rows:
                fh.write(json.dumps(r, default=str) + "\n")
            fh.write(json.dumps({"_meta": True, **meta}, default=str) + "\n"); fh.flush()
            if n % 100 == 0 or n == len(T):
                el = time.time() - t0; print(f"{n}/{len(T)} {el:.0f}s eta {el / n * (len(T) - n):.0f}s", flush=True)


if __name__ == "__main__":
    main()

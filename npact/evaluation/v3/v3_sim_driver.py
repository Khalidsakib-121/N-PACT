"""v3 simulation driver (protocol section 3 S; V3-A1 generator shared/fixtures/v3_generator, v3gen 61115a83, CONFIG_GRID
6d68a8ab; V3-A1b exact fixed-count CRC, b_n = 0; A2/A3/A4/A5 rulings). Writes RAW per-(config, rep) rows only; endpoints
(means, CIs, certification) are computed by a separate summariser, never here.

Per world: clusters = design clusters; the analysis population = EXPERIMENTAL clusters (non-experimental base blocks are
excluded, as on real data). Cluster outcome / covariates / coordinates = means over the cluster's interior units (all units
if none is interior). Analyst inputs: U, A, Y, pi_analyst, train_c; strata for the per-dose layer and the A1b rule =
group_c for D3 / D4 / D5, none for D1 / D2 and for the wrong-pi branch (K9: the analyst ignores strata).
Truth per policy (from Y_po, the constant-assignment table, as V3-A1b item 3 specifies):
  fail_unobs = mean over {CAL, A_c != d_c, d_c != a_std} of 1{prescribed} 1{Ybar_po(d_c) < tau_c}   (A1b validity target)
  fail_obs   = the same over {CAL, A_c = d_c, d_c != a_std} (reported, not bounded)
  risk_cal   = mean over CAL of 1{prescribed} 1{Ybar_po(d_c) < tau_c}    (the R6 policy-risk estimand)
  risk_cal_deploy = the same with outcomes from outcome_fn(deployed assignment) (all knobs, incl. interference)
  n_saved_cal (kg N/ha), netreturn_cal_usd_ha (2016 MSU/OFPE prices), deferred / prescribed shares;
  per-dose coverage (counterfactual: CAL clusters with A != a, at atom a) for the design-based band (Mondrian by stratum)
  and the naive per-atom SRSWOR band (A3 test); interval score; wall time.
K8 (year shift): learner, splits and lambda-hat from year 0 of the K0 config (same geometry, design, rep); prescriptions
deployed on year 1 of the K8 config (same field); truth from year-1 Y_po over the same CAL clusters.
Run: ..\\.venv\\Scripts\\python.exe -I v3\\v3_sim_driver.py --workers 20 [--configs ...] [--reps 0-499] [--smoke]
"""
from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"

import argparse  # noqa: E402
import gzip  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
FIX = HERE.parent.parent / "shared" / "fixtures"
sys.path.insert(0, str(FIX))
import v3_core as K  # noqa: E402
import v3_analysis as VA  # noqa: E402
import v3_comparators as VC  # noqa: E402

GRID = FIX / "v3_generator" / "CONFIG_GRID.json"
OUT = HERE / "runs" / "sim"
B_N = 0.0                                             # V3-A1b (85a867ed...): exact fixed-count CRC
USD_PER_T = K.PRICE_BP_USD_PER_BU / (60 * 0.453592 / 1000)        # 149.18 USD per t grain
USD_PER_KG_N = K.PRICE_CEXP_USD_PER_LBN / 0.453592                # 0.7496 USD per kg N
SIM_CMP_CFG = {"p9_trees": 300, "p9_tune": False}                 # A5.3 DEV-P9-S1


def _sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


UFEAT = None      # optional covariate subset (A10.3 ablation): names from w.U_names; None = all


def check_freeze(allow_unfrozen=False, expect_grid=None):
    """v3gen.py must equal the grid's recorded code sha, and the grid sha must start with the LOGGED value (--expect-grid)."""
    a = _sha(FIX / "v3_generator" / "v3gen.py"); b = _sha(GRID)
    if not allow_unfrozen:
        rec = json.loads(GRID.read_text(encoding="utf-8"))["code_sha256"]["v3gen.py"]
        assert a == rec, f"v3gen.py sha {a} != CONFIG_GRID code_sha256 {rec}"
        assert expect_grid and b.startswith(expect_grid.lower()), f"CONFIG_GRID sha {b} != logged {expect_grid}"
    return a, b


# A6.3 pre-stated subset (logged by the Developer before launch)
PRIMARY_KNOBS = ("K0_base", "K10_binary_candidates")
COSTLY = ("P9", "P9-full", "P10", "P11")
CHEAP = ("P1", "P2", "P3", "P4", "P5", "P6", "P8", "P12", "P13", "P14")


def subset_tasks(grid, stage):
    out = []
    for cid, e in grid.items():
        knob = e["knob"]
        if stage == 1:
            R = 500 if knob in PRIMARY_KNOBS else 200
        else:
            if knob not in PRIMARY_KNOBS:
                continue
            R = 100
        out += [(cid, r) for r in range(R)]
    return out


def load_grid():
    J = json.loads(GRID.read_text(encoding="utf-8"))
    return {c["id"]: c for c in J["configs"]}


def make_cfg(entry):
    from v3_generator import Config
    kw = {k: (tuple(v) if isinstance(v, list) else v) for k, v in entry["config"].items()}
    return Config(**kw)


def cluster_view(w):
    """cluster means over interior units (all units of a cluster if none is interior)."""
    G = w.n_clusters; cl = w.cluster; use = w.interior.copy()
    has = np.bincount(cl[use], minlength=G) > 0
    use = use | ~has[cl]
    cnt = np.bincount(cl[use], minlength=G).astype(float)
    mean = lambda v: np.bincount(cl[use], weights=v[use], minlength=G) / cnt
    U = np.stack([mean(w.U[:, j]) for j in range(w.U.shape[1])], 1) if w.U.shape[1] else np.zeros((G, 0))
    xy = np.stack([mean(w.xy[:, 0]), mean(w.xy[:, 1])], 1)
    Ypo = np.stack([mean(w.Y_po[:, k]) for k in range(w.Y_po.shape[1])], 1)
    return {"U": U, "xy": xy, "Y": mean(w.Y), "Ypo": Ypo, "use": use, "cnt": cnt, "mean": mean}


def strata_for(cfg, w):
    if cfg.pi_analyst == "pooled" or cfg.design in ("D1", "D2"):
        return None
    return w.group_c.copy()


def build_field(cfg, w, cv, tag):
    E = np.flatnonzero(w.experimental)
    st = strata_for(cfg, w)
    U = cv["U"][E]
    if UFEAT is not None:
        U = U[:, [i for i, n in enumerate(w.U_names) if n in UFEAT]]
    F = VA.FieldData(tag=tag, X=U, rates=np.asarray(w.rates, float), A=w.A[E].astype(int), Y=cv["Y"][E],
                     pi=w.pi_analyst[E], train=w.train_c[E].copy(), base=int(w.base_rate_index),
                     cost_ratio=K.COST_RATIO_T_HA_PER_KG_HA, price_per_yield_unit=USD_PER_T,
                     group=None if st is None else st[E], crc_strata=None if st is None else st[E], xy=cv["xy"][E], N_pop=len(E))
    cand = w.info.get("candidate_rate_index")
    if cand:
        m = np.zeros(len(w.rates), bool); m[list(cand)] = True; F.extra["cand_mask"] = m
    if cfg.design == "D5":                                 # V3-A1d: law weight = generator admissibility (uniform law given counts)
        Afull = w.A.copy()

        def law_weight(A_E, Afull=Afull, E=E):
            Ab = Afull.copy(); Ab[E] = A_E; return 1.0 if w.admissible(Ab) else 0.0
        F.extra["law_weight"] = law_weight
    return F, E


def truth_rows(F, E, w_eval, cv_eval, tau, pols_fit, cal, rng_cov=None):
    """per policy: exact truth on the evaluation world (constant-assignment Y_po per A1b; deployed outcomes via outcome_fn)."""
    out = {}
    Ypo = cv_eval["Ypo"][E]; G = len(E); idx = np.arange(G); base = F.base; r = F.rates
    A_eval = w_eval.A[E]
    for name, (d, on) in pols_fit.items():
        fail = on & (Ypo[idx, d] < tau)
        tu = cal & (A_eval != d) & (d != base); to = cal & (A_eval == d) & (d != base)
        Acl = w_eval.A.copy(); Acl[:] = w_eval.base_rate_index; Acl[E] = np.where(on, d, base)
        yd = cv_eval["mean"](w_eval.outcome_fn(Acl))[E]
        nr = np.where(on, (Ypo[idx, d] - Ypo[idx, base]) * USD_PER_T - (r[d] - r[base]) * USD_PER_KG_N, 0.0)
        out[name] = {"fail_unobs": float(fail[tu].mean()) if tu.any() else None, "n_unobs": int(tu.sum()),
                     "fail_obs": float(fail[to].mean()) if to.any() else None, "n_obs": int(to.sum()),
                     "risk_cal": float(fail[cal].mean()), "risk_cal_deploy": float((on & (yd < tau))[cal].mean()),
                     "n_saved_cal": float(np.where(on, r[base] - r[d], 0.0)[cal].mean()),
                     "netreturn_cal_usd_ha": float(nr[cal].mean()), "prescribed_share_cal": float(on[cal].mean()),
                     "deferred_share_cal": float(1 - on[cal & (d != base)].mean()) if (cal & (d != base)).any() else None}
    return out


def coverage_rows(F, Q, Ypo, cal):
    """per-dose counterfactual coverage on CAL clusters with A != a; design-based (Mondrian by stratum) vs naive."""
    R = len(F.rates); res = {}
    for nm, grp in (("design", F.group), ("naive", None)):
        Qh = K.per_dose_cqr(Q, F.A, F.Y, cal, R, grp)
        lo, hi = K.bands(Q, Qh); cov, sc, nn = [], [], []
        for a in range(R):
            m = cal & (F.A != a); y = Ypo[m, a]; l, h = lo[m, a], hi[m, a]
            inn = (y >= l) & (y <= h); nn.append(int(m.sum()))
            cov.append(float(inn.mean()) if m.any() else None)
            with np.errstate(invalid="ignore"):
                isc = (h - l) + (2 / K.ALPHA) * (np.maximum(l - y, 0) + np.maximum(y - h, 0))
            sc.append(float(np.mean(isc)) if m.any() and np.isfinite(isc).all() else None)
        res[nm] = {"coverage": cov, "interval_score": sc, "n": nn}
    return res


SKIP = ()          # set from --skip in the worker initialiser (comparators omitted for this run, e.g. the costly P9/P9-full/P10/P11)


def _init(skip, grid_path=None, ufeat=None):
    global SKIP, GRID, UFEAT
    SKIP = tuple(skip)
    if grid_path:
        GRID = Path(grid_path)
    UFEAT = None if not ufeat else set(ufeat)


def run_one(cid, rep, entry, grid):
    from v3_generator import generate
    t0 = time.perf_counter()
    cfg = make_cfg(entry)
    if entry.get("eval_year", 0) == 1:                    # K8: fit on year 0 of the K0 config, evaluate on year 1 of this one
        k0 = grid[cid.rsplit("|", 1)[0] + "|K0_base"]; cfg_fit = make_cfg(k0)
        w_fit = generate(cfg_fit, rep, year=0); w_ev = generate(cfg, rep, year=1)
    else:
        cfg_fit = cfg; w_fit = generate(cfg, rep, year=0); w_ev = w_fit
    t_gen = time.perf_counter() - t0
    cv = cluster_view(w_fit); cv_ev = cluster_view(w_ev) if w_ev is not w_fit else cv
    tag = f"sim|{cid}|{rep}"
    F, E = build_field(cfg_fit, w_fit, cv, tag)
    comps = VC.make_comparators({**SIM_CMP_CFG, "skip": SKIP})
    t1 = time.perf_counter()
    rows, art = VA.analyse(F, B_N, comparators=comps, want_cov=False, want_frontier=False)
    t_an = time.perf_counter() - t1
    cal = F.cal; out = []
    for eps in K.EPS:
        pe = art["per_eps"][eps]; tau = pe["tau"]
        fitted = pe["deployed"]                         # each policy's deployed (d, on), fitted on the full CAL set
        tr = truth_rows(F, E, w_ev, cv_ev, tau, fitted, cal)
        tr.update(_frontier_truth(F, E, cv_ev, pe, cal))
        for r in rows:
            if r["eps"] != eps:
                continue
            t = tr.get(r["policy"], {})
            out.append({"config": cid, "rep": rep, **{k: v for k, v in r.items()}, **{f"true_{k}": v for k, v in t.items()}})
        out.append({"config": cid, "rep": rep, "eps": eps, "policy": "_frontier", **tr["_frontier"]})
    cov = coverage_rows(F, art["Q"], cv_ev["Ypo"][E], cal)
    out.append({"config": cid, "rep": rep, "policy": "_coverage", **{f"{k}_{kk}": vv for k, v in cov.items() for kk, vv in v.items()},
                "astd_failure_ht": art["astd_failure"]["ht"], "t_generate_s": t_gen, "t_analyse_s": t_an, "t_total_s": time.perf_counter() - t0,
                "n_clusters": int(w_fit.n_clusters), "n_experimental": int(len(E)), "n_cal": int(cal.sum()), "backend": art["backend"],
                "gen_version": w_fit.info.get("gen_version"), "config_key": w_fit.info.get("config_key")})
    return out


def _frontier_truth(F, E, cv_ev, pe, cal):
    """R15: true risk_cal and N saved along 21 quantile thresholds of the V3 score (matched-risk input)."""
    d, s, tau = pe["d"], pe["s"], pe["tau"]; Ypo = cv_ev["Ypo"][E]; G = len(d); idx = np.arange(G)
    fin = s[np.isfinite(s) & (d != F.base)]
    qs = np.unique(np.quantile(fin, np.linspace(0, 1, 21))) if len(fin) else np.zeros(0)
    grid = np.r_[qs, K.INF]; rk, sv = [], []
    for lam in grid:
        on = (s >= lam) & (d != F.base)
        rk.append(float((on & (Ypo[idx, d] < tau))[cal].mean())); sv.append(float(np.where(on, F.rates[F.base] - F.rates[d], 0.0)[cal].mean()))
    return {"_frontier": {"frontier_lambda": grid.tolist(), "frontier_risk_cal": rk, "frontier_n_saved_cal": sv}}


def _task(args):
    cid, rep, entry, grid = args
    try:
        return cid, rep, run_one(cid, rep, entry, grid), None
    except Exception:
        return cid, rep, None, traceback.format_exc()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=20); ap.add_argument("--configs", nargs="*"); ap.add_argument("--reps", default="0-499")
    ap.add_argument("--smoke", action="store_true"); ap.add_argument("--out", default=None)
    ap.add_argument("--allow-unfrozen", action="store_true", help="SMOKE ONLY: run on a generator whose sha is not the logged freeze")
    ap.add_argument("--skip", nargs="*", default=[], help="comparators to omit in this run (pre-stated subset)")
    ap.add_argument("--stage", type=int, choices=(1, 2), help="A6.3 subset stage (1: cheap set, all configs; 2: costly set, primary)")
    ap.add_argument("--expect-grid", default=None, help="logged CONFIG_GRID sha prefix (required unless --smoke --allow-unfrozen)")
    ap.add_argument("--grid", default=None, help="grid file (default CONFIG_GRID.json; e.g. CONFIG_GRID_SUPP_v2.json for V3-A1c-S)")
    ap.add_argument("--ufeat", nargs="*", default=None, help="A10.3 ablation: covariate names (w.U_names) used by the analyst")
    ap.add_argument("--supp", action="store_true", help="V3-A1c-S subset: K12 R 500, K13 R 200, cheap comparators")
    a = ap.parse_args()
    if a.stage == 1 or a.supp:
        a.skip = list(COSTLY)
    elif a.stage == 2:
        a.skip = list(CHEAP)
    if a.grid:
        a.grid = str((FIX / "v3_generator" / a.grid) if not Path(a.grid).is_absolute() else Path(a.grid))
    _init(a.skip, a.grid, a.ufeat)
    assert a.smoke or not a.allow_unfrozen, "--allow-unfrozen is valid only with --smoke"
    shas = check_freeze(a.allow_unfrozen, a.expect_grid); grid = load_grid()
    if a.supp:
        all_tasks = [(c, r) for c, e in grid.items() for r in range(500 if e["knob"].startswith("K12") else 200)]
        if a.configs:
            all_tasks = [t for t in all_tasks if t[0] in set(a.configs)]
    elif a.stage:
        all_tasks = subset_tasks(grid, a.stage)
        if a.configs:
            all_tasks = [t for t in all_tasks if t[0] in set(a.configs)]
    else:
        cids = a.configs or list(grid); lo, hi = map(int, a.reps.split("-"))
        all_tasks = [(c, r) for c in cids for r in range(lo, hi + 1)]
    default_dir = "smoke" if a.smoke else (f"stage{a.stage}" if a.stage else "full")
    out = Path(a.out) if a.out else (OUT / default_dir); out.mkdir(parents=True, exist_ok=True)
    done = set()
    for p in out.glob("rows_*.jsonl.gz"):
        with gzip.open(p, "rt", encoding="utf-8") as fh:
            for line in fh:
                r = json.loads(line); done.add((r["config"], r["rep"]))
    # order: config-major so that whole configs complete early (resumable by config); interleave geometries for load balance
    tasks = [(c, r, grid[c], grid) for c, r in all_tasks if (c, r) not in done]
    (out / "RUN_META.json").write_text(json.dumps({"started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "v3gen_sha256": shas[0],
                                                   "grid_sha256": shas[1], "b_n": B_N, "n_tasks": len(tasks), "workers": a.workers,
                                                   "sim_comparator_cfg": SIM_CMP_CFG, "skip": a.skip, "smoke": a.smoke, "stage": a.stage,
                                                   "grid_file": str(GRID), "ufeat": a.ufeat, "supp": a.supp,
                                                   "code_sha256": {f: _sha(HERE / f) for f in ("v3_core.py", "v3_analysis.py", "v3_comparators.py", "v3_sim_driver.py")}},
                                                  indent=1), encoding="utf-8")
    print(f"tasks {len(tasks)} (done {len(done)})", flush=True)
    part = out / f"rows_{os.getpid()}_{int(time.time())}.jsonl.gz"; errf = out / "ERRORS.log"; t0 = time.time(); n = 0
    with gzip.open(part, "at", encoding="utf-8") as fh:
        if a.workers <= 1:
            it = map(_task, tasks)
        else:
            import multiprocessing as mp
            pool = mp.get_context("spawn").Pool(a.workers, initializer=_init, initargs=(a.skip, a.grid, a.ufeat), maxtasksperchild=200)
            it = pool.imap_unordered(_task, tasks, chunksize=1)
        for cid, rep, rows, err in it:
            n += 1
            if err:
                with open(errf, "a", encoding="utf-8") as ef:
                    ef.write(f"{cid} rep {rep}\n{err}\n")
            else:
                for r in rows:
                    fh.write(json.dumps(r, default=_js) + "\n")
                fh.flush()
            if n % 20 == 0 or n == len(tasks):
                el = time.time() - t0; print(f"{n}/{len(tasks)} {el:.0f}s eta {el / n * (len(tasks) - n):.0f}s", flush=True)
        if a.workers > 1:
            pool.close(); pool.join()


def _js(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o) if math.isfinite(o) else str(float(o))
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, float) and not math.isfinite(o):
        return str(o)
    return str(o)


if __name__ == "__main__":
    main()

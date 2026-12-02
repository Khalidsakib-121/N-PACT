"""Y4C runner: conditional (nested) completion of the Y4 real-yield sharp-null placebo, per Updates/runs/y4c/Y4C_SPEC.md
(sha256 logged in Updates/UPDATES_FREEZE_LOG.md before any unit was run). POST HOC, EXPLORATORY; tables ARTIFICIAL; laws DECLARED.

Re-uses the frozen Y4 components read-only (imported, never edited; sha256 asserted): r6_y4_placebo_v3 (populations, builder,
split, k_rule, feasibility, draw_assignment, tables, fit_predict, get_pop), r6_y4_rules (certin_map, realized), v3_core.
Per (unit, b): training draw = original Y4 stream R6|Y4|<field>|<pop>|<law>|<b> (TRAIN part); one P-order SymQM fit per table
(T0, T1; T1tau shares the T1 fit); then M calibration draws without refit: m = 0 is the CAL part of the original draw t = b,
m >= 1 redraw only CAL from stream Y4C|<field>|<pop>|<law>|<b>|cal under the same fixed-count law.
Writes only under Updates/runs/y4c/.
Usage:
  python -I -B r7_y4c_runner.py smoke                     (U1, b in {0,1}, M = 200, NC-ii at b = 0 -> smoke/)
  python -I -B r7_y4c_runner.py run --B 12 --M 4000 --workers 6 --wall-hours 3.0 [--p64-if-under 2.6]
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import argparse  # noqa: E402
import gzip  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import multiprocessing as mp  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import warnings  # noqa: E402
from pathlib import Path  # noqa: E402

warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); import _paths as PP  # noqa: E402  [release] repository-relative paths
R6 = PP.R6; V3 = PP.V3   # [release] were absolute paths
sys.path.insert(0, str(V3)); sys.path.insert(0, str(R6))
import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent   # [release] code + spec folder
OUT = PP.out_dir("y4c")   # [release] output folder (was the code folder)
SPEC = HERE / "Y4C_SPEC.md"
SPEC_SHA = "693232dcc16f4d3af535aca78277983e21d48d9efcad498828013047dca4c4e0"
SPEC_SHA_RELEASE = "06cb5596a09af60e0be935b7c99019b9a745cef53c3d9d19de1b181dc9897028"   # [release 1.1.0] the shipped spec differs from the logged one only in a project name removed for anonymous review
PINS = {R6 / "r6_y4_placebo_v3.py": "e7df54c3", R6 / "r6_y4_rules.py": "c1660c7a", V3 / "v3_core.py": "4ef7c2b3",   # [release 1.1.0] corrected module; archived original 8d22507c; its released copy npact/frozen/v3_core.py (08e6fe25) differs only in a redacted name
        V3 / "v3_a12_symm.py": "7a3b0834", V3 / "v3_a12_split.py": "b8dfa2ef",
        PP.R6_SPECS / "Y4_SPEC_FILLED_v1.md": "c258fefe",
        PP.MANIFEST: "f0c14a02"}
ETA = 1.0
EPS = (0.1, 0.2)
N_NC2_B = 4
RULES = {"T0": (("R3", "CertiN"), ("NOPLUS1", "NC-iii")),
         "T1": (("R3", "CertiN"), ("UNCERT", "NC-i"), ("NOPLUS1", "NC-iii")),
         "T1tau": (("R3", "CertiN"), ("UNCERT", "NC-i"), ("NOPLUS1", "NC-iii"))}
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
_W = {}


def y4c_rng(tag):
    assert tag.startswith("Y4C|"), tag
    h = hashlib.sha256(tag.encode()).digest()
    return np.random.default_rng(np.random.SeedSequence(int.from_bytes(h[:16], "little")))


def mods():
    if "Y" not in _W:
        import r6_y4_placebo_v3 as Y
        import r6_y4_rules as RL
        import v3_core as K
        PP.redirect(); Y._init(Y.UNITS); _W.update(Y=Y, RL=RL, K=K)   # [release] redirect: data/real
    return _W["Y"], _W["RL"], _W["K"]


def unit_of(uid):
    Y, _, _ = mods()
    return next(u for u in Y.UNITS if u[0] == uid)


def cal_draws(P, law, A_b, tag, M):
    """m = 0: A_b itself (original Y4 draw t = b); m >= 1: TRAIN held at A_b, CAL redrawn under the fixed-count law."""
    Y, _, _ = mods()
    yield A_b.copy()
    rng = y4c_rng(tag); cal = ~P["train"]; n = len(A_b)
    groups = [np.ones(n, bool)] if law == "L1" else [P["terc"] == s for s in (0, 1, 2)]
    idxs = [np.flatnonzero(gm & cal) for gm in groups]; ks = [Y.k_rule(len(ix), None) for ix in idxs]
    for _m in range(1, M):
        A = A_b.copy(); A[cal] = 1
        for ix, k in zip(idxs, ks):
            A[rng.permutation(ix)[:k]] = 0
        yield A


def endpoints(on, lam, d, A, fail_d, fail_std, cal, gap_kg):
    _, RL, _ = mods()
    R, up, ncut, ns = RL.realized(on, d, A, fail_d, cal, 1)
    Pm = on & cal & (d != 1) & (A != d); rec = cal & (d != 1)
    return {"R": R, "u_plus": up, "n_cut_U": ncut, "n_short_cut": ns, "n_std_short_cut": int((Pm & fail_std).sum()),
            "nonempty": bool((on & cal).sum() >= 1), "prescribed_share": float(on[cal].mean()),
            "deferral_share": float(1 - on[rec].mean()) if rec.any() else None, "nominal_saving_kg": gap_kg * float(on[cal].mean()),
            "lambda_hat": lam}


class Agg:
    def __init__(self):
        self.v = {k: [] for k in ("R", "u_plus", "n_cut_U", "n_short_cut", "n_std_short_cut", "nonempty", "prescribed_share",
                                  "deferral_share", "nominal_saving_kg")}

    def add(self, e):
        for k in self.v:
            x = e[k]; self.v[k].append(np.nan if x is None else float(x))

    def out(self, eps):
        a = {k: np.asarray(v, float) for k, v in self.v.items()}; R = a["R"]; M = len(R); df = a["deferral_share"]
        return {"M": M, "R_sum": float(R.sum()), "R_sumsq": float((R * R).sum()), "R_mean": float(R.mean()),
                "R_sd": float(R.std(ddof=1)) if M > 1 else None, "n_R_gt_eps": int((R > eps).sum()),
                "n_nonempty": int(a["nonempty"].sum()), "n_uplus_pos": int((a["u_plus"] > 0).sum()),
                "prescribed_share_mean": float(a["prescribed_share"].mean()), "nominal_saving_mean": float(a["nominal_saving_kg"].mean()),
                "deferral_share_sum": float(np.nansum(df)), "n_deferral_defined": int(np.isfinite(df).sum()),
                "n_short_cut_sum": int(a["n_short_cut"].sum()), "n_cut_U_sum": int(a["n_cut_U"].sum()),
                "n_std_short_cut_sum": int(a["n_std_short_cut"].sum())}


def packset(on, cal):
    return np.packbits(on[cal].astype(np.uint8)).tobytes().hex()


def task(args):
    uid, b, M, do_nc2, P_orders, keep = args
    try:
        return _task(uid, b, M, do_nc2, P_orders, keep)
    except Exception:
        return {"unit": uid, "b": b, "P": P_orders, "error": traceback.format_exc()}


def _task(uid, b, M, do_nc2, P_orders, keep):
    Y, RL, K = mods(); t0 = time.perf_counter()
    unit = unit_of(uid); fy, pop, law = unit[1], unit[2], unit[3]
    P, pool = Y.get_pop(unit); feas = Y.feasibility(P, law); eps_ok = [e for e in EPS if feas[str(e)]]
    tr = P["train"]; cal = ~tr; X = P["X"]; rates_std = np.array([P["d_L"] / P["a_std"], 1.0]); cand = np.array([True, True])
    strata = None if law == "L1" else P["terc"]
    A_b = Y.draw_assignment(P, law, Y.r6rng(f"R6|Y4|{fy}|{pop}|{law}|{b}"))
    T = Y.tables(P, A_b, False); fits = {}; tfit = {}
    for tb in ("T0", "T1"):
        YdL, Ystd = T[tb]; Yob = np.where(A_b == 0, YdL, Ystd)
        Xtr = np.r_[np.c_[rates_std[A_b[tr]], X[tr]], pool[0]]; ytr = np.r_[Yob[tr], pool[1]]
        ts = time.perf_counter(); Q = Y.fit_predict(Xtr, ytr, X, rates_std, P_orders); tfit[tb] = time.perf_counter() - ts
        delta = K.DELTA_FRAC * float(np.median(Yob[tr])); tau, d, g = K.prescribe(Q, rates_std, 1, delta, cand)
        fits[tb] = {"tau": tau, "d": d, "g": g, "Xtr": Xtr, "ytr": ytr, "delta": delta}
    tau1 = fits["T1"]["tau"]; YdL1, Ystd1 = T["T1"]; YdLt = YdL1.copy(); YdLt[cal] = np.minimum(YdL1[cal], tau1[cal] - ETA)
    T["T1tau"] = (YdLt, Ystd1); fits["T1tau"] = fits["T1"]
    prep = {}
    for tb in ("T0", "T1", "T1tau"):
        YdL, Ystd = T[tb]; f = fits[tb]; d, tau = f["d"], f["tau"]
        prep[tb] = (YdL, Ystd, d, f["g"], tau, np.where(d == 0, YdL, Ystd) < tau, Ystd < tau)
    aggs = {}; m0 = []; sets = {}
    for m, A in enumerate(cal_draws(P, law, A_b, f"Y4C|{fy}|{pop}|{law}|{b}|cal", M)):
        for tb, (YdL, Ystd, d, g, tau, fail_d, fail_std) in prep.items():
            Yobs = np.where(A == 0, YdL, Ystd)
            for eps in eps_ok:
                for rule, nm in RULES[tb]:
                    on, lam = RL.certin_map(rule, g, d, A, Yobs, tau, cal, strata, 1, eps)
                    e = endpoints(on, lam, d, A, fail_d, fail_std, cal, P["gap_kg"])
                    aggs.setdefault(f"{tb}|{eps}|{nm}", Agg()).add(e)
                    if m == 0:
                        m0.append({"table": tb, "eps": eps, "rule": nm, **e})
                    if keep and nm == "CertiN":
                        sets.setdefault(f"{tb}|{eps}", []).append(packset(on, cal))
    nc2 = []
    if do_nc2:                                                      # NC-ii: leakage refit + no +1, T1, m = 0 (= original draw t = b)
        YdL, Ystd = T["T1"]; f = fits["T1"]; Yob = np.where(A_b == 0, YdL, Ystd)
        Xl = np.r_[f["Xtr"], np.c_[rates_std[A_b[cal]], X[cal]]]; yl = np.r_[f["ytr"], Yob[cal]]
        ts = time.perf_counter(); Ql = Y.fit_predict(Xl, yl, X, rates_std, P_orders); tfit["NC-ii"] = time.perf_counter() - ts
        dl_ = K.DELTA_FRAC * float(np.median(Yob[tr])); taul, dl, gl = K.prescribe(Ql, rates_std, 1, dl_, cand)
        faill = np.where(dl == 0, YdL, Ystd) < taul; fstd = Ystd < taul
        for eps in eps_ok:
            on, lam = RL.certin_map("NOPLUS1", gl, dl, A_b, Yob, taul, cal, strata, 1, eps)
            nc2.append({"table": "T1", "eps": eps, "rule": "NC-ii", **endpoints(on, lam, dl, A_b, faill, fstd, cal, P["gap_kg"])})
    d1, tau1 = fits["T1"]["d"], fits["T1"]["tau"]; rec = cal & (d1 == 0)
    diag = {"n_cal": int(cal.sum()), "n_cal_rec_dL_T1": int(rec.sum()), "n_cal_rec_dL_T0": int((cal & (fits["T0"]["d"] == 0)).sum()),
            "median_Yobs_minus_tau_rec_T1": float(np.median(P["y"][rec] - tau1[rec])) if rec.any() else None,
            "median_Yobs_minus_tau_cal_T1": float(np.median(P["y"][cal] - tau1[cal])),
            "fit_s": tfit, "task_s": time.perf_counter() - t0}
    res = {"unit": uid, "b": b, "P": P_orders, "M": M, "eps_feasible": eps_ok, "feas": {k: v for k, v in feas.items()},
           "agg": {k: a.out(float(k.split("|")[1])) for k, a in aggs.items()}, "m0": m0, "nc2": nc2, "diag": diag}
    if keep:
        res["sets"] = sets; res["dhat_cal"] = {tb: fits[tb]["d"][cal].tolist() for tb in ("T0", "T1")}
    return res


def preflight():
    for p, pre in PINS.items():
        assert sha(p).startswith(pre), f"pin {p}"
    assert sha(SPEC) == SPEC_SHA_RELEASE, "Y4C spec sha"
    Y, _, _ = mods(); ident = Y.builder_identity()
    return {"pins": {str(p): sha(p) for p in PINS}, "spec_sha256": SPEC_SHA, "builder_identity": ident, "runner_sha256": sha(Path(__file__))}


def jdump(o):
    return json.dumps(o, default=lambda x: x.item() if hasattr(x, "item") else str(x))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=("smoke", "run"))
    ap.add_argument("--B", type=int, default=12); ap.add_argument("--M", type=int, default=4000); ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--wall-hours", type=float, default=3.0); ap.add_argument("--p64-if-under", type=float, default=2.6)
    ap.add_argument("--units", default="all"); a = ap.parse_args()
    assert a.workers <= 6, "at most 6 worker processes"
    pf = preflight(); print("preflight PASS; builder identity PASS", flush=True)
    Y, _, _ = mods()
    ts = time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())
    if a.mode == "smoke":
        od = OUT / "smoke"; od.mkdir(exist_ok=True); fp = od / f"Y4C_SMOKE_{ts}.jsonl.gz"
        tasks = [("U1", 0, 200, True, 16, True), ("U1", 1, 200, False, 16, False)]
    else:
        fp = OUT / f"Y4C_ROWS_{ts}.jsonl.gz"
        units = Y.UNITS if a.units == "all" else [u for u in Y.UNITS if u[0] in set(a.units.split(","))]
        tasks = [(u[0], b, a.M, b < N_NC2_B, 16, u[0] == "U1" and b < 4) for u in units for b in range(a.B)]
    assert not fp.exists()
    t_start = time.time(); wall = a.wall_hours * 3600; nb = {}; want = {}
    for t in tasks:
        want[t[0]] = want.get(t[0], 0) + 1
    with mp.get_context("spawn").Pool(a.workers) as pool, gzip.open(fp, "wt", encoding="utf-8") as fz:
        fz.write(jdump({"_launch": True, "utc": ts, "mode": a.mode, "B": a.B, "M": a.M, "workers": a.workers, "wall_hours": a.wall_hours,
                        "n_tasks": len(tasks), "preflight": pf}) + "\n"); fz.flush()
        stopped = False
        for res in pool.imap(task, tasks, chunksize=1):
            if "error" in res:
                fz.write(jdump({"_problem": True, **res}) + "\n"); fz.flush(); print("ERROR", res["unit"], res["b"], res["error"][-1500:], flush=True)
                pool.terminate(); return 3
            fz.write(jdump({"_task": True, **res}) + "\n"); nb[res["unit"]] = nb.get(res["unit"], 0) + 1
            if nb[res["unit"]] == want[res["unit"]]:
                fz.write(jdump({"_unit_done": True, "unit": res["unit"], "n_b": nb[res["unit"]], "elapsed_s": time.time() - t_start}) + "\n")
                print(f"{res['unit']} done ({nb[res['unit']]} b), {time.time() - t_start:.0f}s", flush=True)
            fz.flush()
            if time.time() - t_start > wall:
                stopped = True; pool.terminate()
                for u in want:
                    if nb.get(u, 0) < want[u]:
                        fz.write(jdump({"_unit": True, "unit": u, "status": "not run (budget)", "completed_b": nb.get(u, 0)}) + "\n")
                fz.flush(); print("WALL reached: stopped", flush=True); break
        el = time.time() - t_start
        if a.mode == "run" and not stopped and el <= a.p64_if_under * 3600 and a.units == "all":
            fz.write(jdump({"_p64_start": True, "elapsed_s": el}) + "\n"); fz.flush(); print(f"P64 check starts at {el:.0f}s", flush=True)
            for res in pool.imap_unordered(task, [("U1", b, a.M, False, 64, True) for b in range(4)], chunksize=1):
                if "error" in res:
                    fz.write(jdump({"_problem": True, **res}) + "\n"); fz.flush(); print("ERROR p64", res["error"][-1500:], flush=True); continue
                fz.write(jdump({"_task": True, **res}) + "\n"); fz.flush(); print(f"P64 U1 b={res['b']} done {time.time() - t_start:.0f}s", flush=True)
        elif a.mode == "run":
            fz.write(jdump({"_p64_skipped": True, "elapsed_s": el, "stopped": stopped}) + "\n")
        fz.write(jdump({"_end": True, "elapsed_s": time.time() - t_start}) + "\n")
    print("output", fp.name, sha(fp), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

r"""run_plasmode.py  VERSION a -- runner + scorer of the real-field plasmode (PLASMODE_SPEC.md; sha256 required on the command line
and must appear in Updates/UPDATES_FREEZE_LOG.md). One task = one world (field-year x scenario x info x design x replicate).
In each task the learner and rule see ONLY the observed table (planted yield at the drawn rate, covariates, rates, split); the
planted potential-outcome table is used afterwards, by the scorer, in the same process (disclosed; no audit hook).
Outputs (this folder): PLASMODE_WORLDS.jsonl.gz (one line per world), PLASMODE_CELLS.jsonl.gz (per-world calibration decisions),
LOFO_FITS.json, RUN_META_<UTC>.json.
Usage:  python -I -B -W ignore run_plasmode.py run --spec PLASMODE_SPEC.md --spec-sha <sha> --reps R --workers 12 [--wall-hours 3]
        python -I -B -W ignore run_plasmode.py smoke --worlds 6           (timing only; flat table = observed yield at every rate)
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys  # noqa: E402

sys.dont_write_bytecode = True
import argparse, gzip, json, time, traceback  # noqa: E401,E402
from pathlib import Path  # noqa: E402

HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import plasmode_lib as L  # noqa: E402
OUT = L.PP.out_dir("plasmode")   # [release] output folder (outputs were written next to the code)

FREEZE_LOG = L.PP.FREEZE_LOG   # [release]
M_REDRAWS = 2000


def _below_normal():
    try:
        import ctypes
        k32 = ctypes.WinDLL("kernel32"); k32.SetPriorityClass(k32.GetCurrentProcess(), 0x4000)   # BELOW_NORMAL_PRIORITY_CLASS
    except Exception:
        pass


def _init():
    _below_normal(); L.released()


def world_id(fy, sc, info, design, rep):
    return f"{fy}|{sc}|{info}|{design}|r{rep:03d}"


def run_world(task):
    fy, sc, info, design, rep, lofo = task
    wid = world_id(fy, sc, info, design, rep); t0 = time.perf_counter()
    try:
        F = L.load_field(fy)
        if sc == "flat":                                                   # smoke / timing only
            Ypot5 = np.tile(F["y"][:, None], (1, 5)); lat = {}
        else:
            Ypot5, lat = L.potential_table(F, sc, info, rep, lofo)
        rates, base, A, pi, strata, col = L.assign(F, design, rep)
        Yp = Ypot5[:, col]; n = F["n"]
        Yobs = Yp[np.arange(n), A]                                         # the observed table: one planted yield per cell
        # ---- method (observed data only)
        D = L.npact_decide(fy, list(F["ids"]), F["X"], rates, A, Yobs, F["train"], base, pi, strata, f"plasmode|{wid}")
        t_fit = time.perf_counter() - t0
        # ---- scorer (truth)
        cal = ~F["train"]; ci = np.array(sorted(np.flatnonzero(cal), key=lambda i: F["ids"][i]))
        dec = {"d": D["d"][ci], "s": D["s"][ci], "tau": D["tau"][ci], "delta": D["delta"], "lam": D["lam"]}
        st = None if strata is None else strata[ci]
        out, ctx = L.score_world(dec, Yp[ci], A[ci], st, rates, base, L.rng_of(f"{wid}|redraw"), M_REDRAWS)
        rows = {f"{r}|{e}": v for (r, e), v in out.items()}
        loss_d = Yp[:, base][:, None] - Yp                                 # truth-side description of the planted table (all cells)
        tab = {"mean_loss_pct_by_rate": (100 * (loss_d / Yp[:, [base]]).mean(0)).tolist(),
               "share_cells_loss_gt_delta_at_next_lower": float((loss_d[:, base - 1] > D["delta"]).mean())}
        rec = {"world": wid, "field": fy, "scenario": sc, "info": info, "design": design, "rep": rep, "n": n,
               "n_train": int(F["train"].sum()), "rates": rates.tolist(), "cand_label": {str(e): v for e, v in D["cand_label"].items()},
               "ctx": ctx, "rules": rows, "latent": lat, "table": tab, "t_fit_s": round(t_fit, 2), "t_s": round(time.perf_counter() - t0, 2)}
        cells = {"world": wid, "cell_id": [str(F["ids"][i]) for i in ci], "stratum": (st.tolist() if st is not None else None),
                 "A": A[ci].tolist(), "d": dec["d"].tolist(), "s": [repr(float(v)) for v in dec["s"]], "tau": [repr(float(v)) for v in dec["tau"]],
                 "Y_d": [repr(float(Yp[i, D["d"][i]])) for i in ci], "Y_std": [repr(float(Yp[i, base])) for i in ci]}
        return {"rec": rec, "cells": cells}
    except Exception:
        return {"world": wid, "error": traceback.format_exc()}


def read_done(fp):
    done = set()
    if fp.exists():
        with gzip.open(fp, "rt", encoding="utf-8") as f:
            for l in f:
                try:
                    done.add(json.loads(l)["world"])
                except Exception:
                    break
    return done


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=("run", "smoke"))
    ap.add_argument("--spec"); ap.add_argument("--spec-sha"); ap.add_argument("--reps", type=int, default=0)
    ap.add_argument("--workers", type=int, default=12); ap.add_argument("--wall-hours", type=float, default=3.0)
    ap.add_argument("--worlds", type=int, default=6); a = ap.parse_args()
    assert 1 <= a.workers <= 12, "at most 12 worker processes"
    pins = L.check_pins(); t_start = time.time(); started = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    import multiprocessing as mp
    if a.mode == "smoke":
        fys = ["sec1east_2019", "sec35middle_2016", "henrys_2016", "sec1west_2016", "henrys_2018", "sec1east_2017"][: a.worlds]
        tasks = [(fy, "flat", "-", dsg, 0, None) for fy in fys for dsg in L.DESIGNS]
        with mp.get_context("spawn").Pool(min(a.workers, len(tasks)), initializer=_init) as pool:
            res = list(pool.imap_unordered(run_world, tasks, chunksize=1))
        errs = [r for r in res if "error" in r]; assert not errs, errs[0]["error"]
        ts = {r["rec"]["world"]: (r["rec"]["t_s"], r["rec"]["t_fit_s"]) for r in res}
        wall = time.time() - t_start
        summ = {"mode": "smoke (flat table: observed yield at every rate; timing only, no plasmode outcome)", "utc_start": started,
                "wall_s": round(wall, 1), "workers": min(a.workers, len(tasks)), "per_world_s": ts,
                "mean_world_s": float(np.mean([v[0] for v in ts.values()])), "max_world_s": float(np.max([v[0] for v in ts.values()]))}
        (OUT / "SMOKE_TIMING.json").write_text(json.dumps(summ, indent=1), encoding="utf-8"); print(json.dumps(summ, indent=1)); return 0
    # ---- run
    released = {"852f0667f19ade5c72935937e54eeb1c20c49fdd137c72fe1cb46f32bc5765c0": "41854a8155a7ffc0cc91bafd0d6e9b2b96a53d40a47f8ae3c5ce92ad733dddb8"}   # [release 1.1.0] the shipped spec differs from the logged one only in a project name removed for anonymous review
    assert a.spec and a.spec_sha and L.sha(a.spec) == released.get(a.spec_sha, a.spec_sha), "spec sha mismatch"
    assert a.spec_sha in FREEZE_LOG.read_text(encoding="utf-8"), "spec sha not in the freeze log"
    assert a.reps >= 1
    lofo = {fy: L.lofo_fit(fy) for fy in L.FIELDS}
    (OUT / "LOFO_FITS.json").write_text(json.dumps(lofo, indent=1), encoding="utf-8")
    tasks = []
    for rep in range(1, a.reps + 1):                                       # replicate-major order: complete replicate blocks first
        for fy in L.FIELDS:
            for sc, info in L.SCENARIOS:
                for dsg in L.DESIGNS:
                    tasks.append((fy, sc, info, dsg, rep, lofo[fy] if sc == "lofo" else None))
    WF, CF = OUT / "PLASMODE_WORLDS.jsonl.gz", OUT / "PLASMODE_CELLS.jsonl.gz"   # [release]
    done = read_done(WF); todo = [t for t in tasks if world_id(*t[:5]) not in done]
    print(f"worlds {len(tasks)}, done {len(done)}, to run {len(todo)}, workers {a.workers}", flush=True)
    n = 0; stopped = False; tsum = 0.0
    with mp.get_context("spawn").Pool(a.workers, initializer=_init, maxtasksperchild=100) as pool, \
            gzip.open(WF, "at", encoding="utf-8") as fw, gzip.open(CF, "at", encoding="utf-8") as fc:
        for res in pool.imap(run_world, todo, chunksize=1):
            if "error" in res:
                print("ERROR", res["world"], res["error"], flush=True); pool.terminate(); return 3
            fw.write(json.dumps(res["rec"], default=float) + "\n"); fc.write(json.dumps(res["cells"]) + "\n"); n += 1; tsum += res["rec"]["t_s"]
            if n % 100 == 0:
                fw.flush(); fc.flush()
                print(f"{n}/{len(todo)} worlds, {time.time() - t_start:.0f}s wall, mean {tsum / n:.1f}s/world", flush=True)
            if time.time() - t_start > a.wall_hours * 3600:
                stopped = True; pool.terminate(); print("WALL reached: stopped", flush=True); break
    meta = {"script": Path(__file__).name, "script_sha256": L.sha(__file__), "lib_sha256": L.sha(HERE / "plasmode_lib.py"), "pins": pins,
            "spec": str(a.spec), "spec_sha256": a.spec_sha, "reps": a.reps, "workers": a.workers, "M_redraws": M_REDRAWS,
            "utc_start": started, "utc_end": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "wall_s": round(time.time() - t_start, 1),
            "worlds_planned": len(tasks), "worlds_written_this_launch": n, "stopped_at_wall": stopped,
            "cpu_s_sum_worlds": round(tsum, 1), "python": sys.version.split()[0], "numpy": np.__version__}
    import sklearn; meta["sklearn"] = sklearn.__version__
    (OUT / f"RUN_META_{time.strftime('%Y%m%dT%H%M%SZ', time.gmtime())}.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
    print("DONE", json.dumps(meta), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

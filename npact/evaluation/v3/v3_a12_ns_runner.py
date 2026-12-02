"""R4 OPTION B (DEV-R4-54) RUNNER ENTRY for H2 (incl. pure-S2 with arms T / TS, folding in the DEV-R4-39 fix) and H1 cheap / costly,
under generator namespace "V4". NEW module; imports v3_a12_ns FIRST; the pinned task function v3_a12_runner.task (c38dec60) is called
UNCHANGED through a thin wrapper that asserts NS == "V4" at the start of every task. Tasks: H1 exactly v3_a12_runner.build_tasks; H2 the
same selector (runner l.165) and labels, but pureS2 arms ('T', 'TS') (DEV-R4-39 ruling) instead of the broken ('T', 'S').
Output root: runs/a12/v4ns/ (V3 run folders under runs/a12/v4/ are never read or written). Row format identical to the runner's;
routing: H2 pureS2 rows -> <root>/pureS2_fix/, other H2 rows -> <root>/H2_cheap/, H1 -> <root>/H1_<stage>/ (the folder layout exporter v3
reads). Resumable by meta lines per folder; progress lines only.
Usage: python -I -W ignore v3/v3_a12_ns_runner.py --hyp H2|H1 [--stage cheap|costly] --reps 1000-1499 --calib <json> --workers 22 --P 16"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys  # noqa: E402
from pathlib import Path  # noqa: E402

HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
import v3_a12_ns as NSM  # noqa: E402  (sets the namespace; MUST precede every generator use)
import argparse  # noqa: E402
import gzip  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402

import v3_a12_runner as RN  # noqa: E402

ROOT_OUT = HERE / "runs" / "a12" / "v4ns"


def task(args):
    NSM.assert_ns()
    return RN.task(args)


def build(hyp, stage, reps, calib, P, rho_grid):
    import v3_sim_driver as SD
    if hyp == "H1":
        return RN.build_tasks(hyp, stage, reps, calib, None, P, rho_grid, False)
    grid = SD.load_grid(); T = []
    cids = sorted(c for c, e in grid.items() if e["knob"] == "K0_base" and c.startswith("A-field:") and c.split("|")[1] in ("D2", "D3"))   # == runner l.165
    for lab in rho_grid:
        arms = ("T", "TS") if lab == "pureS2" else ("T", "TS", "TP", "TPS")                                            # DEV-R4-39
        T += [(hyp, stage, c, r, grid[c], arm, None, lab, calib, None, P, False) for c in cids for r in reps for arm in arms]
    return T


def folder(t):
    hyp, stage, lab = t[0], t[1], t[7]
    return ("pureS2_fix" if lab == "pureS2" else "H2_cheap") if hyp == "H2" else f"H1_{stage}"


def done_keys(d):
    done = set()
    for p in d.glob("rows_*.jsonl.gz"):
        try:
            with gzip.open(p, "rt", encoding="utf-8") as fh:
                for line in fh:
                    r = json.loads(line)
                    if r.get("_meta"):
                        done.add((r["config"], r["rep"], r["arm"], str(r["rho_label"])))
        except (EOFError, OSError):
            pass
    return done


def main():
    import multiprocessing as mp
    ap = argparse.ArgumentParser(); ap.add_argument("--hyp", required=True, choices=("H1", "H2")); ap.add_argument("--stage", default="cheap", choices=("cheap", "costly"))
    ap.add_argument("--reps", required=True); ap.add_argument("--calib", required=True); ap.add_argument("--workers", type=int, default=22); ap.add_argument("--P", type=int, default=16)
    ap.add_argument("--rho-grid", default="zero,calibrated,v11like,pureS2"); a = ap.parse_args()
    NSM.assert_ns(); lo, hi = map(int, a.reps.split("-")); assert lo >= 500, "confirmatory reps must be disjoint from 0-499"
    calib = json.loads(Path(a.calib).read_text(encoding="utf-8")); rho_grid = [s.strip() for s in a.rho_grid.split(",")]
    T = build(a.hyp, a.stage, list(range(lo, hi + 1)), calib, a.P, rho_grid)
    folders = sorted({folder(t) for t in T}); done = {}
    for f in folders:
        (ROOT_OUT / f).mkdir(parents=True, exist_ok=True); done[f] = done_keys(ROOT_OUT / f)
    T = [t for t in T if (t[2], t[3], t[5], str(t[7])) not in done[folder(t)]]
    print(f"tasks {len(T)} (done {sum(len(v) for v in done.values())})", flush=True)
    stamp = f"{os.getpid()}_{int(time.time())}"; fhs = {f: gzip.open(ROOT_OUT / f / f"rows_{stamp}.jsonl.gz", "at", encoding="utf-8") for f in folders}
    t0 = time.time(); n = 0
    try:
        with mp.get_context("spawn").Pool(a.workers, maxtasksperchild=100) as pool:
            for (meta, rows, err), t in zip(pool.imap(task, T, chunksize=1), T):
                n += 1; f = folder(t)
                if err:
                    with open(ROOT_OUT / f / "ERRORS.log", "a", encoding="utf-8") as ef:
                        ef.write(json.dumps(meta) + "\n" + err + "\n")
                else:
                    for r in rows:
                        fhs[f].write(json.dumps(r, default=str) + "\n")
                    fhs[f].write(json.dumps({"_meta": True, **meta}, default=str) + "\n"); fhs[f].flush()
                if n % 100 == 0 or n == len(T):
                    el = time.time() - t0; print(f"{n}/{len(T)} {el:.0f}s eta {el / n * (len(T) - n):.0f}s", flush=True)
    finally:
        for fh in fhs.values():
            fh.close()


if __name__ == "__main__":
    main()

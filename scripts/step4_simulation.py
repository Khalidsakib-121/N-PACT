"""Step 4 - controlled simulation: generator + one world end to end, and the primary simulation table from the frozen inference.

(a) world   Generates ONE world of the confirmatory (A12) study with the simulation generator v1.2b (namespace V4) and analyses it
            with the pinned runner task (npact/evaluation/v3/v3_a12_ns_runner.task -> v3_a12_runner.task: hash split, 16-order
            symmetrised learner, rule (3) and every comparator of the hypothesis), exactly as the production run did. Its R_cert
            (true_fail_unobs of rule (3), policy V3-CRC) is compared with the archived per-world value in
            data/simulation/a12_export/validity.csv.gz. Default world: hypothesis H2, A-field:sec1east_2017|D2|K0_base, rep 1005,
            arm T (imagery-free arm), calibrated rho; about 1 min.
(b) table   Rebuilds the slot values of the frozen A12 decision (main Table IV and the H1/H2/H5 sentences) from the archived
            inference file data/simulation/A12_INFER.json with npact/evaluation/v3/v3_a12_decision.py (unchanged); A12_SLOTS.csv
            must equal expected/step4/A12_SLOTS.csv byte for byte. < 5 s.
Full runs (not part of the test; many CPU hours): see `--commands`.
Usage: python -I -B scripts/step4_simulation.py [--config C] [--rep R] [--arm T] [--hyp H2] [--skip-world] [--commands]"""
import argparse
import gzip
import csv
import json
import math
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _repo  # noqa: E402

_repo.use_v3()

COMMANDS = """Full controlled-simulation runs (from the repository root; outputs go to npact/evaluation/v3/runs/...):
  confirmatory A12 study, 60 configurations x 500 worlds (hypothesis H1, cheap comparator set), namespace V4:
    python -I -W ignore npact/evaluation/v3/v3_a12_ns_runner.py --hyp H1 --stage cheap --reps 1000-1499 --calib data/simulation/V4_CALIB_RUNNER.json --workers <n> --P 16
  H1 costly comparators (P9, P9-full, P10, P11; 100 worlds):
    python -I -W ignore npact/evaluation/v3/v3_a12_ns_runner.py --hyp H1 --stage costly --reps 1000-1099 --calib data/simulation/V4_CALIB_RUNNER.json --workers <n> --P 16
  H2 (imagery arms T / TS / TP / TPS at four rho labels):
    python -I -W ignore npact/evaluation/v3/v3_a12_ns_runner.py --hyp H2 --reps 1000-1499 --calib data/simulation/V4_CALIB_RUNNER.json --workers <n> --P 16
  then: v3_a12_export.py export --rows npact/evaluation/v3/runs/a12/v4ns --out <dir>; v3_a12_infer.py (see its docstring); v3_a12_decision.py run --infer <A12_INFER.json> --out <dir>
  first-generator grid (v1.1 generator, CONFIG_GRID.json; stage 1 = all configurations, cheap comparators):
    python -I -W ignore npact/evaluation/v3/v3_sim_driver.py --stage 1 --expect-grid 72372dcc --workers <n>
The production runs used 20-22 worker processes for several days in total; a single world takes about 1 min on one core."""


def world(a):
    import v3_a12_ns_runner as NR                        # imports v3_a12_ns first: generator namespace "V4"
    import v3_sim_driver as SD
    grid = SD.load_grid(); calib = json.loads((_repo.SIMD / "V4_CALIB_RUNNER.json").read_text(encoding="utf-8"))
    assert a.config in grid, a.config
    t0 = time.time()
    meta, rows, err = NR.task((a.hyp, "cheap", a.config, a.rep, grid[a.config], a.arm, None, a.rho, calib, None, 16, False))
    assert err is None, err
    res = {"world": {"hyp": a.hyp, "config": a.config, "rep": a.rep, "arm": a.arm, "rho_label": a.rho}, "meta": meta, "wall_s": round(time.time() - t0, 1),
           "V3-CRC": {}}
    for r in rows:
        if r["policy"] == "V3-CRC":
            res["V3-CRC"][f"{float(r['eps']):.2f}"] = {k: r.get(k) for k in ("lambda_hat", "true_fail_unobs", "true_fail_obs", "true_risk_cal",
                                                                             "true_n_saved_cal", "n_saved_cert", "true_prescribed_share_cal", "candidate_set")}
    arch = {}
    with gzip.open(_repo.SIMD / "a12_export" / "validity.csv.gz", "rt", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            if r["arm"] == a.arm and r["config"] == a.config and int(r["rep"]) == a.rep:
                arch[r["eps"]] = float(r["R_cert"])
    res["archived_R_cert"] = arch
    checks = []
    for e in ("0.10", "0.20"):
        got = res["V3-CRC"][e]["true_fail_unobs"]; got = 0.0 if got is None or (isinstance(got, float) and math.isnan(got)) else float(got)
        res["V3-CRC"][e]["R_cert"] = got
        if arch:
            checks.append((f"world R_cert eps {e} == archived validity.csv", abs(got - arch[e]) <= 1e-12, f"{got} vs {arch[e]}"))
    if not arch:
        checks.append(("archived value available", a.hyp != "H2" or a.rho != "calibrated", "validity.csv holds H2 calibrated-rho worlds only"))
    (_repo.out_dir("step4") / "WORLD.json").write_text(json.dumps(res, indent=1, default=str), encoding="utf-8")
    print(json.dumps({"world": res["world"], "wall_s": res["wall_s"], "V3-CRC": res["V3-CRC"], "archived_R_cert": arch}, indent=1, default=str))
    return checks


def table():
    import v3_a12_decision as D
    D.CONTRACT = _repo.SIMD / "contract"; D.REQUIRED = D.CONTRACT / "A12_SLOTS_REQUIRED_v24c.csv"; D.MOCKDEC = D.CONTRACT / "A12_DECISION_MOCK.json"
    infer = _repo.SIMD / "A12_INFER.json"; out = _repo.out_dir("step4") / "a12_decision"
    D.write(json.loads(infer.read_text(encoding="utf-8")), out, _repo.sha(infer))
    return [("A12_SLOTS.csv == expected (Table IV slot values)", _repo.sha(out / "A12_SLOTS.csv") == _repo.sha(_repo.EXPECTED / "step4" / "A12_SLOTS.csv"), _repo.sha(out / "A12_SLOTS.csv")[:16]),
            ("A12_DECISION.json == expected", json.loads((out / "A12_DECISION.json").read_text(encoding="utf-8")) == json.loads((_repo.EXPECTED / "step4" / "A12_DECISION.json").read_text(encoding="utf-8")), "A12_DECISION.json")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--hyp", default="H2", choices=("H1", "H2")); ap.add_argument("--config", default="A-field:sec1east_2017|D2|K0_base")
    ap.add_argument("--rep", type=int, default=1005); ap.add_argument("--arm", default="T"); ap.add_argument("--rho", default="calibrated")
    ap.add_argument("--skip-world", action="store_true"); ap.add_argument("--commands", action="store_true")
    a = ap.parse_args()
    if a.hyp == "H1":
        a.arm = "TPS"
    if a.commands:
        print(COMMANDS); return 0
    checks = [] if a.skip_world else world(a)
    checks += table()
    print(COMMANDS)
    return _repo.report("step4", checks)


if __name__ == "__main__":
    sys.exit(main())

"""Step 3 - the frozen-rule verdict on henrys 2018 (prospectively frozen analysis; Table II / Sec. VI of the paper).

Runs the archived production analysis npact/evaluation/v3/v3_a12_h18.py unchanged (load_design / analyse, as its 'run' mode does):
order-symmetrised quantile learner (two ensembles of 64 column orders, sklearn HistGradientBoosting), trained on the 38 henrys 2018
TRAIN cells plus the 369 cells of the four development field-years; tau = q50(u, a_std) - delta; rule (3) on the 74 calibration
cells (missing yields as failures); cross-fit verdict. Data folders are pointed at data/real/ at run time.
Usage: python -I -B scripts/step3_h18_verdict.py        Runtime: about 6 min (one core)
Output: outputs/step3/H18_VERDICT.json; compared with expected/step3/H18_VERDICT.json on every field except the run's own
provenance (outcomes_file, wall_s, created_utc)."""
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _repo  # noqa: E402

RD, H = _repo.redirect_real()
import pandas as pd  # noqa: E402

VOLATILE = ("outcomes_file", "wall_s", "created_utc")


def main():
    outcomes = _repo.PREP / "H18_OUT_112.csv"
    cells, *_ = H.load_design(); O = pd.read_csv(outcomes).set_index("cell_id")
    y = O.reindex(cells).yield_bu_ac.to_numpy(float); t0 = time.time(); out = H.analyse(y)
    out.update({"outcomes_file": "data/real/runs/a12/henrys2018_prep/H18_OUT_112.csv", "outcomes_sha256": _repo.sha(outcomes),
                "wall_s": round(time.time() - t0, 1), "code_sha256": _repo.sha(Path(H.__file__)),
                "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())})
    p = _repo.out_dir("step3") / "H18_VERDICT.json"; p.write_text(json.dumps(out, indent=1, default=str), encoding="utf-8")
    got = json.loads(p.read_text(encoding="utf-8")); exp = json.loads((_repo.EXPECTED / "step3" / "H18_VERDICT.json").read_text(encoding="utf-8"))
    e2 = got["per_eps"]["0.2"]; e1 = got["per_eps"]["0.1"]
    print(f"delta = {got['delta']:.4f} bu/ac | eps 0.10: {e1['label']} | eps 0.20: {e2['primary_label']}; lambda-hat (deployed) = "
          f"{e2['ensembles']['1']['lambda_hat_deployed']}; prescribed share of CAL = {e2['ensembles']['1']['prescribed_share_cal']}")
    diff = sorted(k for k in set(got) | set(exp) if k not in VOLATILE and got.get(k) != exp.get(k))
    checks = [("eps 0.10 infeasible by design", e1["label"] == "certification infeasible by design", e1["label"]),
              ("eps 0.20: lambda-hat = inf, nothing prescribed, label INCONCLUSIVE, ensembles agree",
               e2["ensembles"]["1"]["lambda_hat_deployed"] == "inf" and e2["ensembles"]["1"]["prescribed_share_cal"] == 0.0
               and e2["primary_label"] == "INCONCLUSIVE" and e2["ensembles_agree"], e2["primary_label"]),
              ("all non-volatile fields == expected/step3/H18_VERDICT.json", not diff, diff or "identical")]
    return _repo.report("step3", checks)


if __name__ == "__main__":
    sys.exit(main())

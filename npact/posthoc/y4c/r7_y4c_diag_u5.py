"""POST HOC diagnostic (written after the Y4C summary flagged U5 T1 in the self-check): is the U5 T1 difference between Y4C
(B = 12 training draws) and the original Y4 explained by a rare training-draw mode (empty maps) absent from b = 0..11?
Reads the original Y4 per-draw rows and the Y4C rows. Writes Y4C_DIAG_U5.json."""
import gzip
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import r7_y4c_summary as S  # noqa: E402

OUT = S.OUT   # [release] output folder
orig = S.read_orig(); res = {}
for u in ("U5", "U1", "U6", "U7"):
    for tb in ("T0", "T1"):
        for e in (0.1, 0.2):
            rows = sorted(((k[1], v) for k, v in orig.items() if k[0] == u and k[2] == tb and k[3] == e and k[4] == "CertiN"), key=lambda x: x[0])
            if not rows:
                continue
            t = np.array([x[0] for x in rows]); R = np.array([x[1]["R"] for x in rows], float); ne = np.array([x[1]["nonempty"] for x in rows], bool)
            up = np.array([x[1]["u_plus"] for x in rows], float)
            nb = (~ne)
            res[f"{u}|{tb}|{e}"] = {"N": len(R), "share_empty": float(nb.mean()), "share_empty_t_lt_12": float(nb[t < 12].mean()),
                                    "n_empty_t_lt_12": int(nb[t < 12].sum()), "R_mean_all": float(R.mean()), "R_mean_nonempty": float(R[ne].mean()) if ne.any() else None,
                                    "R_mean_t_lt_12": float(R[t < 12].mean()), "u_plus_mean_empty": float(up[nb].mean()) if nb.any() else None,
                                    "u_plus_mean_nonempty": float(up[ne].mean()) if ne.any() else None,
                                    "R_mean_all_x_scaled_if_no_empty": float(R[ne].mean()) if ne.any() else None,
                                    "R_se_nonempty": float(R[ne].std(ddof=1) / math.sqrt(ne.sum())) if ne.sum() > 1 else None,
                                    "prob_no_empty_in_12_draws": float((1 - nb.mean()) ** 12)}
# Y4C: per-b non-empty and R-bar for U5 T1
tasks, _, _, _ = S.read_run((sorted(OUT.glob("Y4C_ROWS_*.jsonl.gz")) or sorted((S.PP.FROZEN / "runs" / "y4c").glob("Y4C_ROWS_*.jsonl.gz")))[-1])
for e in (0.1, 0.2):
    k = f"T1|{e}|CertiN"
    res[f"Y4C U5 {k}"] = [{"b": b, "R_bar_b": tasks[("U5", b)]["agg"][k]["R_mean"], "P_nonempty_b": tasks[("U5", b)]["agg"][k]["n_nonempty"] / tasks[("U5", b)]["agg"][k]["M"],
                           "n_cal_rec_dL_T1": tasks[("U5", b)]["diag"]["n_cal_rec_dL_T1"]} for b in range(12)]
(OUT / "Y4C_DIAG_U5.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
for k, v in res.items():
    print(k, v if not isinstance(v, list) else [(x["b"], round(x["R_bar_b"], 4), round(x["P_nonempty_b"], 4), x["n_cal_rec_dL_T1"]) for x in v])
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

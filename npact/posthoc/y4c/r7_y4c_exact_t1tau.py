"""POST HOC exact check (written after the Y4C summary; not in the spec): on T1tau every CAL cell recommended d_L fails at d_L, so
for an L1 unit (one group = the CAL cells recommended d_L, n_rec of them, fixed given training draw b) the conditional risk of rule (3)
has a closed form. With k ~ Hypergeometric(n_C, k_C, n_rec) observed and u = n_rec - k unobserved recommended cells, rule (3) admits
the largest nf with (nf + 1)/(k + 1) <= eps (+1e-12, as in v3_core.crc_fixedcount), i.e. r = max{j : j/(k+1) <= eps + 1e-12}
observed failures above lambda-hat; the unobserved cells above the r-th observed one are cut and all fail, so E[R | k] = r/(k+1)
if u > 0 (negative hypergeometric mean r u/(k+1), divided by u), else 0. Also holds for NC-i: E[R | k] = 1{u > 0}.
Compares with the Monte Carlo R-bar_b (M = 4,000) per (unit, b, eps). Assumes no ties among the recommended cells' margins.
Writes Y4C_EXACT_T1TAU.json."""
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.stats import hypergeom

sys.path.insert(0, str(Path(__file__).resolve().parent))
import r7_y4c_summary as S  # noqa: E402

OUT = S.OUT   # [release] output folder


def k_rule(n):
    return max(n // 2, 9) if n >= 10 else (max(n // 2, 4) if n >= 5 else n // 2)


tasks, _, _, _ = S.read_run((sorted(OUT.glob("Y4C_ROWS_*.jsonl.gz")) or sorted((S.PP.FROZEN / "runs" / "y4c").glob("Y4C_ROWS_*.jsonl.gz")))[-1])
rows = []; zs = {"CertiN": [], "NC-i": []}
for uid, fy, pop, law in S.UNITS:
    if law != "L1":
        continue
    for b in range(12):
        t = tasks[(uid, b)]; nC = t["diag"]["n_cal"]; kC = k_rule(nC); nrec = t["diag"]["n_cal_rec_dL_T1"]
        ks = np.arange(0, nrec + 1); pk = hypergeom.pmf(ks, nC, kC, nrec)
        for e in t["eps_feasible"]:
            r = np.array([max([j for j in range(0, k + 2) if j / (k + 1) <= e + 1e-12]) for k in ks])
            ex_c = float(np.sum(pk * np.where(nrec - ks > 0, r / (ks + 1), 0.0)))
            ex_i = float(np.sum(pk * (nrec - ks > 0)))
            for nm, ex in (("CertiN", ex_c), ("NC-i", ex_i)):
                a = t["agg"][f"T1tau|{e}|{nm}"]; se = (a["R_sd"] or 0) / math.sqrt(a["M"])
                z = (a["R_mean"] - ex) / se if se > 0 else (0.0 if abs(a["R_mean"] - ex) < 1e-12 else math.inf)
                rows.append({"unit": uid, "b": b, "eps": e, "rule": nm, "n_C": nC, "k_C": kC, "n_rec": nrec, "exact": ex, "mc": a["R_mean"], "se": se, "z": z})
                zs[nm].append(z)
out = {"what": "POST HOC exact check of T1tau conditional risk, L1 units", "rows": rows}
for nm, z in zs.items():
    z = np.array([v for v in z if np.isfinite(v)]); zi = [v for v in zs[nm] if not np.isfinite(v)]
    out[nm] = {"n": len(zs[nm]), "n_finite": len(z), "n_infinite": len(zi), "max_abs_z": float(np.abs(z).max()), "n_abs_z_gt_3": int((np.abs(z) > 3).sum()),
               "n_abs_z_gt_1.96": int((np.abs(z) > 1.96).sum()), "mean_z": float(z.mean()), "sd_z": float(z.std(ddof=1)),
               "max_exact": float(max(r["exact"] for r in rows if r["rule"] == nm))}
    print(nm, out[nm])
ce = [r for r in rows if r["rule"] == "CertiN"]
print("CertiN max exact value / eps:", max((r["exact"] / r["eps"], r["unit"], r["b"], r["eps"]) for r in ce))
(OUT / "Y4C_EXACT_T1TAU.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

"""Compare the official scores with the clean-room scores, row by row (field_year x eps).
Usage: python -I compare_scores_a.py <official SCORES.csv> <ORACLE_SCORES.csv> <out_json>
Exit 0 = every compared column agrees within 1e-9 (text columns exactly); exit 1 otherwise."""
import json, pathlib, sys
import numpy as np
import pandas as pd

sys.stdout.reconfigure(encoding="utf-8")
A = pd.read_csv(sys.argv[1], keep_default_na=False, na_values=[""]); B = pd.read_csv(sys.argv[2], keep_default_na=False, na_values=[""])
OUT = pathlib.Path(sys.argv[3]); assert not OUT.exists()
NUM = ["n", "n_cal", "lam", "nonempty", "share_cut_cal", "n_saved_cal", "R_realized", "u_plus", "R_cert_mc", "R_cert_mc_se", "share_draws_nonempty",
       "mean_true_loss", "share_true_loss_gt_delta", "shortfall_at_std_cal", "oracle_saved_cal", "delta", "lam_check_equal"]
for d in (A, B):
    d["eps"] = d["eps"].round(6)
m = A.merge(B, on=["field_year", "eps"], suffixes=("_off", "_cr"), validate="one_to_one")
rep = {"rows_official": len(A), "rows_cleanroom": len(B), "rows_matched": len(m), "columns": {}}
ok = len(m) == len(A) == len(B)
for c in NUM:
    x = pd.to_numeric(m[c + "_off"], errors="coerce").to_numpy(float); y = pd.to_numeric(m[c + "_cr"], errors="coerce").to_numpy(float)
    both_nan = np.isnan(x) & np.isnan(y); same_inf = np.isinf(x) & np.isinf(y) & (np.sign(x) == np.sign(y))
    with np.errstate(invalid="ignore"):
        diff = np.where(both_nan | same_inf, 0.0, np.abs(x - y))
    bad = ~(diff <= 1e-9)
    rep["columns"][c] = {"max_abs_diff": float(np.nanmax(diff)) if np.isfinite(np.nanmax(diff)) else "inf-or-nan mismatch", "rows_differing": int(bad.sum()),
                         "fields_differing": sorted(set(m.field_year[bad]))[:8]}
    ok = ok and not bad.any()
sc = (m["scenario_off"].astype(str) == m["scenario_cr"].astype(str))
rep["columns"]["scenario"] = {"rows_differing": int((~sc).sum())}
ok = ok and bool(sc.all())
rep["verdict"] = "MATCH" if ok else "DIFFER"
OUT.write_text(json.dumps(rep, indent=1), encoding="utf-8")
print(rep["verdict"], "| rows", rep["rows_matched"])
for c, v in rep["columns"].items():
    if v.get("rows_differing"):
        print("  DIFF", c, v)
print("  largest differences:", {c: v.get("max_abs_diff") for c, v in rep["columns"].items() if c != "scenario"})
sys.exit(0 if ok else 1)

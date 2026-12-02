"""Compare official comparator scores (SCORES_CMP.csv) with the clean-room comparator scores (ORACLE_SCORES_CMP.csv), keyed by
(field_year, method, eps). Columns compared: realized quantities for all methods; R_cert_mc / se / share_draws_nonempty only where the
clean-room scorer recomputed them (not the text 'not recomputed'). Also reports the clean-room rule checks for IPWCRC.
Usage: python -I compare_cmp_a.py <SCORES_CMP.csv> <ORACLE_SCORES_CMP.csv> <out_json>   exit 0 = all compared values agree (1e-9)"""
import json, pathlib, sys
import numpy as np
import pandas as pd

sys.stdout.reconfigure(encoding="utf-8")
A = pd.read_csv(sys.argv[1], keep_default_na=False, na_values=[""]); B = pd.read_csv(sys.argv[2], keep_default_na=False, na_values=[""])
OUT = pathlib.Path(sys.argv[3]); assert not OUT.exists()
for d in (A, B):
    d["eps"] = pd.to_numeric(d["eps"]).round(6); d["method"] = d["method"].astype(str)
m = A.merge(B, on=["field_year", "method", "eps"], suffixes=("_off", "_cr"), validate="one_to_one")
REAL = ["nonempty", "share_cut_cal", "n_saved_cal", "R_realized", "u_plus", "mean_true_loss", "share_true_loss_gt_delta", "oracle_saved_cal"]
MC = ["R_cert_mc", "R_cert_mc_se", "share_draws_nonempty"]
rep = {"rows_official": len(A), "rows_cleanroom": len(B), "rows_matched": len(m), "columns": {}, "by_method_mc_compared": {}}
ok = len(m) == len(A) == len(B)


def cmp(col, mask):
    x = pd.to_numeric(m.loc[mask, col + "_off"], errors="coerce").to_numpy(float); y = pd.to_numeric(m.loc[mask, col + "_cr"], errors="coerce").to_numpy(float)
    both = np.isnan(x) & np.isnan(y)
    with np.errstate(invalid="ignore"):
        d = np.where(both, 0.0, np.abs(x - y))
    bad = ~(d <= 1e-9)
    return float(np.nanmax(d)) if len(d) else 0.0, int(bad.sum())


allrows = np.ones(len(m), bool)
for c in REAL:
    mx, nb = cmp(c, allrows); rep["columns"][c] = {"max_abs_diff": mx, "rows_differing": nb}; ok = ok and nb == 0
recomputed = m["R_cert_mc_cr"].astype(str) != "not recomputed"
for c in MC:
    mx, nb = cmp(c, recomputed.to_numpy()); rep["columns"][c] = {"max_abs_diff": mx, "rows_differing": nb, "rows_compared": int(recomputed.sum())}; ok = ok and nb == 0
for meth, g in m.groupby("method"):
    rep["by_method_mc_compared"][meth] = int((g["R_cert_mc_cr"].astype(str) != "not recomputed").sum())
for c in ("rule_reproduces_presc", "rule_lam_equal"):
    if c in B.columns:
        v = pd.to_numeric(B.loc[B.method == "IPWCRC", c], errors="coerce")
        rep[c + "_IPWCRC"] = {"rows": int(v.notna().sum()), "equal_1": int((v == 1).sum())}
rep["verdict"] = "MATCH" if ok else "DIFFER"
OUT.write_text(json.dumps(rep, indent=1), encoding="utf-8")
print(json.dumps(rep, indent=1))
sys.exit(0 if ok else 1)

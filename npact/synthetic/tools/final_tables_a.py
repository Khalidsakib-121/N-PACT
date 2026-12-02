"""Result tables of the final run from SCORES.csv (no number typed by hand).
Table M: response scenario x information level x eps, pooled over the three field sizes (18 fields per row).
Table S: the same by field size (6 fields per row). Also overall checks.
Usage: python -I final_tables_a.py <SCORES.csv> <design_manifest.json> <out_dir>"""
import json, pathlib, sys
import numpy as np
import pandas as pd

sys.stdout.reconfigure(encoding="utf-8")
S = pd.read_csv(sys.argv[1], keep_default_na=False, na_values=[""]); man = json.loads(pathlib.Path(sys.argv[2]).read_text(encoding="utf-8"))
OUT = pathlib.Path(sys.argv[3]); OUT.mkdir(parents=True, exist_ok=True)
meta = pd.DataFrame(man["primary"])[["field_year", "response_scenario", "information_level"]]
for c in S.columns:
    if c not in ("field_year", "scenario"):
        S[c] = pd.to_numeric(S[c], errors="coerce")
S["eps"] = S.eps.round(2)
S = S.merge(meta, on="field_year", validate="many_to_one")
assert len(S) == 216 and S.field_year.nunique() == 108
S["viol"] = ((S.R_cert_mc - S.eps) > 3 * S.R_cert_mc_se).astype(int)
S["above_eps"] = (S.R_cert_mc > S.eps).astype(int)
S["n_presc"] = (S.share_cut_cal * S.n_cal).round().astype(int)


def table(keys):
    g = S.groupby(keys, sort=False)
    T = pd.DataFrame({
        "fields": g.size(), "nonempty": g.nonempty.sum().astype(int),
        "share_cut_pct": 100 * g.share_cut_cal.mean(), "N_saved": g.n_saved_cal.mean(), "N_saved_min": g.n_saved_cal.min(), "N_saved_max": g.n_saved_cal.max(),
        "oracle_saved": g.oracle_saved_cal.mean(), "Rcert_mean": g.R_cert_mc.mean(), "Rcert_max": g.R_cert_mc.max(), "se_max": g.R_cert_mc_se.max(),
        "viol_3se": g.viol.sum().astype(int), "above_eps": g.above_eps.sum().astype(int), "R_realized_max": g.R_realized.max(),
        "shortfall_at_std_pct": 100 * g.shortfall_at_std_cal.mean(),
        # pooled over the prescribed calibration cells of the row's fields
        "true_loss_presc": g.apply(lambda z: np.nansum(z.mean_true_loss * z.n_presc) / max(z.n_presc.sum(), 1) if z.n_presc.sum() else np.nan, include_groups=False),
        "loss_gt_delta_pct": g.apply(lambda z: 100 * np.nansum(z.share_true_loss_gt_delta * z.n_presc) / max(z.n_presc.sum(), 1) if z.n_presc.sum() else np.nan, include_groups=False),
        "n_presc_cells": g.n_presc.sum(), "n_cal_cells": g.n_cal.sum().astype(int), "delta_mean": g.delta.mean()})
    return T


order_s = ["surplus", "heterogeneous", "limited"]; order_l = ["high", "low"]
S["response_scenario"] = pd.Categorical(S.response_scenario, order_s, ordered=True); S["information_level"] = pd.Categorical(S.information_level, order_l, ordered=True)
S = S.sort_values(["response_scenario", "information_level", "n", "eps", "field_year"])
M = table(["response_scenario", "information_level", "eps"]); M = M[M.fields > 0]
B = table(["response_scenario", "information_level", "n", "eps"]); B = B[B.fields > 0]
A = table(["eps"])
R = table(["response_scenario", "eps"]); R = R[R.fields > 0]
with pd.option_context("display.width", 280, "display.max_columns", 40, "display.max_rows", 400, "display.float_format", lambda v: f"{v:.3f}"):
    print("== TABLE M (pooled over sizes; 18 fields per row)"); print(M)
    print("== BY RESPONSE SCENARIO (36 fields per row)"); print(R[["fields", "nonempty", "share_cut_pct", "N_saved", "oracle_saved", "Rcert_max", "viol_3se", "loss_gt_delta_pct"]])
    print("== ALL FIELDS"); print(A[["fields", "nonempty", "share_cut_pct", "N_saved", "oracle_saved", "Rcert_mean", "Rcert_max", "se_max", "viol_3se", "above_eps", "R_realized_max"]])
    print("== TABLE S (by size; 6 fields per row)"); print(B[["fields", "nonempty", "share_cut_pct", "N_saved", "oracle_saved", "Rcert_max", "viol_3se", "true_loss_presc", "loss_gt_delta_pct", "shortfall_at_std_pct"]])
kw = dict(lineterminator="\n")
M.reset_index().to_csv(OUT / "TABLE_M.csv", index=False, **kw); B.reset_index().to_csv(OUT / "TABLE_S.csv", index=False, **kw)
A.reset_index().to_csv(OUT / "TABLE_ALL.csv", index=False, **kw); R.reset_index().to_csv(OUT / "TABLE_RESPONSE.csv", index=False, **kw)
# rank of the realized share among its re-draws (design sanity check): share of draws with R >= realized, where available
if "share_draws_R_ge_realized" in S.columns:
    u = S.share_draws_R_ge_realized.dropna()
    print("== realized-share position among re-draws: n", len(u), "min", round(float(u.min()), 4), "share below 0.025:", round(float((u < 0.025).mean()), 3),
          "share below 0.05:", round(float((u < 0.05).mean()), 3))

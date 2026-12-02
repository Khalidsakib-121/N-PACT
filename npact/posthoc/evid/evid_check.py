"""Second, separately written computation of the headline numbers of EVID_SPEC.md from the raw Y1 files (pandas; shares no code with
evid_budget.py; a computational cross-check, not a replication by a separate team).
Run: python -I -B evid_check.py <Y1_ROWS.jsonl.gz> <Y1_ARM_CELLS.csv.gz> <folder with EVID_BUDGET.json>"""
import gzip
import json
import re
import sys
import numpy as np
import pandas as pd
import scipy.stats as sst

rows_fp, cells_fp, folder = sys.argv[1:4]

# 1. savings per world
rec = []
for line in gzip.open(rows_fp, "rt", encoding="utf-8"):
    d = json.loads(line)
    if d.get("_arms"):
        lev = d["arms"]["0.2"]
        rec.append(dict(config=d["config"], rep=d["rep"], rule=lev["CertiN-V3-CRC"]["n_saved_U"], bud=lev["B0r"]["n_saved_U"], pres=bool(lev["CertiN-V3-CRC"]["nonempty_cal"])))
df = pd.DataFrame(rec)
df["geo"] = df.config.str.extract(r"^([^|]+)\|")[0]
df["des"] = df.config.str.extract(r"\|(D\d)\|")[0]
df["gap"] = df.rule - df.bud

# 2. feasible or not, from the stored cells: the floor is compared in integers, sum_g u_g * L/(k_g+1) * 5 <= U * L
usecols = ["config", "rep", "eps", "stratum", "d_rec", "A_assigned", "cal", "g", "in_U"]
c = pd.read_csv(cells_fp, usecols=usecols, dtype={"stratum": str, "g": str})
c = c[(np.isclose(c.eps, 0.2)) & (c.cal == 1)]
stored = c.groupby(["config", "rep"]).size().rename("ncal").reset_index()
c = c[c.g != "-inf"].copy()
c["hit"] = (c.d_rec == c.A_assigned).astype(int)
assert ((c.hit == 0).astype(int) == c.in_U).all()                       # stored eligibility flag agrees
g = c.groupby(["config", "rep", "stratum", "d_rec"]).hit.agg(["sum", "count"]).reset_index()
g["u"] = g["count"] - g["sum"]


def feasible(x):
    U = int(x.u.sum())
    if U == 0:
        return "E"
    L = int(np.lcm.reduce([int(v) + 1 for v in x["sum"]]))
    left = sum(int(a) * (L // (int(b) + 1)) for a, b in zip(x.u, x["sum"]))
    return "F" if 5 * left <= U * L else "I"


f = g.groupby(["config", "rep"])[["u", "sum"]].apply(feasible).rename("cls").reset_index()
f = stored.merge(f, how="left", on=["config", "rep"]); f["cls"] = f.cls.fillna("E")
share = f.assign(y=f.cls.eq("F")).groupby("config").y.mean()
lab = pd.cut(share, [-1, 0, 0.4999999, 0.9999999, 1], labels=["C0", "C1", "C2", "C3"])
df["grp"] = df.config.map(lab.astype(str))


def est(x, col):
    v = x.groupby(["geo", "rep"])[col].mean().to_numpy()
    lo, hi = sst.t.interval(0.95, len(v) - 1, loc=v.mean(), scale=sst.sem(v))
    return [float(v.mean()), float(lo), float(hi)]


res = {"pooled": {k: est(df, k) for k in ("rule", "bud", "gap")}}
for nm, x in list(df.groupby("grp")):
    nwc = df.groupby(["geo", "rep"]).size()
    part = (x.groupby(["geo", "rep"]).gap.sum().reindex(nwc.index).fillna(0) / nwc).to_numpy()
    lo, hi = sst.t.interval(0.95, len(part) - 1, loc=part.mean(), scale=sst.sem(part))
    pc = x.groupby("config").apply(lambda y: pd.Series(dict(lo=est(y, "gap")[1], hi=est(y, "gap")[2])), include_groups=False)
    res[nm] = {**{k: est(x, k) for k in ("rule", "bud", "gap")}, "contr": [float(part.mean()), float(lo), float(hi)], "ncfg": int(x.config.nunique()),
               "designs": x.groupby("des").config.nunique().to_dict(), "more": int((pc.lo > 0).sum()), "less": int((pc.hi < 0).sum()), "pres": float(x.pres.mean())}
w = df.merge(f[["config", "rep", "cls"]], on=["config", "rep"])
for k in "FIE":
    y = w[w.cls == k]; res["w" + k] = {"n": int(len(y)), **({c_: est(y, c_) for c_ in ("rule", "bud", "gap")})}

# 3. compare with the first script
A = json.load(open(folder + "/EVID_BUDGET.json", encoding="utf-8")); worst = 0.0; n = 0


def cmp(mine, his):
    global worst, n
    for a, b in zip(mine, (his["pt"], his["lo"], his["hi"])):
        worst = max(worst, abs(a - b)); n += 1


nm = {"rule": "N_rule3", "bud": "N_budget", "gap": "D"}
for k in nm:
    cmp(res["pooled"][k], A["pooled"][nm[k]])
exact = []
for grp in ("C0", "C1", "C2", "C3"):
    h = A["config_groups"][grp]
    if grp not in res:
        exact.append(h["n_worlds"] == 0); continue
    for k in nm:
        cmp(res[grp][k], h[nm[k]])
    cmp(res[grp]["contr"], h["contribution"])
    exact += [res[grp]["ncfg"] == h["n_configs"], res[grp]["more"] == h["cfg_npact_more"], res[grp]["less"] == h["cfg_budget_more"],
              abs(res[grp]["pres"] - h["share_worlds_rule3_prescribes"]) < 1e-12, all(h["by_design"][d] == v for d, v in res[grp]["designs"].items())]
for k, full in (("F", "FEASIBLE"), ("I", "INFEASIBLE"), ("E", "EMPTY")):
    h = A["world_groups_stored_reps"][full]; exact.append(res["w" + k]["n"] == h["n_worlds"])
    for q in nm:
        cmp(res["w" + k][q], h[nm[q]])
out = {"n_numbers_compared": n, "max_abs_difference": worst, "n_count_checks": len(exact), "all_counts_equal": bool(all(exact)), "PASS": bool(worst < 1e-9 and all(exact)), "second_script_values": res}
json.dump(out, open(folder + "/EVID_CHECK.json", "w", encoding="utf-8"), indent=1)
print({k: v for k, v in out.items() if k != "second_script_values"})

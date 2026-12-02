"""Second, separately written computation of the Task 4 headline numbers from the raw cell file (pandas, brute force over every threshold;
shares no code with evid_gate.py; a computational cross-check, not a replication by a separate team).
Run: python -I -B evid_gate_check.py <Y1_ARM_CELLS...csv.gz> <folder with EVID_T4.json>"""
import json
import sys
import numpy as np
import pandas as pd
import scipy.stats as sst

fp, folder = sys.argv[1:3]
c = pd.read_csv(fp, usecols=["config", "rep", "eps", "stratum", "d_rec", "A_assigned", "cal", "g", "fail_d"])
c = c[c.cal == 1]; ncal = c.groupby(["config", "rep", "eps"]).size()
c = c[np.isfinite(c.g)].copy(); c["grp"] = c.stratum.astype(int) * 10 + c.d_rec; c["seen"] = c.A_assigned == c.d_rec
res = {}
for key, w in c.groupby(["config", "rep", "eps"]):
    m = 10 if key[2] == 0.1 else 5                                            # eps = 1/m
    gid, gi = np.unique(w.grp.to_numpy(), return_inverse=True); z = np.eye(len(gid), dtype=int)[gi]; s = w.seen.to_numpy(); bad = w.fail_d.to_numpy() == 1; g = w.g.to_numpy()
    k = z[s].sum(0); u = z[~s].sum(0); U = int(u.sum()); lams = np.unique(g); at = g[None, :] >= lams[:, None]
    nf = at[:, s & bad].astype(int) @ z[s & bad] if (s & bad).any() else np.zeros((len(lams), len(gid)), int)
    part = u * (nf + 1) / (k + 1)                                             # lambda x group
    keep = k + 1 >= m; on = {}

    def cut(total, denom, mask):
        ok = np.flatnonzero(total * m <= denom * (1 + 1e-10)) if denom > 0 else []
        return at[ok[0]] & mask[gi] if len(ok) else np.zeros(len(g), bool)
    on["r3"] = cut(part.sum(1), U, np.ones(len(gid), bool)); uk = int(u[keep].sum())
    on["ga"] = cut(part[:, keep].sum(1), uk, keep); on["gb"] = cut(part[:, keep].sum(1), U if uk else 0, keep)
    o4 = np.zeros(len(g), bool)
    for j in range(len(gid)):
        ok = np.flatnonzero((nf[:, j] + 1) * m <= k[j] + 1)
        if len(ok):
            o4 |= at[ok[0]] & (gi == j)
    on["r4"] = o4; nc = int(ncal[key]); save = 40.0 * (4 - w.d_rec.to_numpy())
    res[key] = {f"{r}{q}": v for r, o in on.items() for q, v in (("R", (o & ~s & bad).sum() / U if U else 0.0), ("N", save[o & ~s].sum() / nc), ("P", float(o.any())))}
T = pd.DataFrame(res).T.reindex(ncal.index).fillna(0.0); T.index.names = ["config", "rep", "eps"]; T = T.reset_index()
T["geo"] = T.config.str.split("|").str[0]; T["des"] = T.config.str.split("|").str[1]
A = json.load(open(folder + "/EVID_T4.json", encoding="utf-8"))["results"]; worst, n, cnt = 0.0, 0, []


def est(x, col):
    v = x.groupby(["geo", "rep"])[col].mean(); se = sst.sem(v)
    return (v.mean(), v.mean() - sst.t.ppf(.975, len(v) - 1) * se, v.mean() + sst.t.ppf(.975, len(v) - 1) * se)


for e in ("0.1", "0.2"):
    for gn, ds in (("all60", "12345"), ("D1-D4", "1234"), ("D1-D2", "12"), ("D3-D4", "34"), ("D5", "5")):
        x = T[(T.eps == float(e)) & T.des.str[1].isin(list(ds))].copy(); h = A[e][gn]; cnt.append(len(x) == h["n_worlds"])
        for r in ("r3", "r4", "ga", "gb"):
            for q in "RNP":
                for a, t in zip(est(x, r + q), ("pt", "lo", "hi")):
                    worst = max(worst, abs(a - h["rules"][r][q][t])); n += 1
            v = x.groupby("config")[r + "R"].agg(["mean", "sem", "count"]); t = sst.t.ppf(.975, v["count"] - 1) * v["sem"]
            cnt += [int((v["mean"] + t > float(e)).sum()) == h["rules"][r]["cfg_R_upper_above_eps"], int((v["mean"] - t > float(e)).sum()) == h["rules"][r]["cfg_R_lower_above_eps"],
                    abs((v["mean"] + t).max() - h["rules"][r]["cfg_max_R_upper"]) < 1e-9]
        for d, y in h["diffs"].items():
            a, b = d.split("-")
            for q in "RNP":
                x["dd"] = x[a + q] - x[b + q]
                for val, t in zip(est(x, "dd"), ("pt", "lo", "hi")):
                    worst = max(worst, abs(val - y[q][t])); n += 1
            x["dd"] = x[a + "N"] - x[b + "N"]; cnt += [int((x.dd > 1e-9).sum()) == y["worlds_N_more"], int((x.dd < -1e-9).sum()) == y["worlds_N_less"]]
out = {"n_numbers_compared": n, "max_abs_difference": float(worst), "n_count_checks": len(cnt), "all_counts_equal": bool(all(cnt)), "PASS": bool(worst < 1e-9 and all(cnt))}
json.dump(out, open(folder + "/EVID_T4_CHECK.json", "w", encoding="utf-8"), indent=1); print(out)

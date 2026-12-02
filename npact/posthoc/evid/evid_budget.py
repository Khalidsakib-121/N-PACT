"""Paired savings of rule (3) against the random budget rule by outcome-free feasibility (EVID_SPEC.md; post hoc, exploratory,
not blind).  Estimator of Table S21: cluster = (geometry, replication), mean of cluster means, 95% t interval.

  full run    : python -I -B evid_budget.py --rows <Y1_ROWS...jsonl.gz> --cells <Y1_ARM_CELLS...csv.gz> --summary <Y1_SUMMARY.json>
  compact run : python -I -B evid_budget.py --worlds EVID_WORLDS.csv.gz     (the per-world extract written by the full run)
Output files go to --out (default: the folder of this script)."""
import argparse, csv, gzip, hashlib, json, math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy import stats

EPS = "0.2"; FE = Fraction(1, 5); R3, BR = "CertiN-V3-CRC", "B0r"
SHAS = {"rows": "f38b9269df2bf77e36eacbb87de7e807d233452f5e7b99c248f7f0ff7a13af75", "cells": "afdf298133c9c3286bc5a8fe13defff59118ab30f155e01cacfef2f51e194756",
        "summary": "b0b4953a9f2489aaf3eef3dd2d8429662fdd3ebce45e5599bede099cb5b97159"}
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
CG = ("C0", "C1", "C2", "C3", "not computable"); CLAB = {"C0": "p=0", "C1": "0<p<0.5", "C2": "0.5<=p<1", "C3": "p=1", "not computable": "no stored cells"}


def read_rows(fp):
    W = {}
    with gzip.open(fp, "rt", encoding="utf-8") as f:
        for line in f:
            if '"_problem"' in line[:40]:
                raise SystemExit("problem line")
            if '"_arms"' not in line[:40]:
                continue
            r = json.loads(line); k = (r["config"], int(r["rep"])); a, b = r["arms"][EPS][R3], r["arms"][EPS][BR]; assert k not in W
            W[k] = {"n3": float(a["n_saved_U"]), "nb": float(b["n_saved_U"]), "ne": int(a["nonempty_cal"]), "neU": int(a["nonempty_U"]), "up": int(a["u_plus"])}
            assert a["u_plus"] == b["u_plus"]
    return W


def floors(fp):
    """outcome-free: only config, rep, eps, stratum, d_rec, A_assigned, cal and the finiteness of g are used (spec Sec. 2)"""
    k, u, seen = defaultdict(int), defaultdict(int), set()
    with gzip.open(fp, "rt", encoding="utf-8", newline="") as f:
        rd = csv.reader(f); h = next(rd); ix = {c: h.index(c) for c in ("config", "rep", "eps", "stratum", "d_rec", "A_assigned", "cal", "g")}
        for r in rd:
            if r[ix["eps"]] != EPS:
                continue
            w = (r[ix["config"]], int(r[ix["rep"]])); seen.add(w)
            if r[ix["cal"]] != "1" or r[ix["g"]] == "-inf":
                continue
            g = (w, r[ix["stratum"]], r[ix["d_rec"]])
            if r[ix["A_assigned"]] == r[ix["d_rec"]]:
                k[g] += 1
            else:
                u[g] += 1
    U, F = defaultdict(int), defaultdict(Fraction)
    for g, n in u.items():
        U[g[0]] += n
    for g, n in u.items():
        F[g[0]] += Fraction(n, U[g[0]] * (k[g] + 1))
    return {w: (U[w], F[w] if U[w] else None) for w in seen}


def tint(cm):
    cm = np.asarray(cm, float); G = len(cm)
    if G == 0:
        return None
    m = float(cm.mean())
    if G < 2:
        return {"pt": m, "lo": None, "hi": None, "G": G}
    h = float(stats.t.ppf(0.975, G - 1)) * float(cm.std(ddof=1)) / math.sqrt(G)
    return {"pt": m, "lo": m - h, "hi": m + h, "G": G}


def clustered(worlds, val):
    g = defaultdict(list)
    for w in worlds:
        g[(w[0].split("|")[0], w[1])].append(val(w))
    return tint([np.mean(v) for _, v in sorted(g.items())])


def contribution(allw, ing, val):
    s, n = defaultdict(float), defaultdict(int)
    for w in allw:
        c = (w[0].split("|")[0], w[1]); n[c] += 1; s[c] += val(w) if w in ing else 0.0
    return tint([s[c] / n[c] for c in sorted(n)])


def group_stats(W, allw, ws, cfg_d):
    ws = sorted(ws); cf = sorted({w[0] for w in ws}); D = lambda w: W[w]["n3"] - W[w]["nb"]
    o = {"n_configs": len(cf), "by_design": {d: sum(f"|{d}|" in c for c in cf) for d in ("D1", "D2", "D3", "D4", "D5")}, "n_worlds": len(ws)}
    if not ws:
        return {**o, "empty": True}
    o.update(share_worlds_rule3_prescribes=float(np.mean([W[w]["ne"] for w in ws])), N_rule3=clustered(ws, lambda w: W[w]["n3"]), N_budget=clustered(ws, lambda w: W[w]["nb"]),
             D=clustered(ws, D), contribution=contribution(allw, set(ws), D), D_world_mean=float(np.mean([D(w) for w in ws])),
             N_rule3_world_mean=float(np.mean([W[w]["n3"] for w in ws])), N_budget_world_mean=float(np.mean([W[w]["nb"] for w in ws])))
    if cfg_d is not None:
        o["cfg_npact_more"] = sum(cfg_d[c]["D"]["lo"] > 0 for c in cf); o["cfg_budget_more"] = sum(cfg_d[c]["D"]["hi"] < 0 for c in cf)
        o["cfg_contains_0"] = len(cf) - o["cfg_npact_more"] - o["cfg_budget_more"]
        o["cfg_rule3_prescribes"] = sum(cfg_d[c]["prescribes"] > 0 for c in cf)
    return o


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--rows"); ap.add_argument("--cells"); ap.add_argument("--summary"); ap.add_argument("--worlds")
    ap.add_argument("--out", default=str(Path(__file__).resolve().parent)); a = ap.parse_args(); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    chk = {}
    if a.worlds:
        W, fl = {}, {}
        with gzip.open(a.worlds, "rt", encoding="utf-8", newline="") as f:
            for r in csv.DictReader(f):
                w = (r["config"], int(r["rep"])); W[w] = {"n3": float(r["n_saved_U_rule3"]), "nb": float(r["n_saved_U_budget"]), "ne": int(r["rule3_nonempty_cal"]), "neU": int(r["rule3_nonempty_U"]), "up": int(r["u_plus"])}
                if r["floor_U"] != "":
                    fl[w] = (int(r["floor_U"]), Fraction(r["floor"]) if r["floor"] else None)
    else:
        for n in ("rows", "cells", "summary"):
            assert sha(getattr(a, n)) == SHAS[n], f"hash {n}"
        chk["input_hashes"] = "equal to the specification"
        W = read_rows(a.rows); fl = floors(a.cells)
        with gzip.GzipFile(out / "EVID_WORLDS.csv.gz", "wb", mtime=0) as gz:
            L = ["config,rep,u_plus,n_saved_U_rule3,n_saved_U_budget,rule3_nonempty_cal,rule3_nonempty_U,floor_U,floor"]
            for w in sorted(W):
                x = W[w]; U, F = fl.get(w, ("", None)); L.append(",".join(map(str, (w[0], w[1], x["up"], repr(x["n3"]), repr(x["nb"]), x["ne"], x["neU"], U, "" if F is None else F))))
            gz.write(("\n".join(L) + "\n").encode())
    allw = sorted(W); cfgs = sorted({w[0] for w in W}); reps = sorted({w[1] for w in W}); assert len(cfgs) == 60 and len(reps) == 500 and len(W) == 30000
    chk["worlds"] = {"configs": 60, "reps": [reps[0], reps[-1]], "n": len(W), "stored_cells_worlds": len(fl), "stored_cells_reps": [min(w[1] for w in fl), max(w[1] for w in fl)],
                     "configs_with_stored_cells": len({w[0] for w in fl}), "stored_worlds_per_config": sorted({sum(1 for w in fl if w[0] == c) for c in cfgs})}
    cls = {w: ("EMPTY" if not U else "FEASIBLE" if F <= FE else "INFEASIBLE") for w, (U, F) in fl.items()}
    chk["u_plus_mismatch_worlds"] = sum(fl[w][0] != W[w]["up"] for w in fl)
    chk["rule3_prescribes_eligible_in_infeasible_or_empty_worlds"] = sum(W[w]["neU"] for w in fl if cls[w] != "FEASIBLE")
    chk["rule3_saving_nonzero_in_infeasible_or_empty_worlds"] = sum(W[w]["n3"] != 0 for w in fl if cls[w] != "FEASIBLE")
    cfg = {}
    for c in cfgs:
        ws = [w for w in allw if w[0] == c]; st = [cls[w] for w in fl if w[0] == c]; p = (sum(s == "FEASIBLE" for s in st) / len(st)) if st else None
        cfg[c] = {"p_feasible": p, "n_feasible": sum(s == "FEASIBLE" for s in st), "n_empty": sum(s == "EMPTY" for s in st), "n_stored": len(st),
                  "group": "not computable" if p is None else "C0" if p == 0 else "C3" if p == 1 else "C1" if p < 0.5 else "C2",
                  "prescribes": float(np.mean([W[w]["ne"] for w in ws])), "N_rule3": clustered(ws, lambda w: W[w]["n3"]), "N_budget": clustered(ws, lambda w: W[w]["nb"]),
                  "D": clustered(ws, lambda w: W[w]["n3"] - W[w]["nb"])}
    res = {"what": "Paired savings of N-PACT rule (3) minus the random budget rule B0r, eps=0.20, candidate check off; POST HOC, EXPLORATORY, NOT BLIND (EVID_SPEC.md)",
           "sign": "D = rule (3) minus budget; positive favours N-PACT; kg N/ha over all calibration cells", "config_groups": {}, "two_way": {}, "world_groups_stored_reps": {}}
    res["pooled"] = group_stats(W, allw, allw, cfg)
    for g in CG:
        res["config_groups"][g] = {"definition": CLAB[g], **group_stats(W, allw, [w for w in allw if cfg[w[0]]["group"] == g], cfg)}
    for nm, gs in (("p<0.5", ("C0", "C1")), ("p>=0.5", ("C2", "C3"))):
        res["two_way"][nm] = group_stats(W, allw, [w for w in allw if cfg[w[0]]["group"] in gs], cfg)
    sw = sorted(fl); res["world_groups_stored_reps"]["all stored"] = group_stats(W, sw, sw, None)
    for g in ("FEASIBLE", "INFEASIBLE", "EMPTY"):
        res["world_groups_stored_reps"][g] = group_stats(W, sw, [w for w in sw if cls[w] == g], None)
    P = res["pooled"]; chk["pooled"] = {"rule3": round(P["N_rule3"]["pt"], 2), "budget": round(P["N_budget"]["pt"], 2), "D": round(P["D"]["pt"], 2)}
    assert chk["pooled"] == {"rule3": 4.83, "budget": 7.09, "D": -2.26}, chk["pooled"]
    if a.summary:
        S = json.loads(Path(a.summary).read_text(encoding="utf-8")); q = lambda arm: next(r for r in S["table"] if r["arm"] == arm and r["scope"] == "pooled" and r["eps"] == EPS)["n_saved_U"]
        dn = next(r for r in S["paired"] if r["arm"] == BR and r["scope"] == "pooled" and r["eps"] == EPS)["d_n_saved_U"]
        chk["max_abs_diff_vs_Y1_SUMMARY"] = max(abs(P["N_rule3"]["pt"] - q(R3)["theta_hat"]), abs(P["N_budget"]["pt"] - q(BR)["theta_hat"]), abs(P["D"]["pt"] + dn["theta_hat"]),
                                               abs(P["D"]["lo"] + dn["t_hi_95"]), abs(P["D"]["hi"] + dn["t_lo_95"]))
        assert chk["max_abs_diff_vs_Y1_SUMMARY"] < 1e-9
        chk["max_abs_diff_per_config_D_vs_Y1_SUMMARY"] = max(abs(cfg[r["scope"]]["D"]["pt"] + r["d_n_saved_U"]["theta_hat"]) for r in S["paired"] if r["arm"] == BR and r["eps"] == EPS and r["scope"] != "pooled")
    pr = [c for c in cfgs if cfg[c]["prescribes"] > 0]; chk["prescribing_configs"] = len(pr); chk["of_those_npact_more_t_interval"] = sum(cfg[c]["D"]["lo"] > 0 for c in pr)
    assert (chk["prescribing_configs"], chk["of_those_npact_more_t_interval"]) == (24, 18)
    chk["contribution_sum_minus_pooled_D"] = sum(v["contribution"]["pt"] for v in res["config_groups"].values() if v["n_worlds"]) - P["D"]["pt"]
    res["checks"] = chk; res["spec_sha256"] = "388dfb819f8bbe0bf366614e9167041f1b2e80fc0c7386691bbcece7d83f0df2"
    (out / "EVID_BUDGET.json").write_text(json.dumps(res, indent=1), encoding="utf-8", newline="\n")
    with open(out / "EVID_BUDGET_CONFIGS.csv", "w", newline="\n", encoding="utf-8") as f:
        f.write("config,group,n_feasible,n_empty,n_stored,p_feasible,share_worlds_rule3_prescribes,N_rule3,N_budget,D,D_lo,D_hi\n")
        for c in cfgs:
            x = cfg[c]; f.write(",".join(map(str, (c, x["group"], x["n_feasible"], x["n_empty"], x["n_stored"], x["p_feasible"], x["prescribes"], x["N_rule3"]["pt"], x["N_budget"]["pt"], x["D"]["pt"], x["D"]["lo"], x["D"]["hi"]))) + "\n")
    with open(out / "EVID_BUDGET_GROUPS.csv", "w", newline="\n", encoding="utf-8") as f:
        f.write("grouping,group,n_configs,D1,D2,D3,D4,D5,n_worlds,share_prescribes,N_rule3,N3_lo,N3_hi,N_budget,Nb_lo,Nb_hi,D,D_lo,D_hi,contribution,c_lo,c_hi,cfg_npact_more,cfg_budget_more,cfg_contains_0\n")
        for gn, G in (("pooled", {"all": res["pooled"]}), ("config", res["config_groups"]), ("two-way", res["two_way"]), ("world(stored reps)", res["world_groups_stored_reps"])):
            for g, v in G.items():
                b = [v["by_design"][d] for d in ("D1", "D2", "D3", "D4", "D5")]
                r = [gn, g, v["n_configs"], *b, v["n_worlds"]]
                if v["n_worlds"]:
                    r += [v["share_worlds_rule3_prescribes"]] + [v[q][e] for q in ("N_rule3", "N_budget", "D", "contribution") for e in ("pt", "lo", "hi")] + [v.get(q, "") for q in ("cfg_npact_more", "cfg_budget_more", "cfg_contains_0")]
                f.write(",".join(map(str, r)) + "\n")
    print(json.dumps(chk, indent=1)); print((out / "EVID_BUDGET_GROUPS.csv").read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()

"""eff_plasmode.py -- EFFECT_SPEC.md Sec. 4 (plasmode validation of the Neyman estimator) and Sec. 5 (two-rate vs five-rate at equal
cut depth). Reads PLASMODE_CELLS.jsonl.gz / PLASMODE_WORLDS.jsonl.gz (read-only, sha-asserted). Redraws reproduce the plasmode
scorer's stream exactly (plasmode_lib.rng_of(f"{world}|redraw"), plasmode_lib.redraws). Rule (3) on redraws = plasmode_lib.rule3_literal.
Usage: python -I -B eff_plasmode.py [--workers 12] [--limit N]"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys  # noqa: E402

sys.dont_write_bytecode = True
EFF = str(__import__("pathlib").Path(__file__).resolve().parent); PLD = str(__import__("pathlib").Path(__file__).resolve().parents[1] / "plasmode")   # [release] were absolute paths
for _p in (EFF, PLD):
    if _p not in sys.path:
        sys.path.insert(0, _p)
import argparse, gzip, json, math, time  # noqa: E401,E402
from math import comb  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

import eff_common as E  # noqa: E402

CELLS = os.environ.get("NPACT_PLASMODE_CELLS") or str(E.PP.REPO / "outputs" / "step6" / "plasmode" / "PLASMODE_CELLS.jsonl.gz")   # [release] not shipped (5.6 MB); written by run_plasmode.py
WORLDS = os.environ.get("NPACT_PLASMODE_WORLDS") or str(E.PP.FROZEN / "runs" / "plasmode" / "PLASMODE_WORLDS.jsonl.gz")   # [release] frozen copy
SHA_CELLS = "d7a5afaab462b3b00e6b8e5449860479326673242964fdbfb53ca7772611fb17"
SHA_WORLDS = "d17906b4a80bea4aa5db64b8349a674fb58d3d02d12d0a8db330370d9812c76f"
SHA_LIB = "17cb9ad9a7a517f4c35fdeb6b2d7fc7ae40ad21f996dc1ee41b911f64a7c704a"   # [release 1.1.0] plasmode_lib.py of this release (1.0.0: 8f59a528); original sha ad3b07a93ef286d9...
M = 2000
EPS = (0.1, 0.2)
BINS = ((2, 4), (5, 9), (10, 19), (20, 10 ** 9))
BIN_LAB = ("2-4", "5-9", "10-19", ">=20")


def nbin(n):
    for j, (a, b) in enumerate(BINS):
        if a <= n <= b:
            return j
    return -1


def perm_p(yd, ys, tag):
    nd, ns = len(yd), len(ys); n = nd + ns
    if comb(n, nd) <= 20000:
        S, _ = E._splits(n, nd, tag, max_enum=20000)
    else:
        rng = E.seed(tag); S = np.zeros((2000, n), bool)
        for r in range(2000):
            S[r, rng.choice(n, nd, replace=False)] = True
    y0 = np.r_[yd, ys]; s0 = S.astype(float) @ y0; T = s0 / nd - (y0.sum() - s0) / ns; t = yd.mean() - ys.mean()
    return float((np.abs(T) >= abs(t) - 1e-9).mean())


def world_task(args):
    import plasmode_lib as L
    w, c = args
    wid = w["world"]; rates = np.asarray(w["rates"], float); base = len(rates) - 1
    A = np.asarray(c["A"], int); d = np.asarray(c["d"], int); s = np.array([float(v) for v in c["s"]]); tau = np.array([float(v) for v in c["tau"]])
    Yd = np.array([float(v) for v in c["Y_d"]]); Ys = np.array([float(v) for v in c["Y_std"]])
    st = None if c["stratum"] is None else np.asarray(c["stratum"], int)
    nc = len(d); rec = d != base; delta = float(w["ctx"]["delta"])
    stz = np.zeros(nc, int) if st is None else st
    fail = rec & (Yd < tau); lossgt = rec & (Ys - Yd > delta); saved_cell = np.where(rec, rates[base] - rates[d], 0.0)
    assert np.allclose(Yd[~rec], Ys[~rec])
    out = {"world": wid, "units": [], "depth": [], "checks": {}}
    # ---------------- depth, realized (stored lambda)
    for e in EPS:
        R = w["rules"][f"R3|{e}"]; lam = float(R["lam"])
        on = rec & (s >= lam)
        chk = {"n_cut": int(on.sum()) == int(R["n_cut"]),
               "n_saved": abs(saved_cell[on].sum() / nc - R["n_saved_cal"]) < 1e-9,
               "lossgt": (not on.any() and (R["lossgt_among_cut"] is None or not np.isfinite(R["lossgt_among_cut"]))) or
                         (on.any() and abs(lossgt[on].mean() - R["lossgt_among_cut"]) < 1e-9)}
        out["checks"][f"realized|{e}"] = chk
        for r in range(base):
            m = on & (d == r)
            out["depth"].append({"eps": e, "kind": "realized", "rate": float(rates[r]), "n_cut": int(m.sum()), "n_loss": int((m & lossgt).sum()),
                                 "saved_cal": float(saved_cell[m].sum() / nc), "nonempty_rate": int(m.any())})
        out["depth"].append({"eps": e, "kind": "realized_all", "nonempty": int(on.any()), "saved_cal": float(saved_cell[on].sum() / nc),
                             "n_cut": int(on.sum()), "n_loss": int((on & lossgt).sum())})
    # ---------------- groups
    gkeys = sorted(set(zip(stz[rec].tolist(), d[rec].tolist())))
    G = [(k, np.flatnonzero(rec & (stz == k[0]) & (d == k[1]))) for k in gkeys]
    # ---------------- redraws (exact scorer stream)
    AM = np.array(list(L.redraws(A, st, L.rng_of(f"{wid}|redraw"), M)))
    assert AM.shape == (M, nc)
    acc = {e: {"ne": 0, "saved": 0.0, "ncut": 0, "nloss": 0, "by_rate": np.zeros((base, 2), np.int64), "ne80": 0, "saved80": 0.0} for e in EPS}
    for m in range(M):
        am = AM[m]
        for e in EPS:
            lam = L.rule3_literal(s, d, am, fail, st, base, e); on = rec & (s >= lam); a_ = acc[e]
            a_["ne"] += int(on.any()); a_["saved"] += saved_cell[on].sum() / nc; a_["ncut"] += int(on.sum()); a_["nloss"] += int((on & lossgt).sum())
            for r in range(base):
                mm = on & (d == r); a_["by_rate"][r, 0] += int(mm.sum()); a_["by_rate"][r, 1] += int((mm & lossgt).sum())
            m80 = on & (rates[d] == 80.0); a_["ne80"] += int(m80.any()); a_["saved80"] += saved_cell[m80].sum() / nc
    for e in EPS:
        R = w["rules"][f"R3|{e}"]; a_ = acc[e]
        lmc = a_["nloss"] / a_["ncut"] if a_["ncut"] else float("nan")
        out["checks"][f"redraw|{e}"] = {"nonempty": abs(a_["ne"] / M - R["share_draws_nonempty"]) < 1e-12,
                                        "n_saved": abs(a_["saved"] / M - R["n_saved_mc"]) < 1e-9,
                                        "lossgt": (a_["ncut"] == 0) or abs(lmc - R["lossgt_among_cut_mc"]) < 1e-9}
        for r in range(base):
            out["depth"].append({"eps": e, "kind": "redraw", "rate": float(rates[r]), "n_cut": int(a_["by_rate"][r, 0]), "n_loss": int(a_["by_rate"][r, 1])})
        out["depth"].append({"eps": e, "kind": "redraw_all", "ne_share": a_["ne"] / M, "saved_mc": a_["saved"] / M, "ne80_share": a_["ne80"] / M,
                             "saved80_mc": a_["saved80"] / M, "n_cut": a_["ncut"], "n_loss": a_["nloss"]})
    # ---------------- Neyman units
    for (stv, r), g in G:
        truth = float((Yd[g] - Ys[g]).mean()); u = {"stratum": int(stv), "rate": float(rates[r]), "D": int(len(g)), "truth": truth}
        ad, as_ = A[g] == r, A[g] == base
        u["n_d"], u["n_std"] = int(ad.sum()), int(as_.sum())
        if u["n_d"] >= 2 and u["n_std"] >= 2:
            ny = E.neyman(Yd[g][ad], Ys[g][as_])
            u.update({"est": ny["est"], "se": ny["se"], "cov_n": int(ny["ci_lo"] <= truth <= ny["ci_hi"]), "cov_w": int(ny["welch_lo"] <= truth <= ny["welch_hi"])})
            tag = f"pperm|{wid}|{rates[r]}" if st is None else f"pperm|{wid}|{rates[r]}|st{stv}"
            u["p_perm"] = perm_p(Yd[g][ad], Ys[g][as_], tag)
        # conditional (redraws)
        Ag = AM[:, g]; MD = (Ag == r); MS = (Ag == base); nd = MD.sum(1); ns = MS.sum(1); ok = (nd >= 2) & (ns >= 2)
        u["n_valid_redraws"] = int(ok.sum())
        if ok.any():
            yd, ys = Yd[g], Ys[g]
            nd_, ns_ = nd[ok].astype(float), ns[ok].astype(float); MDo, MSo = MD[ok].astype(float), MS[ok].astype(float)
            md = MDo @ yd / nd_; ms = MSo @ ys / ns_
            vd = (MDo @ (yd ** 2) - nd_ * md ** 2) / (nd_ - 1); vs = (MSo @ (ys ** 2) - ns_ * ms ** 2) / (ns_ - 1)
            vd, vs = np.maximum(vd, 0) / nd_, np.maximum(vs, 0) / ns_; V = vd + vs; est = md - ms; se = np.sqrt(V)
            with np.errstate(divide="ignore", invalid="ignore"):
                df = np.where(V > 0, V * V / (vd * vd / (nd_ - 1) + vs * vs / (ns_ - 1)), np.inf)
            tq = np.where(np.isfinite(df), stats.t.ppf(0.975, np.where(np.isfinite(df), df, 1.0)), E.Z975)
            cn = np.abs(est - truth) <= E.Z975 * se + 1e-12; cw = np.abs(est - truth) <= tq * se + 1e-12
            nmin = np.minimum(nd[ok], ns[ok]); bins = np.array([nbin(x) for x in nmin])
            u.update({"cond_cov_n": float(cn.mean()), "cond_cov_w": float(cw.mean()), "cond_bias": float((est - truth).mean()),
                      "cond_bias_mcse": float(est.std(ddof=1) / math.sqrt(len(est))) if len(est) > 1 else float("nan"),
                      "cond_var_est": float(est.var(ddof=1)) if len(est) > 1 else float("nan"), "cond_mean_Vhat": float(V.mean()),
                      "cond_rmse": float(np.sqrt(((est - truth) ** 2).mean())), "cond_mean_nmin": float(nmin.mean()),
                      "cond_bin_n": [int((bins == j).sum()) for j in range(4)], "cond_bin_cov_n": [int(cn[bins == j].sum()) for j in range(4)],
                      "cond_bin_cov_w": [int(cw[bins == j].sum()) for j in range(4)]})
        out["units"].append(u)
    return out


def ratio_se(L, C):
    L, C = np.asarray(L, float), np.asarray(C, float); n = len(L); T = C.sum()
    if T == 0 or n < 2:
        return float("nan"), float("nan")
    r = L.sum() / T
    return float(r), float(math.sqrt(n / (n - 1) * (((L - r * C) ** 2).sum())) / T)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=12); ap.add_argument("--limit", type=int, default=0)
    a = ap.parse_args(); t0 = time.time(); E.check_spec()
    assert E.sha(CELLS) == SHA_CELLS and E.sha(WORLDS) == SHA_WORLDS and E.sha(os.path.join(PLD, "plasmode_lib.py")) == SHA_LIB
    W = {}
    with gzip.open(WORLDS, "rt", encoding="utf-8") as f:
        for l in f:
            r = json.loads(l); W[r["world"]] = {k: r[k] for k in ("world", "field", "scenario", "info", "design", "rep", "rates", "ctx", "rules", "table", "n")}
    assert len(W) == 2688
    tasks = []
    with gzip.open(CELLS, "rt", encoding="utf-8") as f:
        for l in f:
            c = json.loads(l); tasks.append((W[c["world"]], c))
            if a.limit and len(tasks) >= a.limit:
                break
    print(f"{len(tasks)} worlds loaded in {time.time() - t0:.0f}s", flush=True)
    import multiprocessing as mp
    res = []
    with mp.get_context("spawn").Pool(a.workers) as pool:
        for i, r in enumerate(pool.imap_unordered(world_task, tasks, chunksize=4)):
            res.append(r)
            if (i + 1) % 200 == 0:
                print(f"{i + 1}/{len(tasks)} {time.time() - t0:.0f}s", flush=True)
    # ---------------- checks
    chk = {}
    for r in res:
        for k, v in r["checks"].items():
            for kk, vv in v.items():
                chk.setdefault(f"{k}|{kk}", [0, 0]); chk[f"{k}|{kk}"][0] += int(bool(vv)); chk[f"{k}|{kk}"][1] += 1
    fam = lambda sc: sc
    # ---------------- units table
    U = []
    for r in res:
        w = W[r["world"]]
        for u in r["units"]:
            U.append({"world": r["world"], "field": w["field"], "family": w["scenario"], "info": w["info"], "design": w["design"], "rep": w["rep"],
                      **{k: v for k, v in u.items() if not isinstance(v, list)},
                      **{f"cb_n_{BIN_LAB[j]}": u.get("cond_bin_n", [0] * 4)[j] for j in range(4)},
                      **{f"cb_cn_{BIN_LAB[j]}": u.get("cond_bin_cov_n", [0] * 4)[j] for j in range(4)},
                      **{f"cb_cw_{BIN_LAB[j]}": u.get("cond_bin_cov_w", [0] * 4)[j] for j in range(4)}})
    U = pd.DataFrame(U); U.to_csv(E.OUT / "EFFECT_PLASMODE_UNITS.csv.gz", index=False, compression="gzip")
    cov_rows = []

    def summarize(sub, label):
        rz = sub[sub.est.notna()] if "est" in sub else sub.iloc[0:0]
        rc = sub[sub.n_valid_redraws > 0]
        row = {"slice": label, "units_all": int(len(sub)), "worlds": int(sub.world.nunique()),
               "realized_units": int(len(rz)), "realized_cov_normal": float(rz.cov_n.mean()) if len(rz) else None,
               "realized_cov_welch": float(rz.cov_w.mean()) if len(rz) else None,
               "realized_bias": float((rz.est - rz.truth).mean()) if len(rz) else None,
               "realized_bias_se": float((rz.est - rz.truth).std(ddof=1) / math.sqrt(len(rz))) if len(rz) > 1 else None,
               "realized_rmse": float(np.sqrt(((rz.est - rz.truth) ** 2).mean())) if len(rz) else None,
               "realized_perm_reject_5pct": float((rz.p_perm <= 0.05).mean()) if len(rz) else None,
               "realized_mean_truth": float(rz.truth.mean()) if len(rz) else None,
               "cond_units": int(len(rc)), "cond_cov_normal": float(rc.cond_cov_n.mean()) if len(rc) else None,
               "cond_cov_welch": float(rc.cond_cov_w.mean()) if len(rc) else None,
               "cond_min_unit_cov_normal": float(rc.cond_cov_n.min()) if len(rc) else None,
               "cond_bias_mean": float(rc.cond_bias.mean()) if len(rc) else None,
               "cond_bias_max_abs_z": float((rc.cond_bias / rc.cond_bias_mcse).abs().max()) if len(rc) else None,
               "cond_share_units_bias_z_gt3": float(((rc.cond_bias / rc.cond_bias_mcse).abs() > 3).mean()) if len(rc) else None,
               "cond_Vhat_over_Var_median": float((rc.cond_mean_Vhat / rc.cond_var_est).median()) if len(rc) else None}
        for j, b in enumerate(BIN_LAB):
            n_ = rc[f"cb_n_{b}"].sum(); row[f"cond_cov_normal_nmin_{b}"] = float(rc[f"cb_cn_{b}"].sum() / n_) if n_ else None
            row[f"cond_cov_welch_nmin_{b}"] = float(rc[f"cb_cw_{b}"].sum() / n_) if n_ else None; row[f"cond_redraws_nmin_{b}"] = int(n_)
            rb = rz[np.minimum(rz.n_d, rz.n_std).between(*BINS[j])]
            row[f"realized_cov_normal_nmin_{b}"] = float(rb.cov_n.mean()) if len(rb) else None; row[f"realized_units_nmin_{b}"] = int(len(rb))
        cov_rows.append(row)
    for dsg in ("TWO", "CR5", "STR"):
        sd = U[U.design == dsg]; summarize(sd, f"{dsg}|all")
        for fm in ("surplus", "heterogeneous", "limited", "lofo"):
            summarize(sd[sd.family == fm], f"{dsg}|{fm}")
        summarize(sd[sd.field == "henrys_2018"], f"{dsg}|henrys_2018")
    summarize(U[U.design.isin(["TWO", "CR5"])], "TWO+CR5|all")
    C = pd.DataFrame(cov_rows); C.to_csv(E.OUT / "EFFECT_PLASMODE_COVERAGE.csv", index=False)
    # ---------------- depth
    D = []
    for r in res:
        w = W[r["world"]]
        for x in r["depth"]:
            D.append({"world": r["world"], "field": w["field"], "family": w["scenario"], "info": w["info"], "design": w["design"], "rep": w["rep"],
                      "share_cells_lossgt_at80": w["table"]["share_cells_loss_gt_delta_at_next_lower"], **x})
    D = pd.DataFrame(D)
    by_rate, trade = [], []
    for (fm, e, dsg), sub in D.groupby(["family", "eps", "design"]):
        nw = sub.world.nunique()
        for kind in ("realized", "redraw"):
            sr = sub[sub.kind == kind]
            for rate, s2 in sr.groupby("rate"):
                share, se = ratio_se(s2.n_loss, s2.n_cut)
                by_rate.append({"family": fm, "eps": e, "design": dsg, "kind": kind, "rate": rate, "worlds": nw,
                                "worlds_with_cut_at_rate": int((s2.n_cut > 0).sum()), "cut_cells": int(s2.n_cut.sum()),
                                "loss_gt_delta_cells": int(s2.n_loss.sum()), "share_loss_gt_delta": share, "cluster_se": se})
            sa = sub[sub.kind == f"{kind}_all"]; share, se = ratio_se(sa.n_loss, sa.n_cut)
            by_rate.append({"family": fm, "eps": e, "design": dsg, "kind": kind, "rate": "all", "worlds": nw,
                            "worlds_with_cut_at_rate": int((sa.n_cut > 0).sum()), "cut_cells": int(sa.n_cut.sum()),
                            "loss_gt_delta_cells": int(sa.n_loss.sum()), "share_loss_gt_delta": share, "cluster_se": se})
        ra, rd = sub[sub.kind == "realized_all"], sub[sub.kind == "redraw_all"]; r80 = sub[(sub.kind == "realized") & (sub.rate == 80.0)]
        trade.append({"family": fm, "eps": e, "design": dsg, "worlds": nw, "P_nonempty_realized": float(ra.nonempty.mean()),
                      "P_nonempty_mc": float(rd.ne_share.mean()), "N_saved_realized": float(ra.saved_cal.mean()), "N_saved_mc": float(rd.saved_mc.mean()),
                      "P_nonempty_at80_realized": float(r80.nonempty_rate.mean()), "P_nonempty_at80_mc": float(rd.ne80_share.mean()),
                      "N_saved_from80_realized": float(r80.saved_cal.mean()), "N_saved_from80_mc": float(rd.saved80_mc.mean()),
                      "share_cells_lossgt_at80_table": float(ra.share_cells_lossgt_at80.mean())})
    BR = pd.DataFrame(by_rate); BR.to_csv(E.OUT / "DEPTH_BY_RATE.csv", index=False)
    TR = pd.DataFrame(trade); TR.to_csv(E.OUT / "DEPTH_TRADEOFF.csv", index=False)
    # key comparison: TWO at 80 vs CR5 at 80, paired cluster bootstrap over (field, family, info, rep)
    key = []
    R80 = D[(D.kind == "realized") & (D.rate == 80.0) & D.design.isin(["TWO", "CR5"])].copy()
    R80["unit"] = R80["field"] + "|" + R80["family"] + "|" + R80["info"] + "|" + R80["rep"].astype(str)
    for (fm, e), sub in R80.groupby(["family", "eps"]):
        P = sub.pivot_table(index="unit", columns="design", values=["n_cut", "n_loss"], aggfunc="sum").fillna(0)
        Lt, Ct, Lc, Cc = (P[("n_loss", "TWO")].to_numpy(), P[("n_cut", "TWO")].to_numpy(), P[("n_loss", "CR5")].to_numpy(), P[("n_cut", "CR5")].to_numpy())
        st_ = lambda ix: (Lt[ix].sum() / Ct[ix].sum() if Ct[ix].sum() else np.nan) - (Lc[ix].sum() / Cc[ix].sum() if Cc[ix].sum() else np.nan)
        allix = np.arange(len(P)); est = st_(allix); rng = E.seed(f"boot|{fm}|{e}")
        bs = np.array([st_(rng.integers(0, len(P), len(P))) for _ in range(2000)]); bs = bs[np.isfinite(bs)]
        key.append({"family": fm, "eps": e, "units": int(len(P)), "TWO_share": float(Lt.sum() / Ct.sum()) if Ct.sum() else None,
                    "TWO_cut_cells": int(Ct.sum()), "CR5_at80_share": float(Lc.sum() / Cc.sum()) if Cc.sum() else None, "CR5_at80_cut_cells": int(Cc.sum()),
                    "diff_TWO_minus_CR5at80": float(est) if np.isfinite(est) else None,
                    "boot_ci": [float(np.quantile(bs, .025)), float(np.quantile(bs, .975))] if len(bs) else None, "boot_valid": int(len(bs))})
    out = {"spec_sha256": E.SPEC_SHA, "inputs_sha256": {"cells": SHA_CELLS, "worlds": SHA_WORLDS, "plasmode_lib": SHA_LIB},
           "n_worlds": len(res), "M_redraws": M, "checks": chk, "coverage": cov_rows, "key_comparison_80": key,
           "code_sha256": {f: E.sha(E.HERE / f) for f in ("eff_common.py", "eff_plasmode.py")},
           "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "wall_s": round(time.time() - t0, 1)}
    (E.OUT / "EFFECT_PLASMODE_COVERAGE.json").write_text(json.dumps(out, indent=1, default=float), encoding="utf-8")
    (E.OUT / "DEPTH.json").write_text(json.dumps({"spec_sha256": E.SPEC_SHA, "key_comparison_80": key, "tradeoff": trade, "by_rate": by_rate,
                                                     "checks": chk}, indent=1, default=float), encoding="utf-8")
    print("checks", json.dumps(chk))
    with pd.option_context("display.width", 250, "display.max_columns", 40, "display.max_rows", 200):
        print(C[["slice", "realized_units", "realized_cov_normal", "realized_cov_welch", "realized_bias", "realized_bias_se", "cond_units", "cond_cov_normal",
                 "cond_cov_welch", "cond_bias_max_abs_z", "cond_Vhat_over_Var_median", "cond_cov_normal_nmin_2-4", "cond_cov_normal_nmin_5-9",
                 "cond_cov_normal_nmin_10-19", "cond_cov_normal_nmin_>=20"]].round(3).to_string())
        print(pd.DataFrame(key).round(3).to_string())
        print(TR.round(3).to_string())
        print(BR[(BR.kind == "realized")].round(3).to_string())
    print("wall", round(time.time() - t0, 1))


if __name__ == "__main__":
    main()
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

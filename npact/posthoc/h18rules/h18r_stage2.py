"""H18R stage 2 (H18R_SPEC.md v1, sha256 5ac6705e...): the OUTCOME stage. Reads the henrys 2018 CAL yields and applies
rule (3) (frozen, reference), rule (4) (per group) and rule CG (count-gated rule (3)) at eps 0.20 / 0.10, both ensembles.
Inputs: stage-1 outputs (sha-asserted), the production outcome file H18_OUT_112.csv (sha-asserted), and, for ensemble 1, the
production cell file H18_CELLS_E1.csv (d_hat, g, tau only, as a reproduction check).
Usage: python -I -B h18r_stage2.py"""
import sys

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[1] / "crossseason"))   # [release] was an absolute path
import itertools  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
from fractions import Fraction  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import xs_common as X  # noqa: E402

HERE = Path(__file__).resolve().parent   # [release] spec folder
OUT = X.PP.out_dir("h18rules")   # [release] output folder (was an absolute path)
S1D = Path(__import__("os").environ.get("NPACT_H18R_STAGE1") or (X.PP.FROZEN_IN / "h18rules"))   # [release] stage-1 files: the frozen, logged ones by default
SPEC_SHA = "5ac6705edd402272c3b9fefd1f9897af9947497b42a11d0ba254e3830f51d17c"
S1 = {"H18R_STAGE1.json": "85dea15d8bc3c78428d3c1c3e986449705a0d723c0cf034d0957ba2ee79cc35c",   # [release] path-scrubbed copy; original sha 7e4b230f2bbc08d2...
      "H18R_STAGE1_Q.npz": "a8b64f2c9cbbe646ec0da1ff416dff4adb3ab053b6cbf77956c0150b28c934b6",
      "H18R_STAGE1_CELLS.csv": "d2e5ded11d42d3ed1741c8c58b583f8ad35c23491d7aafdef71ce02d8721bbfb"}
OUTF = X.PREP / "H18_OUT_112.csv"; OUT_SHA = "b152cbd67d16c9289a3083f486fb896b82b0f09a37d04b9cf095666c9f4e908d"
B = X.BASE; AT = X.ATOMS; INF = float("inf"); TOL = 1e-12
EPS = (0.2, 0.1)
RULES = ("rule3", "rule4", "CG")


# ------------------------------------------------------------------------------------------ rules (paper Sec. III-B)
def group_data(d, A, s, fail, cal):
    G = {}
    for r in sorted(set(d[cal & (d != B)].tolist())):
        mem = cal & (d == r); obs = mem & (A == r)
        G[r] = {"D": int(mem.sum()), "k": int(obs.sum()), "u": int((mem & (A != r)).sum()), "obs_s": s[obs], "obs_fail": fail[obs]}
    return G


def crit(gd, lam):
    nf = int(((gd["obs_s"] >= lam) & gd["obs_fail"]).sum())
    return (nf + 1) / (gd["k"] + 1), nf


def pooled(G, keys, grid, eps, denom=None):
    """min lambda in grid (ascending, finite) with sum_{keys} (u/denom) crit <= eps; inf if none or denom == 0."""
    Uk = sum(G[r]["u"] for r in keys) if denom is None else denom
    if not keys or Uk == 0:
        return INF
    for lam in grid:
        if sum(G[r]["u"] / Uk * crit(G[r], lam)[0] for r in keys) <= eps + TOL:
            return float(lam)
    return INF


def thresholds(rule, G, grid, eps):
    """dict rate_idx -> threshold."""
    keys = list(G)
    if rule == "rule3":
        lam = pooled(G, keys, grid, eps); return {r: lam for r in keys}, keys
    if rule == "rule4":
        out = {}
        for r in keys:
            out[r] = INF
            for lam in grid:
                if crit(G[r], lam)[0] <= eps + TOL:
                    out[r] = float(lam); break
        return out, keys
    kept = [r for r in keys if Fraction(G[r]["k"] + 1) >= 1 / Fraction(str(eps))]
    lam = pooled(G, kept, grid, eps)
    return {r: (lam if r in kept else INF) for r in keys}, kept


def criterion_at(rule, G, th, kept):
    """(kept-scale criterion, R_cert-scale criterion) at the selected thresholds; None when everything is deferred."""
    U = sum(G[r]["u"] for r in G)
    if rule == "rule4":
        vals = {r: crit(G[r], th[r])[0] for r in G if np.isfinite(th[r])}
        if not vals:
            return None, None
        return {AT[r]: v for r, v in vals.items()}, float(sum(G[r]["u"] / U * v for r, v in vals.items()))
    keys = list(G) if rule == "rule3" else kept
    lam = th[keys[0]] if keys else INF
    if not np.isfinite(lam):
        return None, None
    Uk = sum(G[r]["u"] for r in keys); c = sum(G[r]["u"] / Uk * crit(G[r], lam)[0] for r in keys)
    return float(c), float(Uk / U * c)


def deploy_on(d, s, th):
    on = np.zeros(len(d), bool)
    for r, lam in th.items():
        on |= (d == r) & (s >= lam)
    return on


# ------------------------------------------------------------------------------------------ evaluation
def evaluate(rule, eps, d, s, A, y, tau, fail, cal, tr, cells):
    G = group_data(d, A, s, fail, cal); grid = np.unique(s[cal & (d != B) & np.isfinite(s)])
    th, kept = thresholds(rule, G, grid, eps); on = deploy_on(d, s, th)
    obs = (d != B) & (A == d); elig = (d != B) & (A != d)
    sav = np.where(on, AT[B] - AT[d], 0.0)
    ck, cr = criterion_at(rule, G, th, kept)
    U = sum(G[r]["u"] for r in G)
    res = {"rule": rule, "eps": eps, "kept_groups": [float(AT[r]) for r in kept],
           "lambda_by_group": {str(AT[r]): X.finite(th[r]) for r in G},
           "criterion_at_lambda_kept_scale": ck, "criterion_at_lambda_Rcert_scale": cr,
           "cut_cal_total": int((on & cal).sum()), "cut_cal_eligible": int((on & cal & elig).sum()),
           "cut_cal_observed_at_rec": int((on & cal & obs).sum()), "cut_train_deploy_map": int((on & tr).sum()),
           "observed_failures_total": int((cal & obs & fail).sum()), "observed_failures_at_or_above_lambda": int((cal & obs & fail & on).sum()),
           "N_saved_region_kgha_lbN": float(sav.mean() * X.LB), "N_saved_region_kgha_urea": float(sav.mean() * X.UREA * X.LB),
           "N_saved_cal_kgha_lbN": float(sav[cal].mean() * X.LB), "N_saved_cal_kgha_urea": float(sav[cal].mean() * X.UREA * X.LB),
           "N_saved_cert_per74_lbN": float(sav[cal & elig].sum() / cal.sum() * X.LB), "N_saved_cert_per74_urea": float(sav[cal & elig].sum() / cal.sum() * X.UREA * X.LB),
           "N_saved_cert_per112_lbN": float(sav[cal & elig].sum() / 112 * X.LB), "N_saved_cert_per112_urea": float(sav[cal & elig].sum() / 112 * X.UREA * X.LB),
           "groups": []}
    for r, gd in G.items():
        mem = cal & (d == r)
        res["groups"].append({"rate": float(AT[r]), "D": gd["D"], "k": gd["k"], "u": gd["u"], "lambda": X.finite(th[r]),
                              "S_observed": int(gd["obs_fail"].sum()), "S_at_or_above_lambda": crit(gd, th[r])[1],
                              "cut_total": int((mem & on).sum()), "cut_eligible": int((mem & on & elig).sum()),
                              "cut_observed_at_rec": int((mem & on & obs).sum()), "deferred_eligible": int((mem & ~on & elig).sum())})
    res["_on"] = on; res["_G"] = G; res["_grid"] = grid; res["_th"] = th
    return res


def fragility(rule, eps, d, s, A, fail, cal, base_res):
    """flip currently passing observed members of the kept groups (with s >= their group's threshold or not: all subsets) to failure."""
    th0 = base_res["_th"]; kept_rates = [r for r in th0 if np.isfinite(th0[r])]
    if not kept_rates:
        return None
    elig = (d != B) & (A != d)
    cand = [i for i in np.flatnonzero(cal & (d != B) & (A == d) & ~fail) if d[i] in kept_rates]
    G0 = base_res["_G"]; grid = base_res["_grid"]; rows = []
    for m in range(1, len(cand) + 1):
        cuts = []
        for sub in itertools.combinations(cand, m):
            f2 = fail.copy(); f2[list(sub)] = True
            G = group_data(d, A, s, f2, cal); th, _ = thresholds(rule, G, grid, eps); on = deploy_on(d, s, th)
            cuts.append(int((on & cal & elig).sum()))
        rows.append({"extra_failures": m, "n_subsets": len(cuts), "min_eligible_cut": min(cuts), "max_eligible_cut": max(cuts),
                     "share_subsets_removing_cut": float(np.mean([c == 0 for c in cuts]))})
    obs_s_max = {float(AT[r]): float(G0[r]["obs_s"].max()) for r in kept_rates if G0[r]["k"]}
    elig_above = {float(AT[r]): int((cal & elig & (d == r) & (s > G0[r]["obs_s"].max())).sum()) for r in kept_rates if G0[r]["k"]}
    fails_s = {float(AT[r]): [float(v) for v in G0[r]["obs_s"][G0[r]["obs_fail"]]] for r in kept_rates}
    first_remove = next((r["extra_failures"] for r in rows if r["min_eligible_cut"] == 0), None)
    return {"flippable_observed_members": len(cand), "by_extra_failures": rows,
            "smallest_m_that_can_remove_cut": (first_remove if first_remove is not None else "never"),
            "max_observed_margin_by_group": obs_s_max, "eligible_with_margin_above_every_observed_member": elig_above,
            "observed_failure_margins_by_group": fails_s,
            "gap_lambda_minus_highest_failure_margin": {k: (X.finite(th0[[r for r in kept_rates if float(AT[r]) == k][0]]) if not v else
                                                            float(th0[[r for r in kept_rates if float(AT[r]) == k][0]] - max(v))) for k, v in fails_s.items()}}


def main():
    global OUT
    selftest = len(sys.argv) > 1 and sys.argv[1] == "selftest"            # FABRICATED yields; writes to argv[2]; reads no real CAL yield
    src = S1D   # [release] was OUT (stage-1 files and spec lived in the output folder)
    if selftest:
        OUT = Path(sys.argv[2]); OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time(); X.check_pins(); assert X.sha(HERE / "H18R_SPEC.md") == SPEC_SHA   # [release] spec next to the code
    run(src, selftest, t0)


def run(src, selftest, t0):
    for f, h in S1.items():
        assert X.sha(src / f) == h, f
    S1J = json.loads((src / "H18R_STAGE1.json").read_text(encoding="utf-8")); delta = S1J["delta"]
    Qz = np.load(src / "H18R_STAGE1_Q.npz"); T = pd.read_csv(src / "H18R_STAGE1_CELLS.csv", float_precision="round_trip")
    import v3_a12_h18 as H
    import v3_core as K
    cells, A, Xh, tr, fo = H.load_design(); assert (T.cell_id.to_numpy() == cells).all() and (T.A_idx.to_numpy() == A).all()
    cal = ~tr; fa, fb = cal & (fo == "a"), cal & (fo == "b"); n_fold = int(min(fa.sum(), fb.sum()))
    cand, *_ = K.candidate_atoms(np.array([X.COUNTS[a] / 112 for a in AT]), B, 0.2, n_fold)
    # ---- outcomes (first read of henrys 2018 CAL yields in this analysis)
    if selftest:
        rng = np.random.default_rng(7); tau1 = T["tau_e1"].to_numpy(float)
        y = tau1 + rng.normal(4.0, 6.0, 112); y[np.flatnonzero(cal & (T.obs_at_rec_e1.to_numpy() == 1))[:1]] = np.nan   # stage-1 delta kept
    else:
        assert X.sha(OUTF) == OUT_SHA
        O = pd.read_csv(OUTF).set_index("cell_id"); y = O.reindex(cells).yield_bu_ac.to_numpy(float)
    miss = ~np.isfinite(y)
    out = {"stage": "2 (outcome stage)" + (" SELFTEST ON FABRICATED YIELDS" if selftest else ""), "spec_sha256": SPEC_SHA, "stage1_sha256": S1, "outcome_file_sha256": OUT_SHA,
           "missing": {"total": int(miss.sum()), "cal": int((miss & cal).sum()), "train": int((miss & tr).sum())}, "checks": {}, "ensembles": {}}
    assert selftest or abs(0.05 * float(np.median(y[tr & ~miss])) - delta) < 1e-12
    cells_out = pd.DataFrame({"cell_id": cells, "role": np.where(tr, "TRAIN", "CAL"), "fold": fo, "A_rate": AT[A], "yield_bu_ac": y})
    for e in (1, 2):
        tau, d, s = K.prescribe(Qz[f"Q{e}"], AT / AT[B], B, delta, cand)
        assert np.array_equal(d, T[f"d_idx_e{e}"].to_numpy()) and np.allclose(tau, T[f"tau_e{e}"], atol=0, rtol=0)
        assert np.array_equal(np.isfinite(s), np.isfinite(T[f"g_e{e}"].to_numpy(float)))
        assert np.array_equal(s[np.isfinite(s)], T[f"g_e{e}"].to_numpy(float)[np.isfinite(s)])
        if e == 1 and not selftest:
            C = pd.read_csv(X.PREP / "H18_CELLS_E1.csv", usecols=["cell_id", "d_hat", "g", "tau"]).set_index("cell_id").loc[cells]
            dh = C.d_hat.to_numpy(float); cg = C.g.to_numpy(float)
            out["checks"]["e1_dhat_vs_production"] = bool(np.allclose(dh, AT[d]) or np.array_equal(dh, d))
            out["checks"]["e1_g_vs_production"] = bool(np.array_equal(np.isfinite(cg), np.isfinite(s)) and np.allclose(cg[np.isfinite(s)], s[np.isfinite(s)], atol=1e-9, rtol=0))
            out["checks"]["e1_tau_vs_production"] = bool(np.allclose(C.tau.to_numpy(float), tau, atol=1e-9, rtol=0))
        y_fail = np.where(miss, -np.inf, y); fail = y_fail < tau; fail_ss = np.where(miss, False, y < tau)
        obs = (d != B) & (A == d)
        rec = {"tau_leniency": {}, "observed_members": [], "rules": {}}
        for nm, sel in (("CAL_std", cal & (A == B)), ("all112_std", A == B)):
            ok = sel & ~miss; r_ = y[ok] - tau[ok]
            rec["tau_leniency"][nm] = {"n": int(sel.sum()), "n_nonmissing": int(ok.sum()), "n_below_tau": int((r_ < 0).sum()),
                                      "share_below_tau": float((r_ < 0).mean()), "median_Y_minus_tau": float(np.median(r_)),
                                      "min_Y_minus_tau": float(r_.min())}
        for i in np.flatnonzero(cal & obs):
            rec["observed_members"].append({"cell_id": cells[i], "rate": float(AT[d[i]]), "g": float(s[i]), "Y": float(y[i]), "tau": float(tau[i]),
                                            "Y_minus_tau": float(y[i] - tau[i]), "failure": bool(fail[i]), "missing": bool(miss[i])})
        rec["observed_members"].sort(key=lambda r: (r["rate"], r["g"]))
        rec["missing_observed_members"] = int((cal & obs & miss).sum())
        for eps in EPS:
            for rule in RULES:
                r = evaluate(rule, eps, d, s, A, y, tau, fail, cal, tr, cells)
                r["fragility"] = fragility(rule, eps, d, s, A, fail, cal, r) if r["cut_cal_total"] else None
                if rec["missing_observed_members"]:
                    r2 = evaluate(rule, eps, d, s, A, y, tau, fail_ss, cal, tr, cells)
                    r["missing_as_success"] = {k: r2[k] for k in ("lambda_by_group", "cut_cal_total", "cut_cal_eligible", "N_saved_region_kgha_lbN")}
                on = r.pop("_on"); r.pop("_G"); r.pop("_grid"); th = r.pop("_th")
                # production cross-checks
                if rule == "rule3":
                    lamK = K.crc_fixedcount(s, d, A, y_fail, tau, cal, None, B, eps)
                    out["checks"][f"e{e}_eps{eps}_rule3_vs_crc_fixedcount"] = bool(lamK == th[list(th)[0]])
                if rule == "rule4":
                    _, lp = K.crc_fixedcount_percell(s, d, A, y_fail, tau, cal, None, B, eps)
                    on_p = np.zeros(len(d), bool)
                    for (_, rr), lam in lp.items():
                        on_p |= (d == rr) & (s >= lam)
                    out["checks"][f"e{e}_eps{eps}_rule4_cal_vs_percell"] = bool(np.array_equal(on_p & cal, on & cal))
                    r["percell_owngrid_lambda"] = {str(AT[rr]): X.finite(lam) for (_, rr), lam in lp.items()}
                    r["percell_owngrid_train_cut"] = int((on_p & tr).sum())
                cells_out[f"on_e{e}_{rule}_eps{eps}"] = on.astype(int)
                rec["rules"][f"{rule}_eps{eps}"] = r
        cells_out[f"d_rate_e{e}"] = AT[d]; cells_out[f"g_e{e}"] = s; cells_out[f"tau_e{e}"] = tau; cells_out[f"fail_e{e}"] = fail.astype(int)
        cells_out[f"obs_at_rec_e{e}"] = obs.astype(int)
        out["ensembles"][str(e)] = rec
    r3 = out["ensembles"]["1"]["rules"]["rule3_eps0.2"]
    out["checks"]["frozen_rule3_reproduces_inf"] = all(v == "inf" for v in r3["lambda_by_group"].values()) and r3["cut_cal_total"] == 0
    out["PASS"] = bool(all(out["checks"].values()))
    cells_out.to_csv(OUT / "H18R_STAGE2_CELLS.csv", index=False, float_format="%.17g")
    out.update({"created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "wall_s": round(time.time() - t0, 1),
                "code_sha256": {"h18r_stage2.py": X.sha(Path(__file__))}, "cells_sha256": X.sha(OUT / "H18R_STAGE2_CELLS.csv")})
    (OUT / "H18R_STAGE2.json").write_text(json.dumps(out, indent=1, default=str), encoding="utf-8")
    print("PASS" if out["PASS"] else "FAIL", {k: v for k, v in out["checks"].items() if not v})
    for e in ("1", "2"):
        rec = out["ensembles"][e]; print(f"== ensemble {e}; tau leniency", rec["tau_leniency"])
        for m in rec["observed_members"]:
            print("   obs", m)
        for k, r in rec["rules"].items():
            print(f" {k}: kept {r['kept_groups']} lam {r['lambda_by_group']} crit {r['criterion_at_lambda_kept_scale']} / {r['criterion_at_lambda_Rcert_scale']} "
                  f"cut CAL {r['cut_cal_total']} (elig {r['cut_cal_eligible']}, obs {r['cut_cal_observed_at_rec']}) TRAIN {r['cut_train_deploy_map']} "
                  f"S {r['observed_failures_total']} S>=lam {r['observed_failures_at_or_above_lambda']} "
                  f"Nsaved region {r['N_saved_region_kgha_lbN']:.3f} ({r['N_saved_region_kgha_urea']:.3f}) cal {r['N_saved_cal_kgha_lbN']:.3f} "
                  f"cert/74 {r['N_saved_cert_per74_lbN']:.3f} cert/112 {r['N_saved_cert_per112_lbN']:.3f}")
            if r["fragility"]:
                print("    fragility", r["fragility"])
            if "percell_owngrid_lambda" in r:
                print("    percell own-grid", r["percell_owngrid_lambda"], "train cut", r["percell_owngrid_train_cut"])
    print("wall", out["wall_s"])


if __name__ == "__main__":
    main()
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

"""eff_real.py -- EFFECT_SPEC.md Sec. 1-3 (reads henrys 2018 yields). Writes EFFECT_REAL.json, EFFECT_REAL_ROWS.csv.
Usage: python -I -B eff_real.py"""
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))   # [release] was an absolute path
import os  # noqa: E402  [release]
import json  # noqa: E402
import time  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import eff_common as E  # noqa: E402

PREP = str(E.PP.PREP)   # [release] was an absolute path
XSD = os.environ.get("NPACT_XS_STAGE_DIR") or str(E.PP.FROZEN_IN / "crossseason")   # [release] frozen XS stage-1/2 cell files by default
PINS = {PREP + os.sep + r"H18_CELLS_E1.csv": "2b187a491990f5245e51c2e89065d86986e4aa7e17a03bedfbbe0456cafe61b4",
        PREP + os.sep + r"H18_OUT_112.csv": "b152cbd67d16c9289a3083f486fb896b82b0f09a37d04b9cf095666c9f4e908d",
        XSD + os.sep + r"XS_STAGE2_CELLS.csv": "56cac08abc3b9cdafb3eeec716dc28e73a47eebef8352def625161eb01df4d77",
        XSD + os.sep + r"XS_STAGE1_CELLS.csv": "d3f9c972ccfa752066c8232811653b64c1b34d0097d1901c6a1f6872663d445e"}
A_STD = 75.2
GRID = np.round(np.arange(-80.0, 80.0 + 1e-9, 0.01), 2)


def row(label, role, cells, d, a_std=A_STD, inference=True):
    """cells: DataFrame with columns rate (assigned), y, tau (for the group g)."""
    gd, gs = cells[np.isclose(cells.rate, d)], cells[np.isclose(cells.rate, a_std)]
    r = {"label": label, "role": role, "D": int(len(cells)), "d": d, "a_std": a_std,
         "assigned_counts": {str(k): int(v) for k, v in cells.rate.value_counts().sort_index().items()}}
    r.update(E.neyman(gd.y, gs.y))
    if len(gd) >= 2 and len(gs) >= 2 and inference:
        r["est_t_ha"] = r["est"] * E.BU_AC_TO_T_HA
        r["ci_t_ha"] = [r["ci_lo"] * E.BU_AC_TO_T_HA, r["ci_hi"] * E.BU_AC_TO_T_HA]
        r.update(E.perm_test(gd.y.to_numpy(), gs.y.to_numpy(), f"perm|{label}", theta_grid=GRID))
        r["net_return"] = E.net_return(r["est"], r["ci_lo"], r["ci_hi"], a_std - d)
        r["net_return_randCI"] = E.net_return(r["est"], r.get("rand_ci_lo"), r.get("rand_ci_hi"), a_std - d)
        r["verdict_yield"] = "inconclusive (95% Neyman CI contains 0)" if r["ci_lo"] <= 0 <= r["ci_hi"] else \
            ("cut lowers yield (CI below 0)" if r["ci_hi"] < 0 else "cut raises yield (CI above 0)")
        nr = r["net_return"]["lbN"]; nu = r["net_return"]["lb_urea"]
        r["verdict_net_lbN"] = "inconclusive" if nr["net_ci_lo"] <= 0 <= nr["net_ci_hi"] else ("positive" if nr["net_ci_lo"] > 0 else "negative")
        r["verdict_net_urea"] = "inconclusive" if nu["net_ci_lo"] <= 0 <= nu["net_ci_hi"] else ("positive" if nu["net_ci_lo"] > 0 else "negative")
    for arm, sub in (("std", gs), ("d", gd)):
        if len(sub):
            r[f"tau_{arm}_share_below"] = float((sub.y < sub.tau).mean()); r[f"tau_{arm}_median_Y_minus_tau"] = float(np.median(sub.y - sub.tau))
    return r


def main():
    t0 = time.time(); E.check_spec()
    for p, h in PINS.items():
        assert E.sha(p) == h, p
    O = pd.read_csv(PREP + os.sep + r"H18_OUT_112.csv").set_index("cell_id")
    assert O.yield_bu_ac.notna().all() and len(O) == 112
    # ---------------- (a) production
    P = pd.read_csv(PREP + os.sep + r"H18_CELLS_E1.csv").set_index("cell_id")
    assert np.allclose(P["yield"].to_numpy(float), O.reindex(P.index).yield_bu_ac.to_numpy(float)), "production yields != H18_OUT_112"
    assert not P.missing.fillna(False).astype(bool).any()
    P = P.assign(rate=P.A.astype(float), y=P["yield"].astype(float), tau=P.tau.astype(float), dr=P.d_hat.astype(float))
    cal = P[P.role == "CAL"]; assert len(cal) == 74
    rows = []
    rows.append(row("a_prod_rec42.9", "primary", cal[np.isclose(cal.dr, 42.9)], 42.9))
    g178 = cal[np.isclose(cal.dr, 17.8)]
    rows.append({"label": "a_prod_rec17.8", "role": "stray group (not estimable)", "D": int(len(g178)), "d": 17.8,
                 "assigned_counts": {str(k): int(v) for k, v in g178.rate.value_counts().items()},
                 "note": "D = 1, no cell of the group assigned 17.8: the contrast is not estimable"})
    rows.append(row("a_prod_comp_rec75.2", "secondary (complement, targeting check)", cal[np.isclose(cal.dr, A_STD)], 42.9))
    rows.append(row("a_prod_allCAL", "context (all CAL cells)", cal, 42.9))
    # ---------------- (b) XS
    X2 = pd.read_csv(XSD + os.sep + r"XS_STAGE2_CELLS.csv").set_index("cell_id")
    X1 = pd.read_csv(XSD + os.sep + r"XS_STAGE1_CELLS.csv").set_index("cell_id").reindex(X2.index)
    assert np.allclose(X2.yield_bu_ac.to_numpy(float), O.reindex(X2.index).yield_bu_ac.to_numpy(float)), "XS yields != H18_OUT_112"
    assert np.allclose(X2.tau_e1, X1.tau_e1) and np.allclose(X2.dhat_rate_e1, X1.dhat_rate_e1) and len(X2) == 112
    X = X2.assign(rate=X2.assigned_rate.astype(float), y=X2.yield_bu_ac.astype(float), tau=X2.tau_e1.astype(float))
    rows.append(row("b_xs_rec42.9_e1", "primary", X[np.isclose(X.dhat_rate_e1, 42.9)], 42.9))
    Xe2 = X2.assign(rate=X2.assigned_rate.astype(float), y=X2.yield_bu_ac.astype(float), tau=X1.tau_e2.astype(float))
    rows.append(row("b_xs_rec42.9_e2", "sensitivity (ensemble 2)", Xe2[np.isclose(X1.dhat_rate_e2, 42.9)], 42.9))
    rows.append(row("b_xs_comp_rec75.2_e1", "secondary (complement, targeting check)", X[np.isclose(X.dhat_rate_e1, A_STD)], 42.9))
    rows.append(row("b_xs_all112", "context (all 112 cells)", X, 42.9))
    cut = X[X["cut_eps0.2_e1"].astype(bool)]
    cd, cs = cut[np.isclose(cut.rate, 42.9)], cut[np.isclose(cut.rate, A_STD)]
    rows.append({"label": "b_xs_certified_cut_eps0.2_DESCRIPTIVE", "role": "descriptive only (outcome-selected subset; NOT an effect estimate)",
                 "D": int(len(cut)), "assigned_counts": {str(k): int(v) for k, v in cut.rate.value_counts().sort_index().items()},
                 "n_d": int(len(cd)), "n_std": int(len(cs)), "mean_d": float(cd.y.mean()), "mean_std": float(cs.y.mean()),
                 "diff_in_means": float(cd.y.mean() - cs.y.mean()),
                 "note": "lambda-hat was placed using the 42.9 arm's outcomes (the failing member was excluded), so the 42.9 arm is selected upward; no CI"})
    # ---------------- differences rec - complement (targeting check)
    byl = {r["label"]: r for r in rows}
    diffs = {}
    for a, b in (("a_prod_rec42.9", "a_prod_comp_rec75.2"), ("b_xs_rec42.9_e1", "b_xs_comp_rec75.2_e1")):
        ra, rb = byl[a], byl[b]; dd = ra["est"] - rb["est"]; se = (ra["se"] ** 2 + rb["se"] ** 2) ** 0.5
        diffs[f"{a}_minus_{b}"] = {"est": dd, "se": se, "ci": [dd - E.Z975 * se, dd + E.Z975 * se]}
    out = {"spec_sha256": E.SPEC_SHA, "inputs_sha256": PINS, "rows": rows, "targeting_differences": diffs,
           "constants": {"bu_ac_to_t_ha": E.BU_AC_TO_T_HA, "lb_ac_to_kg_ha": E.LB_AC_TO_KG_HA, "urea_N": E.UREA_N, "P_wheat_usd_t": E.P_WHEAT,
                         "P_N_usd_kgN": E.P_N, "grid": [float(GRID[0]), float(GRID[-1]), 0.01]},
           "code_sha256": {f: E.sha(E.HERE / f) for f in ("eff_common.py", "eff_real.py")},
           "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "wall_s": round(time.time() - t0, 1)}
    (E.OUT / "EFFECT_REAL.json").write_text(json.dumps(out, indent=1, default=float), encoding="utf-8")
    flat = []
    for r in rows:
        f = {k: v for k, v in r.items() if not isinstance(v, dict)}
        for rd in ("lbN", "lb_urea"):
            if "net_return" in r:
                f[f"net_usd_ha_{rd}"] = r["net_return"][rd]["net_usd_ha"]; f[f"net_lo_{rd}"] = r["net_return"][rd]["net_ci_lo"]
                f[f"net_hi_{rd}"] = r["net_return"][rd]["net_ci_hi"]; f[f"break_even_loss_bu_ac_{rd}"] = r["net_return"][rd]["break_even_loss_bu_ac"]
        f["assigned_counts"] = json.dumps(r.get("assigned_counts"))
        flat.append(f)
    pd.DataFrame(flat).to_csv(E.OUT / "EFFECT_REAL_ROWS.csv", index=False)
    for r in rows:
        keys = ("label", "D", "n_d", "n_std", "mean_d", "mean_std", "est", "se", "ci_lo", "ci_hi", "welch_lo", "welch_hi", "p_two_sided",
                "p_one_sided_cut_lowers", "rand_ci_lo", "rand_ci_hi", "tau_std_share_below", "tau_std_median_Y_minus_tau", "diff_in_means")
        print({k: (round(r[k], 3) if isinstance(r.get(k), float) else r.get(k)) for k in keys if k in r})
        if "net_return" in r:
            for rd in ("lbN", "lb_urea"):
                n = r["net_return"][rd]; print(f"   net {rd}: {n['net_usd_ha']:.1f} [{n['net_ci_lo']:.1f}, {n['net_ci_hi']:.1f}] US$/ha; N value {n['N_value_usd_ha']:.1f}; break-even loss {n['break_even_loss_bu_ac']:.2f} bu/ac")
    print(json.dumps(diffs, indent=1))
    print("EFFECT_REAL.json", E.sha(E.OUT / "EFFECT_REAL.json"))


if __name__ == "__main__":
    main()
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

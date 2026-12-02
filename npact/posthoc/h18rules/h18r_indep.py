"""H18R independent recomputation (H18R_SPEC.md v1 Sec. 6). Written from the rule definitions in the spec (paper rules (3), (4) and
the count-gated rule CG); imports nothing from h18r_stage1/2, xs_*, or v3_core. Pure Python, exact rationals for every criterion.
Inputs: H18R_STAGE1_CELLS.csv (d_hat, g, tau, assignment, role) and the production outcome file H18_OUT_112.csv.
Compares with H18R_STAGE2.json and writes H18R_INDEP.json. Usage: python -I -B h18r_indep.py"""
import csv
import hashlib
import json
import math
import statistics
from fractions import Fraction
from pathlib import Path

import os  # noqa: E402  [release]
import sys  # noqa: E402  [release]
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); import _paths as PP  # noqa: E402  [release] repository-relative paths
HERE = PP.out_dir("h18rules")   # [release] folder of H18R_STAGE2.json and of the output (was an absolute path)
S1D = Path(os.environ.get("NPACT_H18R_STAGE1") or (PP.FROZEN_IN / "h18rules"))   # [release] stage-1 cells: the frozen ones by default
YF = PP.PREP / "H18_OUT_112.csv"   # [release] was an absolute path
STD = 75.2; KG_PER_LB_AC = 1.12085; UREA_N = 0.46


def h(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def load():
    with open(S1D / "H18R_STAGE1_CELLS.csv", newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    with open(YF, newline="", encoding="utf-8") as f:
        Y = {r["cell_id"]: (float(r["yield_bu_ac"]) if r["yield_bu_ac"].strip() not in ("", "nan", "NaN") else None) for r in csv.DictReader(f)}
    for r in rows:
        r["Y"] = Y[r["cell_id"]]
    return rows


def run(rows, e, eps_s, rule):
    eps = Fraction(eps_s)
    cal = [r for r in rows if r["role"] == "CAL"]
    rec = lambda r: float(r[f"d_rate_e{e}"]) != STD
    g = lambda r: float(r[f"g_e{e}"])
    tau = lambda r: float(r[f"tau_e{e}"])
    observed = lambda r: rec(r) and float(r["A_rate"]) == float(r[f"d_rate_e{e}"])
    failed = lambda r: (r["Y"] is None) or (r["Y"] < tau(r))          # missing observed member = failure (spec Sec. 1)
    rates = sorted({float(r[f"d_rate_e{e}"]) for r in cal if rec(r)})
    grp = {}
    for d in rates:
        mem = [r for r in cal if float(r[f"d_rate_e{e}"]) == d]
        O = [r for r in mem if observed(r)]
        grp[d] = {"mem": mem, "O": O, "k": len(O), "u": len(mem) - len(O)}
    U = sum(v["u"] for v in grp.values())
    grid = sorted({g(r) for r in cal if rec(r) and math.isfinite(g(r))}) + [math.inf]

    def term(d, lam):                                                   # (k Rhat(lam) + 1) / (k + 1), exact
        nf = sum(1 for r in grp[d]["O"] if g(r) >= lam and failed(r))
        return Fraction(nf + 1, grp[d]["k"] + 1)

    def pooled(keys):
        Uk = sum(grp[d]["u"] for d in keys)
        if Uk == 0:
            return math.inf, None
        for lam in grid:
            c = sum(Fraction(grp[d]["u"], Uk) * term(d, lam) for d in keys)
            if c <= eps:
                return lam, c
        return math.inf, None

    if rule == "rule3":
        lam, c = pooled(rates); th = {d: lam for d in rates}; kept = rates
        crit_k = c; crit_r = c
    elif rule == "rule4":
        th = {}
        for d in rates:
            th[d] = next((lam for lam in grid if term(d, lam) <= eps), math.inf)
        kept = [d for d in rates if math.isfinite(th[d])]
        crit_k = {d: term(d, th[d]) for d in kept} or None
        crit_r = (sum(Fraction(grp[d]["u"], U) * term(d, th[d]) for d in kept) if kept else None)
    else:
        kmin = math.ceil(1 / eps) - 1
        kept = [d for d in rates if grp[d]["k"] >= kmin]
        lam, c = pooled(kept) if kept else (math.inf, None)
        th = {d: (lam if d in kept else math.inf) for d in rates}
        crit_k = c; crit_r = (Fraction(sum(grp[d]["u"] for d in kept), U) * c if c is not None else None)
        if not math.isfinite(lam):
            crit_k = crit_r = None
    if rule == "rule3" and not math.isfinite(th[rates[0]]):
        crit_k = crit_r = None

    def prescribed(r):
        d = float(r[f"d_rate_e{e}"])
        return d != STD and d in th and g(r) >= th[d]
    cut = [r for r in cal if prescribed(r)]
    sav = lambda rs: sum(STD - float(r[f"d_rate_e{e}"]) for r in rs)
    elig_cut = [r for r in cut if not observed(r)]
    region = [r for r in rows if prescribed(r)]
    return {"lambda_by_group": {str(d): ("inf" if not math.isfinite(th[d]) else th[d]) for d in rates},
            "kept_groups": kept if rule != "rule4" or True else kept,
            "crit_kept": (None if crit_k is None else ({str(k): float(v) for k, v in crit_k.items()} if isinstance(crit_k, dict) else float(crit_k))),
            "crit_Rcert": None if crit_r is None else float(crit_r),
            "crit_Rcert_exact": None if crit_r is None else str(crit_r),
            "cut_cal_total": len(cut), "cut_cal_eligible": len(elig_cut), "cut_cal_observed_at_rec": len(cut) - len(elig_cut),
            "cut_train_deploy_map": len(region) - len(cut),
            "observed_failures_total": sum(1 for d in rates for r in grp[d]["O"] if failed(r)),
            "observed_failures_at_or_above_lambda": sum(1 for r in cut if observed(r) and failed(r)),
            "N_saved_region_kgha_lbN": sav(region) / 112 * KG_PER_LB_AC, "N_saved_region_kgha_urea": sav(region) / 112 * KG_PER_LB_AC * UREA_N,
            "N_saved_cal_kgha_lbN": sav(cut) / len(cal) * KG_PER_LB_AC, "N_saved_cert_per74_lbN": sav(elig_cut) / len(cal) * KG_PER_LB_AC,
            "N_saved_cert_per112_lbN": sav(elig_cut) / 112 * KG_PER_LB_AC,
            "groups": {str(d): (grp[d]["k"] + grp[d]["u"], grp[d]["k"], grp[d]["u"]) for d in rates}}


def tau_len(rows, e):
    out = {}
    for nm, sel in (("CAL_std", [r for r in rows if r["role"] == "CAL" and float(r["A_rate"]) == STD]), ("all112_std", [r for r in rows if float(r["A_rate"]) == STD])):
        res = [r["Y"] - float(r[f"tau_e{e}"]) for r in sel if r["Y"] is not None]
        out[nm] = {"n_below_tau": sum(1 for v in res if v < 0), "median_Y_minus_tau": statistics.median(res)}
    return out


def main():
    rows = load(); S2 = json.loads((HERE / "H18R_STAGE2.json").read_text(encoding="utf-8"))
    res = {"inputs_sha256": {"H18R_STAGE1_CELLS.csv": h(S1D / "H18R_STAGE1_CELLS.csv"), "H18_OUT_112.csv": h(YF), "H18R_STAGE2.json": h(HERE / "H18R_STAGE2.json")},
           "code_sha256": h(Path(__file__)), "runs": {}, "mismatches": []}
    keys_exact = ("cut_cal_total", "cut_cal_eligible", "cut_cal_observed_at_rec", "cut_train_deploy_map", "observed_failures_total", "observed_failures_at_or_above_lambda")
    keys_float = ("N_saved_region_kgha_lbN", "N_saved_region_kgha_urea", "N_saved_cal_kgha_lbN", "N_saved_cert_per74_lbN", "N_saved_cert_per112_lbN")
    for e in ("1", "2"):
        tl = tau_len(rows, e); s_tl = S2["ensembles"][e]["tau_leniency"]
        for nm in tl:
            if tl[nm]["n_below_tau"] != s_tl[nm]["n_below_tau"] or abs(tl[nm]["median_Y_minus_tau"] - s_tl[nm]["median_Y_minus_tau"]) > 1e-9:
                res["mismatches"].append(f"e{e} tau leniency {nm}")
        res["runs"][f"e{e}_tau_leniency"] = tl
        for eps in ("0.2", "0.1"):
            for rule in ("rule3", "rule4", "CG"):
                r = run(rows, e, eps, rule); key = f"{rule}_eps{eps}"; s = S2["ensembles"][e]["rules"][key]
                res["runs"][f"e{e}_{key}"] = r
                lam_s = {k: v for k, v in s["lambda_by_group"].items()}
                for d, v in r["lambda_by_group"].items():
                    sv = lam_s.get(d)
                    if not ((v == "inf" and sv == "inf") or (v != "inf" and sv != "inf" and float(v) == float(sv))):
                        res["mismatches"].append(f"e{e} {key} lambda {d}: indep {v} vs stage2 {sv}")
                for k in keys_exact:
                    if r[k] != s[k]:
                        res["mismatches"].append(f"e{e} {key} {k}: {r[k]} vs {s[k]}")
                for k in keys_float:
                    if abs(r[k] - s[k]) > 1e-9:
                        res["mismatches"].append(f"e{e} {key} {k}: {r[k]} vs {s[k]}")
                sc = s["criterion_at_lambda_Rcert_scale"]
                if (r["crit_Rcert"] is None) != (sc is None) or (sc is not None and abs(r["crit_Rcert"] - sc) > 1e-12):
                    res["mismatches"].append(f"e{e} {key} criterion R_cert scale: {r['crit_Rcert']} vs {sc}")
                print(f"e{e} {key}: lam {r['lambda_by_group']} cut {r['cut_cal_total']} (elig {r['cut_cal_eligible']}, obs {r['cut_cal_observed_at_rec']}) "
                      f"train {r['cut_train_deploy_map']} S {r['observed_failures_total']} S>=lam {r['observed_failures_at_or_above_lambda']} "
                      f"crit {r['crit_kept']} / {r['crit_Rcert_exact']} Nsaved {r['N_saved_region_kgha_lbN']:.4f} ({r['N_saved_region_kgha_urea']:.4f})")
    res["PASS"] = not res["mismatches"]
    (HERE / "H18R_INDEP.json").write_text(json.dumps(res, indent=1, default=str), encoding="utf-8")
    print("INDEPENDENT RECOMPUTATION", "PASS" if res["PASS"] else "FAIL", res["mismatches"])


if __name__ == "__main__":
    main()
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

"""Y4C summary per Updates/runs/y4c/Y4C_SPEC.md Sec. 5-8 (sha256 logged before the main run). POST HOC, EXPLORATORY.
Reads one Y4C_ROWS_*.jsonl.gz (the main run) and the original Y4 parts (read-only, tolerant of killed gzip tails; a draw counts
only with its '_draw_done' line). Writes Y4C_SUMMARY.json and Y4C_TABLES.md next to this file.
Usage: python -I -B r7_y4c_summary.py <Y4C_ROWS file> [--B 12]
"""
import argparse
import gzip
import hashlib
import json
import math
import sys
import zlib
from pathlib import Path

import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1])); import _paths as PP  # noqa: E402  [release] repository-relative paths
OUT = PP.out_dir("y4c")   # [release] output folder (was the code folder)
ORIG = Path(__import__("os").environ.get("NPACT_Y4_ORIG") or (PP.REPO / "outputs" / "y4_original_parts"))   # [release] original Y4 per-draw parts (not shipped; sha-asserted below)
ORIG_SHAS = {"e8673a1c41154de279bb3eb138e97ef89c371efffdcd83faeda6ef860e116677", "d678886df71bfaf554b62af0cc12c940becd92d3f6ef16cecb67f025102dd956",
             "58e9941a33340b191ecc617e8ddeeef2d508cd5cc5aa18e78b7285ec65651840"}
UNITS = [("U1", "henrys_2018", "B", "L1"), ("U2", "henrys_2018", "A", "L1"), ("U3", "henrys_2018", "B", "L2"), ("U4", "henrys_2018", "A", "L2"),
         ("U5", "sec1east_2019", "B", "L1"), ("U6", "henrys_2016", "B", "L1"), ("U7", "sec1east_2017", "B", "L1"), ("U8", "sec1west_2016", "B", "L1"),
         ("U9", "sec1west_2019", "B", "L1"), ("U10", "sec35middle_2018", "B", "L1"), ("U11", "sec35middle_2016", "B", "L1"), ("U12", "sec1east_2019", "A", "L1"),
         ("R1", "sec1east_2019", "B", "L2"), ("R2", "sec1west_2016", "A", "L1"), ("R3", "sec1west_2019", "A", "L1"), ("R4", "sec1east_2017", "A", "L1"),
         ("R5", "sec35middle_2018", "A", "L1"), ("R6", "sec35middle_2016", "A", "L1"), ("R7", "henrys_2016", "A", "L1")]
ORIG_COMPLETE = ["U1", "U2", "U3", "U4", "U5", "U6", "U7"]
SLACK, Z_U95 = 0.01, 1.645
GUARD = ["A pass does not validate real treatment effects, the reconstructed historical design, or cross-year deployment.",
         "The tables and laws are artificial. Savings are policy outputs. P = 16 orders, not the frozen 64.",
         "Y4C is a post hoc amendment (conditional calibration re-draws without refit); its table T1tau was declared after the original Y4 "
         "results and the NC-i diagnosis were seen. Post hoc, exploratory; results reported whatever they show."]
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()


def gz_tolerant_lines(fp):
    d = zlib.decompressobj(16 + zlib.MAX_WBITS); data = d.decompress(Path(fp).read_bytes()); ch = data.split(b"\n")
    if ch and ch[-1] == b"":
        ch = ch[:-1]
    elif not d.eof and ch:
        ch = ch[:-1]
    return [c.decode("utf-8") for c in ch], (not d.eof)


def read_orig():
    parts = sorted(ORIG.glob("Y4_DRAWS_part*.jsonl.gz")); assert {sha(p) for p in parts} == ORIG_SHAS, "original part shas"
    rows, done = {}, set()
    for p in parts:
        lines, _ = gz_tolerant_lines(p)
        for l in lines:
            if not l.strip():
                continue
            r = json.loads(l)
            if r.get("_draw_done"):
                done.add((r["unit"], int(r["t"])))
            elif "rule" in r and r["rule"] != "P64-agreement" and not r.get("_unit"):
                rows.setdefault((r["unit"], int(r["t"]), r["table"], float(r["eps"]), r["rule"]), r)
    return {k: v for k, v in rows.items() if (k[0], k[1]) in done}


def read_run(fp):
    tasks, p64, status, meta = {}, {}, {}, {}
    with gzip.open(fp, "rt", encoding="utf-8") as f:
        for l in f:
            r = json.loads(l)
            if r.get("_launch"):
                meta["launch"] = {k: v for k, v in r.items() if k != "preflight"}; meta["preflight"] = r["preflight"]
            elif r.get("_problem"):
                meta.setdefault("problems", []).append({"unit": r.get("unit"), "b": r.get("b")})
            elif r.get("_task"):
                (p64 if r["P"] == 64 else tasks)[(r["unit"], r["b"])] = r
            elif r.get("_unit_done"):
                status[r["unit"]] = ("done", r["n_b"], r["elapsed_s"])
            elif r.get("_unit"):
                status[r["unit"]] = ("not run (budget)", r["completed_b"], None)
            elif r.get("_end"):
                meta["elapsed_s"] = r["elapsed_s"]
            elif r.get("_p64_skipped") or r.get("_p64_start"):
                meta["p64"] = r
    return tasks, p64, status, meta


def tq(n):
    return float(stats.t.ppf(0.95, n - 1)) if n > 1 else math.inf


def cell(tl, key, eps):
    a = [t["agg"][key] for t in tl]; B = len(a); Rb = np.array([x["R_mean"] for x in a]); M = np.array([x["M"] for x in a])
    sdb = np.array([x["R_sd"] if x["R_sd"] is not None else math.inf for x in a]); u95b = Rb + Z_U95 * sdb / np.sqrt(M)
    Rbar = float(Rb.mean()); sdB = float(Rb.std(ddof=1)) if B > 1 else math.inf; hw = tq(B) * sdB / math.sqrt(B)
    S = lambda k: sum(x[k] for x in a); nd = S("n_deferral_defined"); ncut = S("n_cut_U_sum"); Mt = int(M.sum())
    lim = eps + SLACK
    out = {"B": B, "M_per_b": int(M[0]), "R_bar": Rbar, "sd_between_b": sdB, "U95_pool": Rbar + hw, "L95_pool": Rbar - hw,
           "PASS_pool": bool(Rbar + hw <= lim), "max_R_bar_b": float(Rb.max()), "min_R_bar_b": float(Rb.min()), "max_U95_b": float(u95b.max()),
           "n_b_U95_gt_limit": int((u95b > lim).sum()), "n_b_Rbar_gt_limit": int((Rb > lim).sum()), "PASS_cond": bool((u95b <= lim).all()),
           "P_nonempty": S("n_nonempty") / Mt, "share_uplus_pos": S("n_uplus_pos") / Mt, "share_R_gt_eps": S("n_R_gt_eps") / Mt,
           "prescribed_share_mean": float(np.mean([x["prescribed_share_mean"] for x in a])), "nominal_saving_kg_mean": float(np.mean([x["nominal_saving_mean"] for x in a])),
           "deferral_share_mean": S("deferral_share_sum") / nd if nd else None, "shortfall_share_among_cuts_pooled": S("n_short_cut_sum") / ncut if ncut else None,
           "std_share_among_cuts_pooled": S("n_std_short_cut_sum") / ncut if ncut else None, "limit": lim, "R_bar_b": Rb.tolist()}
    out["holds"] = out["PASS_pool"] and out["PASS_cond"]; out["FAILS_as_control"] = not out["PASS_pool"]; out["clear_breach"] = bool(out["L95_pool"] > eps)
    out["weak_evidence"] = "nearly all-empty: weak evidence" if out["P_nonempty"] < 0.05 else None
    return out


def nc2_cell(tl, eps):
    R = np.array([r["R"] for t in tl for r in t["nc2"] if float(r["eps"]) == eps], float); n = len(R)
    if n == 0:
        return None
    m = float(R.mean()); sd = float(R.std(ddof=1)) if n > 1 else math.inf; hw = tq(n) * sd / math.sqrt(n)
    return {"N": n, "R_bar": m, "sd": sd, "U95_pool": m + hw, "L95_pool": m - hw, "PASS_pool": bool(m + hw <= eps + SLACK),
            "FAILS_as_control": bool(m + hw > eps + SLACK), "clear_breach": bool(m - hw > eps),
            "P_nonempty": float(np.mean([r["nonempty"] for t in tl for r in t["nc2"] if float(r["eps"]) == eps]))}


def tie(tasks, orig, B):
    F = ("R", "u_plus", "n_cut_U", "n_short_cut", "nonempty", "prescribed_share", "lambda_hat"); n, bad = 0, []
    for (u, b), t in tasks.items():
        if u not in ORIG_COMPLETE:
            continue
        for r in t["m0"] + t["nc2"]:
            if r["rule"] not in ("CertiN", "NC-i", "NC-ii") or r["table"] == "T1tau":
                continue
            k = (u, b, r["table"], float(r["eps"]), r["rule"]); o = orig.get(k)
            if o is None:
                bad.append({"key": list(k), "why": "original row missing"}); continue
            n += 1
            for f in F:
                x, y = r[f], o[f]
                if x is None or y is None:
                    ok = x is None and y is None
                else:
                    ok = (float(x) == float(y) or abs(float(x) - float(y)) <= 1e-12) if f in ("R", "prescribed_share", "lambda_hat") else x == y
                if not ok:
                    bad.append({"key": list(k), "field": f, "y4c": x, "orig": y})
    return {"rows_compared": n, "mismatches": len(bad), "detail": bad[:50]}


def consistency(summ, orig, B):
    out = []
    for u in ORIG_COMPLETE:
        if u not in summ:
            continue
        for key, c in summ[u]["cells"].items():
            tb, e, rule = key.split("|"); e = float(e)
            if tb not in ("T0", "T1") or rule not in ("CertiN", "NC-i"):
                continue
            Ro = np.array([v["R"] for k, v in orig.items() if k[0] == u and k[2] == tb and k[3] == e and k[4] == rule and k[1] >= B], float)
            if len(Ro) < 2:
                continue
            se_o = float(Ro.std(ddof=1)) / math.sqrt(len(Ro)); se_n = c["sd_between_b"] / math.sqrt(c["B"])
            den = math.sqrt(se_o ** 2 + se_n ** 2); z = (c["R_bar"] - float(Ro.mean())) / den if den > 0 else (0.0 if c["R_bar"] == Ro.mean() else math.inf)
            out.append({"unit": u, "table": tb, "eps": e, "rule": rule, "R_bar_y4c": c["R_bar"], "se_y4c": se_n, "R_bar_orig_t_ge_B": float(Ro.mean()),
                        "se_orig": se_o, "N_orig": len(Ro), "z": z})
    zs = np.array([x["z"] for x in out]) if out else np.zeros(0)
    return {"comparisons": out, "n": len(out), "n_abs_z_gt_1.96": int((np.abs(zs) > 1.96).sum()), "n_abs_z_gt_3": int((np.abs(zs) > 3).sum()),
            "max_abs_z": float(np.abs(zs).max()) if len(zs) else None, "consistent": bool(len(zs) and (np.abs(zs) <= 3).all())}


def p64_check(tasks, p64):
    out = []
    for (u, b), t64 in sorted(p64.items()):
        t16 = tasks.get((u, b))
        if t16 is None or "sets" not in t16:
            continue
        rec = {"unit": u, "b": b, "dhat_identical_share": {tb: float(np.mean(np.array(t16["dhat_cal"][tb]) == np.array(t64["dhat_cal"][tb]))) for tb in ("T0", "T1")},
               "identical_prescribed_set_share": {k: float(np.mean([x == y for x, y in zip(t16["sets"][k], t64["sets"][k])])) for k in t16["sets"]},
               "R_bar_b": {k: {"P16": t16["agg"][k]["R_mean"], "P64": t64["agg"][k]["R_mean"],
                               "U95_b_P64": t64["agg"][k]["R_mean"] + Z_U95 * (t64["agg"][k]["R_sd"] or 0) / math.sqrt(t64["agg"][k]["M"])}
                           for k in t16["agg"] if k.endswith("CertiN")}}
        out.append(rec)
    return out


def analyse(fp, B):
    tasks, p64, status, meta = read_run(fp); orig = read_orig(); summ = {}; units_out = {}
    for uid, fy, pop, law in UNITS:
        tl = [tasks[(uid, b)] for b in range(B) if (uid, b) in tasks]; st = status.get(uid)
        complete = bool(st and st[0] == "done" and len(tl) == B)
        units_out[uid] = {"field": fy, "pop": pop, "law": law, "status": st[0] if st else "not run", "completed_b": len(tl), "complete": complete}
        if not complete:
            continue
        eps_ok = tl[0]["eps_feasible"]; keys = sorted(tl[0]["agg"])
        cells = {k: cell(tl, k, float(k.split("|")[1])) for k in keys}
        for e in eps_ok:
            c2 = nc2_cell(tl, float(e))
            if c2:
                cells[f"T1|{e}|NC-ii"] = c2
        dg = [t["diag"] for t in tl]; mr = [x["median_Yobs_minus_tau_rec_T1"] for x in dg if x["median_Yobs_minus_tau_rec_T1"] is not None]
        summ[uid] = {"eps_feasible": eps_ok, "feas": tl[0]["feas"], "cells": cells,
                     "diag": {"n_cal": dg[0]["n_cal"], "mean_n_cal_rec_dL_T1": float(np.mean([x["n_cal_rec_dL_T1"] for x in dg])),
                              "mean_n_cal_rec_dL_T0": float(np.mean([x["n_cal_rec_dL_T0"] for x in dg])),
                              "mean_over_b_median_Yobs_minus_tau_rec_T1": float(np.mean(mr)) if mr else None, "n_b_with_rec": len(mr),
                              "mean_over_b_median_Yobs_minus_tau_cal_T1": float(np.mean([x["median_Yobs_minus_tau_cal_T1"] for x in dg])),
                              "mean_task_s": float(np.mean([x["task_s"] for x in dg]))}}
        units_out[uid].update(summ[uid])
    # requirements (spec Sec. 6)
    fld = {u[0]: u[1] for u in UNITS}; val_fail, nci_tau_nd, nci_tau_ne, nci_t1_nd, nc2f = [], [], [], [], {}
    evaluable_fields = set(); feasible_fields = set()
    for u, s in summ.items():
        feasible_fields.add(fld[u])
        for e in s["eps_feasible"]:
            for tb in ("T0", "T1", "T1tau"):
                c = s["cells"][f"{tb}|{e}|CertiN"]
                if not c["holds"]:
                    val_fail.append({"unit": u, "table": tb, "eps": e, "PASS_pool": c["PASS_pool"], "PASS_cond": c["PASS_cond"]})
            c = s["cells"][f"T1tau|{e}|NC-i"]
            if c["share_uplus_pos"] >= 0.05:
                evaluable_fields.add(fld[u])
                if not c["FAILS_as_control"]:
                    nci_tau_nd.append({"unit": u, "eps": e})
            else:
                nci_tau_ne.append({"unit": u, "eps": e, "share_uplus_pos": c["share_uplus_pos"]})
            if not s["cells"][f"T1|{e}|NC-i"]["FAILS_as_control"]:
                nci_t1_nd.append({"unit": u, "eps": e})
            c2 = s["cells"].get(f"T1|{e}|NC-ii")
            if c2:
                nc2f.setdefault(fld[u], []).append(c2["FAILS_as_control"])
    nc2_field = {f: ("fails in >= 1 unit" if any(v) else "NON-DISCRIMINATING") for f, v in nc2f.items()}
    crit = {"i_NCi_T1tau_fails_every_evaluable": not nci_tau_nd, "i_every_feasible_field_has_evaluable_case": feasible_fields <= evaluable_fields,
            "ii_NCii_fails_per_field": bool(nc2_field) and all(v == "fails in >= 1 unit" for v in nc2_field.values()),
            "iii_CertiN_holds_T1tau": not [v for v in val_fail if v["table"] == "T1tau"]}
    crit["discrimination_criterion_met"] = all(crit.values())
    res = {"what": "Y4C summary (spec Y4C_SPEC.md); POST HOC, EXPLORATORY; artificial tables; declared laws", "rows_file": Path(fp).name, "rows_sha256": sha(fp),
           "summary_script_sha256": sha(Path(__file__)), "meta": meta, "B": B, "units": units_out,
           "requirements": {"CertiN_validity_failures": val_fail, "NCi_T1tau_non_discriminating": nci_tau_nd, "NCi_T1tau_not_evaluable": nci_tau_ne,
                            "NCi_T1_non_discriminating": nci_t1_nd, "NCii_per_field": nc2_field, "criterion": crit,
                            "fields_feasible": sorted(feasible_fields), "fields_evaluable_T1tau": sorted(evaluable_fields)},
           "crosscheck_exact_tie": tie(tasks, orig, B), "crosscheck_consistency": consistency(summ, orig, B), "p64": p64_check(tasks, p64), "guardrails": GUARD}
    return res


def f3(x):
    return "n/a" if x is None else ("inf" if isinstance(x, float) and math.isinf(x) else f"{x:.3f}")


def tables_md(res):
    L = ["| Unit | Field-year | Pop / law | eps | T0: R-bar / U95_pool / max U95_b / PASS | T0 non-empty | T1: R-bar / U95 / PASS | T1tau: R-bar / U95 / PASS | T1tau non-empty | NC-i T1: R-bar (fails?) | NC-i T1tau: R-bar (fails?) | NC-ii T1: R-bar (fails?) | NC-iii T1tau: R-bar |",
         "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    yn = lambda c: "FAIL" if c["FAILS_as_control"] else "no"
    for uid, fy, pop, law in UNITS:
        u = res["units"][uid]
        if not u["complete"]:
            L.append(f"| {uid} | {fy} | {pop} {law} | - | {u['status']} ({u['completed_b']} b) | | | | | | | | |"); continue
        for e in (0.1, 0.2):
            if e not in u["eps_feasible"]:
                L.append(f"| {uid} | {fy} | {pop} {law} | {e} | infeasible by design | | | | | | | | |"); continue
            c = u["cells"]; g = lambda k: c[f"{k}"]
            t0, t1, tt = g(f"T0|{e}|CertiN"), g(f"T1|{e}|CertiN"), g(f"T1tau|{e}|CertiN")
            v = lambda x: "PASS" if x["holds"] else "FAIL"
            n2 = c.get(f"T1|{e}|NC-ii")
            L.append(f"| {uid} | {fy} | {pop} {law} | {e} | {f3(t0['R_bar'])} / {f3(t0['U95_pool'])} / {f3(t0['max_U95_b'])} / {v(t0)} | {f3(t0['P_nonempty'])} | "
                     f"{f3(t1['R_bar'])} / {f3(t1['U95_pool'])} / {v(t1)} | {f3(tt['R_bar'])} / {f3(tt['U95_pool'])} / {v(tt)} | {f3(tt['P_nonempty'])} | "
                     f"{f3(g(f'T1|{e}|NC-i')['R_bar'])} ({yn(g(f'T1|{e}|NC-i'))}) | {f3(g(f'T1tau|{e}|NC-i')['R_bar'])} ({yn(g(f'T1tau|{e}|NC-i'))}) | "
                     f"{f3(n2['R_bar']) + ' (' + yn(n2) + ')' if n2 else 'n/a'} | {f3(g(f'T1tau|{e}|NC-iii')['R_bar'])} |")
    return "\n".join(L)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("rows"); ap.add_argument("--B", type=int, default=12); ap.add_argument("--tag", default=""); a = ap.parse_args()
    res = analyse(a.rows, a.B)
    o = OUT / f"Y4C_SUMMARY{a.tag}.json"; o.write_text(json.dumps(res, indent=1, default=str), encoding="utf-8")
    (OUT / f"Y4C_TABLES{a.tag}.md").write_text(tables_md(res) + "\n", encoding="utf-8")
    print(o.name, sha(o), "| criterion", res["requirements"]["criterion"], "| tie", res["crosscheck_exact_tie"]["rows_compared"], res["crosscheck_exact_tie"]["mismatches"], flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

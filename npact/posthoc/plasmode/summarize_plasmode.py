r"""summarize_plasmode.py -- tables and summary JSON of the real-field plasmode (definitions: PLASMODE_SPEC.md v1, Sections 9-12).
Written after the spec freeze and before reading any world output. Reads PLASMODE_WORLDS.jsonl.gz; keeps only complete replicate
blocks (all 168 worlds of a replicate). Writes PLASMODE_SUMMARY.json, PLASMODE_BY_FIELD.csv, PLASMODE_TABLES.md, PLASMODE_TABLE.tex.
"""
import sys
sys.dont_write_bytecode = True
import csv, gzip, json, math
from collections import defaultdict
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
import plasmode_lib as L
OUT = L.PP.out_dir("plasmode")   # [release] output folder
WORLDS = OUT / "PLASMODE_WORLDS.jsonl.gz" if (OUT / "PLASMODE_WORLDS.jsonl.gz").exists() else L.PP.FROZEN / "runs" / "plasmode" / "PLASMODE_WORLDS.jsonl.gz"   # [release] a fresh run, else the frozen worlds

EPS = (0.1, 0.2); M = 2000
SC_LABEL = {("surplus", "cov"): "Surplus / cov", ("surplus", "grf"): "Surplus / GRF", ("heterogeneous", "cov"): "Heterog. / cov",
            ("heterogeneous", "grf"): "Heterog. / GRF", ("limited", "cov"): "Limited / cov", ("limited", "grf"): "Limited / GRF",
            ("lofo", "-"): "LOFO empirical"}
FY_LABEL = {f: f.replace("_", " ") for f in L.FIELDS}


def load():
    W = []
    with gzip.open(WORLDS, "rt", encoding="utf-8") as f:
        while True:
            try:
                l = f.readline()
            except (EOFError, OSError):
                break                                  # file still open by the runner (only used for the mid-run code test)
            if not l:
                break
            try:
                W.append(json.loads(l))
            except json.JSONDecodeError:
                break
    by_rep = defaultdict(int)
    for w in W:
        by_rep[w["rep"]] += 1
    per = len(L.FIELDS) * len(L.SCENARIOS) * len(L.DESIGNS)
    full = sorted(r for r, c in by_rep.items() if c == per)
    assert full == list(range(1, len(full) + 1)), f"replicate blocks not contiguous: {dict(by_rep)}"
    W = [w for w in W if w["rep"] in set(full)]
    assert len({w["world"] for w in W}) == len(W)
    return W, full, dict(by_rep)


def agg(ws, e):
    r3 = [w["rules"][f"R3|{e}"] for w in ws]
    ncut = np.array([r["n_cut"] for r in r3]); fail = np.array([0 if r["n_cut"] == 0 else round(r["n_cut"] * r["fail_among_cut"]) for r in r3])
    loss = np.array([0 if r["n_cut"] == 0 else round(r["n_cut"] * r["lossgt_among_cut"]) for r in r3])
    mc = np.array([r["R_cert_mc"] for r in r3]); se = np.array([r["R_cert_mc_se"] for r in r3])
    ex = [r["R_cert_exact"] for r in r3 if "R_cert_exact" in r]
    best = np.array([r.get("R_cert_exact", r["R_cert_mc"]) for r in r3])
    mcd_cut = sum(r["cut_share_mc"] * w["ctx"]["n_cal"] * M for r, w in zip(r3, ws))
    return {"worlds": len(ws), "maps_pct": 100 * float(np.mean([r["nonempty"] for r in r3])),
            "p_nonempty_draws": float(np.mean([r["share_draws_nonempty"] for r in r3])),
            "cut_pct": 100 * float(np.mean([r["cut_share"] for r in r3])),
            "Rcert_mean": float(best.mean()), "Rcert_max": float(best.max()), "Rcert_mc_max": float(mc.max()),
            "n_mc_gt_eps": int((mc > e).sum()), "n_mc_gt_eps_3se": int((mc > e + 3 * se).sum()), "max_z": float(np.max((mc - e) / np.maximum(se, 1e-12))),
            "n_exact": len(ex), "exact_max": float(max(ex)) if ex else float("nan"), "n_exact_gt_eps": int(sum(x > e + 1e-12 for x in ex)),
            "R_realized_mean": float(np.mean([r["R_realized"] for r in r3])), "R_realized_max": float(np.max([r["R_realized"] for r in r3])),
            "n_cut_cells": int(ncut.sum()), "fail_among_cut_pct": 100 * float(fail.sum() / ncut.sum()) if ncut.sum() else float("nan"),
            "lossgt_among_cut_pct": 100 * float(loss.sum() / ncut.sum()) if ncut.sum() else float("nan"),
            "fail_among_cut_mc_pct": 100 * float(sum((r["fail_among_cut_mc"] if r["fail_among_cut_mc"] == r["fail_among_cut_mc"] else 0) * r["cut_share_mc"] * w["ctx"]["n_cal"] * M
                                                  for r, w in zip(r3, ws)) / mcd_cut) if mcd_cut else float("nan"),
            "N_saved": float(np.mean([r["n_saved_cal"] for r in r3])), "N_saved_mc": float(np.mean([r["n_saved_mc"] for r in r3])),
            "ref": float(np.mean([w["ctx"]["oracle_saved_cal"] for w in ws])),
            "std_shortfall_pct": 100 * float(np.mean([w["ctx"]["shortfall_at_std_cal"] for w in ws])),
            "median_yobs_minus_tau": float(np.median([w["ctx"]["median_yobs_minus_tau"] for w in ws]))}


def nc_agg(ws, e):
    out = {}
    must = [w for w in ws if w["ctx"]["n_rec_cal"] >= 5 and w["ctx"]["fail_share_rec"] >= e + 0.05]
    for rule in ("UNCERT", "NOPLUS1", "R3"):
        rr = [w["rules"][f"{rule}|{e}"] for w in ws]; rm = [w["rules"][f"{rule}|{e}"] for w in must]
        val = lambda r: r.get("R_cert_exact", r["R_cert_mc"]) if rule != "NOPLUS1" else r["R_cert_mc"]
        out[rule] = {"n_gt_eps_3se_all": int(sum(r["R_cert_mc"] > e + 3 * r["R_cert_mc_se"] for r in rr)),
                     "n_must": len(must), "n_must_breach": int(sum(val(r) > e for r in rm)),
                     "n_must_gt_eps_3se": int(sum(r["R_cert_mc"] > e + 3 * r["R_cert_mc_se"] for r in rm)),
                     "max_Rcert": float(max(val(r) for r in rr)), "mean_Rcert_must": float(np.mean([val(r) for r in rm])) if rm else float("nan"),
                     "maps_pct": 100 * float(np.mean([r["nonempty"] for r in rr]))}
    return out


def f(x, nd=1):
    return "n/a" if x is None or (isinstance(x, float) and math.isnan(x)) else f"{x:.{nd}f}"


def main():
    W, full, by_rep = load(); S = {"replicates_complete": full, "worlds_by_rep_written": by_rep, "n_worlds": len(W)}
    groups = defaultdict(list)
    for w in W:
        groups[(w["scenario"], w["info"], w["design"])].append(w)
    # ---- Table A
    TA = {}
    for (sc, info, d), ws in groups.items():
        for e in EPS:
            TA[f"{sc}|{info}|{d}|{e}"] = agg(ws, e)
    S["table_A"] = TA
    # ---- Table B (field x table x design x eps)
    gb = defaultdict(list)
    for w in W:
        gb[(w["field"], w["scenario"], w["info"], w["design"])].append(w)
    rowsB = []
    for (fy, sc, info, d), ws in sorted(gb.items(), key=lambda kv: (L.FIELDS.index(kv[0][0]), L.SCENARIOS.index((kv[0][1], kv[0][2])), L.DESIGNS.index(kv[0][3]))):
        for e in EPS:
            a = agg(ws, e); rowsB.append({"field": fy, "scenario": sc, "info": info, "design": d, "eps": e, **a})
    with open(OUT / "PLASMODE_BY_FIELD.csv", "w", newline="", encoding="utf-8") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rowsB[0].keys()), lineterminator="\n"); wr.writeheader(); wr.writerows(rowsB)
    # ---- by field pooled over tables and designs (validity per field)
    gf = defaultdict(list)
    for w in W:
        gf[w["field"]].append(w)
    S["by_field"] = {fy: {str(e): agg(ws, e) for e in EPS} for fy, ws in gf.items()}
    gfd = defaultdict(list)
    for w in W:
        gfd[(w["field"], w["design"])].append(w)
    S["by_field_design"] = {f"{fy}|{d}": {str(e): agg(ws, e) for e in EPS} for (fy, d), ws in gfd.items()}
    gd = defaultdict(list)
    for w in W:
        gd[w["design"]].append(w)
    S["by_design"] = {d: {str(e): agg(ws, e) for e in EPS} for d, ws in gd.items()}
    S["overall"] = {str(e): agg(W, e) for e in EPS}
    # ---- negative controls
    gn = defaultdict(list)
    for w in W:
        gn[(w["scenario"], w["design"])].append(w)
    S["nc_by_scenario_design"] = {f"{sc}|{d}|{e}": nc_agg(ws, e) for (sc, d), ws in gn.items() for e in EPS}
    S["nc_overall"] = {str(e): nc_agg(W, e) for e in EPS}
    # ---- checks
    agree = []; lit = 0; lam_ok = True
    for w in W:
        lit += w["ctx"]["rule3_literal_mismatch"]
        for e in EPS:
            for rule in ("R3", "UNCERT"):
                r = w["rules"][f"{rule}|{e}"]
                if "R_cert_exact" in r:
                    agree.append(abs(r["R_cert_mc"] - r["R_cert_exact"]) / max(r["R_cert_mc_se"], 1 / M))
    agree = np.array(agree)
    exceed = [{"world": w["world"], "eps": e, "mc": w["rules"][f"R3|{e}"]["R_cert_mc"], "se": w["rules"][f"R3|{e}"]["R_cert_mc_se"],
               "exact": w["rules"][f"R3|{e}"].get("R_cert_exact")} for w in W for e in EPS
              if w["rules"][f"R3|{e}"]["R_cert_mc"] > e + 3 * w["rules"][f"R3|{e}"]["R_cert_mc_se"]
              or w["rules"][f"R3|{e}"].get("R_cert_exact", 0) > e + 1e-12]
    point_exceed = [{"world": w["world"], "eps": e, "mc": w["rules"][f"R3|{e}"]["R_cert_mc"], "se": w["rules"][f"R3|{e}"]["R_cert_mc_se"],
                     "exact": w["rules"][f"R3|{e}"].get("R_cert_exact")} for w in W for e in EPS if w["rules"][f"R3|{e}"]["R_cert_mc"] > e]
    must_all = {str(e): nc_agg(W, e) for e in EPS}
    S["checks"] = {"literal_rule_mismatches": int(lit), "n_exact_rule_values": int(len(agree)),
                   "n_agree_within_3.5": int((agree <= 3.5).sum()), "share_agree": float((agree <= 3.5).mean()) if len(agree) else float("nan"),
                   "max_abs_z_mc_vs_exact": float(agree.max()) if len(agree) else float("nan"),
                   "P1_exceedances": exceed, "R3_mc_point_above_eps": point_exceed,
                   "n_worlds_single_or_zero_group": int(sum(w["ctx"]["n_groups"] <= 1 for w in W)),
                   "groups_hist": {str(k): int(v) for k, v in zip(*np.unique([w["ctx"]["n_groups"] for w in W], return_counts=True))}}
    tight = {}
    for e in EPS:
        gaps = [e - w["rules"][f"R3|{e}"]["R_cert_exact"] for w in W if "R_cert_exact" in w["rules"][f"R3|{e}"]]
        tight[str(e)] = {"n_exact_within_1e-6_of_eps": int(sum(g < 1e-6 for g in gaps)), "min_gap_eps_minus_exact": float(min(gaps)),
                         "n_exact_within_1e-6_by_design": {d: int(sum(1 for w in W if w["design"] == d and "R_cert_exact" in w["rules"][f"R3|{e}"]
                                                                and e - w["rules"][f"R3|{e}"]["R_cert_exact"] < 1e-6)) for d in L.DESIGNS},
                         "multigroup_mc_max_by_design": {d: max([w["rules"][f"R3|{e}"]["R_cert_mc"] for w in W if w["design"] == d
                                                                 and "R_cert_exact" not in w["rules"][f"R3|{e}"]], default=None) for d in L.DESIGNS}}
    rounded_rows = []                                        # Table-1 rows whose largest R_cert prints as eps (3 decimals)
    for (sc, info, d), ws in groups.items():
        for e in EPS:
            b = max((w["rules"][f"R3|{e}"].get("R_cert_exact", w["rules"][f"R3|{e}"]["R_cert_mc"]), "R_cert_exact" in w["rules"][f"R3|{e}"]) for w in ws)
            if round(b[0], 3) == e:
                rounded_rows.append({"row": f"{sc}|{info}|{d}", "eps": e, "max": b[0], "is_exact": b[1], "gap": e - b[0]})
    tight["rows_printing_eps"] = {"n": len(rounded_rows), "all_exact": all(r["is_exact"] for r in rounded_rows),
                                  "max_gap": max((r["gap"] for r in rounded_rows), default=None), "min_gap": min((r["gap"] for r in rounded_rows), default=None)}
    S["checks"]["tightness"] = tight
    S["pass"] = {"P1_validity": len(exceed) == 0,
                 "P2_mc_exact_agreement": bool(len(agree) == 0 or (agree <= 3.5).mean() >= 0.99),
                 "P3_uncert_must_breach": all(must_all[str(e)]["UNCERT"]["n_must_breach"] == must_all[str(e)]["UNCERT"]["n_must"] for e in EPS),
                 "P4_noplus1_discriminating": all(must_all[str(e)]["NOPLUS1"]["n_gt_eps_3se_all"] >= 1 for e in EPS),
                 "literal_mismatch_zero": lit == 0}
    S["timing"] = {"t_s_mean": float(np.mean([w["t_s"] for w in W])), "t_fit_s_mean": float(np.mean([w["t_fit_s"] for w in W])),
                   "cpu_s_sum": float(np.sum([w["t_s"] for w in W]))}
    S["planted_loss_pct_by_rate"] = {f"{sc}|{info}": np.mean([w["table"]["mean_loss_pct_by_rate"] for w in W if w["scenario"] == sc and w["info"] == info and w["design"] == "CR5"], 0).tolist()
                                     for sc, info in L.SCENARIOS}
    S["share_cells_loss_gt_delta_next_lower_CR5"] = {f"{sc}|{info}": float(np.mean([w["table"]["share_cells_loss_gt_delta_at_next_lower"] for w in W if w["scenario"] == sc and w["info"] == info and w["design"] == "CR5"]))
                                                    for sc, info in L.SCENARIOS}
    (OUT / "PLASMODE_SUMMARY.json").write_text(json.dumps(S, indent=1, default=float), encoding="utf-8")
    # ---- markdown tables
    md = []
    md.append("### Table 1. By planted table x design (pooled over 8 field-years and %d replicates; entries eps = 0.10 / 0.20)\n" % len(full))
    md.append("| Table | Design | Worlds | Maps (%) | P(non-empty) | Cut (%) | R_cert mean | R_cert max | MC > eps+3se | Exact n / max | Shortfall among cuts (%) | Loss > delta among cuts (%) | N saved | Ref. |")
    md.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for sc, info in L.SCENARIOS:
        for d in L.DESIGNS:
            a, b = TA[f"{sc}|{info}|{d}|0.1"], TA[f"{sc}|{info}|{d}|0.2"]
            md.append(f"| {SC_LABEL[(sc, info)]} | {d} | {a['worlds']} | {f(a['maps_pct'],0)} / {f(b['maps_pct'],0)} | {f(a['p_nonempty_draws'],2)} / {f(b['p_nonempty_draws'],2)} | "
                      f"{f(a['cut_pct'])} / {f(b['cut_pct'])} | {f(a['Rcert_mean'],3)} / {f(b['Rcert_mean'],3)} | {f(a['Rcert_max'],3)} / {f(b['Rcert_max'],3)} | "
                      f"{a['n_mc_gt_eps_3se']} / {b['n_mc_gt_eps_3se']} | {a['n_exact']}, {f(a['exact_max'],3)} / {b['n_exact']}, {f(b['exact_max'],3)} | "
                      f"{f(a['fail_among_cut_pct'],0)} / {f(b['fail_among_cut_pct'],0)} | {f(a['lossgt_among_cut_pct'],0)} / {f(b['lossgt_among_cut_pct'],0)} | "
                      f"{f(a['N_saved'])} / {f(b['N_saved'])} | {f(a['ref'])} |")
    for e in EPS:
        md.append(f"\n### Table 2.{int(e*10)}. By field-year x table x design, eps = {e:.2f} ({len(full)} replicates per cell; per design: "
                  "Maps % | R_cert mean / max | shortfall among cuts % | N saved / Ref.)\n")
        md.append("| Field-year | Table | CR5 maps | CR5 R_cert | CR5 short. | CR5 N / Ref | TWO maps | TWO R_cert | TWO short. | TWO N / Ref | "
                  "STR maps | STR R_cert | STR short. | STR N / Ref |")
        md.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
        for fy in L.FIELDS:
            for sc, info in L.SCENARIOS:
                cells = []
                for d in L.DESIGNS:
                    r = next(x for x in rowsB if x["field"] == fy and x["scenario"] == sc and x["info"] == info and x["design"] == d and x["eps"] == e)
                    cells += [f(r["maps_pct"], 0), f"{f(r['Rcert_mean'], 3)} / {f(r['Rcert_max'], 3)}", f(r["fail_among_cut_pct"], 0),
                              f"{f(r['N_saved'])} / {f(r['ref'])}"]
                md.append(f"| {FY_LABEL[fy]} | {SC_LABEL[(sc, info)]} | " + " | ".join(cells) + " |")
    md.append("\n### Table 3. Negative controls (pooled over field-years and replicates; entries eps = 0.10 / 0.20)\n")
    md.append("| Table | Design | Must-breach worlds | UNCERT breaching (of must) | UNCERT mean R_cert (must) | NOPLUS1 > eps+3se (all worlds) | NOPLUS1 > eps+3se (must) | NOPLUS1 max R_cert | Rule (3) max R_cert |")
    md.append("|---|---|---|---|---|---|---|---|---|")
    for sc, _ in [("surplus", 0), ("heterogeneous", 0), ("limited", 0), ("lofo", 0)]:
        for d in L.DESIGNS:
            a, b = S["nc_by_scenario_design"][f"{sc}|{d}|0.1"], S["nc_by_scenario_design"][f"{sc}|{d}|0.2"]
            md.append(f"| {sc} | {d} | {a['UNCERT']['n_must']} / {b['UNCERT']['n_must']} | {a['UNCERT']['n_must_breach']} / {b['UNCERT']['n_must_breach']} | "
                      f"{f(a['UNCERT']['mean_Rcert_must'],3)} / {f(b['UNCERT']['mean_Rcert_must'],3)} | {a['NOPLUS1']['n_gt_eps_3se_all']} / {b['NOPLUS1']['n_gt_eps_3se_all']} | "
                      f"{a['NOPLUS1']['n_must_gt_eps_3se']} / {b['NOPLUS1']['n_must_gt_eps_3se']} | {f(a['NOPLUS1']['max_Rcert'],3)} / {f(b['NOPLUS1']['max_Rcert'],3)} | "
                      f"{f(a['R3']['max_Rcert'],3)} / {f(b['R3']['max_Rcert'],3)} |")
    md.append("\n### Table 4. By field-year (pooled over tables and designs; entries eps = 0.10 / 0.20)\n")
    md.append("| Field-year | Worlds | Maps (%) | R_cert mean | R_cert max | MC > eps+3se | Shortfall among cuts (%) | N saved | Ref. | Std-rate shortfall (%) |")
    md.append("|---|---|---|---|---|---|---|---|---|---|")
    for fy in L.FIELDS:
        a, b = S["by_field"][fy]["0.1"], S["by_field"][fy]["0.2"]
        md.append(f"| {FY_LABEL[fy]} | {a['worlds']} | {f(a['maps_pct'],0)} / {f(b['maps_pct'],0)} | {f(a['Rcert_mean'],3)} / {f(b['Rcert_mean'],3)} | {f(a['Rcert_max'],3)} / {f(b['Rcert_max'],3)} | "
                  f"{a['n_mc_gt_eps_3se']} / {b['n_mc_gt_eps_3se']} | {f(a['fail_among_cut_pct'],0)} / {f(b['fail_among_cut_pct'],0)} | {f(a['N_saved'])} / {f(b['N_saved'])} | {f(a['ref'])} | {f(a['std_shortfall_pct'],0)} |")
    (OUT / "PLASMODE_TABLES.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    # ---- LaTeX table (scenario x design, eps 0.10 / 0.20)
    ft = lambda x, nd=1: f(x, nd).replace("n/a", "--")
    tex = [r"\begin{table}[t]", r"\centering", r"\caption{Real-field plasmode: unchanged N-PACT on the eight yield-bearing field-years with planted, known potential yields (post hoc, exploratory; planted responses, not real treatment effects; %d worlds per row, 8 field-years $\times$ %d replicates). Entries are $\varepsilon=0.10$\,/\,$0.20$. Maps: worlds with a non-empty map. Cut: share of calibration cells cut. Largest $R_{\mathrm{cert}}$: exact value where the world has one recommendation group, otherwise the estimate from 2,000 calibration redraws with the trained model fixed; no exact value exceeded $\varepsilon$, and entries printed as 0.100 or 0.200 are exact single-group values at most %.4f below $\varepsilon$ (%d and %d worlds lie within $10^{-6}$ of it); in multi-group worlds the largest estimates were %.3f and %.3f (CR5) and %.3f and %.3f (STR). Loss $>\delta$: share of cut cells whose planted yield fell more than $\delta$ below their own standard-rate yield, pooled. N saved and Ref. (known-truth reference) in kg\,N/ha per calibration cell; on TWO the reference is capped at 17.3.}" % (len(full) * 8, len(full), tight["rows_printing_eps"]["max_gap"], tight["0.1"]["n_exact_within_1e-6_of_eps"], tight["0.2"]["n_exact_within_1e-6_of_eps"],
                                                       tight["0.1"]["multigroup_mc_max_by_design"]["CR5"], tight["0.2"]["multigroup_mc_max_by_design"]["CR5"],
                                                       tight["0.1"]["multigroup_mc_max_by_design"]["STR"], tight["0.2"]["multigroup_mc_max_by_design"]["STR"]),
           r"\label{tab:plasmode}", r"\scriptsize", r"\setlength{\tabcolsep}{2.5pt}", r"\begin{tabular}{llrrrrrr}", r"\hline",
           r"Planted table & Design & Maps (\%) & Cut (\%) & Largest $R_{\mathrm{cert}}$ & Loss $>\delta$ (\%) & N saved & Ref. \\", r"\hline"]
    for sc, info in L.SCENARIOS:
        for d in L.DESIGNS:
            a, b = TA[f"{sc}|{info}|{d}|0.1"], TA[f"{sc}|{info}|{d}|0.2"]
            tex.append(f"{SC_LABEL[(sc, info)] if d == 'CR5' else ''} & {d} & {ft(a['maps_pct'],0)}/{ft(b['maps_pct'],0)} & {ft(a['cut_pct'],0)}/{ft(b['cut_pct'],0)} & "
                       f"{ft(a['Rcert_max'],3)}/{ft(b['Rcert_max'],3)} & {ft(a['lossgt_among_cut_pct'],0)}/{ft(b['lossgt_among_cut_pct'],0)} & {ft(a['N_saved'])}/{ft(b['N_saved'])} & {ft(a['ref'])} \\\\")
        tex.append(r"\hline")
    tex += [r"\end{tabular}", r"\end{table}"]
    (OUT / "PLASMODE_TABLE.tex").write_text("\n".join(tex) + "\n", encoding="utf-8")
    print(json.dumps({"n_worlds": len(W), "reps": full, "pass": S["pass"], "checks": {k: v for k, v in S["checks"].items() if k not in ("P1_exceedances", "R3_mc_point_above_eps")},
                      "overall": S["overall"]}, indent=1, default=float))


if __name__ == "__main__":
    main()
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

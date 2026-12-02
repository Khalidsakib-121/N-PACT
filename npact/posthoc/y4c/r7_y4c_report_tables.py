"""Formatting only (no new statistics): Y4C_SUMMARY.json -> Markdown tables and LaTeX rows for the results note.
Usage: python -I -B r7_y4c_report_tables.py [Y4C_SUMMARY.json]  -> Y4C_REPORT_TABLES.md, Y4C_TABLE_S27C.tex"""
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1])); import _paths as PP  # noqa: E402  [release] repository-relative paths
OUT = PP.out_dir("y4c")   # [release] output folder
S = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8")) if len(sys.argv) > 1 else json.loads(__import__("gzip").open(PP.FROZEN / "runs" / "y4c" / "Y4C_SUMMARY.json.gz", "rt", encoding="utf-8").read())   # [release] default: the frozen summary
NAME = {"henrys_2018": "henrys 2018", "henrys_2016": "henrys 2016", "sec1west_2016": "sec1west 2016", "sec1west_2019": "sec1west 2019",
        "sec35middle_2018": "sec35middle 2018", "sec35middle_2016": "sec35middle 2016", "sec1east_2017": "sec1east 2017", "sec1east_2019": "sec1east 2019"}
ORDER = ["U1", "U2", "U3", "U4", "U5", "U6", "U7", "U8", "U9", "U10", "U11", "U12", "R1", "R2", "R3", "R4", "R5", "R6", "R7"]


def f(x, n=3):
    if x is None:
        return "n/a"
    if isinstance(x, float) and math.isinf(x):
        return "inf"
    return f"{x:.{n}f}"


def ctl(c):
    return "n/a" if c is None else f"{f(c['R_bar'])} {'FAIL' if c['FAILS_as_control'] else 'no fail'}"


md = []
md.append("### Table A. N-PACT (rule 3) per unit, level and table\n")
md.append("R-bar = pooled mean over 12 x 4,000 redraws; U95 = pooled clustered upper limit; maxU95_b = largest conditional upper limit over the 12 training draws; "
          "verdict = PASS iff both <= eps + 0.01; NE = P(non-empty map).\n")
md.append("| Unit | Field-year, pop, law | eps | No effect: R-bar / U95 / maxU95_b / verdict / NE | Harm: R-bar / U95 / maxU95_b / verdict / NE | Harm below target: R-bar / U95 / maxU95_b / verdict / NE |")
md.append("|---|---|---|---|---|---|")
for u in ORDER:
    U = S["units"][u]; lab = f"{NAME[U['field']]}, {U['pop']}, {U['law']}"
    if not U["complete"]:
        md.append(f"| {u} | {lab} | - | {U['status']} ({U['completed_b']} b) | | |"); continue
    for e in (0.1, 0.2):
        if e not in U["eps_feasible"]:
            md.append(f"| {u} | {lab} | {e} | infeasible by design | | |"); continue
        row = []
        for tb in ("T0", "T1", "T1tau"):
            c = U["cells"][f"{tb}|{e}|CertiN"]
            row.append(f"{f(c['R_bar'])} / {f(c['U95_pool'])} / {f(c['max_U95_b'])} / {'PASS' if c['holds'] else 'FAIL'} / {f(c['P_nonempty'])}"
                       + (" (weak)" if c["weak_evidence"] else ""))
        md.append(f"| {u} | {lab} | {e} | " + " | ".join(row) + " |")
md.append("\n### Table B. Negative controls per unit and level (R-bar; FAIL = U95_pool > eps + 0.01)\n")
md.append("| Unit | eps | NC-i harm (T1) | NC-i harm below target (T1tau) | share u+>0 (T1tau) | NC-ii harm (T1; 4 draws) | NC-iii no-effect / harm / below-target (descriptive) |")
md.append("|---|---|---|---|---|---|---|")
for u in ORDER:
    U = S["units"][u]
    if not U["complete"]:
        continue
    for e in U["eps_feasible"]:
        c = U["cells"]
        md.append(f"| {u} | {e} | {ctl(c[f'T1|{e}|NC-i'])} | {ctl(c[f'T1tau|{e}|NC-i'])} | {f(c[f'T1tau|{e}|NC-i']['share_uplus_pos'])} | "
                  f"{ctl(c.get(f'T1|{e}|NC-ii'))} | {f(c[f'T0|{e}|NC-iii']['R_bar'])} / {f(c[f'T1|{e}|NC-iii']['R_bar'])} / {f(c[f'T1tau|{e}|NC-iii']['R_bar'])} |")
md.append("\n### Table C. Target-level diagnostic (T1 fit; mean over the 12 training draws)\n")
md.append("| Unit | n_cal | CAL cells recommended d_L (T0 / T1) | median(Y_obs - tau) on recommended CAL cells, bu/ac | median(Y_obs - tau) on all CAL cells | mean task s |")
md.append("|---|---|---|---|---|---|")
for u in ORDER:
    U = S["units"][u]
    if not U["complete"]:
        continue
    d = U["diag"]
    md.append(f"| {u} | {d['n_cal']} | {f(d['mean_n_cal_rec_dL_T0'], 1)} / {f(d['mean_n_cal_rec_dL_T1'], 1)} | {f(d['mean_over_b_median_Yobs_minus_tau_rec_T1'], 1)} "
              f"({d['n_b_with_rec']} b) | {f(d['mean_over_b_median_Yobs_minus_tau_cal_T1'], 1)} | {f(d['mean_task_s'], 0)} |")
cc = S["crosscheck_consistency"]
md.append(f"\n### Table D. Self-check against the original Y4 (U1-U7; original draws t >= 12)\n\n{cc['n']} comparisons; |z| > 1.96: {cc['n_abs_z_gt_1.96']}; "
          f"|z| > 3: {cc['n_abs_z_gt_3']}; max |z| = {f(cc['max_abs_z'], 2)}; consistent: {cc['consistent']}.\n")
md.append("| Unit | Table | eps | Rule | Y4C R-bar (SE) | Original R-bar (SE), N | z |")
md.append("|---|---|---|---|---|---|---|")
for x in cc["comparisons"]:
    md.append(f"| {x['unit']} | {x['table']} | {x['eps']} | {x['rule']} | {f(x['R_bar_y4c'], 4)} ({f(x['se_y4c'], 4)}) | {f(x['R_bar_orig_t_ge_B'], 4)} ({f(x['se_orig'], 4)}), {x['N_orig']} | {f(x['z'], 2)} |")
tie = S["crosscheck_exact_tie"]
md.append(f"\nExact implementation tie (m = 0 vs original draw t = b, b < 12): {tie['rows_compared']} rows compared, {tie['mismatches']} mismatches.\n")
if S["p64"]:
    md.append("### Table E. 64-order agreement (U1, training draws b = 0..3; same 4,000 calibration redraws)\n")
    md.append("| b | identical d-hat on CAL (T0 / T1) | identical prescribed set: T0 eps .1 / .2 | T1tau eps .1 / .2 | R-bar_b T0 eps .1: P16 / P64 | T0 eps .2: P16 / P64 | T1tau eps .1: P16 / P64 | T1tau eps .2: P16 / P64 | max U95_b at P64 (CertiN, all tables) |")
    md.append("|---|---|---|---|---|---|---|---|---|")
    for r in S["p64"]:
        R = r["R_bar_b"]; I = r["identical_prescribed_set_share"]; D = r["dhat_identical_share"]
        mx = max(v["U95_b_P64"] for v in R.values())
        md.append(f"| {r['b']} | {f(D['T0'])} / {f(D['T1'])} | {f(I['T0|0.1'])} / {f(I['T0|0.2'])} | {f(I['T1tau|0.1'])} / {f(I['T1tau|0.2'])} | "
                  f"{f(R['T0|0.1|CertiN']['P16'])} / {f(R['T0|0.1|CertiN']['P64'])} | {f(R['T0|0.2|CertiN']['P16'])} / {f(R['T0|0.2|CertiN']['P64'])} | "
                  f"{f(R['T1tau|0.1|CertiN']['P16'])} / {f(R['T1tau|0.1|CertiN']['P64'])} | {f(R['T1tau|0.2|CertiN']['P16'])} / {f(R['T1tau|0.2|CertiN']['P64'])} | {f(mx)} |")
(OUT / "Y4C_REPORT_TABLES.md").write_text("\n".join(md) + "\n", encoding="utf-8")

# LaTeX: one compact row per (unit, eps)
tex = []
for e in (0.2, 0.1):
    tex.append(r"\multicolumn{10}{l}{$\varepsilon=" + f"{e:.2f}" + r"$}\\")
    for u in ORDER:
        U = S["units"][u]
        if not U["complete"]:
            tex.append(f"{u} & {NAME[U['field']]} & {U['pop']}/{U['law']} & \\multicolumn{{7}}{{l}}{{{U['status']}}}\\\\"); continue
        if e not in U["eps_feasible"]:
            tex.append(f"{u} & {NAME[U['field']]} & {U['pop']}/{U['law']} & \\multicolumn{{7}}{{l}}{{infeasible by design}}\\\\"); continue
        c = U["cells"]; t0, t1, tt = c[f"T0|{e}|CertiN"], c[f"T1|{e}|CertiN"], c[f"T1tau|{e}|CertiN"]
        star = lambda x: "$^*$" if x["weak_evidence"] else ""
        cf = lambda x: "n/a" if x is None else (f"{x['R_bar']:.3f}" + ("" if x["FAILS_as_control"] else r"$^\dagger$"))
        v = lambda x: f"{x['R_bar']:.3f} ({x['U95_pool']:.3f})" + ("" if x["holds"] else r"$^\ddagger$")
        tex.append(f"{u} & {NAME[U['field']]} & {U['pop']}/{U['law']} & {v(t0)} & {t0['P_nonempty']:.2f}{star(t0)} & {v(t1)} & {v(tt)} & {tt['P_nonempty']:.2f}{star(tt)} & "
                   f"{cf(c[f'T1|{e}|NC-i'])} / {cf(c[f'T1tau|{e}|NC-i'])} & {cf(c.get(f'T1|{e}|NC-ii'))}\\\\")
(OUT / "Y4C_TABLE_S27C.tex").write_text("\n".join(tex) + "\n", encoding="utf-8")
print("written Y4C_REPORT_TABLES.md, Y4C_TABLE_S27C.tex")
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

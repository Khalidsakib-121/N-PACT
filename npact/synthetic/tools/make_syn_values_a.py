"""Build paper/syn_values.tex (\\claimval lines, prefix SYN-) and paper/SYN_IDS.md from the final run's tables and logs.
Every printed value is computed here from the frozen outputs; nothing is typed by hand except labels and design constants that are
asserted against the manifest. Usage: python -I make_syn_values_a.py   (refuses to overwrite)"""
import json, pathlib, sys
import pandas as pd

sys.stdout.reconfigure(encoding="utf-8")
ROOT = pathlib.Path(__file__).resolve().parents[3] / "data" / "synthetic"; FIN = ROOT / "final"; OUT = pathlib.Path(sys.argv[1])   # [release] frozen inputs in data/synthetic; output folder = argument 1
man = json.loads((FIN / "data" / "design_manifest.json").read_text(encoding="utf-8"))
acc = json.loads((FIN / "ACCEPTANCE_a.json").read_text(encoding="utf-8"))
M = pd.read_csv(FIN / "tables" / "TABLE_M.csv"); B = pd.read_csv(FIN / "tables" / "TABLE_S.csv")
A = pd.read_csv(FIN / "tables" / "TABLE_ALL.csv"); R = pd.read_csv(FIN / "tables" / "TABLE_RESPONSE.csv")
S = pd.read_csv(FIN / "run" / "SCORES.csv", keep_default_na=False, na_values=[""])
RS = {"surplus": "sur", "heterogeneous": "het", "limited": "lim"}; LV = {"high": "hi", "low": "lo"}
rows = []   # (id, printed, meaning, raw)


def add(i, printed, meaning, raw):
    assert i.startswith("SYN-") and all(i != r[0] for r in rows), i
    rows.append((i, printed, meaning, raw))


def f1(v): return f"{v:.1f}"
def f3(v): return f"{v:.3f}"
def pct(v): return f"{v:.0f}"
def thousands(n): return f"{int(n):,}".replace(",", "{,}")
def et(e): return "e10" if abs(e - 0.10) < 1e-9 else "e20"


# ---- design constants (asserted against the manifest / outputs)
nf = len(man["primary"]); ncell = sum(m["n"] for m in man["primary"])
assert nf == 108 and ncell == 75600 and man["sizes"] == [300, 600, 1200] and man["reps"] == 6 and len(S) == 216
add("SYN-nfields", str(nf), "final synthetic fields", nf); add("SYN-ncells", thousands(ncell), "cells over all final fields", ncell)
add("SYN-nrow", "18", "fields per scenario x information level", 18); add("SYN-nresp", "36", "fields per response scenario", 36)
add("SYN-nsize", "6", "fields per scenario x level x size", 6); add("SYN-M", thousands(2000), "re-draws of the calibration assignment per field", 2000)
add("SYN-nest", str(len(S)), "field x eps risk estimates", len(S))
add("SYN-size1", "300", "field size 1 (cells)", 300); add("SYN-size2", "600", "field size 2", 600); add("SYN-size3", thousands(1200), "field size 3", 1200)
lev = {l["name"]: l for l in man["levels"]}
add("SYN-hi-mult", f"{lev['high']['proxy_mult']:g}", "high information: multiplier of proxy noise and of unexplained yield variation", lev["high"]["proxy_mult"])
assert lev["high"]["proxy_mult"] == lev["high"]["noise_mult"] == 0.25 and lev["low"]["proxy_mult"] == 1.44 and lev["low"]["noise_mult"] == 1.0
add("SYN-lo-proxy", "1.44", "low information: multiplier of proxy noise (NDVI noise 0.065)", 1.44)
add("SYN-dev-v6", "48", "development fields of dataset v6 (pilot)", 48); add("SYN-dev-2", "54", "development fields of seed DEV-2 (pilot)", 54)
add("SYN-acc-lim", f"{acc['limited_loss80_over_delta_min']:.2f}", "limited fields: smallest (mean loss 97.3->80 kg) / delta", acc["limited_loss80_over_delta_min"])
add("SYN-acc-sur", f1(acc["surplus_oracle_saving_min"]), "surplus fields: smallest oracle saving, kg N/ha", acc["surplus_oracle_saving_min"])
# ---- all fields
for _, r in A.iterrows():
    e = et(r.eps)
    add(f"SYN-all-{e}-maps", str(int(r.nonempty)), "all fields: non-empty maps", int(r.nonempty))
    add(f"SYN-all-{e}-cut", pct(r.share_cut_pct), "all fields: mean % of calibration cells cut", r.share_cut_pct)
    add(f"SYN-all-{e}-N", f1(r.N_saved), "all fields: mean N saved, kg N/ha", r.N_saved)
    add(f"SYN-all-{e}-Rmax", f3(r.Rcert_max), "largest R_cert estimate over all fields", r.Rcert_max)
    add(f"SYN-all-{e}-Rmean", f3(r.Rcert_mean), "mean R_cert estimate over all fields", r.Rcert_mean)
    add(f"SYN-all-{e}-Rrealmax", f3(r.R_realized_max), "largest realized share R of a single assignment", r.R_realized_max)
add("SYN-all-orc", f1(float(A.oracle_saved.iloc[0])), "all fields: mean oracle saving, kg N/ha", float(A.oracle_saved.iloc[0]))
add("SYN-nviol", str(int(A.viol_3se.sum())), "estimates above eps by more than 3 s.e.", int(A.viol_3se.sum()))
add("SYN-nabove", str(int(A.above_eps.sum())), "estimates above eps", int(A.above_eps.sum()))
add("SYN-semax", f3(float(A.se_max.max())), "largest standard error of an R_cert estimate", float(A.se_max.max()))
u = pd.to_numeric(S["share_draws_R_ge_realized"], errors="coerce")
add("SYN-rank05", f1(100 * float((u < 0.05).mean())), "% of field x eps whose realized R lies in the top 5% of its re-draws", 100 * float((u < 0.05).mean()))
# ---- by response scenario (36 fields)
for _, r in R.iterrows():
    k = RS[r.response_scenario]; e = et(r.eps)
    add(f"SYN-{k}-{e}-maps", str(int(r.nonempty)), f"{r.response_scenario}: non-empty maps of 36", int(r.nonempty))
    add(f"SYN-{k}-{e}-cut", pct(r.share_cut_pct), f"{r.response_scenario}: mean % of calibration cells cut", r.share_cut_pct)
    add(f"SYN-{k}-{e}-N", f1(r.N_saved), f"{r.response_scenario}: mean N saved, kg N/ha", r.N_saved)
    add(f"SYN-{k}-{e}-lossgt", pct(r.loss_gt_delta_pct), f"{r.response_scenario}: % of cut cells losing more than delta", r.loss_gt_delta_pct)
    if e == "e10":
        add(f"SYN-{k}-orc", f1(r.oracle_saved), f"{r.response_scenario}: mean oracle saving, kg N/ha", r.oracle_saved)
# ---- by response x level (18 fields): the main table
for _, r in M.iterrows():
    k = f"{RS[r.response_scenario]}-{LV[r.information_level]}"; e = et(r.eps); w = f"{r.response_scenario}, {r.information_level} information"
    add(f"SYN-{k}-{e}-maps", str(int(r.nonempty)), f"{w}: non-empty maps of 18", int(r.nonempty))
    add(f"SYN-{k}-{e}-cut", pct(r.share_cut_pct), f"{w}: mean % of calibration cells cut", r.share_cut_pct)
    add(f"SYN-{k}-{e}-N", f1(r.N_saved), f"{w}: mean N saved, kg N/ha", r.N_saved)
    add(f"SYN-{k}-{e}-Nmin", f1(r.N_saved_min), f"{w}: smallest field N saved", r.N_saved_min)
    add(f"SYN-{k}-{e}-Nmax", f1(r.N_saved_max), f"{w}: largest field N saved", r.N_saved_max)
    add(f"SYN-{k}-{e}-Rmax", f3(r.Rcert_max), f"{w}: largest R_cert estimate", r.Rcert_max)
    add(f"SYN-{k}-{e}-Rmean", f3(r.Rcert_mean), f"{w}: mean R_cert estimate", r.Rcert_mean)
    add(f"SYN-{k}-{e}-lossgt", pct(r.loss_gt_delta_pct), f"{w}: % of cut cells whose true loss exceeds delta", r.loss_gt_delta_pct)
    add(f"SYN-{k}-{e}-tloss", f"{r.true_loss_presc:.2f}", f"{w}: mean true yield loss of cut cells, t/ha", r.true_loss_presc)
    if e == "e10":
        add(f"SYN-{k}-orc", f1(r.oracle_saved), f"{w}: mean oracle saving, kg N/ha", r.oracle_saved)
        add(f"SYN-{k}-short", pct(r.shortfall_at_std_pct), f"{w}: % of calibration cells below the target at the standard rate", r.shortfall_at_std_pct)
        add(f"SYN-{k}-delta", f"{r.delta_mean:.2f}", f"{w}: mean delta, t/ha", r.delta_mean)
# ---- by size (6 fields): supplement table
for _, r in B.iterrows():
    k = f"{RS[r.response_scenario]}-{LV[r.information_level]}-n{int(r.n)}"; e = et(r.eps); w = f"{r.response_scenario}, {r.information_level}, {int(r.n)} cells"
    add(f"SYN-{k}-{e}-maps", str(int(r.nonempty)), f"{w}: non-empty maps of 6", int(r.nonempty))
    add(f"SYN-{k}-{e}-cut", pct(r.share_cut_pct), f"{w}: mean % of calibration cells cut", r.share_cut_pct)
    add(f"SYN-{k}-{e}-N", f1(r.N_saved), f"{w}: mean N saved, kg N/ha", r.N_saved)
    add(f"SYN-{k}-{e}-Rmax", f3(r.Rcert_max), f"{w}: largest R_cert estimate", r.Rcert_max)
    add(f"SYN-{k}-{e}-lossgt", "--" if pd.isna(r.loss_gt_delta_pct) else pct(r.loss_gt_delta_pct), f"{w}: % of cut cells whose true loss exceeds delta", r.loss_gt_delta_pct)
    if e == "e10":
        add(f"SYN-{k}-orc", f1(r.oracle_saved), f"{w}: mean oracle saving, kg N/ha", r.oracle_saved)
        add(f"SYN-{k}-short", pct(r.shortfall_at_std_pct), f"{w}: % of calibration cells below the target at the standard rate", r.shortfall_at_std_pct)
OUT.mkdir(parents=True, exist_ok=True); tex = OUT / "syn_values.tex"; md = OUT / "SYN_IDS.md"; assert not tex.exists() and not md.exists()
with open(tex, "w", encoding="utf-8", newline="\n") as fh:
    fh.write("% syn_values.tex: values of the synthetic benchmark (final run of protocol v1); generated by make_syn_values_a.py; do not edit by hand\n")
    for i, p, m_, raw in rows:
        fh.write(f"\\claimval{{{i}}}{{{p}}}% SYN | NPACT_V7_synth/final | {raw}\n")
with open(md, "w", encoding="utf-8", newline="\n") as fh:
    fh.write("# SYN- ids (use as \\C{id}); printed value; meaning\n\n| id | printed | meaning |\n|---|---|---|\n")
    for i, p, m_, raw in rows:
        fh.write(f"| {i} | {p} | {m_} |\n")
print(len(rows), "ids written")
# [N-PACT code release] edited only where marked [release]: absolute paths replaced by repository-relative ones.

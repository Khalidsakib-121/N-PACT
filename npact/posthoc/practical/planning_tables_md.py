"""Render the planning lookup (PLANNING_LOOKUP.json) as markdown tables. No computation beyond formatting."""
import json
from pathlib import Path

import gzip, sys  # noqa: E401  [release]
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); import _paths as PP  # noqa: E402  [release] repository-relative paths
OUTD = PP.out_dir("practical")   # [release] output folder
d = json.loads((OUTD / "PLANNING_LOOKUP.json").read_text(encoding="utf-8")) if (OUTD / "PLANNING_LOOKUP.json").exists() else json.loads(gzip.open(PP.FROZEN / "practical" / "outputs" / "PLANNING_LOOKUP.json.gz", "rt", encoding="utf-8").read())   # [release]
look = {(r["eps"], r["rates"], r["strata"], r["rho"], r["cells"]): r for r in d["lookup"]}
mins = {(r["eps"], r["rates"], r["strata"], r["rho"]): r for r in d["min_cells"]}
CELLS = (100, 150, 200, 300, 400, 500, 700, 1000)


def fmt(p):
    if p >= 0.995:
        return "1.00"
    if p < 0.005:
        return "0" if p == 0 else "<.01"
    return f"{p:.2f}"


for col, tag in (("P_feas", "feas"), ("P_full_r0.05", "full05")):
    for rho in ("1/2", "1/4"):
        s = f"| eps | rates | strata | " + " | ".join(f"{c} cells ({c*0.15:.0f} ha)" for c in CELLS) + " |\n|" + "|".join(["---"] * (3 + len(CELLS))) + "|\n"
        for eps in ("0.20", "0.10"):
            for R in (3, 4, 5, 6):
                for S in (1, 2, 3, 4):
                    cells = []
                    for c in CELLS:
                        r = look[(eps, R, S, rho, c)]
                        cells.append(("**X** " if r["sure_ruleout"] else "") + fmt(r[col]))
                    s += f"| {eps} | {R} | {S} | " + " | ".join(cells) + " |\n"
        (OUTD / f"tables_planning_{tag}_rho{rho.replace('/', '-')}.md").write_text(s, encoding="utf-8")

s = "| eps | rates | strata | rho=1/2: cells for P>=0.5 / 0.8 / 0.9 | rho=1/4: cells for P>=0.5 / 0.8 / 0.9 | ha at P>=0.8 (rho=1/2 / 1/4) | D6 minimum cells (one zone per stratum) |\n|---|---|---|---|---|---|---|\n"
for eps in ("0.20", "0.10"):
    for R in (3, 4, 5, 6):
        for S in (1, 2, 3, 4):
            a, b = mins[(eps, R, S, "1/2")], mins[(eps, R, S, "1/4")]
            s += (f"| {eps} | {R} | {S} | {a['minN_P50']} / {a['minN_P80']} / {a['minN_P90']} | {b['minN_P50']} / {b['minN_P80']} / {b['minN_P90']} | "
                  f"{a['minHa_P80']} / {b['minHa_P80']} | {a['D6_min_total_cells']} |\n")
(OUTD / "tables_planning_mincells.md").write_text(s, encoding="utf-8")
print("ok")
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

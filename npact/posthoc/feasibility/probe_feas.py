"""Read-only probe: per-field-year inventory + outcome-free (design-only) feasibility map for N-PACT.
Reads only design cells, rate assignments and (for counting availability only) the yield column's finiteness."""
import sys, json, math
from math import comb, ceil
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); import _paths as PP  # noqa: E402  [release] repository-relative paths
R = PP.RUNS   # [release] data/real/runs (byte copies)
sys.path.insert(0, str(PP.V3))   # [release]
import v3_a12_split as SPL

C = pd.read_csv(R / "design_cells" / "V3_CELLS.csv")
AT = pd.read_csv(R / "design_cells" / "V3_CELLS_ATOMS.csv")
A3 = pd.read_csv(PP.RUNS / "a2_checks" / "V3_ANALYSIS_REGION_A3.csv")[["cell_id", "in_design_stable_core"]]
FYS = ["henrys_2016", "henrys_2018", "sec35middle_2016", "sec35middle_2018", "sec1west_2016", "sec1west_2019",
       "sec1east_2017", "sec1east_2019", "millview_2019"]
EPS = (0.2, 0.1)
kstar = lambda e: ceil(1 / e - 1e-12) - 1


def hyp_pmf(N, K, n, k):
    return comb(K, k) * comb(N - K, n - k) / comb(N, n)


def p_feas_single(n, n_d, D, eps):
    """one group of D of n CAL cells recommended d; k ~ Hyp(n, n_d, D); zero-failure certifiable iff k>=k* and D-k>=1."""
    ks = kstar(eps)
    return sum(hyp_pmf(n, n_d, D, k) for k in range(ks, min(n_d, D) + 1) if D - k >= 1)


def p_all(k, r, eps):
    fs = [f for f in range(k + 1) if (f + 1) / (k + 1) <= eps + 1e-12]
    if not fs:
        return 0.0
    f = max(fs); return sum(comb(k, s) * r ** s * (1 - r) ** (k - s) for s in range(f + 1))


def d6_best(n, r, eps):
    best = (0.0, None)
    for k in range(1, n):
        J = p_all(k, r, eps) * (n - k)
        if J > best[0] + 1e-15:
            best = (J, k)
    return best


rows = []
for fy in FYS:
    at = AT[AT.field_year == fy]; std = float(at[at.is_base.astype(bool)].atom_native.iloc[0]) if at.is_base.any() else None
    lbs = dict(zip(at.atom_native.astype(float), at.atom_lbsN.astype(float)))
    if fy == "henrys_2018":
        Rg = pd.read_csv(PP.V4X / "H18_REGION_112.csv"); ids = Rg.cell_id.astype(str).tolist()
        rate = Rg.assigned_atom_native.to_numpy(float); std = 75.2
        O = pd.read_csv(R / "a12/henrys2018_prep/H18_OUT_112.csv").set_index("cell_id")
        y = O.reindex(ids).yield_bu_ac.to_numpy(float); y[O.reindex(ids).missing.fillna(True).astype(bool).to_numpy()] = np.nan
        region = "H18_REGION_112 (base block excluded)"
    else:
        c = C[(C.field_year == fy) & C.keepF2.astype(bool)]
        if fy == "henrys_2016":
            c = c.merge(A3, on="cell_id", how="left"); c = c[c.in_design_stable_core.fillna(False).astype(bool)]; region = "A3 design-stable core (keepF2)"
        else:
            region = "keepF2 cells"
        ids = c.cell_id.astype(str).tolist(); rate = c.atom_native.to_numpy(float)
        op = R / "outcomes" / f"OUT_{fy}.csv"
        if op.exists():
            y = pd.read_csv(op).set_index("cell_id").reindex(ids).yield_bu_ac.to_numpy(float)
        else:
            y = np.full(len(ids), np.nan)
    tr, _ = SPL.hash_split(fy, ids, 0.3); cal = ~tr
    n = int(cal.sum()); N = len(ids)
    rc = pd.Series(rate).value_counts().sort_index(); rcc = pd.Series(rate[cal]).value_counts().sort_index()
    lower = [a for a in rcc.index if a < std - 1e-9]
    nd_max = int(max([rcc[a] for a in lower], default=0)); d_best = max(lower, key=lambda a: rcc[a]) if lower else None
    row = dict(field_year=fy, region=region, N_region=N, n_rates=int((rc > 0).sum()), std_native=std,
               std_lbsN=lbs.get(std), counts_region={str(k): int(v) for k, v in rc.items()},
               n_yield=int(np.isfinite(y).sum()), n_train=int(tr.sum()), n_cal=n,
               cal_counts={str(k): int(v) for k, v in rcc.items()}, max_lower_cal_count=nd_max, best_lower=d_best)
    for e in EPS:
        es = f"{e:.1f}"; ks = kstar(e)
        row[f"asrun_ruledout_{es}"] = (nd_max + 1 < 1 / e - 1e-12)          # Cor. S18 design-only rule-out
        for rho in (1.0, 0.5, 0.25):
            D = int(math.floor(rho * n))
            row[f"asrun_P_{es}_rho{rho}"] = p_feas_single(n, nd_max, D, e) if nd_max and D else 0.0
        for Rr in (2, 3, 5):
            nd = n // Rr
            row[f"bal{Rr}_P_{es}_rho0.5"] = p_feas_single(n, nd, n // 2, e) if nd else 0.0
            row[f"bal{Rr}_P_{es}_rho1"] = p_feas_single(n, nd, n, e) if nd else 0.0
        row[f"d6_feasible_{es}"] = n >= ks + 1
        for r in (0.05, 0.10, 0.20):
            J, k = d6_best(n, r, e)
            row[f"d6_r{r}_{es}"] = dict(k=k, P_all=(p_all(k, r, e) if k else 0.0), exp_cert_share=(J / n if n else 0.0))
        # minimum CAL size so balanced-5-rate, rho=0.5 design has P>=0.5
        mmin = next((m for m in range(5, 3000) if p_feas_single(m, m // 5, m // 2, e) >= 0.5), None)
        row[f"bal5_rho0.5_nmin_P50_{es}"] = mmin
    # larger calibration share (train 0.2)
    tr2, _ = SPL.hash_split(fy, ids, 0.2); n2 = int((~tr2).sum()); rcc2 = pd.Series(rate[~tr2]).value_counts()
    nd2 = int(max([rcc2.get(a, 0) for a in lower], default=0))
    row["train0.2_n_cal"] = n2; row["train0.2_P_0.2_rho0.5"] = p_feas_single(n2, nd2, n2 // 2, 0.2) if nd2 else 0.0
    rows.append(row)

out = Path(sys.argv[1]); out.write_text(json.dumps(rows, indent=1, default=str), encoding="utf-8")
for r in rows:
    print(r["field_year"], "N", r["N_region"], "rates", r["n_rates"], "yield", r["n_yield"], "cal", r["n_cal"], "maxlow", r["max_lower_cal_count"],
          "rulout.2", r["asrun_ruledout_0.2"], "rulout.1", r["asrun_ruledout_0.1"],
          "Pasrun.2 rho1/.5/.25", [round(r[f"asrun_P_0.2_rho{x}"], 3) for x in (1.0, 0.5, 0.25)],
          "Pasrun.1", [round(r[f"asrun_P_0.1_rho{x}"], 3) for x in (1.0, 0.5, 0.25)],
          "bal2/3/5 .2 rho.5", [round(r[f"bal{R_}_P_0.2_rho0.5"], 3) for R_ in (2, 3, 5)],
          "bal2/3/5 .1 rho.5", [round(r[f"bal{R_}_P_0.1_rho0.5"], 3) for R_ in (2, 3, 5)],
          "d6 r.1 .2", r["d6_r0.1_0.2"], "d6 r.1 .1", r["d6_r0.1_0.1"], "nmin5", r["bal5_rho0.5_nmin_P50_0.2"], r["bal5_rho0.5_nmin_P50_0.1"],
          "tr0.2", r["train0.2_n_cal"], round(r["train0.2_P_0.2_rho0.5"], 3))
    print("   counts", r["counts_region"], "cal", r["cal_counts"], "std", r["std_native"])
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

"""R4 V4-real clean-room gate export (Developer request; DATA ONLY, NO outcome value, NO TRAIN/CAL split).
Written under 06_evaluation (Evaluation writes only there); the Developer copies to shared/fixtures/v4_real/ and verifies the shas.
(1) H18_DESIGN.json: atoms (native; kg N/ha under the lbs N reading x 1.12085 and the urea reading x 0.46 x 1.12085), a_std,
    stratum definition (complete randomization, one stratum), counts and pi per atom on the 113 all-keepF2 region AND on the 112
    alternative (base block held fixed, Addendum 3), candidate rule at eps 0.20 (R6(c): a_std + atoms with pi >= 0.1 -> {17.8, 42.9}).
(2) H18_REGION_113.csv: cell_id, base_block flag, in_R1, assigned atom (native), lattice ia / ic.
(3) H18_COV_R4SET9.csv: cell_id + the 9 learner columns in EXACT order [rate_std, elev_m, slope_deg, northness, eastness,
    ndvi_pre_median, ls_ndvi_pre_median, prevseason_peak_ndvi, prev_yield_median]; rate_std = assigned atom / that field's a_std
    (the Developer's unit-invariance rule for the pooled learner); NaN native (written 'NaN').
(4) TRAIN_POOL_DEV_R4SET9.csv: the DEV training pool (production pool rule: V3_CELLS keepF2, region 'all', non-missing yield),
    field_year, cell_id, and the same 9 columns (rate_std = atom / field a_std); sec35middle 2018 prev_yield from the R4 build.
Output folder runs/a12/v4_real_export/ + EXPORT_META.json with shas."""
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
OUT = HERE / "runs" / "a12" / "v4_real_export"; FY = "henrys_2018"; G = HERE / "runs" / "a12" / "henrys2018_prep"
ATOMS = [0.0, 17.8, 42.9, 75.2, 88.2]; BASE = 75.2; LB = 1.12085
COLS = ["rate_std", "elev_m", "slope_deg", "northness", "eastness", "ndvi_pre_median", "ls_ndvi_pre_median", "prevseason_peak_ndvi", "prev_yield_median"]
DEV = ["sec1west_2016", "sec35middle_2018", "sec1west_2019", "sec1east_2017"]
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    import v3_realdata as RD
    OUT.mkdir(parents=True, exist_ok=True)
    C = pd.read_csv(HERE / "runs" / "design_cells" / "V3_CELLS.csv"); Rg = pd.read_csv(HERE / "runs" / "preextract" / "V3_RANDOMIZED_REGION.csv")
    g = C[(C.field_year == FY) & C.keepF2].merge(Rg, on="cell_id").reset_index(drop=True); assert len(g) == 113
    g["base_block"] = ~g.in_randomized_region.astype(bool)
    reg = g[["cell_id", "base_block", "in_randomized_region", "atom_native", "ia", "ic"]].rename(columns={"in_randomized_region": "in_R1", "atom_native": "assigned_atom_native"})
    p2 = OUT / "H18_REGION_113.csv"; reg.to_csv(p2, index=False)
    cnt113 = {a: int((g.atom_native == a).sum()) for a in ATOMS}; g112 = g[~g.base_block]; cnt112 = {a: int((g112.atom_native == a).sum()) for a in ATOMS}
    pi = lambda c, n: {str(a): c[a] / n for a in ATOMS}
    design = {"field_year": FY, "atoms_native": ATOMS, "native_unit_documented": "rate_appld (OFPEDATA doc conflict; primary reading lbs N/ac)",
              "atoms_kg_N_ha_lbsN_reading": [round(a * LB, 6) for a in ATOMS], "atoms_kg_N_ha_urea_reading": [round(a * 0.46 * LB, 6) for a in ATOMS],
              "a_std_native": BASE, "stratum": "complete randomization, ONE stratum (no strata)",
              "region_113": {"rule": "all keepF2 cells (keepF2 fixed as an as-applied coverage property)", "N": 113, "counts": {str(k): v for k, v in cnt113.items()}, "pi": pi(cnt113, 113)},
              "region_112_alt": {"rule": "keepF2 minus the realized base block held fixed (Addendum 3)", "N": 112, "counts": {str(k): v for k, v in cnt112.items()}, "pi": pi(cnt112, 112)},
              "candidate_rule_eps_0.20": "R6(c): all atoms infeasible at the fold size -> a_std + atoms with pi >= 0.1; atoms below a_std with pi >= 0.1 = {17.8, 42.9}",
              "eps_0.10": "infeasible by design", "rate_feature": "rate_std = assigned (or candidate) atom / the field's a_std (unit-invariant); learner column 0",
              "split": "NOT drawn (waits for the A12 freeze)", "outcomes": "none exported"}
    p1 = OUT / "H18_DESIGN.json"; p1.write_text(json.dumps(design, indent=1), encoding="utf-8")
    cov = pd.read_csv(HERE / "runs" / "covariates" / f"COV_{FY}.csv").merge(pd.read_csv(G / f"LS_{FY}.csv"), on="cell_id", how="left").merge(
        pd.read_csv(G / f"PREV_YIELD_{FY}.csv")[["cell_id", "prev_yield_median"]], on="cell_id", how="left")
    h = g[["cell_id", "atom_native"]].merge(cov, on="cell_id", how="left")
    if "ndvi_pre_median" not in h:
        h["ndvi_pre_median"] = np.nan
    h["rate_std"] = h.atom_native / BASE
    p3 = OUT / "H18_COV_R4SET9.csv"; h[["cell_id"] + COLS].to_csv(p3, index=False, na_rep="NaN", float_format=None)
    py35 = pd.read_csv(HERE / "runs" / "a12" / "covariates_r4" / "PREV_YIELD_sec35middle_2018.csv").set_index("cell_id").prev_yield_median
    pool = []
    for e in DEV:
        Ce, base_native = RD.cell_table(e, "all", "yield_bu_ac"); Ce = Ce[Ce["yield_bu_ac"].notna()].copy()
        if e == "sec35middle_2018":
            assert Ce.prev_yield_median.isna().all(); Ce["prev_yield_median"] = Ce.cell_id.map(py35)
        Ce["rate_std"] = Ce.atom_native / base_native; Ce["field_year"] = e
        pool.append(Ce[["field_year", "cell_id"] + COLS])
    P = pd.concat(pool, ignore_index=True); assert "yield_bu_ac" not in P.columns
    p4 = OUT / "TRAIN_POOL_DEV_R4SET9.csv"; P.to_csv(p4, index=False, na_rep="NaN", float_format=None)
    meta = {"created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "content": "DATA ONLY; no outcome value; no TRAIN/CAL split",
            "column_order_learner": COLS, "files": {p.name: {"sha256": sha(p), "rows": (len(pd.read_csv(p)) if p.suffix == ".csv" else None)} for p in (p1, p2, p3, p4)},
            "pool_by_field": P.field_year.value_counts().to_dict(), "nan_token": "NaN",
            "code_sha256": {f: sha(HERE / f) for f in ("v3_a12_v4real_export.py", "v3_realdata.py")}}
    (OUT / "EXPORT_META.json").write_text(json.dumps(meta, indent=1), encoding="utf-8"); print(json.dumps(meta, indent=1))


if __name__ == "__main__":
    main()

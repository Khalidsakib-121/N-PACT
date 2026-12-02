"""R4 henrys 2018 OUTCOME EXTRACTION (A12 9.4.7 (3) R5-INT, (5) R10; NEW module; frozen v3_cell_outcomes functions reused UNCHANGED:
y1_clean (Y1 cleaning), interior_labels, yield_points (Y1.read_points)). REFUSES to run unless --go is given AND
runs/extraction/V3_EXTRACTION_LOG.md holds a 'GO henrys_2018' line (the Developer's explicit go for step 5).
File spec (fixed BEFORE any read, from the schema and the OFPEDATA documentation of FarmerI_yld_henrys_2018: 'yld_vl_d: Volume of dry
yield, this is the harvest yield in bushels per acre'; 'dstnc_f: Distance between observations in feet'; date: 'Date of observation'):
  ("FarmerI_YL18_YLD_2018_henrys.zip", resp "yld_vl_d", dist "dstnc_f", date "date") -> year filter 2018 (R10: one harvest date).
Cell value (PRIMARY, R5-INT): median of the Y1-cleaned points inside the cell's 3-along x 1-across eroded interior on the 10 m grid
  (passes N-S, bearing 0: along-pass = grid rows); fewer than 5 points -> missing.
SENSITIVITY (5 m long axis): the same interior points restricted to perpendicular distance <= 5 m from the cell's long axis (the line
  through the cell centroid along the pass bearing); fewer than 5 -> missing. (Evaluation operationalisation, stated before any read.)
Outputs: runs/a12/henrys2018_prep/H18_OUT_112.csv (cell_id, yield_bu_ac, missing, n_points, yield_5m_axis, n_points_5m_axis) + manifest;
  runs/a12/v4_real_export/TRAIN_POOL_DEV_YIELD.csv (field_year, cell_id, yield_bu_ac for the 369 DEV pool cells, from their existing
  spent OUT_<fy>.csv, in TRAIN_POOL_DEV_R4SET9 order).
Self-test on FABRICATED points only, with a guard that raises if the real henrys 2018 yield file is ever opened: python -I ... selftest"""
import builtins
import hashlib
import json
import math
import sys
import time
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
FY = "henrys_2018"; SPEC = [("FarmerI_YL18_YLD_2018_henrys.zip", "yld_vl_d", "dstnc_f", "date")]; REAL_TAG = "YL18_YLD_2018_henrys"
P_DIR = HERE / "runs" / "a12" / "henrys2018_prep"; X_DIR = HERE / "runs" / "a12" / "v4_real_export"
EXTLOG = HERE / "runs" / "extraction" / "V3_EXTRACTION_LOG.md"; AXIS_M = 5.0; MIN_PTS = 5
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()


def geometry():
    z = np.load(HERE / "runs" / "design_cells" / f"cellid_{FY}.npz"); cid = z["cid"]; x0, y1 = float(z["x0"]), float(z["y1"])
    R = pd.read_csv(X_DIR / "H18_REGION_112.csv"); C = pd.read_csv(HERE / "runs" / "design_cells" / "V3_CELLS.csv").set_index("cell_id").loc[R.cell_id]
    ids = [int(c.rsplit("_c", 1)[1]) for c in R.cell_id]; cen = C[["centroid_x", "centroid_y"]].to_numpy(float)
    b = float(pd.read_csv(HERE / "runs" / "design_cells" / "V3_CELLS_SUMMARY.csv").set_index("field_year").loc[FY, "pass_bearing_deg"])
    return R.cell_id.to_numpy(), cid, ids, cen, b, x0, y1


def cell_values(P, cid, ids, cen, bearing_deg, x0, y1):
    """P: DataFrame (resp, dist, x, y, orig_file). Returns per cell (median interior, n, median 5 m axis, n_axis) + cleaning counts."""
    import v3_cell_outcomes as CO
    P = P[np.isfinite(P.x) & np.isfinite(P.y)].reset_index(drop=True); P, n_a, n_b = CO.y1_clean(P, x0, y1)
    inter = CO.interior_labels(cid, ids, struct=(3, 1)); H, W = inter.shape
    col = np.floor((P.x.to_numpy() - x0) / 10).astype(int); row = np.floor((y1 - P.y.to_numpy()) / 10).astype(int)
    ins = (row >= 0) & (row < H) & (col >= 0) & (col < W); k = np.full(len(P), -1); k[ins] = inter[row[ins], col[ins]]
    th = math.radians(bearing_deg); r = P.resp.to_numpy(); out = []
    for j in range(len(ids)):
        m = k == j; v = r[m]; dx = P.x.to_numpy()[m] - cen[j, 0]; dy = P.y.to_numpy()[m] - cen[j, 1]
        perp = np.abs(dx * math.cos(th) - dy * math.sin(th)); va = v[perp <= AXIS_M]
        out.append((float(np.median(v)) if v.size >= MIN_PTS else np.nan, int(v.size), float(np.median(va)) if va.size >= MIN_PTS else np.nan, int(va.size)))
    return out, {"removed_a": n_a, "removed_b": n_b, "n_retained": int(len(P))}


def pool_yields():
    T = pd.read_csv(X_DIR / "TRAIN_POOL_DEV_R4SET9.csv", na_values=["NaN"])[["field_year", "cell_id"]]; ys = []
    for fy, g in T.groupby("field_year", sort=False):
        O = pd.read_csv(HERE / "runs" / "outcomes" / f"OUT_{fy}.csv").set_index("cell_id").yield_bu_ac; ys.append(g.cell_id.map(O))
    T["yield_bu_ac"] = pd.concat(ys).loc[T.index].to_numpy(float); assert T.yield_bu_ac.notna().all() and len(T) == 369
    return T


def run(go):
    import v3_cell_outcomes as CO
    assert go, "--go required (the Developer's explicit go for step 5)"
    txt = EXTLOG.read_text(encoding="utf-8") if EXTLOG.exists() else ""; assert f"GO {FY}" in txt, "no 'GO henrys_2018' line in the extraction log"
    cells, cid, ids, cen, b, x0, y1 = geometry(); P, info = CO.yield_points(FY, SPEC)            # FIRST henrys 2018 outcome read (step 5)
    vals, cl = cell_values(P, cid, ids, cen, b, x0, y1)
    D = pd.DataFrame({"cell_id": cells, "yield_bu_ac": [v[0] for v in vals], "missing": [not np.isfinite(v[0]) for v in vals], "n_points": [v[1] for v in vals],
                      "yield_5m_axis": [v[2] for v in vals], "n_points_5m_axis": [v[3] for v in vals]})
    fp = P_DIR / "H18_OUT_112.csv"; D.to_csv(fp, index=False)
    (P_DIR / "H18_OUT_MANIFEST.json").write_text(json.dumps({"spec": SPEC, "files": info, "cleaning": cl, "n_cells": len(D), "n_missing": int(D.missing.sum()),
                                                             "output_sha256": sha(fp), "script_sha256": sha(Path(__file__)), "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}, indent=1, default=str), encoding="utf-8")
    print("written", fp, sha(fp), "| missing", int(D.missing.sum()))


def write_pool():
    T = pool_yields(); fp = X_DIR / "TRAIN_POOL_DEV_YIELD.csv"; T.to_csv(fp, index=False, float_format=None); print("pool yields", len(T), sha(fp)); return fp


class _Guard:
    """raises if anything tries to open the real henrys 2018 yield file (open / zipfile / Y1.read_points / pyogrio / geopandas)."""
    def __enter__(self):
        import v3_cell_outcomes as CO
        self.saved = (builtins.open, zipfile.ZipFile, CO.Y1.read_points); o, Z, rp = self.saved
        def chk(p):
            if REAL_TAG in str(p):
                raise AssertionError(f"REAL henrys 2018 yield file touched: {p}")
        builtins.open = lambda f, *a, **k: (chk(f), o(f, *a, **k))[1]
        zipfile.ZipFile = lambda f, *a, **k: (chk(f), Z(f, *a, **k))[1]
        CO.Y1.read_points = lambda f, *a, **k: (chk(f), rp(f, *a, **k))[1]
        return self

    def __exit__(self, *exc):
        import v3_cell_outcomes as CO
        builtins.open, zipfile.ZipFile, CO.Y1.read_points = self.saved; return False


def _selftest():
    with _Guard():
        cells, cid, ids, cen, b, x0, y1 = geometry()
        rng = np.random.default_rng(7); rows = []
        # choose two cells; fabricate points: interior (middle 3 rows) vs excluded edge rows; near / far from the long axis
        j_ok, j_few = 0, 1
        for j, n in ((j_ok, 12), (j_few, 3)):
            m = cid == ids[j]; rr, cc = np.nonzero(m); r_mid = sorted(set(rr))[1:-1]               # 3x1 erosion keeps the middle rows
            for i in range(n):
                r0 = r_mid[i % len(r_mid)]; c0 = cc[rr == r0][0]
                x = x0 + c0 * 10 + 5 + (-3 if i % 2 else 3); y = y1 - r0 * 10 - 5
                rows.append({"resp": 60.0 + i, "dist": float(rng.normal(4.0, 0.5)), "x": x, "y": y, "orig_file": "fab"})
            r_edge = sorted(set(rr))[0]; c_e = cc[rr == r_edge][0]
            for i in range(4):                                                                       # edge-row points: must NOT count
                rows.append({"resp": 999.0, "dist": float(rng.normal(4.0, 0.5)), "x": x0 + c_e * 10 + 5, "y": y1 - r_edge * 10 - 5, "orig_file": "fab"})
        far = cid == ids[j_ok]; rr, cc = np.nonzero(far); rm = sorted(set(rr))[2]
        for i in range(6):                                                                           # interior but > 5 m from the axis
            rows.append({"resp": 10.0, "dist": float(rng.normal(4.0, 0.5)), "x": cen[j_ok, 0] + 8.0, "y": y1 - rm * 10 - 5, "orig_file": "fab"})
        filler = [{"resp": float(rng.normal(60, 3)), "dist": float(rng.normal(4.0, 0.5)), "x": float(x0 + 5 + 10 * rng.integers(0, cid.shape[1])), "y": float(y1 - 5 - 10 * rng.integers(0, cid.shape[0])),
                   "orig_file": "fab"} for _ in range(4000)]                                         # field-wide filler so Y1 cleaning has a population
        P = pd.DataFrame(rows + filler)
        vals, cl = cell_values(P, cid, ids, cen, b, x0, y1)
        v_ok, v_few = vals[j_ok], vals[j_few]
        assert np.isnan(v_few[0]), "fewer than 5 interior points must be missing"
        assert np.isfinite(v_ok[0]) and v_ok[0] < 900, "edge-row points (999) must be excluded by the 3-along interior"
        assert v_ok[3] < v_ok[1], "the 5 m axis sensitivity must drop the far points"
        assert all(not (v[2] < 20) for v in [v_ok] if np.isfinite(v[2])), "far points (10.0) must not enter the axis median"
        T = pool_yields(); assert len(T) == 369
    print("v3_a12_h18_extract self-test OK on FABRICATED points (real henrys 2018 yield file never opened: guard active): <5 -> missing; "
          "edge rows excluded by the 3x1 interior; 5 m axis drops far points (n %d -> %d); Y1 cleaning ran (removed_a %d, removed_b %d); pool yields 369"
          % (v_ok[1], v_ok[3], cl["removed_a"], cl["removed_b"]))


if __name__ == "__main__":
    m = sys.argv[1] if len(sys.argv) > 1 else ""
    if m == "selftest":
        _selftest()
    elif m == "pool":
        write_pool()
    elif m == "run":
        run("--go" in sys.argv)
    else:
        print("modes: selftest | pool | run --go (step 5, after the Developer's explicit go)")

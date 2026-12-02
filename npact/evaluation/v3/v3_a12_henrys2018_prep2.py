"""R4 (G) henrys 2018, Developer decisions (4) and (5) (logged before running):
prev_yield  previous-crop yield for henrys 2018 from the SPENT henrys 2016 yield file FarmerI_YE_YLD_2016_henrys.zip, rule D.3 of
            v3/runs/V3_FROZEN_RULES_cells_covariates.md exactly as implemented in v3_covariates.run (frozen helpers read_dbf /
            read_pts; positive values below the file's 99.5th percentile; cell value = median of the points in the henrys 2018
            cell on the 2018 10 m cell raster; n points), column 'yield' (production's henrys 2016 outcome column), all points of
            the file (A0.3.3). Output PREV_YIELD_henrys_2018.csv (cell_id, prev_yield_median, prev_yield_npts) + manifest.
r10         R10 yield-file integrity for the henrys 2018 yield file FarmerI_YL18_YLD_2018_henrys.zip by the FROZEN
            v3_a2_checks.r10 with a COLUMN-RESTRICTED reader: the field names are read from the schema (pyogrio.read_info: names
            and types only, no attribute value); only date / year / orig_file / heading columns are requested; the code asserts that
            no requested or loaded column matches an outcome pattern (yield, mass, moist, flow, vol, wet, dry, protein, ndvi) and
            that the loaded frame holds only the requested columns + geometry. NO yield value of henrys 2018 is loaded.
Outputs in runs/a12/henrys2018_prep/."""
import hashlib
import json
import re
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
OUT = HERE / "runs" / "a12" / "henrys2018_prep"; FY = "henrys_2018"
RAWY = HERE.parent.parent / "07_literature" / "open_db_sweep" / "raw_r2_ofpedata_yield_20261110"
F16 = "FarmerI_YE_YLD_2016_henrys.zip"; F18 = "FarmerI_YL18_YLD_2018_henrys.zip"
OUTCOME_PAT = re.compile(r"(?i)yld|yield|mass|moist|flow|vol|wet|dry|protein|ndvi|bu_?ac|crp")
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()


def prev_yield():
    import v3_covariates as V
    from pyproj import Transformer
    z = np.load(HERE / "runs" / "design_cells" / f"cellid_{FY}.npz"); cid = z["cid"]; valid = set(z["valid_ids"].tolist())
    x0, y1, res = float(z["x0"]), float(z["y1"]), float(z["res"]); H, W = cid.shape
    zf = zipfile.ZipFile(RAWY / F16); nm = [n for n in zf.namelist() if not n.startswith("__MACOSX")]
    rows = V.read_dbf(zf.read([n for n in nm if n.lower().endswith(".dbf")][0])); pts = V.read_pts(zf.read([n for n in nm if n.lower().endswith(".shp")][0]))
    prj = zf.read([n for n in nm if n.lower().endswith(".prj")][0]).decode("latin1"); geo = prj.startswith("GEOGCS")
    tow = Transformer.from_crs("EPSG:4326", "EPSG:32612", always_xy=True); vals, X, Y = [], [], []
    for r, p in zip(rows, pts):
        if p is None:
            continue
        try:
            v = float(r["yield"])
        except (TypeError, ValueError, KeyError):
            continue
        x, y = tow.transform(*p) if geo else p; vals.append(v); X.append(x); Y.append(y)
    vals, X, Y = np.array(vals), np.array(X), np.array(Y)
    okv = (vals > 0) & (vals < np.percentile(vals[vals > 0], 99.5))
    ri = ((y1 - Y[okv]) // res).astype(int); ci = ((X[okv] - x0) // res).astype(int); ins = (ri >= 0) & (ri < H) & (ci >= 0) & (ci < W)
    pc = cid[ri[ins], ci[ins]]; dfy = pd.DataFrame({"cell": pc, "y": vals[okv][ins]}); dfy = dfy[dfy.cell.isin(valid)]
    yc = dfy.groupby("cell").y.agg(prev_yield_median="median", prev_yield_npts="size").reset_index()
    yc["cell_id"] = [f"{FY}_c{int(c):05d}" for c in yc.cell]
    C = pd.read_csv(HERE / "runs" / "design_cells" / "V3_CELLS.csv"); C = C[C.field_year == FY][["cell_id"]]
    assert set(yc.cell_id) <= set(C.cell_id), "cell id format mismatch"
    out = C.merge(yc[["cell_id", "prev_yield_median", "prev_yield_npts"]], on="cell_id", how="left")
    fp = OUT / f"PREV_YIELD_{FY}.csv"; out.to_csv(fp, index=False)
    man = {"field_year": FY, "source_file": F16, "source_sha256": sha(RAWY / F16), "column": "yield", "status_of_source": "henrys 2016 outcome, SPENT (v3 confirmatory field-year)",
           "rule": "V3_FROZEN_RULES_cells_covariates.md D.3 as implemented in v3_covariates.run (positive, < 99.5th percentile, cell median)",
           "projected_source": not geo, "n_points_file": len(rows), "n_points_used": int(okv.sum()), "n_points_in_grid": int(ins.sum()),
           "cells": len(out), "cells_with_value": int(out.prev_yield_median.notna().sum()), "output_sha256": sha(fp), "script_sha256": sha(Path(__file__))}
    (OUT / f"PREV_YIELD_MANIFEST_{FY}.json").write_text(json.dumps(man, indent=1), encoding="utf-8"); print(json.dumps(man, indent=1))


def r10():
    import pyogrio
    import v3_a2_checks as A2
    shp = [m for m in zipfile.ZipFile(RAWY / F18).namelist() if m.lower().endswith(".shp") and not m.startswith("__MACOSX")][0]
    info = pyogrio.read_info(f"/vsizip/{RAWY / F18}/{shp}"); fields = list(info["fields"])
    low = {f.lower(): f for f in fields}
    datecol = next((low[c] for c in ("isotime", "date", "time", "datetime") if c in low), None)
    hcol = next((low[c] for c in ("heading", "hdng_dg", "hdng", "trck_d_") if c in low), None)    # trck_d_ = track direction (deg), henrys 2018 schema
    extra = [low[c] for c in ("year", "orig_file") if c in low]
    req = [c for c in [datecol, hcol, *extra] if c]
    assert not any(OUTCOME_PAT.search(c) for c in req), f"outcome-like column requested: {req}"
    orig = pyogrio.read_dataframe

    def guarded(path, columns=None, **kw):                    # column-restricted reader; asserts nothing else is loaded
        assert columns is not None and not any(OUTCOME_PAT.search(c) for c in columns), columns
        df = orig(path, columns=columns, **kw); extra_cols = set(df.columns) - set(columns) - {"geometry"}
        assert not extra_cols, f"unexpected columns loaded: {extra_cols}"
        return df
    pyogrio.read_dataframe = guarded
    A2.FYS = [FY]; A2.YEAR[FY] = 2018; A2.YFILES[FY] = [(F18, datecol, hcol, extra)]
    S = pd.read_csv(HERE / "runs" / "design_cells" / "V3_CELLS_SUMMARY.csv").set_index("field_year")
    try:
        res = A2.r10(S)[FY]
    finally:
        pyogrio.read_dataframe = orig
    out = {"file": F18, "file_sha256": sha(RAWY / F18), "schema_field_names": fields, "schema_field_types": [str(t) for t in info["dtypes"]],
           "columns_requested": req, "outcome_columns_loaded": [], "R10": res, "reader": "pyogrio.read_dataframe(columns=...) behind an asserting wrapper",
           "script_sha256": sha(Path(__file__))}
    (OUT / "R10_YIELD_INTEGRITY.json").write_text(json.dumps(out, indent=1, default=str), encoding="utf-8"); print(json.dumps(out, indent=1, default=str))


if __name__ == "__main__":
    {"prev_yield": prev_yield, "r10": r10}[sys.argv[1]]()

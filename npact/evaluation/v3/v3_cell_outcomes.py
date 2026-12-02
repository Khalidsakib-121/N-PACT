"""v3 cell outcomes under pre-stated rule R5 (v3/V3_EVAL_LOG.md, 2026-11-10T21:43:51Z, sha 4eb49328...).
Yield: frozen Y1 cleaning (runs/WP9/wp9_outcomes_yield.py, imported by path, unmodified: read_points + the same (a)/(b) rule
re-applied on the v3 cell raster grid). Cell value = median of cleaned points in the 3x3-eroded cell interior, < 5 -> missing.
NDVI: WP9 rule (L2A, <year>-06-01..07-15, SCL {4,5}, BOA offset, first-valid per date, per-pixel median), cell value = median of
interior pixels with >= 1 clear date, < 4 -> missing.
DEVELOPMENT field-years only by default. Reserved field-years (henrys 2016, sec35middle 2016, sec1east 2019) are refused unless
--reserved is given AND v3/runs/extraction/V3_EXTRACTION_LOG.md holds a GO line for that field-year (Developer's go).
Untrusted remote data: run with -I.  ..\\.venv\\Scripts\\python.exe -I v3\\v3_cell_outcomes.py [--fy sec1west_2016 ...]
Outputs: v3/runs/outcomes/OUT_<fy>.csv (cell_id, yield_bu_ac, yield_n_points, ndvi, ndvi_n_clear_px, n_interior_px) + manifest.
"""
from __future__ import annotations

import argparse
import collections
import datetime as dt
import hashlib
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = HERE / "runs" / "outcomes"
EXTLOG = HERE / "runs" / "extraction" / "V3_EXTRACTION_LOG.md"
YD = ROOT.parent / "07_literature" / "open_db_sweep" / "raw_r2_ofpedata_yield_20261110"
DEV = ["sec1west_2016", "sec35middle_2018", "sec1west_2019", "sec1east_2017"]
RESERVED = ["henrys_2016", "sec35middle_2016", "sec1east_2019"]
YEAR = {"sec1west_2016": 2016, "sec1east_2017": 2017, "sec35middle_2018": 2018, "sec1west_2019": 2019, "henrys_2016": 2016,
        "sec35middle_2016": 2016, "sec1east_2019": 2019}
MIN_PTS, MIN_PX = 5, 4
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


Y1 = _load("wp9_outcomes_yield", ROOT / "runs" / "WP9" / "wp9_outcomes_yield.py")
S2 = _load("wp9_outcomes_s2", ROOT / "runs" / "WP9" / "wp9_outcomes_s2.py")
# yield file specs: the frozen WP9 table for the development field-years; reserved specs are added only at extraction time
FILES = dict(Y1.FILES)
# reserved yield files (from the SCHEMA-only read of 2026-11-10; columns as in the frozen Y1 table; A0.3.3 for henrys 2016: no
# date column, all points of the file). Used only with --reserved AND a GO line in the extraction log.
RESERVED_FILES: dict = {
    "henrys_2016": [("FarmerI_YE_YLD_2016_henrys.zip", "yield", "dist_in", None)],
    "sec35middle_2016": [("FarmerB_YL_YLD_2016_FarmerBFarmsInFarmerBFamilyLLCsec35middleWheatHrdRdWtr.zip", "vryieldvol", "distance", "isotime")],
    "sec1east_2019": [("FarmerB Farms Inc.-FarmerB Family LLC-sec 1 east-Wheat (Hrd Rd Wtr).zip", "VRYIELDVOL", "DISTANCE", "IsoTime")],
}


def interior_labels(cid, ids, struct=(3, 3)):
    """cell-interior raster: erosion of each lattice cell mask (all pixels of the cell, any atom); -1 elsewhere.
    struct (3, 3) = R5 primary; (5, 3) = R10(iii) anisotropic sensitivity (5 along-pass grid rows x 3 across)."""
    out = np.full(cid.shape, -1, int)
    for k, i in enumerate(ids):
        m = cid == i
        if m.any():
            out[ndi.binary_erosion(m, structure=np.ones(struct))] = k
    return out


def y1_clean(P, x0, y1):
    """Y1 (a) per original file, (b) per 10 m grid cell; identical inequalities to wp9_outcomes_yield.main."""
    keep = np.ones(len(P), bool)
    for _, grp in P.groupby("orig_file"):
        r, d = grp.resp, grp.dist
        mr, sr = r.mean(), r.std(ddof=1); md, sd_ = d.mean(), d.std(ddof=1)
        max_r = mr + 4 * sr
        max_d, min_d = (10000.0, 0.0) if (pd.isna(md) or pd.isna(sd_)) else (md + 4 * sd_, max(0.0, md - 4 * sd_))
        bad = (r >= max_r) | (r <= 0) | (d >= max_d) | (d <= min_d) | r.isna()
        keep[grp.index[bad.to_numpy()]] = False
    n_a = int((~keep).sum()); P = P[keep].copy()
    col = np.floor((P.x.to_numpy() - x0) / 10).astype(int); row = np.floor((y1 - P.y.to_numpy()) / 10).astype(int)
    P["cell"] = row * 100000 + col
    st = P.groupby("cell").resp.agg(["mean", "std"]); sdv = st["std"].where(st["std"].notna() & (st["std"] != 0), 10.0)
    mx = (st["mean"] + 2 * sdv).reindex(P.cell).to_numpy()
    k2 = (P.resp.to_numpy() < mx) & (P.resp.to_numpy() > 0)
    return P[k2].copy(), n_a, int((~k2).sum())


def yield_points(fy, specs):
    from pyproj import Transformer
    parts, info = [], {}
    for zn, resp, dist, datecol in specs:
        zp = YD / zn
        df, shpname = Y1.read_points(str(zp), resp, dist, datecol)
        c = {"file_sha256": sha(zp), "shp": shpname, "n_points": int(len(df))}
        if datecol:
            yr = pd.to_datetime(df[datecol].astype(str).str[:10], errors="coerce").dt.year
            c["n_other_year_removed"] = int((yr != YEAR[fy]).sum()); df = df[yr == YEAR[fy]]
        xx, yy = Transformer.from_crs(df.crs, "EPSG:32612", always_xy=True).transform(df.geometry.x.to_numpy(), df.geometry.y.to_numpy())
        parts.append(pd.DataFrame({"resp": pd.to_numeric(df[resp], errors="coerce").to_numpy(float), "dist": pd.to_numeric(df[dist], errors="coerce").to_numpy(float),
                                   "x": np.asarray(xx, float), "y": np.asarray(yy, float),
                                   "orig_file": (df["orig_file"].astype(str).to_numpy() if "orig_file" in df.columns else np.full(len(df), zn))}))
        info[zn] = c
    return pd.concat(parts, ignore_index=True), info


def cell_yield(fy, inter, ids, x0, y1, inter53=None):
    specs = FILES.get(fy) or RESERVED_FILES[fy]
    P, info = yield_points(fy, specs); n0 = len(P)
    P = P[np.isfinite(P.x) & np.isfinite(P.y)].reset_index(drop=True)
    P, n_a, n_b = y1_clean(P, x0, y1)
    H, W = inter.shape
    col = np.floor((P.x.to_numpy() - x0) / 10).astype(int); row = np.floor((y1 - P.y.to_numpy()) / 10).astype(int)
    ins = (row >= 0) & (row < H) & (col >= 0) & (col < W)
    r = P.resp.to_numpy(); res = []
    for lab in ([inter] + ([inter53] if inter53 is not None else [])):
        k = np.full(len(P), -1); k[ins] = lab[row[ins], col[ins]]; vals, npts = [], []
        for j in range(len(ids)):
            v = r[k == j]; npts.append(int(v.size)); vals.append(float(np.median(v)) if v.size >= MIN_PTS else np.nan)
        res.append((np.array(vals), np.array(npts)))
    info = {"files": info, "n_points_in_year": n0, "removed_a": n_a, "removed_b": n_b, "n_retained": int(len(P))}
    return res, info


def ndvi_raster(fy, x0, y1, H, W):
    import rasterio
    import rasterio.windows
    from rasterio.enums import Resampling
    from rasterio.warp import transform_bounds
    tr_crs = "EPSG:32612"; x1, y0 = x0 + 10 * W, y1 - 10 * H
    bbox = list(transform_bounds(tr_crs, "EPSG:4326", x0, y0, x1, y1, densify_pts=21))
    items, raw = S2.stac_items(bbox, YEAR[fy])
    tok = json.loads(S2._get("https://planetarycomputer.microsoft.com/api/sas/v1/token/sentinel-2-l2a"))["token"]
    bydate = collections.defaultdict(list)
    for it in items:
        bydate[it["properties"]["datetime"][:10]].append(it)
    stack, scenes = [], []
    with rasterio.Env(**S2.ENV):
        for d in sorted(bydate):
            ndv = np.full((H, W), np.nan); filled = np.zeros((H, W), bool)
            for it in sorted(bydate[d], key=lambda z: z["id"]):
                pb = float(it["properties"].get("s2:processing_baseline") or 0); off = -1000.0 if pb >= 4.0 else 0.0

                def rd(asset):
                    with rasterio.open(it["assets"][asset]["href"] + "?" + tok) as s:
                        if str(s.crs) != tr_crs:
                            return None
                        win = rasterio.windows.from_bounds(x0, y0, x1, y1, transform=s.transform)
                        return s.read(1, window=win, out_shape=(H, W), resampling=Resampling.nearest, boundless=True, fill_value=0).astype("float64")
                scl = rd("SCL")
                if scl is None:
                    scenes.append({"date": d, "item": it["id"], "skipped": "crs"}); continue
                b4, b8 = rd("B04"), rd("B08")
                ok = np.isin(scl, (4, 5)) & (b4 > 0) & (b8 > 0) & ~filled
                r4, r8 = (b4 + off) / 1e4, (b8 + off) / 1e4
                with np.errstate(invalid="ignore", divide="ignore"):
                    v = (r8 - r4) / (r8 + r4)
                ndv[ok] = v[ok]; filled |= ok
                scenes.append({"date": d, "item": it["id"], "processing_baseline": pb, "boa_offset": off, "clear_px_new": int(ok.sum())})
            if filled.any():
                stack.append(ndv)
    with np.errstate(all="ignore"):
        N = np.nanmedian(np.stack(stack), 0) if stack else np.full((H, W), np.nan)
    return N, {"stac_response_sha256": hashlib.sha256(raw).hexdigest(), "n_items": len(items), "n_dates": len(bydate),
               "n_dates_contributing": len(stack), "scenes": scenes}


def extraction_go(fy):
    return EXTLOG.exists() and any(l.startswith("GO ") and fy in l for l in EXTLOG.read_text(encoding="utf-8").splitlines())


def run(fy):
    z = np.load(HERE / "runs" / "design_cells" / f"cellid_{fy}.npz")
    cid, x0, y1 = z["cid"], float(z["x0"]), float(z["y1"]); H, W = cid.shape
    assert float(z["res"]) == 10.0 and x0 == int(x0) and y1 == int(y1)
    C = pd.read_csv(HERE / "runs" / "design_cells" / "V3_CELLS.csv"); C = C[C.field_year == fy]
    ids = np.array([int(s.rsplit("_c", 1)[1]) for s in C.cell_id]); assert set(ids) == set(z["valid_ids"].tolist())
    inter = interior_labels(cid, ids); inter53 = interior_labels(cid, ids, (5, 3))
    res, yinfo = cell_yield(fy, inter, ids, x0, y1, inter53)
    (yv, yn), (yv53, yn53) = res
    N, ninfo = ndvi_raster(fy, x0, y1, H, W)
    nv, nn, ni = [], [], []
    for j in range(len(ids)):
        a = N[inter == j]; ni.append(int(a.size)); a = a[~np.isnan(a)]; nn.append(int(a.size)); nv.append(float(np.median(a)) if a.size >= MIN_PX else np.nan)
    out = pd.DataFrame({"cell_id": C.cell_id.to_numpy(), "n_interior_px": ni, "yield_bu_ac": yv, "yield_n_points": yn, "ndvi": nv, "ndvi_n_clear_px": nn,
                        "yield_bu_ac_e53": yv53, "yield_n_points_e53": yn53})          # R10(iii) sensitivity (5 along x 3 across)
    OUT.mkdir(parents=True, exist_ok=True); fp = OUT / f"OUT_{fy}.csv"; out.to_csv(fp, index=False)
    man = {"rule": "R5 (v3/V3_EVAL_LOG.md 2026-11-10T21:43:51Z)", "field_year": fy, "created_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
           "yield": yinfo, "ndvi": ninfo, "n_cells": len(out), "n_yield_missing": int(np.isnan(yv).sum()), "n_ndvi_missing": int(np.isnan(nv).sum()),
           "output_sha256": sha(fp), "script_sha256": sha(__file__), "y1_source_sha256": sha(ROOT / "runs" / "WP9" / "wp9_outcomes_yield.py"),
           "s2_source_sha256": sha(ROOT / "runs" / "WP9" / "wp9_outcomes_s2.py")}
    (OUT / f"OUT_MANIFEST_{fy}.json").write_text(json.dumps(man, indent=1), encoding="utf-8")
    # counts only (no outcome statistic printed)
    print(fy, "cells", len(out), "yield missing", man["n_yield_missing"], "ndvi missing", man["n_ndvi_missing"], "ndvi dates", ninfo["n_dates_contributing"], flush=True)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--fy", nargs="*", default=DEV); ap.add_argument("--reserved", action="store_true"); a = ap.parse_args()
    for fy in a.fy:
        if fy in RESERVED:
            if not (a.reserved and extraction_go(fy) and fy in RESERVED_FILES):
                sys.exit(f"REFUSED: {fy} is reserved; needs --reserved, a GO line in {EXTLOG} and a logged RESERVED_FILES spec")
        elif fy not in DEV:
            sys.exit(f"unknown field-year {fy}")
        run(fy)


if __name__ == "__main__":
    main()

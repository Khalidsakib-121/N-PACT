"""v3 pre-treatment covariates per reconstructed design cell (FROZEN rule D in v3/runs/V3_FROZEN_RULES_cells_covariates.md).
OUTCOME-BLIND for the reserved field-years: only PRE-APPLICATION Sentinel-2 L2A, GLO-30 terrain and NON-reserved previous-crop
yield layers are read. Cells: v3/runs/design_cells/cellid_<fy>.npz (valid cells). Outputs: v3/runs/covariates/.
  python -I v3/v3_covariates.py [fy ...]
"""
from __future__ import annotations

import datetime as dt
import hashlib
import json
import math
import struct
import sys
import urllib.request
import zipfile
from collections import defaultdict
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CELLS = HERE / "runs" / "design_cells"
OUT = HERE / "runs" / "covariates"
RULES = HERE / "runs" / "V3_FROZEN_RULES_cells_covariates.md"
RAWY = ROOT / "07_literature" / "open_db_sweep" / "raw_r2_ofpedata_yield_20261110"
UA = "PROJ-evaluation-v3/1.0 (research script)"
STAC = "https://planetarycomputer.microsoft.com/api/stac/v1/search"
ENV = dict(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", GDAL_HTTP_USERAGENT=UA, CPL_VSIL_CURL_ALLOWED_EXTENSIONS=".tif,.TIF,.tiff",
           GDAL_HTTP_MAX_RETRY="4", GDAL_HTTP_RETRY_DELAY="2")
WINDOW = {"sec1west_2016": ("2016-03-01", "2016-04-20"), "sec35middle_2016": ("2016-03-01", "2016-04-20"), "sec1east_2017": ("2017-03-01", "2017-04-17"),
          "sec35middle_2018": ("2018-03-01", "2018-04-16"), "sec1west_2019": ("2019-03-01", "2019-04-15"), "sec1east_2019": ("2019-03-01", "2019-04-15"),
          "millview_2019": ("2019-03-01", "2019-05-04"), "henrys_2016": ("2016-03-01", "2016-04-15"), "henrys_2018": ("2018-03-01", "2018-04-15")}
PREV = {"sec1west_2016": ("FarmerB_YE_YLD_2014_sec1west.zip", "yield", None), "sec1east_2017": ("FarmerB_YE_YLD_2015_sec1east.zip", "yield", None),
        "sec1east_2019": ("FarmerB_YE_YLD_2017_sec1east.zip", "yield", None),
        "sec1west_2019": ("FarmerB_YL_YLD_2016_FarmerBFarmsInFarmerBFamilyLLCsec1westWheatHrdRdWtr.zip", "vryieldvol", 2016),
        "millview_2019": ("FarmerC Hill Farms-FarmerC Hill Farms-Millview-Oats.zip", "VRYIELDVOL", None)}
RESERVED = {"sec35middle_2016", "henrys_2016", "henrys_2018", "sec1east_2019"}


def token():
    r = urllib.request.Request("https://planetarycomputer.microsoft.com/api/sas/v1/token/sentinel-2-l2a", headers={"User-Agent": UA})
    return json.loads(urllib.request.urlopen(r, timeout=60).read())["token"]


def stac_search(bbox, t0, t1):
    body = {"collections": ["sentinel-2-l2a"], "bbox": bbox, "datetime": f"{t0}T00:00:00Z/{t1}T23:59:59Z", "limit": 200}
    feats, url, data = [], STAC, json.dumps(body).encode()
    while url:
        req = urllib.request.Request(url, data=data, headers={"User-Agent": UA, "Content-Type": "application/json"})
        js = json.loads(urllib.request.urlopen(req, timeout=120).read()); feats += js["features"]
        nxt = [l for l in js.get("links", []) if l.get("rel") == "next"]
        url, data = (nxt[0]["href"], json.dumps(nxt[0].get("body", body)).encode()) if nxt else (None, None)
    return feats


def read_dbf(b):
    n = struct.unpack("<I", b[4:8])[0]; hl, rl = struct.unpack("<HH", b[8:12]); fl = []
    for i in range(32, hl - 1, 32):
        fl.append((b[i:i + 11].split(b"\0")[0].decode("latin1"), b[i + 16]))
    rows = []
    for r in range(n):
        o = hl + r * rl + 1; row = {}
        for f, ln in fl:
            row[f] = b[o:o + ln].decode("latin1").strip(); o += ln
        rows.append(row)
    return rows


def read_pts(b):
    o = 100; out = []
    while o < len(b):
        cl = struct.unpack(">i", b[o + 4:o + 8])[0] * 2; rec = b[o + 8:o + 8 + cl]; o += 8 + cl; t = struct.unpack("<i", rec[:4])[0]
        out.append(struct.unpack("<2d", rec[4:20]) if t in (1, 11, 21) else None)
    return out


def run(fy):
    import rasterio
    from rasterio.vrt import WarpedVRT
    from rasterio.warp import Resampling
    from pyproj import Transformer
    z = np.load(CELLS / f"cellid_{fy}.npz"); cid = z["cid"]; valid = set(z["valid_ids"].tolist()); x0, y1, res = float(z["x0"]), float(z["y1"]), float(z["res"])
    H, W = cid.shape; tr = rasterio.transform.from_origin(x0, y1, res, res); crs = "EPSG:32612"
    toll = Transformer.from_crs(crs, "EPSG:4326", always_xy=True)
    xs = [x0, x0 + W * res]; ys = [y1 - H * res, y1]
    lon, lat = toll.transform([xs[0], xs[1], xs[0], xs[1]], [ys[0], ys[0], ys[1], ys[1]])
    bbox = [min(lon), min(lat), max(lon), max(lat)]
    man = {"field_year": fy, "bbox_wgs84": bbox, "window": WINDOW[fy], "rules_sha256": hashlib.sha256(RULES.read_bytes()).hexdigest()}
    out = {}
    with rasterio.Env(**ENV):
        # --- terrain (GLO-30)
        clon, clat = (bbox[0] + bbox[2]) / 2, (bbox[1] + bbox[3]) / 2
        tile = f"Copernicus_DSM_COG_10_N{int(math.floor(clat)):02d}_00_W{abs(int(math.floor(clon))):03d}_00_DEM"
        url = f"https://copernicus-dem-30m.s3.amazonaws.com/{tile}/{tile}.tif"; man["dem"] = url
        with rasterio.open(url) as src:
            with WarpedVRT(src, crs=crs, transform=tr, width=W, height=H, resampling=Resampling.bilinear) as v:
                elev = v.read(1).astype("float64")
            tr30 = rasterio.transform.from_origin(x0 - 60, y1 + 60, 30, 30); W30, H30 = int(W * res / 30) + 5, int(H * res / 30) + 5
            with WarpedVRT(src, crs=crs, transform=tr30, width=W30, height=H30, resampling=Resampling.bilinear) as v:
                e30 = v.read(1).astype("float64")
        dzdx = np.gradient(e30, axis=1) / 30.0; dzdy = -np.gradient(e30, axis=0) / 30.0
        slope30 = np.degrees(np.arctan(np.hypot(dzdx, dzdy))); asp30 = np.arctan2(-dzdx, -dzdy)   # aspect from north (downslope)
        rr, cc = np.mgrid[0:H, 0:W]; px = x0 + (cc + 0.5) * res; py = y1 - (rr + 0.5) * res
        i30 = np.clip(((y1 + 60 - py) / 30).astype(int), 0, H30 - 1); j30 = np.clip(((px - (x0 - 60)) / 30).astype(int), 0, W30 - 1)
        out["elev_m"] = elev; out["slope_deg"] = slope30[i30, j30]; out["northness"] = np.cos(asp30)[i30, j30]; out["eastness"] = np.sin(asp30)[i30, j30]
        # --- Sentinel-2 L2A pre-application
        items = stac_search(bbox, *WINDOW[fy]); tok = token()
        bydate = defaultdict(list)
        for it in items:
            bydate[it["properties"]["datetime"][:10]].append(it)
        ndvi_dates, used = [], []
        for d in sorted(bydate):
            nd = np.full((H, W), np.nan)
            for it in bydate[d]:
                try:
                    pb = float(it["properties"].get("s2:processing_baseline", "0") or 0)
                    off = 1000.0 if pb >= 4.0 else 0.0
                    arr = {}
                    for b_ in ("B04", "B08", "SCL"):
                        with rasterio.open(it["assets"][b_]["href"] + "?" + tok) as s:
                            with WarpedVRT(s, crs=crs, transform=tr, width=W, height=H, resampling=Resampling.nearest) as v:
                                arr[b_] = v.read(1).astype("float64")
                    r4, r8 = arr["B04"] - off, arr["B08"] - off
                    ok = np.isin(arr["SCL"], (4, 5, 6, 7)) & (r4 > 0) & (r8 > 0) & np.isnan(nd)
                    nd[ok] = ((r8 - r4) / (r8 + r4))[ok]
                    used.append({"date": d, "item": it["id"], "processing_baseline": pb, "valid_px_added": int(ok.sum())})
                except Exception as exc:
                    used.append({"date": d, "item": it["id"], "error": f"{type(exc).__name__}: {exc}"[:200]})
            if np.isfinite(nd).any():
                ndvi_dates.append((d, nd))
        man["s2_items"] = used; man["s2_dates_with_valid"] = [d for d, _ in ndvi_dates]
        if ndvi_dates:
            S = np.stack([a for _, a in ndvi_dates])
            out["ndvi_pre_median"] = np.nanmedian(S, axis=0)
            latest = np.full((H, W), np.nan)
            for _, a in ndvi_dates:                       # chronological: later valid overwrites
                latest = np.where(np.isfinite(a), a, latest)
            out["ndvi_pre_latest"] = latest; out["ndvi_pre_nvalid"] = np.isfinite(S).sum(0).astype(float)
    # --- previous-crop yield (non-reserved only)
    ycell = None
    if fy in PREV and fy not in RESERVED:
        f, col, yr = PREV[fy]; zf = zipfile.ZipFile(RAWY / f); nm = [n for n in zf.namelist() if not n.startswith("__MACOSX")]
        rows = read_dbf(zf.read([n for n in nm if n.lower().endswith(".dbf")][0])); pts = read_pts(zf.read([n for n in nm if n.lower().endswith(".shp")][0]))
        prj = zf.read([n for n in nm if n.lower().endswith(".prj")][0]).decode("latin1"); geo = prj.startswith("GEOGCS")
        tow = Transformer.from_crs("EPSG:4326", crs, always_xy=True)
        vals, X, Y = [], [], []
        for r, p in zip(rows, pts):
            if p is None:
                continue
            if yr is not None:
                t = r.get("isotime") or r.get("time") or ""
                if not t.startswith(str(yr)) and str(yr) not in t[-6:]:
                    continue
            try:
                v = float(r[col])
            except (TypeError, ValueError):
                continue
            x, y = tow.transform(*p) if geo else p
            vals.append(v); X.append(x); Y.append(y)
        vals = np.array(vals); X = np.array(X); Y = np.array(Y)
        okv = (vals > 0) & (vals < np.percentile(vals[vals > 0], 99.5))
        ri = ((y1 - Y[okv]) // res).astype(int); ci = ((X[okv] - x0) // res).astype(int); ins = (ri >= 0) & (ri < H) & (ci >= 0) & (ci < W)
        pc = cid[ri[ins], ci[ins]]; dfy = pd.DataFrame({"cell": pc, "y": vals[okv][ins]}); dfy = dfy[dfy.cell.isin(valid)]
        ycell = dfy.groupby("cell").y.agg(prev_yield_median="median", prev_yield_npts="size")
        man["prev_yield"] = {"file": f, "column": col, "year_filter": yr, "n_points_used": int(okv.sum()), "n_points_in_grid": int(ins.sum())}
    else:
        man["prev_yield"] = {"status": "not used (reserved field-year or no non-reserved previous-crop layer)"}
    # --- cell aggregation
    f_ = cid.ravel(); sel = np.isin(f_, list(valid))
    df = pd.DataFrame({"cell": f_[sel]})
    for k, a in out.items():
        df[k] = a.ravel()[sel]
    C = df.groupby("cell").median()
    if ycell is not None:
        C = C.join(ycell, how="left")
    C.index = [f"{fy}_c{i:05d}" for i in C.index]; C.index.name = "cell_id"
    OUT.mkdir(parents=True, exist_ok=True)
    C.to_csv(OUT / f"COV_{fy}.csv"); json.dump(man, open(OUT / f"COV_MANIFEST_{fy}.json", "w"), indent=1, default=str)
    return fy, len(C), len(man["s2_dates_with_valid"]), int(sum(1 for u in man["s2_items"] if "error" in u))


if __name__ == "__main__":
    fys = sys.argv[1:] or list(WINDOW)
    with Pool(min(9, len(fys))) as p:
        for r in p.imap_unordered(run, fys):
            print("done", r, flush=True)

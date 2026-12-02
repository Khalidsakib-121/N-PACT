"""R11 (A2.2; rule pre-stated in v3/V3_EVAL_LOG.md 2026-11-10T22:02:31Z): PRE-TREATMENT satellite covariates, all analysed
field-years, one rule. NO outcome: (i) the pre-application window of rule D, (ii) the PREVIOUS growing season.
(i) Planetary Computer landsat-c2-l2, platforms landsat-8 / landsat-9 only; clear = QA_PIXEL bit 0 (fill) = 0, bits 1-5
    (dilated cloud, cirrus, cloud, cloud shadow, snow) = 0 and bit 7 (water) = 0; SR = DN * 2.75e-5 - 0.2, valid 0 < SR < 1;
    NDVI = (SR_B5 - SR_B4) / (SR_B5 + SR_B4), read NEAREST onto the field-year's 10 m cell grid (EPSG:32612); per-pixel median and
    latest over clear dates; cell value = median over the cell's pixels; n valid.
(ii) prior-season peak NDVI, window (year-1)-05-01..(year-1)-08-31: Landsat 8/9 as (i) plus S2 L2A (SCL in {4, 5}, B04/B08 > 0,
    BOA offset -1000 for processing baseline >= 4.0) where available; per-pixel MAX over all clear observations of both;
    cell value = median over the cell's pixels; n observations.
Outputs: v3/runs/covariates/LS_<fy>.csv (cell_id, ls_ndvi_pre_median, ls_ndvi_pre_latest, ls_ndvi_pre_nvalid,
prevseason_peak_ndvi, prevseason_nobs) and LS_MANIFEST_<fy>.json (coverage: items, dates, valid share over the footprint).
Run with -I (untrusted remote data).
"""
from __future__ import annotations

import hashlib
import json
import sys
import urllib.request
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import v3_covariates as V  # noqa: E402  (UA, STAC, ENV, WINDOW only)

OUT = HERE / "runs" / "covariates"
FYS = ["henrys_2016", "sec35middle_2016", "sec1east_2019", "sec1west_2016", "sec35middle_2018", "sec1west_2019", "sec1east_2017"]
QA_BAD = (1 << 0) | (1 << 1) | (1 << 2) | (1 << 3) | (1 << 4) | (1 << 5) | (1 << 7)


def token(coll):
    r = urllib.request.Request(f"https://planetarycomputer.microsoft.com/api/sas/v1/token/{coll}", headers={"User-Agent": V.UA})
    return json.loads(urllib.request.urlopen(r, timeout=60).read())["token"]


def search(coll, bbox, t0, t1, query=None):
    body = {"collections": [coll], "bbox": bbox, "datetime": f"{t0}T00:00:00Z/{t1}T23:59:59Z", "limit": 200}
    if query:
        body["query"] = query
    feats, url, data = [], V.STAC, json.dumps(body).encode()
    while url:
        req = urllib.request.Request(url, data=data, headers={"User-Agent": V.UA, "Content-Type": "application/json"})
        js = json.loads(urllib.request.urlopen(req, timeout=120).read()); feats += js["features"]
        nxt = [l for l in js.get("links", []) if l.get("rel") == "next"]
        url, data = (nxt[0]["href"], json.dumps(nxt[0].get("body", body)).encode()) if nxt else (None, None)
    return feats


def reader(tr, W, H):
    import rasterio
    from rasterio.vrt import WarpedVRT
    from rasterio.warp import Resampling

    def rd(href, tok):
        with rasterio.open(href + "?" + tok) as s:
            with WarpedVRT(s, crs="EPSG:32612", transform=tr, width=W, height=H, resampling=Resampling.nearest, nodata=0) as v:
                return v.read(1).astype("float64")
    return rd


def landsat_stack(items, rd, tok, foot):
    """per-date NDVI arrays (first-valid merge of same-date scenes), with per-scene coverage records."""
    bydate = defaultdict(list); rec = []
    for it in items:
        bydate[it["properties"]["datetime"][:10]].append(it)
    out = []
    for d in sorted(bydate):
        nd = np.full(foot.shape, np.nan); filled = np.zeros(foot.shape, bool)
        for it in sorted(bydate[d], key=lambda z: z["id"]):
            qa = rd(it["assets"]["qa_pixel"]["href"], tok)
            r4 = rd(it["assets"]["red"]["href"], tok) * 2.75e-5 - 0.2; r5 = rd(it["assets"]["nir08"]["href"], tok) * 2.75e-5 - 0.2
            ok = (qa > 0) & ((qa.astype(np.int64) & QA_BAD) == 0) & (r4 > 0) & (r4 < 1) & (r5 > 0) & (r5 < 1) & ~filled
            with np.errstate(all="ignore"):
                v = (r5 - r4) / (r5 + r4)
            nd[ok] = v[ok]; filled |= ok
            rec.append({"sensor": "landsat", "date": d, "item": it["id"], "platform": it["properties"].get("platform"),
                        "cloud_cover_item": it["properties"].get("eo:cloud_cover"), "valid_share_footprint": float(ok[foot].mean())})
        if filled[foot].any():
            out.append((d, nd))
    return out, rec


def s2_stack(items, rd, tok, foot):
    bydate = defaultdict(list); rec = []; out = []
    for it in items:
        bydate[it["properties"]["datetime"][:10]].append(it)
    for d in sorted(bydate):
        nd = np.full(foot.shape, np.nan); filled = np.zeros(foot.shape, bool)
        for it in sorted(bydate[d], key=lambda z: z["id"]):
            pb = float(it["properties"].get("s2:processing_baseline") or 0); off = -1000.0 if pb >= 4.0 else 0.0
            scl = rd(it["assets"]["SCL"]["href"], tok); b4 = rd(it["assets"]["B04"]["href"], tok); b8 = rd(it["assets"]["B08"]["href"], tok)
            ok = np.isin(scl, (4, 5)) & (b4 > 0) & (b8 > 0) & ~filled
            r4, r8 = (b4 + off) / 1e4, (b8 + off) / 1e4
            with np.errstate(all="ignore"):
                v = (r8 - r4) / (r8 + r4)
            nd[ok] = v[ok]; filled |= ok
            rec.append({"sensor": "s2", "date": d, "item": it["id"], "processing_baseline": pb, "valid_share_footprint": float(ok[foot].mean())})
        if filled[foot].any():
            out.append((d, nd))
    return out, rec


def run(fy):
    import rasterio
    z = np.load(HERE / "runs" / "design_cells" / f"cellid_{fy}.npz"); cid = z["cid"]; H, W = cid.shape
    tr = rasterio.transform.from_origin(float(z["x0"]), float(z["y1"]), 10, 10); foot = np.isin(cid, z["valid_ids"])
    m = json.loads((OUT / f"COV_MANIFEST_{fy}.json").read_text(encoding="utf-8")); bbox = m["bbox_wgs84"]; w0, w1 = m["window"]
    year = int(fy[-4:]); rd = reader(tr, W, H); q = {"platform": {"in": ["landsat-8", "landsat-9"]}}
    tl, ts = token("landsat-c2-l2"), token("sentinel-2-l2a")
    man = {"field_year": fy, "rule": "R11 (v3/V3_EVAL_LOG.md 2026-11-10T22:02:31Z)", "bbox_wgs84": bbox}
    with rasterio.Env(**V.ENV):
        it_pre = search("landsat-c2-l2", bbox, w0, w1, q)
        pre, rec_pre = landsat_stack(it_pre, rd, tl, foot)
        p0, p1 = f"{year - 1}-05-01", f"{year - 1}-08-31"
        it_pl = search("landsat-c2-l2", bbox, p0, p1, q); it_ps = search("sentinel-2-l2a", bbox, p0, p1)
        prl, rec_pl = landsat_stack(it_pl, rd, tl, foot); prs, rec_ps = s2_stack(it_ps, rd, ts, foot)
    with np.errstate(all="ignore"):
        st = np.stack([a for _, a in pre]) if pre else np.full((1, H, W), np.nan)
        med = np.nanmedian(st, 0); nval = np.isfinite(st).sum(0)
        latest = np.full((H, W), np.nan)
        for _, a in pre:                                   # dates ascending: later valid values overwrite
            latest = np.where(np.isfinite(a), a, latest)
        ps = np.stack([a for _, a in prl + prs]) if (prl or prs) else np.full((1, H, W), np.nan)
        peak = np.nanmax(ps, 0); nobs = np.isfinite(ps).sum(0)
    C = pd.read_csv(HERE / "runs" / "design_cells" / "V3_CELLS.csv"); C = C[C.field_year == fy]
    rows = []
    for cell in C.cell_id:
        i = int(cell.rsplit("_c", 1)[1]); px = cid == i
        f = lambda a: float(np.nanmedian(a[px])) if np.isfinite(a[px]).any() else np.nan
        rows.append({"cell_id": cell, "ls_ndvi_pre_median": f(med), "ls_ndvi_pre_latest": f(latest), "ls_ndvi_pre_nvalid": float(np.median(nval[px])),
                     "prevseason_peak_ndvi": f(peak), "prevseason_nobs": float(np.median(nobs[px]))})
    df = pd.DataFrame(rows); fp = OUT / f"LS_{fy}.csv"; df.to_csv(fp, index=False)
    man.update({"pre_window": [w0, w1], "pre_landsat_items": len(it_pre), "pre_landsat_dates_contributing": len(pre), "pre_scenes": rec_pre,
                "prev_window": [p0, p1], "prev_landsat_items": len(it_pl), "prev_s2_items": len(it_ps),
                "prev_dates_contributing": {"landsat": len(prl), "s2": len(prs)}, "prev_scenes": rec_pl + rec_ps,
                "cells": len(df), "cells_missing_ls_pre": int(df.ls_ndvi_pre_median.isna().sum()), "cells_missing_prevseason": int(df.prevseason_peak_ndvi.isna().sum()),
                "output_sha256": hashlib.sha256(fp.read_bytes()).hexdigest(), "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()})
    (OUT / f"LS_MANIFEST_{fy}.json").write_text(json.dumps(man, indent=1), encoding="utf-8")
    print(fy, "pre L8/9 items", len(it_pre), "dates", len(pre), "| prev L items", len(it_pl), "S2 items", len(it_ps), "dates", len(prl), len(prs),
          "| cells", len(df), "missing pre", man["cells_missing_ls_pre"], "missing prev", man["cells_missing_prevseason"], flush=True)


def main():
    for fy in (sys.argv[1:] or FYS):
        run(fy)


if __name__ == "__main__":
    main()

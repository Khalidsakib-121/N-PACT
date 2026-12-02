"""A2 outcome-blind checks, rules pre-stated in v3/V3_EVAL_LOG.md (2026-11-10T22:02:31Z, sha d2805e9c...):
R7 region invariance (+/-1 cell), R8 design checks (rule-D U), R9 operating characteristics (henrys 2016 restricted set),
R10 yield-file integrity (geometry + date/year/orig_file + heading columns ONLY; no yield/mass/moisture/flow/volume column is
read), R10(iii) erosion feasibility. Outputs v3/runs/a2_checks/. Run with -I (untrusted remote files).
"""
from __future__ import annotations

import importlib.util
import json
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import v3_core as K  # noqa: E402

OUT = HERE / "runs" / "a2_checks"
YD = HERE.parent.parent / "07_literature" / "open_db_sweep" / "raw_r2_ofpedata_yield_20261110"
FYS = ["henrys_2016", "sec35middle_2016", "sec1east_2019", "sec1west_2016", "sec35middle_2018", "sec1west_2019", "sec1east_2017"]
CONF = FYS[:3]
UCOLS = ["elev_m", "slope_deg", "northness", "eastness", "ndvi_pre_median", "ndvi_pre_latest", "ndvi_pre_nvalid", "prev_yield_median"]
YFILES = {  # (zip, date column or None, heading column, extra id columns); NO outcome column listed
    "henrys_2016": [("FarmerI_YE_YLD_2016_henrys.zip", None, "hdng_dg", ["year", "orig_file"])],
    "sec35middle_2016": [("FarmerB_YL_YLD_2016_FarmerBFarmsInFarmerBFamilyLLCsec35middleWheatHrdRdWtr.zip", "isotime", "heading", ["orig_file"])],
    "sec1east_2019": [("FarmerB Farms Inc.-FarmerB Family LLC-sec 1 east-Wheat (Hrd Rd Wtr).zip", "IsoTime", "Heading", [])],
}
FORBIDDEN = {"yield", "vryieldvol", "wetmass", "moisture", "moistur", "flw_lbs", "yld_mss_w", "yld_vl_w", "yld_mss_d", "yld_vl_d", "crp_flw_m", "crp_flw_v"}
YEAR = {"henrys_2016": 2016, "sec35middle_2016": 2016, "sec1east_2019": 2019, "sec1west_2016": 2016, "sec35middle_2018": 2018,
        "sec1west_2019": 2019, "sec1east_2017": 2017}


def _load(name, path):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


PX = _load("v3_preextract_checks", HERE / "v3_preextract_checks.py")


def region_mask(ia, ic, nonbase):
    H, W = ia.max() + 3, ic.max() + 3
    nb = np.zeros((H, W), bool); nb[ia[nonbase] + 1, ic[nonbase] + 1] = True
    R = ndi.binary_dilation(ndi.binary_closing(nb, structure=np.ones((5, 5))), structure=np.ones((3, 3)))
    return R[ia + 1, ic + 1]


def lattice_morph(ia, ic, member, op):
    H, W = ia.max() + 3, ic.max() + 3; M = np.zeros((H, W), bool); M[ia[member] + 1, ic[member] + 1] = True
    M2 = (ndi.binary_dilation if op == "dilate" else ndi.binary_erosion)(M, structure=np.ones((3, 3)))
    return M2[ia + 1, ic + 1]


def r7(C, Rg):
    out = {}
    for fy in FYS:
        g = C[C.field_year == fy].merge(Rg, on="cell_id"); ia, ic = g.ia.to_numpy(), g.ic.to_numpy()
        atoms = g.atom_index.to_numpy(); base = int(g[g.is_base].atom_index.iloc[0]); real = g.in_randomized_region.to_numpy()
        assert (region_mask(ia, ic, atoms != base) == real).all()
        rng = K.seed_of(f"V3-A2.5|{fy}"); inv_a = inv_b = 0; ins = np.flatnonzero(real)
        for _ in range(1000):
            a = atoms.copy(); a[ins] = a[ins][rng.permutation(len(ins))]; inv_a += (region_mask(ia, ic, a != base) == real).all()
            b = atoms[rng.permutation(len(atoms))]; inv_b += (region_mask(ia, ic, b != base) == real).all()
        f2 = g.keepF2.to_numpy()
        dil = lattice_morph(ia, ic, real, "dilate"); ero = lattice_morph(ia, ic, real, "erode")
        out[fy] = {"n_valid": int(len(g)), "n_region": int(real.sum()), "n_region_F2": int((real & f2).sum()),
                   "invariance_within_region_primary": inv_a / 1000, "invariance_whole_field_diagnostic": inv_b / 1000,
                   "R1_stands": bool(inv_a / 1000 >= 0.99),
                   "pm1_cell": {"dilated_F2": int((dil & f2).sum()), "eroded_F2": int((ero & f2).sum()),
                                "dilated_adds_base_cells": int((dil & ~real & f2).sum())}}
    return out


def kw_H(ranks, labels, R):
    n = len(ranks); cnt = np.bincount(labels, minlength=R); s = np.bincount(labels, weights=ranks, minlength=R); m = cnt > 0
    return 12 / (n * (n + 1)) * np.sum(s[m] ** 2 / cnt[m]) - 3 * (n + 1)


def r8(C, Rg, B=5000):
    out = {}
    strata = pd.read_csv(HERE / "runs" / "preextract" / "V3_SEC1EAST2019_CHECKS.csv").set_index("cell_id").stratum
    for fy in FYS:
        g = C[(C.field_year == fy) & C.keepF2].merge(Rg, on="cell_id"); g = g[g.in_randomized_region].reset_index(drop=True)
        cov = pd.read_csv(HERE / "runs" / "covariates" / f"COV_{fy}.csv").set_index("cell_id")
        lab = g.atom_index.to_numpy(); _, lab = np.unique(lab, return_inverse=True); R = lab.max() + 1
        grp = g.cell_id.map(strata).to_numpy() if fy == "sec1east_2019" else np.zeros(len(g), int)
        _, grp = np.unique(grp.astype(str), return_inverse=True)
        rng = K.seed_of(f"V3-A2.4|{fy}")
        perms = []
        for _ in range(B):
            p = lab.copy()
            for s in np.unique(grp):
                ix = np.flatnonzero(grp == s); p[ix] = p[ix][rng.permutation(len(ix))]
            perms.append(p)
        perms = np.array(perms)
        Hobs, Hnull, smd, used = 0.0, np.zeros(B), {}, []
        for u in UCOLS:
            if u not in cov:
                continue
            v = g.cell_id.map(cov[u]).to_numpy(float); ok = np.isfinite(v)
            if ok.sum() < 3 or np.nanstd(v) == 0:
                continue
            used.append(u); rk = pd.Series(v[ok]).rank().to_numpy()
            Hobs += kw_H(rk, lab[ok], R); Hnull += np.array([kw_H(rk, p[ok], R) for p in perms])
            for a in range(R):
                x, y = v[ok & (lab == a)], v[ok & (lab != a)]
                if len(x) and len(y):
                    sd = np.sqrt((x.var(ddof=1 if len(x) > 1 else 0) + y.var(ddof=1)) / 2)
                    smd[f"{u}|atom{a}"] = float((x.mean() - y.mean()) / sd) if sd > 0 else 0.0
        p_bal = float((1 + (Hnull >= Hobs - 1e-12).sum()) / (B + 1)) if used else None
        pos = {(a, b): i for i, (a, b) in enumerate(zip(g.ia, g.ic))}
        E = np.array([(i, pos[(a + da, b + db)]) for (a, b), i in pos.items() for da, db in ((1, 0), (0, 1)) if (a + da, b + db) in pos]).reshape(-1, 2)
        jc = lambda L: int((L[E[:, 0]] == L[E[:, 1]]).sum()) if len(E) else 0
        jo = jc(lab); jn = np.array([jc(p) for p in perms])
        p_jc = float((1 + (np.abs(jn - jn.mean()) >= abs(jo - jn.mean()) - 1e-12).sum()) / (B + 1))
        n_a = np.bincount(lab)
        out[fy] = {"n_cells": int(len(g)), "atom_counts": n_a.tolist(), "U_used": used, "omnibus_KW_H": float(Hobs), "omnibus_p": p_bal,
                   "joincount_obs": jo, "joincount_null_mean": float(jn.mean()), "joincount_p": p_jc,
                   "REJECT": bool((p_bal is not None and p_bal < 0.05) or p_jc < 0.05),
                   "label": "design-conditional; diagnostics adverse" if ((p_bal is not None and p_bal < 0.05) or p_jc < 0.05) else "design checks pass",
                   "max_abs_SMD": float(max(abs(v) for v in smd.values())) if smd else None,
                   "share_abs_SMD_ge_0.1": float(np.mean([abs(v) >= 0.1 for v in smd.values()])) if smd else None,
                   "SMD": smd, "relabelling": "within R2 strata" if fy == "sec1east_2019" else "within region",
                   "smd_caveat": "SE(SMD) ~ sqrt(1/n_a + 1/n_rest); |SMD|<0.1 not attainable for small atoms; reported, not a trigger"}
    return out


def r9(n_reps=20000):
    rng = K.seed_of("V3-A2.8"); counts = np.array([10, 11, 98, 14, 62]); N = 195; n_tr = N - int(np.floor(0.7 * N))
    red = 2; res = {}
    for q in (1.0, 0.5):
        for Rt in (0.0, 0.02, 0.05, 0.10):
            tallies = {eps: {"certified": 0, "INCONCLUSIVE": 0, "FAIL": 0, "not certified": 0} for eps in (0.1, 0.2)}
            if True:
                for _ in range(n_reps):
                    A = rng.permutation(np.repeat(np.arange(5), counts)); order = rng.permutation(N)
                    cal = order[n_tr:]; fa, fb = cal[:len(cal) // 2], cal[len(cal) // 2:]
                    los, his, pts = [], [], []
                    for fold in (fa, fb):
                        nf = len(fold); npres = int(round(q * nf)); nlos = int(round(Rt * nf)); pres = rng.permutation(nf)[:npres]
                        loss = np.zeros(nf); loss[pres[:nlos]] = 1.0
                        obs = A[fold] == red; strat = np.full(nf, -1); strat[pres] = 0
                        pt, lo, hi, _ = K.strat_betting_ci(loss, obs, strat, np.ones(nf, bool), 0.05 / 2, rng)
                        los.append(lo); his.append(hi); pts.append(pt)
                    for eps in (0.1, 0.2):
                        tallies[eps][K.verdict(np.mean(los), np.mean(his), np.mean(pts), eps)] += 1
            for eps in (0.1, 0.2):
                res[f"eps{eps}|q{q}|R{Rt}"] = {k: v / n_reps for k, v in tallies[eps].items()}
    return res


def _heading_axial(h):
    t = np.deg2rad(np.asarray(h, float) % 360) * 2
    return float(np.rad2deg(np.arctan2(np.sin(t).mean(), np.cos(t).mean())) / 2 % 180)


def r10(S):
    import pyogrio
    from pyproj import Transformer
    Y1 = _load("wp9_outcomes_yield", HERE.parent / "runs" / "WP9" / "wp9_outcomes_yield.py")
    files = dict(YFILES)
    for fy, specs in Y1.FILES.items():
        lst = []
        for zn, resp, dist, datecol in specs:
            shp = [m for m in zipfile.ZipFile(YD / zn).namelist() if m.lower().endswith(".shp") and not m.startswith("__MACOSX")][0]
            flds = list(pyogrio.read_info(f"/vsizip/{YD / zn}/{shp}")["fields"])
            hd = next((c for c in flds if c.lower() in ("heading", "hdng_dg")), None)
            lst.append((zn, datecol, hd, [c for c in ("orig_file",) if c in flds]))
        files[fy] = lst
    out = {}
    for fy in FYS:
        z = np.load(HERE / "runs" / "design_cells" / f"cellid_{fy}.npz"); cid = z["cid"]; x0, y1 = float(z["x0"]), float(z["y1"]); H, W = cid.shape
        foot = np.isin(cid, z["valid_ids"]); rec = {"files": []}
        hs, dates = [], []
        for zn, datecol, hcol, extra in files[fy]:
            cols = [c for c in [datecol, hcol, *extra] if c]
            assert not ({c.lower() for c in cols} & FORBIDDEN), cols
            shp = [m for m in zipfile.ZipFile(YD / zn).namelist() if m.lower().endswith(".shp") and not m.startswith("__MACOSX")][0]
            df = pyogrio.read_dataframe(f"/vsizip/{YD / zn}/{shp}", columns=cols)
            assert not ({c.lower() for c in df.columns if c != "geometry"} & FORBIDDEN)
            xx, yy = Transformer.from_crs(df.crs, "EPSG:32612", always_xy=True).transform(df.geometry.x.to_numpy(), df.geometry.y.to_numpy())
            col = np.floor((np.asarray(xx) - x0) / 10).astype(int); row = np.floor((y1 - np.asarray(yy)) / 10).astype(int)
            ins = (row >= 0) & (row < H) & (col >= 0) & (col < W); inf_ = np.zeros(len(df), bool); inf_[ins] = foot[row[ins], col[ins]]
            fr = {"zip": zn, "n_points": int(len(df)), "n_in_footprint": int(inf_.sum()), "columns_read": cols}
            if datecol:
                d = pd.to_datetime(df[datecol].astype(str).str[:10], errors="coerce")
                fr["date_counts_in_footprint"] = d[inf_].dt.strftime("%Y-%m-%d").value_counts().sort_index().to_dict()
                fr["share_outside_year"] = float((d[inf_].dt.year != YEAR[fy]).mean()); dates.append(d[inf_ & (d.dt.year == YEAR[fy])])
            if "year" in df.columns:
                fr["year_counts_in_footprint"] = df.loc[inf_, "year"].value_counts().to_dict()
            if "orig_file" in df.columns:
                fr["orig_file_counts_in_footprint"] = df.loc[inf_, "orig_file"].astype(str).value_counts().to_dict()
            if hcol:
                hv = pd.to_numeric(df.loc[inf_, hcol], errors="coerce").to_numpy(float); hs.append(hv[np.isfinite(hv)])
            rec["files"].append(fr)
        if dates:
            dd = pd.concat(dates).dropna().sort_values().drop_duplicates()
            gaps = dd.diff().dt.days.dropna()
            rec["max_gap_days_within_year"] = float(gaps.max()) if len(gaps) else 0.0
            rec["contamination_flag"] = bool(any(f.get("share_outside_year", 0) > 0 for f in rec["files"]) or (len(gaps) and gaps.max() > 30))
        else:
            rec["contamination_flag"] = None; rec["contamination_note"] = "date untestable (no date column); A0.3.3 fallback"
        b = float(S.loc[fy, "pass_bearing_deg"]) % 180
        if hs:
            h = np.concatenate(hs); ax = _heading_axial(h); diff = abs((h % 180) - b); diff = np.minimum(diff, 180 - diff)
            rec.update({"heading_axial_mean_deg": ax, "pass_bearing_deg": b, "axial_diff_deg": float(min(abs(ax - b), 180 - abs(ax - b))),
                        "share_within_20deg_of_strips": float((diff <= 20).mean()), "heading_flag": bool((diff <= 20).mean() < 0.5)})
        out[fy] = rec
    return out


def erosion_feasibility(C, Rg):
    out = {}
    for fy in FYS:
        z = np.load(HERE / "runs" / "design_cells" / f"cellid_{fy}.npz"); cid = z["cid"]
        g = C[(C.field_year == fy) & C.keepF2].merge(Rg, on="cell_id"); g = g[g.in_randomized_region]
        ids = [int(s.rsplit("_c", 1)[1]) for s in g.cell_id]
        n3 = n55 = n53 = 0
        for i in ids:
            m = cid == i
            n3 += ndi.binary_erosion(m, structure=np.ones((3, 3))).any()
            n55 += ndi.binary_erosion(m, structure=np.ones((5, 5))).any()
            n53 += ndi.binary_erosion(m, structure=np.ones((5, 3))).any()
        out[fy] = {"n_region_F2": len(ids), "nonempty_3x3": int(n3), "nonempty_5x5": int(n55), "nonempty_5along_x_3across": int(n53),
                   "sensitivity_rule": "5x5" if n55 >= 0.5 * len(ids) else "anisotropic substitute 5x3"}
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    C = pd.read_csv(HERE / "runs" / "design_cells" / "V3_CELLS.csv"); Rg = pd.read_csv(HERE / "runs" / "preextract" / "V3_RANDOMIZED_REGION.csv")
    S = pd.read_csv(HERE / "runs" / "design_cells" / "V3_CELLS_SUMMARY.csv").set_index("field_year")
    res = {"rules": "v3/V3_EVAL_LOG.md 2026-11-10T22:02:31Z (R7-R10)"}
    res["R7_region_invariance"] = r7(C, Rg); print("R7", json.dumps({k: {kk: v[kk] for kk in ("invariance_within_region_primary", "invariance_whole_field_diagnostic", "R1_stands", "pm1_cell")} for k, v in res["R7_region_invariance"].items()}), flush=True)
    res["R10iii_erosion_feasibility"] = erosion_feasibility(C, Rg); print("R10iii", json.dumps(res["R10iii_erosion_feasibility"]), flush=True)
    res["R8_design_checks"] = r8(C, Rg); print("R8", json.dumps({k: {kk: v[kk] for kk in ("omnibus_p", "joincount_p", "REJECT", "max_abs_SMD", "share_abs_SMD_ge_0.1")} for k, v in res["R8_design_checks"].items()}), flush=True)
    res["R10_yield_integrity"] = r10(S); print("R10", json.dumps({k: {kk: v.get(kk) for kk in ("contamination_flag", "max_gap_days_within_year", "axial_diff_deg", "share_within_20deg_of_strips", "heading_flag")} for k, v in res["R10_yield_integrity"].items()}), flush=True)
    res["R9_operating_characteristics"] = r9(); print("R9", json.dumps(res["R9_operating_characteristics"]), flush=True)
    res["script_sha256"] = K.hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    (OUT / "V3_A2_CHECKS.json").write_text(json.dumps(res, indent=1, default=str), encoding="utf-8")


if __name__ == "__main__":
    main()

"""v3 OFPE design reconstruction (Developer v3 kickoff, 2026-11-11). OUTCOME-BLIND: reads only OFPEDATA dose (as-applied /
TargetRate) and geometry layers, plus file NAMES of yield / protein layers (never their contents). For the two primary
field-years already analysed in v2 (sec1west 2016, sec1east 2017) it also reads the frozen v2 WP9 outputs for the C7
accounting and Q16. Standing rule respected: no outcome of sec35middle 2016, henrys 2016, henrys 2018, sec1east 2019 is read.

(1) Per dose field-year (9): units = Literature's frozen unit builder (runs/WP9/staging_copy/scripts/wp9_units.py, imported by
    path, unmodified): 10 m raster, design rate = TargetRate where recorded (2019) else as-applied snapped to atoms, cells =
    same-atom components split at the median non-base along/across-pass extent (L_cell x W_cell). Added here:
      pass bearing and number of application passes touching units; edge buffer (distance of non-base pixels to the
      covered footprint edge, p05 / median); base ("check") share of the experimental frame; units per atom (all and >= 4
      interior px); the implied design probabilities under the OFPE ExpGen complete-randomization reading
      pi(r) = n_r / N over the cell frame; join-count permutation test of the atom layout (queen adjacency, 2000 label
      permutations among kept units; and among non-base units).
(2) C7 accounting (v2 WP9 primary, sec1west 2016 + sec1east 2017): per atom - inferred design units, kept units, training /
    pool split, pool size, K used, complete block, gate ESS, returned / refused queries, identified queries, coverage.
(3) Q16: distinct patches / passes among the 154 primary queries.
(5) Design-based OPE feasibility on the reserved field-years (design layers only).
Outputs: v3/runs/design_recon/
"""
from __future__ import annotations

import collections
import importlib.util
import json
import math
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
EVAL = HERE.parent
ROOT = EVAL.parent
OUT = HERE / "runs" / "design_recon"
RAW = ROOT / "07_literature" / "open_db_sweep" / "raw_r2_ofpedata_20261110"
RAWY = ROOT / "07_literature" / "open_db_sweep" / "raw_r2_ofpedata_yield_20261110"
WP9 = EVAL / "runs" / "WP9"
RESERVED = {"sec35middle_2016", "henrys_2016", "henrys_2018", "sec1east_2019"}

spec = importlib.util.spec_from_file_location("wp9_units", WP9 / "staging_copy" / "scripts" / "wp9_units.py")
U = importlib.util.module_from_spec(spec); spec.loader.exec_module(U)

FY = {
    "sec1west_2016": dict(U.FY["sec1west_2016"]),
    "sec1east_2017": dict(U.FY["sec1east_2017"]),
    "sec35middle_2016": dict(f="FarmerB_AA1617_POLY_AA_N_sec35middle.zip", design="vrappratev", applied="vrappratev", unit="gal UAN32/ac", k=3.5,
                             atoms=[8.7, 12.9, 16.4, 31.2], dtype="intermixed", tier="reserved", rec="inferred"),
    "henrys_2016": dict(f="FarmerI_AA16_AA_N_2016_henrys.zip", design="rt_apd_ms_", applied="rt_apd_ms_", unit="lb urea/ac", k=0.46,
                        atoms=[39.6, 66.7, 95.6, 148.4, 188.7], dtype="strip", tier="reserved", rec="inferred"),
    "sec35middle_2018": dict(U.FY["sec35middle_2018"]),
    "henrys_2018": dict(f="FarmerI_henrys_2018_AA_N.zip", design="rate_appld", applied="rate_appld", unit="UNRESOLVED (lbs N/ac or lb urea/ac)", k=1.0,
                        atoms=[0.0, 17.8, 42.9, 75.2, 88.2], dtype="intermixed", tier="reserved", rec="inferred"),
    "sec1east_2019": dict(f="FarmerB Farms Inc.-FarmerB Family LLC-sec 1 east-32 percent UAN.zip", design="TargetRate", applied="AppliedRate",
                          unit="gal UAN32/ac", k=3.5, atoms=[8.0, 17.0, 18.0, 20.0, 21.0, 23.0, 24.0, 25.0, 28.0, 34.0, 37.0, 42.0, 51.0],
                          dtype="intermixed", tier="reserved", rec="recorded"),
    "sec1west_2019": dict(U.FY["sec1west_2019"]),
    "millview_2019": dict(f="FarmerC Hill Farms-FarmerC Hill Farms-Millview-Wheat (Hrd Rd Spr) seeding.zip", design="TargtRt", applied="AppldRt",
                          unit="lb seed/ac", k=1.0, atoms=[145.0, 180.0], dtype="intermixed", tier="other", rec="recorded"),
}
for k in ("sec1west_2016", "sec1east_2017"):
    FY[k]["tier"] = "v2_primary"
FY["sec35middle_2018"]["tier"] = "v2_secondary"; FY["sec1west_2019"]["tier"] = "v2_secondary"


def footprint_stats(cfg):
    """Re-rasterise exactly as wp9_units.build (coverage + atom labels) to measure the edge buffer and base share."""
    from scipy import ndimage as ndi
    import rasterio.features, rasterio.transform
    recs, _ = U.load(str(RAW / cfg["f"]), cfg)
    xs = np.array([r["x"] for r in recs]); ys = np.array([r["y"] for r in recs]); RES = U.RES
    x0, y1 = math.floor(xs.min() / RES) * RES - 50, math.ceil(ys.max() / RES) * RES + 50
    W, H = int((math.ceil(xs.max() / RES) * RES + 50 - x0) / RES), int((y1 - (math.floor(ys.min() / RES) * RES - 50)) / RES)
    tr = rasterio.transform.from_origin(x0, y1, RES, RES); nA = len(cfg["atoms"]); vote = np.zeros((nA + 1, H, W))
    pts = [r for r in recs if r["kind"] == "pt"]; pls = [r for r in recs if r["kind"] == "poly"]
    if pts:
        c = ((np.array([r["x"] for r in pts]) - x0) // RES).astype(int); rr = ((y1 - np.array([r["y"] for r in pts])) // RES).astype(int)
        a = np.array([r["atom"] if r["atom"] >= 0 else nA for r in pts]); w = np.array([r["w"] for r in pts]); np.add.at(vote, (a, rr, c), w)
    for k in range(nA + 1):
        sh = [(r["geom"], min(r["w"], RES * RES)) for r in pls if (r["atom"] if r["atom"] >= 0 else nA) == k]
        if sh:
            vote[k] += rasterio.features.rasterize(sh, out_shape=(H, W), transform=tr, all_touched=True, merge_alg=rasterio.enums.MergeAlg.add, dtype="float64")
    tot = vote.sum(0); win = vote.argmax(0); share = np.where(tot > 0, vote.max(0) / np.maximum(tot, 1e-12), 0); covered = tot > 0
    lab = np.full((H, W), -9, int); lab[covered] = -2; ok = covered & (share >= 0.6); lab[ok] = np.where(win[ok] == nA, -1, win[ok])
    base = int(np.bincount(lab[lab >= 0], minlength=nA).argmax())
    foot = ndi.binary_closing(covered, structure=np.ones((3, 3)), iterations=1) | covered
    dist = ndi.distance_transform_edt(foot) * RES
    nb = (lab >= 0) & (lab != base)
    px_share = {float(cfg["atoms"][k]): float((lab == k).sum() / max(1, (lab >= 0).sum())) for k in range(nA)}
    n_rec = len(recs); n_uns = sum(1 for r in recs if r["atom"] < 0)
    return {"n_records": n_rec, "share_records_unsnapped": n_uns / n_rec, "covered_ha": float(covered.sum() * RES * RES / 1e4),
            "base_atom_native": float(cfg["atoms"][base]), "pixel_area_share_by_atom": px_share,
            "edge_buffer_nonbase_p05_m": float(np.percentile(dist[nb], 5)) if nb.any() else None,
            "edge_buffer_nonbase_min_m": float(dist[nb].min()) if nb.any() else None,
            "edge_dist_nonbase_median_m": float(np.median(dist[nb])) if nb.any() else None}


def join_test(units, B=2000, seed=11):
    rng = np.random.default_rng(seed)
    keep = [u for u in units if u["keep_primary"]]; ids = {u["unit_id"]: i for i, u in enumerate(keep)}
    if len(keep) < 3:
        return {"all_kept_units": {"n_units": len(keep)}, "non_base_kept_units": {"n_units": 0}}
    lab = np.array([u["atom_index"] for u in keep]); base = collections.Counter(lab).most_common(1)[0][0]
    pairs = np.array(sorted({tuple(sorted((ids[u["unit_id"]], ids[v]))) for u in keep for v in u["queen_neighbours"] if v in ids}), int).reshape(-1, 2)
    out = {}
    for nm, sel in (("all_kept_units", np.ones(len(keep), bool)), ("non_base_kept_units", lab != base)):
        idx = np.flatnonzero(sel); m = {j: i for i, j in enumerate(idx)}
        pp = np.array([(m[a], m[b]) for a, b in pairs if a in m and b in m], int).reshape(-1, 2)
        if len(pp) == 0 or len(idx) < 3:
            out[nm] = {"n_units": int(len(idx)), "n_pairs": int(len(pp))}; continue
        L = lab[idx]; obs = int((L[pp[:, 0]] == L[pp[:, 1]]).sum())
        null = np.array([(lambda P: (P[pp[:, 0]] == P[pp[:, 1]]).sum())(rng.permutation(L)) for _ in range(B)])
        out[nm] = {"n_units": int(len(idx)), "n_pairs": int(len(pp)), "same_atom_joins": obs, "null_mean": float(null.mean()), "null_sd": float(null.std()),
                   "z": float((obs - null.mean()) / max(null.std(), 1e-9)), "p_two_sided": float((1 + (np.abs(null - null.mean()) >= abs(obs - null.mean())).sum()) / (B + 1))}
    return out


def recon():
    rows, per_atom, metas = [], [], {}
    for fy, cfg in FY.items():
        units, meta = U.build(fy, cfg, str(RAW))
        fs = footprint_stats(cfg)
        kept = [u for u in units if u["keep_primary"]]
        nk = collections.Counter(u["atom_native"] for u in kept); na = collections.Counter(u["atom_native"] for u in units)
        N = sum(nk.values()); passes = {u["pass_id"] for u in units if u["pass_id"] is not None}
        jt = join_test(units)
        for a in cfg["atoms"]:
            per_atom.append({"field_year": fy, "reserved": fy in RESERVED, "atom_native": a, "atom_unit": cfg["unit"], "atom_lbsN": round(a * cfg["k"], 1),
                             "is_base": a == fs["base_atom_native"], "units_all": na.get(a, 0), "units_kept_ge4px": nk.get(a, 0),
                             "pi_complete_randomization_kept": nk.get(a, 0) / N if N else None, "pixel_area_share": fs["pixel_area_share_by_atom"].get(float(a))})
        pis = [nk.get(a, 0) / N for a in cfg["atoms"] if N and nk.get(a, 0) > 0]
        rows.append({"field_year": fy, "reserved_outcome_blind": fy in RESERVED, "tier": cfg["tier"], "dose_file": cfg["f"], "design_field": cfg["design"],
                     "applied_field": cfg["applied"], "design_rate_source": cfg["rec"], "unit": cfg["unit"], "n_atoms": len(cfg["atoms"]),
                     "atoms_native": cfg["atoms"], **{k: v for k, v in fs.items() if k != "pixel_area_share_by_atom"},
                     "pass_bearing_deg": meta["pass_bearing_deg"], "n_passes_touching_units": len(passes), "L_cell_m": meta["L_cell_m"], "W_cell_m": meta["W_cell_m"],
                     "n_units_all": len(units), "n_units_kept": N, "n_atoms_with_ge10_kept": sum(1 for v in nk.values() if v >= 10),
                     "min_pi_kept_nonzero": min(pis) if pis else None, "exp_frame_unsnapped_or_mixed_share": meta["exp_unsnapped_or_mixed_share"],
                     "join_all_z": jt.get("all_kept_units", {}).get("z"), "join_all_p": jt.get("all_kept_units", {}).get("p_two_sided"),
                     "join_nonbase_z": jt.get("non_base_kept_units", {}).get("z"), "join_nonbase_p": jt.get("non_base_kept_units", {}).get("p_two_sided")})
        metas[fy] = {"meta": meta, "join": jt}
        print("done", fy, len(units), N, flush=True)
    return pd.DataFrame(rows), pd.DataFrame(per_atom), metas


def strata_layers():
    yfiles = sorted(os.listdir(RAWY)); dfiles = sorted(os.listdir(RAW))
    pro = [f for f in yfiles + dfiles if "PRO" in f.upper() or "SN1228" in f.upper()]
    tab = [("sec1west_2016", "sec1west 2014 yield", "FarmerB_YE_YLD_2014_sec1west.zip", "present; also mixed into the 2016 yield file (dates 2014-08 and 2016-08)", "usable"),
           ("sec1east_2017", "sec1east 2015 yield", "FarmerB_YE_YLD_2015_sec1east.zip", "present", "usable"),
           ("sec35middle_2016", "sec35middle 2014 yield", "inside FarmerB_YL_YLD_2016_...sec35middle...zip (mixed 2014/2016 dates)", "present but ENTANGLED with the reserved 2016 outcome file", "NOT usable without reading the reserved file"),
           ("henrys_2016", "henrys 2014 yield", "none", "absent", "n/a"),
           ("sec35middle_2018", "sec35middle 2016 yield", "FarmerB_YL_YLD_2016_...sec35middle...zip", "present but it IS the reserved sec35middle 2016 outcome", "FORBIDDEN by the standing rule"),
           ("henrys_2018", "henrys 2016 yield", "FarmerI_YE_YLD_2016_henrys.zip", "present but it IS the reserved henrys 2016 outcome", "FORBIDDEN by the standing rule"),
           ("sec1east_2019", "sec1east 2017 yield", "FarmerB_YE_YLD_2017_sec1east.zip", "present (v2 primary field-year)", "usable"),
           ("sec1west_2019", "sec1west 2016 yield", "FarmerB_YL_YLD_2016_...sec1west...zip", "present (v2 primary field-year)", "usable")]
    T = pd.DataFrame(tab, columns=["trial_field_year", "previous_crop_yield_layer", "file", "status", "usable_for_strata"])
    T["protein_layers_local"] = "none downloaded (OFPEDATA data-raw lists FarmerB_PRO_PRO_*.csv and SN1228 CropScan csvs; not fetched)" if not pro else ";".join(pro)
    return T, {"yield_dir_files": yfiles, "dose_dir_files": dfiles}


def c7_and_q16():
    units = pd.read_csv(WP9 / "staging_copy" / "WP9_UNITS.csv")
    s2 = pd.read_csv(WP9 / "WP9_OUTCOMES_S2.csv").set_index("unit_id")
    rows, q = [], []
    sc = pd.read_csv(WP9 / "WP9_SCORED_IDENTIFIED.csv.gz", low_memory=False)
    for fy, tag in (("sec1west_2016", "primary_ndvi_mnl_unit_sec1west_2016"), ("sec1east_2017", "primary_ndvi_mnl_unit_sec1east_2017")):
        u = units[units.field_year == fy]; kp = u[u.keep_primary.astype(bool) & u.unit_id.map(lambda i: np.isfinite(s2.ndvi.get(i, np.nan)))]
        cut = math.ceil(0.25 * int(u.keep_primary.astype(bool).sum())); train = kp[kp.pa_rank < cut]; pool = kp[kp.pa_rank >= cut]
        d = pd.read_csv(WP9 / f"WP9_QUERY_ROWS__{tag}.csv.gz"); m6 = d[d.method == "M6v2"]
        assert set(m6.unit_id) == set(pool.unit_id), "pool reconstruction differs from the frozen run"
        fw = u.groupby("atom_lbsN").size()
        for a in sorted(u.atom_lbsN.unique()):
            qa = m6[m6.query_atom_lbsN == a]
            idn = sc[(sc.field_year == fy) & (sc.method == "M6v2_smoothed") & (sc.g_mode == "multinomial_logistic") & (sc.level == "unit") & (sc.outcome == "ndvi") & (sc.query_atom_lbsN == a)]
            rows.append({"field_year": fy, "atom_lbsN": a, "inferred_design_units_all": int((u.atom_lbsN == a).sum()), "units_kept_ge4px_with_outcome": int((kp.atom_lbsN == a).sum()),
                         "training_band_units": int((train.atom_lbsN == a).sum()), "pool_units_at_atom": int((pool.atom_lbsN == a).sum()), "pool_size_all_atoms": len(pool),
                         "supported_atom_ge10_fieldwide": bool(fw.get(a, 0) >= 10), "n_queries_at_atom": len(qa), "K_used": sorted(qa.K.unique().tolist()),
                         "complete_block": bool((qa.K == min(40, len(pool) - 1)).all()), "ess_median": float(qa.kernel_ess.median()), "ess_min": float(qa.kernel_ess.min()),
                         "ess_max": float(qa.kernel_ess.max()), "returned": int(qa.returned.sum()), "refused_ess_lt_2": int((~qa.returned.astype(bool)).sum()),
                         "identified_queries": int(qa.truth_identified.sum()), "coverage_identified_smoothed": float(pd.to_numeric(idn[idn.returned.astype(bool)].covered, errors="coerce").mean()) if len(idn) else None})
        prim = sc[(sc.field_year == fy) & (sc.method == "M6v2_smoothed") & (sc.g_mode == "multinomial_logistic") & (sc.level == "unit") & (sc.outcome == "ndvi") & sc.supported.fillna(False)]
        q.append(prim[["field_year", "unit_id", "query_atom_lbsN"]])
    C7 = pd.DataFrame(rows)
    Q = pd.concat(q); u2p = pd.read_csv(WP9 / "WP9_UNIT_TO_PATCH.csv")
    Q = Q.merge(u2p, on="unit_id", how="left").merge(units[["unit_id", "pass_id"]], on="unit_id", how="left")
    pc = Q.groupby("patch_id").size()
    q16 = {"n_primary_queries": int(len(Q)), "n_distinct_units": int(Q.unit_id.nunique()), "n_distinct_patches": int(Q.patch_id.nunique()),
           "share_queries_whose_patch_has_one_query_unit": float((Q.patch_id.map(pc) == 1).mean()),
           "share_distinct_patches_over_queries": float(Q.patch_id.nunique() / len(Q)), "patch_size_distribution_in_queries": pc.value_counts().sort_index().to_dict(),
           "n_distinct_pass_ids": int(Q.pass_id.nunique()), "by_field_year": Q.groupby("field_year").agg(n=("unit_id", "size"), patches=("patch_id", "nunique")).to_dict("index")}
    return C7, q16


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    R, A, M = recon()
    R.to_csv(OUT / "V3_DESIGN_RECON_FIELDYEARS.csv", index=False); A.to_csv(OUT / "V3_DESIGN_RECON_ATOMS.csv", index=False)
    json.dump(M, open(OUT / "V3_DESIGN_RECON_META.json", "w", encoding="utf-8"), indent=1, default=float)
    S, files = strata_layers(); S.to_csv(OUT / "V3_STRATA_LAYERS.csv", index=False); json.dump(files, open(OUT / "V3_RAW_FILE_LISTING.json", "w"), indent=1)
    C7, q16 = c7_and_q16(); C7.to_csv(OUT / "V3_C7_ACCOUNTING.csv", index=False); json.dump(q16, open(OUT / "V3_Q16.json", "w"), indent=1, default=float)
    with pd.option_context("display.width", 300, "display.max_columns", 40, "display.max_colwidth", 40):
        print(R.drop(columns=["dose_file", "atoms_native"]).round(3).to_string(index=False)); print(A.round(3).to_string(index=False))
        print(S.to_string(index=False)); print(C7.round(3).to_string(index=False)); print(json.dumps(q16, indent=1, default=float))


if __name__ == "__main__":
    main()

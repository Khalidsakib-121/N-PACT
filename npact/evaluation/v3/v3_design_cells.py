"""v3 design-cell reconstruction, finer interior rule and power sketch (rules FROZEN in
v3/runs/V3_FROZEN_RULES_cells_covariates.md, sections A-C, written before this script ran). OUTCOME-BLIND: dose and
geometry only, all 9 OFPEDATA dose field-years. Outputs: v3/runs/design_cells/ (summary, per-atom, per-cell tables and a
cell-id raster per field-year for the covariate step).
"""
from __future__ import annotations

import collections
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import v3_design_recon as R  # noqa: E402

U = R.U
OUT = HERE / "runs" / "design_cells"
RULES = HERE / "runs" / "V3_FROZEN_RULES_cells_covariates.md"
PHASES = (0.0, 0.2, 0.4, 0.6, 0.8)
B = 5000


def label_raster(cfg):
    """Identical to wp9_units.build: vote raster, >= 60 % share, one-pass 3x3 majority fill."""
    from scipy import ndimage as ndi
    import rasterio.features, rasterio.transform
    recs, _ = U.load(str(R.RAW / cfg["f"]), cfg)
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
    pad = np.pad(lab, 1, constant_values=-9); cnt = np.zeros((nA, H, W), int)
    for dr in (-1, 0, 1):
        for dc in (-1, 0, 1):
            if dr or dc:
                nbv = pad[1 + dr:1 + dr + H, 1 + dc:1 + dc + W]
                for k in range(nA):
                    cnt[k] += nbv == k
    fill = ((lab == -1) | (lab == -2)) & (cnt.max(0) >= 5); lab[fill] = cnt.argmax(0)[fill]
    foot = ndi.binary_closing(covered, structure=np.ones((3, 3)), iterations=1) | covered
    dist = ndi.distance_transform_edt(foot) * RES
    return dict(lab=lab, covered=covered, dist=dist, x0=x0, y1=y1, H=H, W=W, base=base, nA=nA)


def lattice(Rr, theta, L, Wc, a, c):
    H, W, RES = Rr["H"], Rr["W"], U.RES
    rr, cc = np.mgrid[0:H, 0:W]; px = Rr["x0"] + (cc + 0.5) * RES; py = Rr["y1"] - (rr + 0.5) * RES
    ux, uy = math.sin(math.radians(theta)), math.cos(math.radians(theta))
    along = px * ux + py * uy; across = -px * uy + py * ux
    ia = np.floor((along - along.min() - a * L) / L).astype(int); ic = np.floor((across - across.min() - c * Wc) / Wc).astype(int)
    ia -= ia.min(); ic -= ic.min(); ncol = ic.max() + 1
    return ia * ncol + ic, ia, ic, ncol, px, py, along, across


def cell_stats(Rr, cid):
    lab, cov = Rr["lab"], Rr["covered"]; nA = Rr["nA"]; n = cid.max() + 1; f = cid.ravel()
    npx = np.bincount(f, minlength=n); ncov = np.bincount(f, weights=cov.ravel(), minlength=n)
    cnt = np.stack([np.bincount(f, weights=(lab.ravel() == k), minlength=n) for k in range(nA)])
    nlab = cnt.sum(0); maj = cnt.argmax(0); pur = np.where(nlab > 0, cnt.max(0) / np.maximum(nlab, 1), 0)
    return npx, ncov, cnt, nlab, maj, pur


def join(labels, pairs, rng, B=B):
    if len(pairs) == 0 or len(labels) < 3:
        return {"n": int(len(labels)), "n_pairs": int(len(pairs))}
    obs = int((labels[pairs[:, 0]] == labels[pairs[:, 1]]).sum())
    null = np.empty(B)
    for b in range(B):
        P = rng.permutation(labels); null[b] = (P[pairs[:, 0]] == P[pairs[:, 1]]).sum()
    z = (obs - null.mean()) / max(null.std(), 1e-9)
    return {"n": int(len(labels)), "n_pairs": int(len(pairs)), "same": obs, "null_mean": float(null.mean()), "z": float(z),
            "p_two_sided": float((1 + (np.abs(null - null.mean()) >= abs(obs - null.mean())).sum()) / (B + 1))}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rules_sha = hashlib.sha256(RULES.read_bytes()).hexdigest()
    rng = np.random.default_rng(20261111)
    summ, atoms_rows, cells_all = [], [], []
    for fy, cfg in R.FY.items():
        units, meta = U.build(fy, cfg, str(R.RAW))
        Rr = label_raster(cfg); theta, L, Wc = meta["pass_bearing_deg"], meta["L_cell_m"], meta["W_cell_m"]
        best = None
        for a in PHASES:
            for c in PHASES:
                cid, *_ = lattice(Rr, theta, L, Wc, a, c)
                npx, ncov, cnt, nlab, maj, pur = cell_stats(Rr, cid)
                cv = (ncov / np.maximum(npx, 1) >= 0.5) & (nlab > 0)
                score = float(pur[cv].mean()) if cv.any() else 0.0
                if best is None or score > best[0]:
                    best = (score, a, c)
        _, a, c = best
        cid, ia, ic, ncol, px, py, along, across = lattice(Rr, theta, L, Wc, a, c)
        npx, ncov, cnt, nlab, maj, pur = cell_stats(Rr, cid); n = len(npx); f = cid.ravel()
        cx = np.bincount(f, weights=px.ravel(), minlength=n) / np.maximum(npx, 1); cy = np.bincount(f, weights=py.ravel(), minlength=n) / np.maximum(npx, 1)
        # centroid pixel lookup and edge distance at centroid
        cr = np.clip(((Rr["y1"] - cy) // U.RES).astype(int), 0, Rr["H"] - 1); cc_ = np.clip(((cx - Rr["x0"]) // U.RES).astype(int), 0, Rr["W"] - 1)
        cdist = Rr["dist"][cr, cc_]; clab = Rr["lab"][cr, cc_]
        valid = (ncov / np.maximum(npx, 1) >= 0.5) & (cdist >= 30.0) & (pur >= 0.6) & (nlab > 0)
        # F1: interior pixels (all 8 neighbours same label and same cell) that carry the cell's atom
        lab = Rr["lab"]; H, W = lab.shape
        inter = (lab >= 0)
        pl = np.pad(lab, 1, constant_values=-9); pc = np.pad(cid, 1, constant_values=-1)
        for dr in (-1, 0, 1):
            for dc in (-1, 0, 1):
                if dr or dc:
                    inter &= (pl[1 + dr:1 + dr + H, 1 + dc:1 + dc + W] == lab) & (pc[1 + dr:1 + dr + H, 1 + dc:1 + dc + W] == cid)
        own = inter & (lab == maj[cid])
        n_int = np.bincount(f, weights=own.ravel(), minlength=n)
        keepF1 = valid & (n_int >= 2); keepF2 = valid & (clab == maj)
        # units per cell
        ux, uy = math.sin(math.radians(theta)), math.cos(math.radians(theta))
        upc = collections.Counter()
        for u in units:
            ucx, ucy = u["centroid_x"], u["centroid_y"]
            rr_ = int(np.clip((Rr["y1"] - ucy) // U.RES, 0, H - 1)); cc2 = int(np.clip((ucx - Rr["x0"]) // U.RES, 0, W - 1)); upc[int(cid[rr_, cc2])] += 1
        units_per_cell = np.array([upc.get(i, 0) for i in range(n)])
        # adjacency on the lattice (rook / queen) among a given cell subset
        iac, icc = np.arange(n) // ncol, np.arange(n) % ncol

        def pairs(sel, queen):
            idx = np.flatnonzero(sel); pos = {(int(iac[i]), int(icc[i])): j for j, i in enumerate(idx)}
            nb = [(1, 0), (0, 1)] + ([(1, 1), (1, -1)] if queen else [])
            out = [(j, pos[(int(iac[i]) + d0, int(icc[i]) + d1)]) for j, i in enumerate(idx) for d0, d1 in nb if (int(iac[i]) + d0, int(icc[i]) + d1) in pos]
            return idx, np.array(out, int).reshape(-1, 2)
        tests = {}
        for setname, sel in (("valid", valid), ("keptF1", keepF1)):
            for adjn in ("rook", "queen"):
                idx, pp = pairs(sel, adjn == "queen"); labs = maj[idx]
                tests[f"{setname}_{adjn}_all"] = join(labs, pp, rng)
                nb_sel = sel & (maj != Rr["base"]); idx2, pp2 = pairs(nb_sel, adjn == "queen")
                tests[f"{setname}_{adjn}_nonbase"] = join(maj[idx2], pp2, rng)
        NF1 = int(keepF1.sum()); cntF1 = collections.Counter(maj[keepF1].tolist()); cntV = collections.Counter(maj[valid].tolist()); cntF2 = collections.Counter(maj[keepF2].tolist())
        pis = [cntF1[k] / NF1 for k in range(Rr["nA"]) if NF1 and cntF1.get(k, 0) > 0]
        pmin = min(pis) if pis else None
        for k, a_ in enumerate(cfg["atoms"]):
            atoms_rows.append({"field_year": fy, "reserved": fy in R.RESERVED, "atom_native": a_, "atom_lbsN": round(a_ * cfg["k"], 1), "is_base": k == Rr["base"],
                               "cells_valid": cntV.get(k, 0), "cells_keptF1": cntF1.get(k, 0), "cells_keptF2": cntF2.get(k, 0),
                               "pi_F1": cntF1.get(k, 0) / NF1 if NF1 else None,
                               "units_in_keptF1_cells_median": float(np.median(units_per_cell[keepF1 & (maj == k)])) if (keepF1 & (maj == k)).any() else None})
        power = {}
        for eps in (0.1, 0.2):
            need = (1 / (pmin * eps) - 1) if pmin else None
            power[f"eps{eps}"] = {"n_needed_cells": need, "n_available_F1": NF1, "feasible": bool(need is not None and NF1 >= need),
                                  "atoms_with_n_r_ge_1_over_eps_minus_1": int(sum(1 for k in range(Rr["nA"]) if cntF1.get(k, 0) >= 1 / eps - 1))}
        summ.append({"field_year": fy, "reserved": fy in R.RESERVED, "L_cell_m": L, "W_cell_m": Wc, "pass_bearing_deg": theta, "phase_along": a, "phase_across": c,
                     "mean_purity_covered_cells": best[0], "n_lattice_cells_covered": int(((ncov / np.maximum(npx, 1)) >= 0.5).sum()), "n_cells_valid": int(valid.sum()),
                     "n_cells_keptF1": NF1, "n_cells_keptF2": int(keepF2.sum()), "n_atoms": Rr["nA"], "base_atom": cfg["atoms"][Rr["base"]],
                     "atoms_with_ge10_keptF1": sum(1 for v in cntF1.values() if v >= 10), "pi_min_F1": pmin,
                     "units_per_keptF1_cell_median": float(np.median(units_per_cell[keepF1])) if keepF1.any() else None,
                     **{f"join_{k}_z": v.get("z") for k, v in tests.items()}, **{f"join_{k}_p": v.get("p_two_sided") for k, v in tests.items()},
                     "power": power, "rules_sha256": rules_sha})
        for i in np.flatnonzero(valid):
            cells_all.append({"field_year": fy, "cell_id": f"{fy}_c{i:05d}", "ia": int(iac[i]), "ic": int(icc[i]), "centroid_x": round(float(cx[i]), 1), "centroid_y": round(float(cy[i]), 1),
                              "atom_index": int(maj[i]), "atom_native": cfg["atoms"][int(maj[i])], "is_base": int(maj[i]) == Rr["base"], "purity": round(float(pur[i]), 3),
                              "covered_frac": round(float(ncov[i] / max(npx[i], 1)), 3), "n_interior_own_px": int(n_int[i]), "keepF1": bool(keepF1[i]), "keepF2": bool(keepF2[i]),
                              "units_in_cell": int(units_per_cell[i]), "edge_dist_m": round(float(cdist[i]), 1)})
        np.savez_compressed(OUT / f"cellid_{fy}.npz", cid=cid.astype(np.int32), valid_ids=np.flatnonzero(valid), x0=Rr["x0"], y1=Rr["y1"], res=U.RES)
        json.dump(tests, open(OUT / f"join_{fy}.json", "w"), indent=1)
        print("done", fy, "valid", int(valid.sum()), "F1", NF1, "pmin", pmin, flush=True)
    S = pd.DataFrame(summ); A = pd.DataFrame(atoms_rows); C = pd.DataFrame(cells_all)
    S.to_csv(OUT / "V3_CELLS_SUMMARY.csv", index=False); A.to_csv(OUT / "V3_CELLS_ATOMS.csv", index=False); C.to_csv(OUT / "V3_CELLS.csv", index=False)
    with pd.option_context("display.width", 330, "display.max_columns", 60):
        cols = ["field_year", "reserved", "L_cell_m", "W_cell_m", "mean_purity_covered_cells", "n_cells_valid", "n_cells_keptF1", "n_cells_keptF2", "pi_min_F1", "units_per_keptF1_cell_median",
                "join_valid_queen_all_z", "join_valid_queen_all_p", "join_valid_queen_nonbase_z", "join_valid_queen_nonbase_p", "join_keptF1_queen_all_z", "join_keptF1_queen_nonbase_z", "join_keptF1_queen_nonbase_p"]
        print(S[cols].round(3).to_string(index=False)); print(A.round(3).to_string(index=False))
        print(S[["field_year", "power"]].to_string(index=False))


if __name__ == "__main__":
    main()

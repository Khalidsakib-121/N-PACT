r"""npact_skill_a.py  VERSION a   (N-PACT V7 synthetic benchmark, Amendment 1 A1.3; EVALUATION agent)

Predictive skill of the covariates (observed data only; no hidden truth), exactly as AMENDMENT_1 A1.3 states:
  measure   5-fold cross-validated R^2 of the observed cell yield, predicted from the eight covariates and the applied rate by
            the released learner's median model: v3_a12_symm.SymQM (order-symmetrised ensemble) with the 16 column orders
            v3_a12_symm.perms(9, 16, 'V4-perm') of [rate, 8 covariates] and the released v3_core settings (HGB quantile 0.1 /
            0.5 / 0.9, 300 trees, depth 4, learning rate 0.05, min 5 per leaf, monotone in rate). The prediction of a held-out
            cell is the q50 of SymQM.predict_grid(covariates, the field's distinct rates in ascending order) at the cell's
            own rate, i.e. after the released quantile sort and monotone envelope along the rate grid.
  folds     fold = floor(5 u), u = int.from_bytes(sha256(("AM1-cv|" + field + "|" + cell id).encode()).digest()[:8], "little") / 2^64.
            For each fold the model is fitted on the other folds' cells and predicts this fold's cells.
  R^2       1 - SSE / SST, SST around the mean of the field's observed yields; cells with a missing yield are left out
            (of fitting, prediction and SST). Missing covariate values are passed to the learner as they are (NaN).
Modes:
  list-real  assemble the real field-year tables (NO model, NO R^2) and write SKILL_REAL_FIELDS.json (names, cell counts,
             rate counts, sources). This file is logged before any R^2 is computed.
  real       recompute the tables, assert they equal the logged list (no field-year dropped), compute R^2 per field-year.
  synth      R^2 per synthetic field from an observed table (never the truth table: an audit hook refuses it).
  table      TABLE_SKILL.csv: real rows, synthetic field rows (information level and size from the design manifests), and
             mean / min / max per synthetic information level x size.
Real field-years (project folder --dev-root = PROJ_v2_dev/06_evaluation/v3, read-only):
  group R4SET9_export: the four development field-years in runs/a12/v4_real_export/TRAIN_POOL_DEV_R4SET9.csv (yield from
        TRAIN_POOL_DEV_YIELD.csv; all cells of the table) and henrys_2018 from H18_COV_R4SET9.csv restricted to the 112 cells of
        H18_REGION_112.csv (yield_bu_ac of runs/a12/henrys2018_prep/H18_OUT_112.csv, rows with missing == False). Rate =
        rate_std (rate / the field's standard rate).
  group v3_cell_table: henrys_2016, sec35middle_2016, sec1east_2019, assembled by the rule of v3_realdata.cell_table(fy, 'A3',
        'yield_bu_ac') (V3_CELLS keepF2 cells in the A3 design-stable core, COV_<fy>.csv + LS_<fy>.csv, OUT_<fy>.csv; rate
        = atom_lbsN x 1.12085 kg N/ha; cells with a yield). Covariate columns that the source tables do not hold are entirely
        missing (NaN), as cell_table does; they are named per field-year in the list.
  Rule membership (fixed before any R^2): a field-year is IN the A1.3 set iff its project table holds all eight R4SET9 columns
  (in_A1_3_rule = no covariate absent from the source). The v3_cell_table field-years each lack one or two of the eight columns,
  so they are OUTSIDE the A1.3 set; they are listed, computed (absent columns entirely missing) and reported SEPARATELY as
  context, never pooled with the A1.3 set.
Usage: python -I npact_skill_a.py list-real --dev-root <dir> --out <SKILL_REAL_FIELDS.json>
       python -I npact_skill_a.py real --dev-root <dir> --list <json> --out-dir <dir>
       python -I npact_skill_a.py synth --observed <csv> --label final|small --out-dir <dir> [--workers 1..6]
       python -I npact_skill_a.py table --out-dir <dir> --list <json> --manifest-final <json> --manifest-small <json> --out <TABLE_SKILL.csv>
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys  # noqa: E402

sys.dont_write_bytecode = True
_BLOCKED = ("evaluator_only", "potential_outcome", "potential_yield", "diagnostic_repeated", "api.docx") + \
           (() if (len(sys.argv) > 1 and sys.argv[1] == "table") else ("design_manifest",))


def _audit(event, args):
    if event != "open" or not args:
        return
    try:
        p = os.fsdecode(args[0]).lower().replace("/", "\\")
    except TypeError:
        return
    if any(b in p for b in _BLOCKED) or "\\npact_v7_synth\\oracle" in p:
        raise PermissionError("npact_skill: refused to open a truth / walled file: " + p)


sys.addaudithook(_audit)
import argparse  # noqa: E402
import csv  # noqa: E402
import hashlib  # noqa: E402
import importlib.util  # noqa: E402
import io  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

VERSION = "a"
RELEASED_DEFAULT = str(__import__("pathlib").Path(__file__).resolve().parents[2] / "evaluation" / "v3")   # [release] was an absolute path
PIN = {"v3_core.py": "4ef7c2b31679fc7a6e57461f535c0ebdd26b07669402c4f9d787cc87144f2653",   # [release 1.1.0] corrected module; archived original 8d22507c; its released copy npact/frozen/v3_core.py (08e6fe25) differs only in a redacted name
       "v3_a12_symm.py": "7a3b0834d9c3d6d97bfe4964ef8e9d37c50e1556ac9f9ec248b0097a79d775ac",
       "v3_a12_eo_skill.py": "568d748d2865dd46f3e4894360203e32decbc36e0b5ba4222d487b3f6552845c"}
P_ORDERS = 16
SYN_COV = ("terrain_elevation_m", "terrain_slope_deg", "terrain_northness", "terrain_eastness", "preapplication_sentinel2_ndvi_median",
           "preapplication_landsat_ndvi_median", "previous_fallow_peak_ndvi", "previous_crop_yield_t_ha")
R4COV = ("elev_m", "slope_deg", "northness", "eastness", "ndvi_pre_median", "ls_ndvi_pre_median", "prevseason_peak_ndvi", "prev_yield_median")
DEV = ("sec1west_2016", "sec35middle_2018", "sec1west_2019", "sec1east_2017")
V3CONF = ("henrys_2016", "sec35middle_2016", "sec1east_2019")
LB_TO_KG = 1.12085


def _sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def _atomic_write(path, text):
    tmp = Path(str(path) + ".tmp")
    with open(tmp, "w", encoding="utf-8", newline="") as fh:
        fh.write(text)
    os.replace(tmp, path)


def _read(p):
    with open(p, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def _num(v):
    v = (v or "").strip()
    return float("nan") if v == "" or v.lower() == "nan" else float(v)


def _out_ok(p):
    root = Path(__file__).resolve().parents[1]; p = Path(p).resolve()
    pass   # [release] the original restriction of outputs to the benchmark work folders is lifted
    return p


_REL = None


def released(rel_dir):
    global _REL
    if _REL is None:
        rel = Path(rel_dir).resolve()
        for f, h in PIN.items():
            got = _sha(rel / f); assert got == h, f"released {f} sha256 {got} != pinned {h}"
        assert importlib.util.find_spec("lightgbm") is None, "lightgbm importable: the released learner would switch backend"
        sys.path.insert(0, str(rel))
        import v3_core as K
        import v3_a12_symm as SY
        for m in (K, SY):
            assert Path(m.__file__).resolve().parent == rel, m.__file__
        reg, label = K._make_regressor(0.5, [1] + [0] * 8); assert label == "sklearn-HGB" and type(reg).__name__ == "HistGradientBoostingRegressor"
        plist = SY.perms(9, P_ORDERS, "V4-perm"); assert len(plist) == P_ORDERS and len({tuple(p) for p in plist}) == P_ORDERS
        _REL = (K, SY, plist)
    return _REL


def cv_r2(rel_dir, field, ids, rate, y, X):
    """A1.3 measure for one field. ids: cell ids; rate (n,), y (n,) (nan = missing yield), X (n, 8) (nan allowed)."""
    K, SY, plist = released(rel_dir); t0 = time.perf_counter()
    ok = np.isfinite(y); assert np.isfinite(rate[ok]).all() and X.shape[1] == 8
    ids = [c for c, o in zip(ids, ok) if o]; rate, y, X = rate[ok], y[ok], X[ok]; n = len(y)
    grid = np.unique(rate); A = np.searchsorted(grid, rate); assert (grid[A] == rate).all()
    fold = np.array([int(5 * (int.from_bytes(hashlib.sha256(("AM1-cv|" + field + "|" + c).encode()).digest()[:8], "little") / 2.0 ** 64)) for c in ids])
    assert fold.min() >= 0 and fold.max() <= 4
    pred = np.full(n, np.nan)
    for k in range(5):
        te = fold == k
        if not te.any():
            continue
        tr = ~te; M = SY.SymQM(np.c_[rate[tr], X[tr]], y[tr], plist)
        assert all(type(m).__name__ == "HistGradientBoostingRegressor" and int(m.n_iter_) == 300 for ms in M.fits for m in ms)
        Q = M.predict_grid(X[te], grid); pred[te] = Q[np.arange(int(te.sum())), A[te], 1]
    assert np.isfinite(pred).all()
    sse = float(((y - pred) ** 2).sum()); sst = float(((y - y.mean()) ** 2).sum())
    return {"field": field, "n_cells": n, "n_missing_yield": int((~ok).sum()), "n_rates": int(len(grid)), "r2": 1 - sse / sst, "sse": sse, "sst": sst,
            "fold_sizes": np.bincount(fold, minlength=5).tolist(), "cov_all_missing": [j for j in range(8) if not np.isfinite(X[:, j]).any()],
            "cov_missing_share": [round(float((~np.isfinite(X[:, j])).mean()), 4) for j in range(8)], "t_s": round(time.perf_counter() - t0, 1)}


# ------------------------------------------------------------------------------------------ real tables
def real_tables(dev_root):
    R = Path(dev_root) / "runs"; X4 = R / "a12" / "v4_real_export"; out = {}
    pool = _read(X4 / "TRAIN_POOL_DEV_R4SET9.csv"); py = {(r["field_year"], r["cell_id"]): r["yield_bu_ac"] for r in _read(X4 / "TRAIN_POOL_DEV_YIELD.csv")}
    assert len(pool) == len(py) == 369 and all((r["field_year"], r["cell_id"]) in py for r in pool)
    for fy in DEV:
        g = [r for r in pool if r["field_year"] == fy]
        out[fy] = {"group": "R4SET9_export", "ids": [r["cell_id"] for r in g], "rate": [_num(r["rate_std"]) for r in g],
                   "y": [_num(py[(fy, r["cell_id"])]) for r in g], "X": [[_num(r[c]) for c in R4COV] for r in g], "rate_column": "rate_std",
                   "yield_unit": "bu/ac", "cells_used": "all cells of the development pool table (v3_realdata.cell_table 'all', cells with a yield)",
                   "source": ["runs/a12/v4_real_export/TRAIN_POOL_DEV_R4SET9.csv", "runs/a12/v4_real_export/TRAIN_POOL_DEV_YIELD.csv"],
                   "cov_absent_in_source": [k for k in R4COV if k not in pool[0]]}
    assert sum(len(out[fy]["ids"]) for fy in DEV) == 369
    reg = [r["cell_id"] for r in _read(X4 / "H18_REGION_112.csv")]; cov = {r["cell_id"]: r for r in _read(X4 / "H18_COV_R4SET9.csv")}
    oy = {r["cell_id"]: r for r in _read(R / "a12" / "henrys2018_prep" / "H18_OUT_112.csv")}
    assert len(reg) == 112 and all(c in cov and c in oy for c in reg)
    out["henrys_2018"] = {"group": "R4SET9_export", "ids": reg, "rate": [_num(cov[c]["rate_std"]) for c in reg],
                          "y": [float("nan") if oy[c]["missing"].strip().lower() == "true" else _num(oy[c]["yield_bu_ac"]) for c in reg],
                          "X": [[_num(cov[c][k]) for k in R4COV] for c in reg], "rate_column": "rate_std", "yield_unit": "bu/ac",
                          "cells_used": "the 112-cell analysis region of the paper (H18_REGION_112.csv)",
                          "source": ["runs/a12/v4_real_export/H18_COV_R4SET9.csv", "runs/a12/v4_real_export/H18_REGION_112.csv",
                                     "runs/a12/henrys2018_prep/H18_OUT_112.csv"], "cov_absent_in_source": [k for k in R4COV if k not in cov[reg[0]]]}
    cells = _read(R / "design_cells" / "V3_CELLS.csv"); core = {r["cell_id"] for r in _read(R / "a2_checks" / "V3_ANALYSIS_REGION_A3.csv")
                                                              if r["in_design_stable_core"].strip().lower() == "true"}
    atoms = _read(R / "design_cells" / "V3_CELLS_ATOMS.csv")
    for fy in V3CONF:
        C = [r for r in cells if r["field_year"] == fy and r["keepF2"].strip().lower() == "true" and r["cell_id"] in core]
        cv = {r["cell_id"]: r for r in _read(R / "covariates" / f"COV_{fy}.csv")}; ls = {r["cell_id"]: r for r in _read(R / "covariates" / f"LS_{fy}.csv")}
        oc = {r["cell_id"]: r for r in _read(R / "outcomes" / f"OUT_{fy}.csv")}
        am = {float(r["atom_native"]): float(r["atom_lbsN"]) * LB_TO_KG for r in atoms if r["field_year"] == fy}
        have = set(next(iter(cv.values()))) | set(next(iter(ls.values())))
        ids, rate, y, X = [], [], [], []
        for r in C:
            c = r["cell_id"]; yv = _num(oc[c]["yield_bu_ac"]) if c in oc else float("nan")
            ids.append(c); rate.append(am[float(r["atom_native"])]); y.append(yv)
            X.append([_num({**ls.get(c, {}), **cv.get(c, {})}.get(k, "")) for k in R4COV])
        out[fy] = {"group": "v3_cell_table", "ids": ids, "rate": rate, "y": y, "X": X, "rate_column": "rate_kg_ha (atom_lbsN x 1.12085)", "yield_unit": "bu/ac",
                   "cells_used": "v3_realdata.cell_table(fy, 'A3', 'yield_bu_ac'): keepF2 cells in the A3 design-stable core (the v3 real-data analysis region)",
                   "source": ["runs/design_cells/V3_CELLS.csv", "runs/a2_checks/V3_ANALYSIS_REGION_A3.csv", f"runs/covariates/COV_{fy}.csv",
                              f"runs/covariates/LS_{fy}.csv", f"runs/outcomes/OUT_{fy}.csv", "runs/design_cells/V3_CELLS_ATOMS.csv"],
                   "cov_absent_in_source": [k for k in R4COV if k not in have]}
    return out


def real_summary(T):
    S = {}
    for fy, t in T.items():
        y = np.array(t["y"], float); ok = np.isfinite(y); X = np.array(t["X"], float)
        S[fy] = {"group": t["group"], "in_A1_3_rule": not t["cov_absent_in_source"], "n_cells_in_table": len(y), "n_cells_with_yield": int(ok.sum()), "n_rates": int(len(np.unique(np.array(t["rate"])[ok]))),
                 "rate_column": t["rate_column"], "yield_unit": t["yield_unit"], "cells_used": t["cells_used"], "source": t["source"],
                 "covariates_absent_in_source": t["cov_absent_in_source"],
                 "covariates_all_missing_in_used_cells": [R4COV[j] for j in range(8) if not np.isfinite(X[ok][:, j]).any()]}
    return S


def mode_list_real(a):
    S = real_summary(real_tables(a.dev_root)); R = Path(a.dev_root) / "runs"
    doc = {"purpose": "Amendment 1 A1.3: the real field-years entering the predictive-skill measure. Written BEFORE any R^2 was computed (names, cell and rate counts, sources only).",
           "covariates_R4SET9": list(R4COV), "field_years": S,
           "not_listed": {"millview_2019": "covariate table exists (runs/covariates/COV_millview_2019.csv) but the project holds no cell yield table (no runs/outcomes/OUT_millview_2019.csv)"},
           "reading": "Two groups. R4SET9_export: the project's own R4SET9 tables hold all eight columns; these field-years form the A1.3 set (in_A1_3_rule = true). "
                      "v3_cell_table: no R4SET9 export exists; the table is assembled by the released v3_realdata.cell_table rule, and one or two of the eight "
                      "covariates are absent from the project's source tables (named per field-year), so these field-years are OUTSIDE the A1.3 rule "
                      "(in_A1_3_rule = false); they are computed with the absent columns entirely missing and reported separately as context, never pooled.",
           "dev_root": str(Path(a.dev_root).resolve()), "script_sha256": _sha(__file__),
           "source_sha256": {p: _sha(R / p) for p in ("a12/v4_real_export/TRAIN_POOL_DEV_R4SET9.csv", "a12/v4_real_export/TRAIN_POOL_DEV_YIELD.csv",
                                                      "a12/v4_real_export/H18_COV_R4SET9.csv", "a12/v4_real_export/H18_REGION_112.csv",
                                                      "a12/henrys2018_prep/H18_OUT_112.csv", "design_cells/V3_CELLS.csv", "a2_checks/V3_ANALYSIS_REGION_A3.csv")}}
    _atomic_write(_out_ok(a.out), json.dumps(doc, indent=1))
    for fy, s in S.items():
        print(fy, s["group"], "cells", s["n_cells_in_table"], "with yield", s["n_cells_with_yield"], "rates", s["n_rates"], "absent", s["covariates_absent_in_source"],
              "all-missing", s["covariates_all_missing_in_used_cells"])
    print("SKILL_REAL_FIELDS", _sha(a.out))


def mode_real(a):
    T = real_tables(a.dev_root); S = real_summary(T); L = json.loads(Path(a.list).read_text(encoding="utf-8"))["field_years"]
    assert json.loads(json.dumps(S)) == L, "the real tables differ from the logged list"
    od = _out_ok(a.out_dir); od.mkdir(parents=True, exist_ok=True); rows = []
    for fy, t in T.items():
        try:
            r = cv_r2(a.released, fy, t["ids"], np.array(t["rate"], float), np.array(t["y"], float), np.array(t["X"], float)); err = ""
        except Exception as ex:                                              # a field-year is never dropped silently
            r = {"n_cells": S[fy]["n_cells_with_yield"], "n_rates": S[fy]["n_rates"], "r2": float("nan"), "sse": float("nan"), "sst": float("nan"), "t_s": 0}
            err = f"{type(ex).__name__}: {ex}"
        rows.append([fy, t["group"], r["n_cells"], r["n_rates"], repr(r["r2"]), repr(r["sse"]), repr(r["sst"]), t["yield_unit"],
                     ";".join(S[fy]["covariates_all_missing_in_used_cells"]), err])
        print(fy, t["group"], "n", r["n_cells"], "rates", r["n_rates"], "R2", round(r["r2"], 4), "t", r["t_s"], err, flush=True)
    buf = io.StringIO(); w = csv.writer(buf, lineterminator="\n")
    w.writerow(["field_year", "group", "n_cells", "n_rates", "r2", "sse", "sst", "yield_unit", "covariates_all_missing", "error"]); w.writerows(rows)
    _atomic_write(od / "SKILL_REAL.csv", buf.getvalue()); print("SKILL_REAL.csv", _sha(od / "SKILL_REAL.csv"))


def _synth_field(task):
    rel_dir, label, fy, g, pp, prov = task
    r = cv_r2(rel_dir, fy, g["ids"], np.array(g["rate"], float), np.array(g["y"], float), np.array(g["X"], float))
    _atomic_write(pp, json.dumps({"prov": prov, "res": r}, indent=1))
    return fy, r


def mode_synth(a):
    assert 1 <= a.workers <= 6 and a.label in ("final", "small")
    od = _out_ok(a.out_dir); parts = od / f"skill_parts_{a.label}"; parts.mkdir(parents=True, exist_ok=True); t0 = time.time()
    released(a.released); data = {}
    with open(a.observed, newline="", encoding="utf-8") as fh:
        rd = csv.DictReader(fh); assert not [h for h in rd.fieldnames if "potential" in h.lower() or "latent" in h.lower()]
        for r in rd:
            g = data.setdefault(r["field_year"], {"ids": [], "rate": [], "y": [], "X": []})
            g["ids"].append(r["design_cell_id"]); g["rate"].append(float(r["assigned_n_kg_ha"])); g["y"].append(_num(r["observed_yield_t_ha"]))
            g["X"].append([_num(r[c]) for c in SYN_COV])
    prov = {"script_sha256": _sha(__file__), "observed_sha256": _sha(a.observed), "released_sha256": PIN}; res = {}; tasks = []
    for fy, g in data.items():
        pp = parts / f"SK_{fy}.json"
        if pp.is_file():
            try:
                j = json.loads(pp.read_text(encoding="utf-8"))
                if j.get("prov") == prov:
                    res[fy] = j["res"]; continue
            except ValueError:
                pass
        tasks.append((a.released, a.label, fy, g, str(pp), prov))
    tasks.sort(key=lambda t: -len(t[3]["ids"]))
    print(f"{a.label}: fields {len(data)} (parts reused {len(res)}, to run {len(tasks)}); workers {a.workers}", flush=True)
    if a.workers <= 1 or len(tasks) <= 1:
        it = map(_synth_field, tasks); pool = None
    else:
        import multiprocessing as mp
        pool = mp.get_context("spawn").Pool(min(a.workers, len(tasks))); it = pool.imap_unordered(_synth_field, tasks, chunksize=1)
    for k, (fy, r) in enumerate(it, 1):
        res[fy] = r; print(f"{k}/{len(tasks)} {fy} n {r['n_cells']} rates {r['n_rates']} R2 {r['r2']:.4f} t {r['t_s']}s", flush=True)
    if pool is not None:
        pool.close(); pool.join()
    buf = io.StringIO(); w = csv.writer(buf, lineterminator="\n"); w.writerow(["dataset", "field_year", "n_cells", "n_rates", "r2", "sse", "sst"])
    w.writerows([[a.label, fy, res[fy]["n_cells"], res[fy]["n_rates"], repr(res[fy]["r2"]), repr(res[fy]["sse"]), repr(res[fy]["sst"])] for fy in data])
    fp = od / f"SKILL_SYNTH_{a.label}.csv"; _atomic_write(fp, buf.getvalue())
    print(f"DONE {a.label} fields {len(data)} wall {time.time() - t0:.1f}s; sum of field times {sum(res[fy]['t_s'] for fy in data):.0f}s"); print(fp.name, _sha(fp))


def mode_table(a):
    od = Path(a.out_dir); rows = []; syn = []
    L = json.loads(Path(a.list).read_text(encoding="utf-8"))["field_years"]
    for r in _read(od / "SKILL_REAL.csv"):
        rows.append({"kind": "real_field_year" if L[r["field_year"]]["in_A1_3_rule"] else "real_field_year_outside_A1_3_rule", "dataset": r["group"], "name": r["field_year"], "n_cells": int(r["n_cells"]), "n_rates": int(r["n_rates"]),
                     "r2": float(r["r2"]), "note": ("all-missing covariates: " + r["covariates_all_missing"] if r["covariates_all_missing"] else "") + (" ERROR " + r["error"] if r["error"] else "")})
    for label, mp_ in (("final", a.manifest_final), ("small", a.manifest_small)):
        man = {m["field_year"]: m for m in json.loads(Path(mp_).read_text(encoding="utf-8"))["primary"]}
        for r in _read(od / f"SKILL_SYNTH_{label}.csv"):
            resp, lev = man[r["field_year"]]["scenario_label"].rsplit("_", 1); n = int(man[r["field_year"]]["n"]); assert n == int(r["n_cells"])
            syn.append({"kind": "synthetic_field", "dataset": label, "name": r["field_year"], "response_scenario": resp, "information_level": lev, "size": n,
                        "n_cells": n, "n_rates": int(r["n_rates"]), "r2": float(r["r2"])})
    for lev in ("high", "low"):
        for n in (100, 150, 300, 600, 1200):
            v = [s["r2"] for s in syn if s["information_level"] == lev and s["size"] == n]; assert len(v) == 18, (lev, n, len(v))
            rows.append({"kind": "synthetic_summary", "dataset": "small" if n < 300 else "final", "name": f"{lev}_n{n}", "information_level": lev, "size": n,
                         "fields": len(v), "r2_mean": sum(v) / len(v), "r2_min": min(v), "r2_max": max(v)})
    for lev in ("high", "low"):
        v = [s["r2"] for s in syn if s["information_level"] == lev]
        rows.append({"kind": "synthetic_summary", "dataset": "final+small", "name": f"{lev}_all_sizes", "information_level": lev, "size": "all",
                     "fields": len(v), "r2_mean": sum(v) / len(v), "r2_min": min(v), "r2_max": max(v)})
    rows += syn
    cols = ["kind", "dataset", "name", "response_scenario", "information_level", "size", "fields", "n_cells", "n_rates", "r2", "r2_mean", "r2_min", "r2_max", "note"]
    buf = io.StringIO(); w = csv.writer(buf, lineterminator="\n"); w.writerow(cols)
    w.writerows([[(round(r[c], 6) if isinstance(r.get(c), float) else r.get(c, "")) for c in cols] for r in rows])
    out = _out_ok(a.out); _atomic_write(out, buf.getvalue())
    assert len(L) == sum(1 for r in rows if r["kind"].startswith("real_field_year")), "a listed real field-year is missing from the table"
    print("\n".join(buf.getvalue().split("\n")[:1 + sum(1 for r in rows if r["kind"] != "synthetic_field")])); print(f"(+ {len(syn)} synthetic field rows)"); print(out.name, _sha(out))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=("list-real", "real", "synth", "table"))
    ap.add_argument("--dev-root"); ap.add_argument("--list"); ap.add_argument("--out"); ap.add_argument("--out-dir"); ap.add_argument("--observed")
    ap.add_argument("--label"); ap.add_argument("--workers", type=int, default=1); ap.add_argument("--manifest-final"); ap.add_argument("--manifest-small")
    ap.add_argument("--released", default=RELEASED_DEFAULT); a_ = ap.parse_args()
    {"list-real": mode_list_real, "real": mode_real, "synth": mode_synth, "table": mode_table}[a_.mode](a_)
# [N-PACT code release] edited only where marked [release]: absolute paths replaced by repository-relative ones.

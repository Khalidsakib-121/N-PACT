r"""npact_runner_a.py  VERSION a   (N-PACT V7 synthetic validation; EVALUATION agent)

Thin adapter: applies the RELEASED, UNCHANGED N-PACT code (older code names PROJ v3 / CertiN / "V3-CRC") to an OBSERVED
on-farm nitrogen trial table and writes the decisions in the format of protocol/INTERFACE_v1.md. No tuning, no method change.

What this process reads:  (1) the observed CSV given by --observed, (2) the allow-list JSON given by --allowlist,
(3) the released modules (sha256-pinned below, imported from --released via sys.path; never copied or edited),
(4) its own part files under --out. It never globs an input folder, and an audit hook refuses every open() of a truth /
scenario-label / walled file (names in _BLOCKED), so the hidden potential yields cannot be opened by this process.

Released one-field pipeline (controlled-study path, simulation settings), mirrored call by call:
  install   v3_a12_runner._install(16): v3_analysis.fit = sym_fit (v3_a12_symm.SymQM, 16 fixed column orders of
            [rate, covariates], seed tag 'V4-perm'), v3_core.eval_folds = hash_folds; _CTX['ids'] / _CTX['key'] set per
            field exactly as v3_a12_runner.world_and_field does (l.103).
  split     v3_a12_split.hash_split(key, cell_ids, 0.3) with key = the field_year string and cell_ids = the design_cell_id
            strings (the released real-data call, v3_a12_h18.py l.58: hash_split("henrys_2018", R.cell_id.tolist(), 0.3)).
            TRAIN iff u('V4-split', key, id) < 0.3. The dataset's own `split` column is NOT used (differences are counted).
  field     v3_analysis.FieldData: X = the 8 covariates in COVARS order (released R4SET9 order), rates = RATES, A = rate
            index, Y = observed yield, pi = 0.2 everywhere (D2, five equal-count rates), train = hash split, base = 4,
            group = crc_strata = None (one stratum), no cand_mask, no law_weight, xy = None; cost / price constants as in
            v3_sim_driver.build_field (they do not enter the primary rule).
  analysis  v3_analysis.analyse(F, v3_sim_driver.B_N (= 0.0), comparators=<capture hook returning no policy>,
            want_cov=False, want_frontier=False)  (the call of v3_a12_runner.analyse_world l.112).
  extract   PRIMARY policy "V3-CRC": tau, d, s from art['per_eps'][eps]; lambda-hat = the row's lambda_hat (full
            calibration set, the deployed map); on = art['per_eps'][eps]['deployed']['V3-CRC'][1].
  checks    for EVERY field the same v3_core functions are also called directly, in the released order and with the
            released arguments (delta, eval_folds, pi_atoms, candidate_atoms, prescribe, crc_fixedcount), on the Q of the
            same fit, and tau / d / s / lambda / on are asserted identical to what analyse returned.
            If tau / d / s differ between eps = 0.10 and 0.20 (candidate restriction) the run STOPS with exit code 3.
            The learner backend is asserted: lightgbm NOT importable, v3_core._make_regressor label 'sklearn-HGB', every
            fitted regressor a HistGradientBoostingRegressor with 300 iterations, 16 orders = v3_a12_symm.perms(9, 16, 'V4-perm').

Outputs in --out: parts/DEC_<field>.csv + parts/FLD_<field>.json (one pair per field, written when the field is done; a
re-run reuses a pair only if it was written by the same runner sha and the same observed-file sha), then DECISIONS.csv,
FIELDS.csv (INTERFACE_v1 columns + split_method) and RUN_META.json (provenance, timing, per-field diagnostics).

Usage:  python -I npact_runner_a.py --observed <PRIMARY_observed_trials.csv> --allowlist <FEATURE_ALLOWLIST.json>
                                    --out <dir> [--fields FY001,FY002] [--workers 1..6] [--refit-check]
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"                       # as the released runners (v3_a12_runner.py l.26-27)
import sys  # noqa: E402

sys.dont_write_bytecode = True                 # the released folder is READ-ONLY: no __pycache__ may appear there
_BLOCKED = ("evaluator_only", "potential_outcome", "potential_yield", "design_manifest", "diagnostic_repeated", "api.docx")


def _audit(event, args):
    if event != "open" or not args:
        return
    try:
        p = os.fsdecode(args[0]).lower().replace("/", "\\")
    except TypeError:
        return
    if any(b in p for b in _BLOCKED) or "\\synthetic\\oracle" in p:   # [release] oracle folder of this repository
        raise PermissionError("npact_runner: refused to open a truth / scenario-label / walled file: " + p)


sys.addaudithook(_audit)                       # installed at import: also active in every spawned worker

import argparse  # noqa: E402
import csv  # noqa: E402
import hashlib  # noqa: E402
import importlib.util  # noqa: E402
import json  # noqa: E402
import math  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

VERSION = "a"
RATES = (20.4, 40.0, 60.0, 80.0, 97.3)
BASE = 4
TRAIN_FRAC = 0.3
P_ORDERS = 16
PI = 0.2
# released covariate order R4SET9 (v3_a12_symm.R4COV): elev, slope, northness, eastness, S2 NDVI, Landsat NDVI,
# previous-season peak NDVI, previous yield
COVARS = ("terrain_elevation_m", "terrain_slope_deg", "terrain_northness", "terrain_eastness",
          "preapplication_sentinel2_ndvi_median", "preapplication_landsat_ndvi_median",
          "previous_fallow_peak_ndvi", "previous_crop_yield_t_ha")
SPLIT_METHOD = "v3_a12_split.hash_split(key=field_year;ids=design_cell_id;train_frac=0.3)"
RELEASED_DEFAULT = str(__import__("pathlib").Path(__file__).resolve().parents[2] / "evaluation" / "v3")   # [release] was an absolute path
PIN = {   # the six modules of the brief (full sha256, computed 2026-11-21 from the released repo)
    "v3_core.py": "4ef7c2b31679fc7a6e57461f535c0ebdd26b07669402c4f9d787cc87144f2653",   # [release 1.1.0] corrected module; archived original 8d22507c; its released copy npact/frozen/v3_core.py (08e6fe25) differs only in a redacted name
    "v3_analysis.py": "71cb093e3b6a31ae2091acadb2b349eda3112da9f161ae9601733913c4ae489d",
    "v3_sim_driver.py": "3e381916de4a67d6fddde8e929a856ebc92dd5b1440d2a5d30731583a3f34c2f",
    "v3_a12_split.py": "b8dfa2efb2c005ed6cc2a3e6b2e3b2ab54366c31c0369baf76b13ac46b9f6835",
    "v3_a12_runner.py": "c38dec609fc4fbffc89737034b070cc257a7285d88b771609bdc3b98f5556664",
    "v3_a12_symm.py": "7a3b0834d9c3d6d97bfe4964ef8e9d37c50e1556ac9f9ec248b0097a79d775ac",
}
PIN_TRANSITIVE = {   # imported by the six at module import (v3_a12_symm -> v3_a12_eo_skill; v3_sim_driver -> v3_comparators)
    "v3_a12_eo_skill.py": "568d748d2865dd46f3e4894360203e32decbc36e0b5ba4222d487b3f6552845c",
    "v3_comparators.py": "641760dfc513675cfc82efba304eb453536e5e3453a3ba9a4cb9ae0017fc4706",
}
DEC_COLS = ["field_year", "design_cell_id", "split", "a_index", "d_index", "tau", "margin", "lam_e10", "lam_e20",
            "presc_e10", "presc_e20", "split_method"]
FLD_COLS = ["field_year", "n", "n_train", "n_cal", "delta", "backend", "n_orders", "lam_e10", "lam_e20",
            "n_recommended_cal", "split_method"]
EPS_TAG = {0.10: "e10", 0.20: "e20"}


class StopRun(Exception):
    pass


def _sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def _f(x):
    """exact text of a float (shortest round-trip repr); 'inf' / '-inf' for the infinities."""
    return repr(float(x))


def _atomic_write(path, text):
    tmp = Path(str(path) + ".tmp")
    with open(tmp, "w", encoding="utf-8", newline="") as fh:
        fh.write(text)
    os.replace(tmp, path)


def peak_mem_mb():
    """peak working set of this process (Windows psapi), MB; nan if unavailable."""
    try:
        import ctypes
        from ctypes import wintypes

        class PMC(ctypes.Structure):
            _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD), ("PeakWorkingSetSize", ctypes.c_size_t),
                        ("WorkingSetSize", ctypes.c_size_t), ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
                        ("QuotaPagedPoolUsage", ctypes.c_size_t), ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
                        ("QuotaNonPagedPoolUsage", ctypes.c_size_t), ("PagefileUsage", ctypes.c_size_t),
                        ("PeakPagefileUsage", ctypes.c_size_t)]
        k32 = ctypes.WinDLL("kernel32"); psapi = ctypes.WinDLL("psapi")
        k32.GetCurrentProcess.restype = wintypes.HANDLE
        psapi.GetProcessMemoryInfo.argtypes = [wintypes.HANDLE, ctypes.POINTER(PMC), wintypes.DWORD]
        pmc = PMC(); pmc.cb = ctypes.sizeof(PMC)
        ok = psapi.GetProcessMemoryInfo(k32.GetCurrentProcess(), ctypes.byref(pmc), pmc.cb)
        return round(pmc.PeakWorkingSetSize / 2 ** 20, 1) if ok else float("nan")
    except Exception:
        return float("nan")


def priority_and_affinity():
    """(priority class, process affinity mask) read back from Windows (0x40 = IDLE_PRIORITY_CLASS); None if unavailable."""
    try:
        import ctypes
        from ctypes import wintypes
        k32 = ctypes.WinDLL("kernel32"); k32.GetCurrentProcess.restype = wintypes.HANDLE
        k32.GetPriorityClass.argtypes = [wintypes.HANDLE]; k32.GetPriorityClass.restype = wintypes.DWORD
        h = k32.GetCurrentProcess(); pm = ctypes.c_size_t(); sm = ctypes.c_size_t()
        k32.GetProcessAffinityMask.argtypes = [wintypes.HANDLE, ctypes.POINTER(ctypes.c_size_t), ctypes.POINTER(ctypes.c_size_t)]
        k32.GetProcessAffinityMask(h, ctypes.byref(pm), ctypes.byref(sm))
        return hex(k32.GetPriorityClass(h)), hex(pm.value)
    except Exception:
        return None, None


# ------------------------------------------------------------------------------------------ released code (pinned)
_REL = None


def released(rel_dir):
    """sha-assert the released modules, import them from rel_dir, assert the backend, install the R4 wrappers (once)."""
    global _REL
    if _REL is not None:
        return _REL
    rel = Path(rel_dir).resolve(); pins = {**PIN, **PIN_TRANSITIVE}
    for f, h in pins.items():
        got = _sha(rel / f)
        if got != h:
            raise StopRun(f"released module {f}: sha256 {got} != pinned {h}")
    if importlib.util.find_spec("lightgbm") is not None:
        raise StopRun("lightgbm is importable: the released learner would silently switch backend")
    sys.path.insert(0, str(rel))
    import v3_core as K
    import v3_analysis as VA
    import v3_a12_split as SPL
    import v3_a12_symm as SY
    import v3_a12_runner as RN
    import v3_sim_driver as SD
    for m in (K, VA, SPL, SY, RN, SD):
        assert Path(m.__file__).resolve().parent == rel, m.__file__
    repo = rel.parents[0]; loaded = []   # [release] was rel.parents[1]: in this repository the runner itself lives under npact/
    for m in list(sys.modules.values()):
        fp = getattr(m, "__file__", None)
        if fp and repo in Path(fp).resolve().parents:
            assert Path(fp).resolve().parent == rel and Path(fp).name in pins, f"unpinned released module loaded: {fp}"
            loaded.append(Path(fp).name)
    assert sorted(loaded) == sorted(pins), (sorted(loaded), sorted(pins))
    if importlib.util.find_spec("lightgbm") is not None:          # again: sys.path now holds the released folders
        raise StopRun("lightgbm is importable after the released imports")
    try:
        import lightgbm  # noqa: F401
        raise StopRun("import lightgbm succeeded")
    except ImportError:
        pass
    reg, label = K._make_regressor(0.5, [0] * len(COVARS) + [1])
    assert label == "sklearn-HGB" and type(reg).__name__ == "HistGradientBoostingRegressor", (label, type(reg))
    assert tuple(K.EPS) == (0.10, 0.20) and K.DELTA_FRAC == 0.05 and tuple(K.QUANTILES) == (0.1, 0.5, 0.9) and SD.B_N == 0.0
    RN._install(P_ORDERS)
    assert VA.fit.__name__ == "sym_fit" and K.eval_folds.__name__ == "hash_folds" and RN._CTX["P"] == P_ORDERS
    _REL = {"K": K, "VA": VA, "SPL": SPL, "SY": SY, "RN": RN, "SD": SD, "label": label}
    return _REL


# ------------------------------------------------------------------------------------------ input (observed table only)
def load_observed(observed, allowlist):
    op = Path(observed); assert op.is_file(), observed
    low = op.name.lower(); assert not any(b in low for b in _BLOCKED), f"refused: {op.name} is not an observed table"
    allow = json.loads(Path(allowlist).read_text(encoding="utf-8"))
    cov = list(allow["pre_treatment_covariates"])
    assert len(cov) == 8 and sorted(cov) == sorted(COVARS), f"allow-list covariates != the 8 released covariates: {cov}"
    assert allow["treatment_input"] == "assigned_n_kg_ha" and allow["outcome"] == "observed_yield_t_ha"
    need = ["field_year", "design_cell_id", "assigned_n_kg_ha", "standard_n_kg_ha", "observed_yield_t_ha", *COVARS]
    fields = {}
    with open(op, newline="", encoding="utf-8") as fh:
        rd = csv.DictReader(fh); hdr = list(rd.fieldnames)
        bad = [h for h in hdr if any(t in h.lower() for t in ("potential", "latent", "scenario", "oracle", "truth"))]
        assert not bad, f"observed table carries truth-like columns: {bad}"
        assert all(c in hdr for c in need), [c for c in need if c not in hdr]
        for row in rd:
            g = fields.setdefault(row["field_year"], {"id": [], "split": [], "rate": [], "std": [], "y": [], "x": [],
                                                      "stratum": [], "p": []})
            g["id"].append(row["design_cell_id"]); g["split"].append(row.get("split") or "none")
            g["rate"].append(float(row["assigned_n_kg_ha"])); g["std"].append(float(row["standard_n_kg_ha"]))
            g["y"].append(float(row["observed_yield_t_ha"])); g["x"].append([float(row[c]) for c in COVARS])
            g["stratum"].append(row.get("stratum", "whole_field")); g["p"].append(float(row.get("assignment_probability", PI)))
    out = {}
    for fy, g in fields.items():
        n = len(g["id"]); rate = np.array(g["rate"]); R = np.array(RATES)
        assert len(set(g["id"])) == n, f"{fy}: duplicate design_cell_id"
        A = np.array([int(np.flatnonzero(R == r)[0]) if (R == r).any() else -1 for r in rate])
        assert (A >= 0).all(), f"{fy}: assigned rate outside the five design rates"
        cnt = np.bincount(A, minlength=5)
        assert n % 5 == 0 and (cnt == n // 5).all(), f"{fy}: not an equal-count five-rate design: {cnt.tolist()}"
        assert all(s == RATES[BASE] for s in g["std"]), f"{fy}: standard rate != 97.3"
        assert all(s == "whole_field" for s in g["stratum"]), f"{fy}: more than one stratum"
        assert all(p == PI for p in g["p"]), f"{fy}: assignment_probability != 0.2"
        assert set(g["split"]) <= {"training", "calibration"} or set(g["split"]) == {"none"}, f"{fy}: split labels"
        X = np.array(g["x"], float); Y = np.array(g["y"], float)
        assert X.shape == (n, 8) and np.isfinite(X).all() and np.isfinite(Y).all(), f"{fy}: non-finite input"
        out[fy] = {"id": list(g["id"]), "A": A, "Y": Y, "X": X, "split_dataset": list(g["split"])}
    return out


# ------------------------------------------------------------------------------------------ one field
def run_field(rel_dir, fy, g, refit_check=False):
    R = released(rel_dir); K, VA, SPL, SY, RN, SD = (R[k] for k in ("K", "VA", "SPL", "SY", "RN", "SD"))
    t0 = time.perf_counter()
    ids = g["id"]; G = len(ids); rates = np.asarray(RATES, float)
    train, fold = SPL.hash_split(fy, ids, TRAIN_FRAC)                    # the method's split (assignment-independent)
    RN._CTX["ids"] = np.asarray(ids); RN._CTX["key"] = fy              # as world_and_field (v3_a12_runner.py l.103)
    F = VA.FieldData(tag=f"v7synth|{fy}", X=g["X"], rates=rates, A=g["A"].astype(int), Y=g["Y"], pi=np.full((G, 5), PI),
                     train=train.copy(), base=BASE, cost_ratio=K.COST_RATIO_T_HA_PER_KG_HA, price_per_yield_unit=SD.USD_PER_T,
                     group=None, crc_strata=None, xy=None, N_pop=G)
    cal = F.cal; cap = {}

    def capture(F_, ctx):                                                # released comparator hook; adds NO policy
        cap[ctx["eps"]] = {"M": ctx["M"], "B": float(ctx["B"]), "feasible": bool(ctx["feasible"]), "cand": ctx["cand"].copy()}
        return []
    t1 = time.perf_counter()
    rows, art = VA.analyse(F, SD.B_N, comparators=capture, want_cov=False, want_frontier=False)
    t_an = time.perf_counter() - t1
    eps_list = tuple(K.EPS); pe = art["per_eps"]; Q = art["Q"]; delta = float(art["delta"])
    tau, d, s = pe[eps_list[0]]["tau"], pe[eps_list[0]]["d"], pe[eps_list[0]]["s"]
    for e in eps_list[1:]:
        if not (np.array_equal(tau, pe[e]["tau"]) and np.array_equal(d, pe[e]["d"]) and np.array_equal(s, pe[e]["s"])):
            raise StopRun(f"{fy}: tau / d / s differ between eps {eps_list[0]} and {e} (candidate restriction): "
                          "the single-column interface does not apply; stopped as instructed")
    # ---- backend / ensemble assertions on the fitted model of THIS field
    M = cap[eps_list[0]]["M"]
    assert art["backend"] == f"sklearn-HGB symmetrised P={P_ORDERS}", art["backend"]
    assert M.plist == SY.perms(1 + len(COVARS), P_ORDERS, "V4-perm") and len(M.fits) == P_ORDERS
    assert len({tuple(p) for p in M.plist}) == P_ORDERS, "column orders not distinct"
    for ms in M.fits:
        assert len(ms) == 3 and all(type(m).__name__ == "HistGradientBoostingRegressor" and int(m.n_iter_) == 300 for m in ms)
    assert Q.shape == (G, 5, 3) and np.isfinite(Q).all()
    # ---- extraction of the deployed PRIMARY map + direct recomputation with the same released functions
    assert delta == K.DELTA_FRAC * float(np.median(F.Y[F.train]))
    folds = K.eval_folds(cal, f"V3-evalfold|{F.tag}")                    # installed hash_folds
    assert np.array_equal(folds[0], cal & (fold == "a")) and np.array_equal(folds[1], cal & (fold == "b")), "fold wiring"
    n_fold = int(min(folds[0].sum(), folds[1].sum())); piA = VA.pi_atoms(F, cal)
    assert np.array_equal(tau, Q[:, BASE, 1] - delta)                    # INTERFACE: tau = q_med(u, a_std) - delta
    rec = d != BASE
    assert np.array_equal(s[rec], Q[np.arange(G), d, 0][rec] - tau[rec]) and np.all(np.isneginf(s[~rec]))   # g = q_lo(u, d) - tau
    lam, on, clab = {}, {}, {}
    for e in eps_list:
        rr = [r for r in rows if r["policy"] == "V3-CRC" and r["eps"] == e]; assert len(rr) == 1, len(rr)
        lam[e] = float(rr[0]["lambda_hat"]); dd, on_e = pe[e]["deployed"]["V3-CRC"]; on[e] = np.asarray(on_e, bool)
        clab[e] = rr[0]["candidate_set"]
        assert rr[0]["eps_prime"] == e and rr[0]["n_cal"] == int(cal.sum()) and rr[0]["n_fold"] == n_fold
        cand, B, feas, label = K.candidate_atoms(piA, F.base, e - SD.B_N, n_fold, rates_ok=F.extra.get("cand_mask"))
        tau2, d2, s2 = K.prescribe(Q, F.rates, F.base, delta, cand)
        lam2 = K.crc_fixedcount(s2, d2, F.A, F.Y, tau2, cal, F.crc_strata, F.base, e - SD.B_N)
        assert label == clab[e] and np.array_equal(cand, cap[e]["cand"]) and B == cap[e]["B"] and feas == cap[e]["feasible"]
        assert np.array_equal(tau2, tau) and np.array_equal(d2, d) and np.array_equal(s2, s), f"{fy}: direct call != analyse"
        assert lam2 == lam[e], f"{fy} eps {e}: direct lambda {lam2} != analyse {lam[e]}"
        assert np.array_equal(dd, d) and np.array_equal(on[e], (s >= lam[e]) & (d != BASE)), f"{fy}: deployed map"
    refit_same = None
    if refit_check:                                                      # determinism of the fit inside one process
        _, Q2 = VA.fit(F); refit_same = bool(np.array_equal(Q2, Q))
        assert refit_same, f"{fy}: a second fit gives different predictions"
    # ---- outputs
    sp = np.where(train, "training", "calibration"); l10, l20 = _f(lam[0.10]), _f(lam[0.20])
    dec = [[fy, ids[i], sp[i], int(F.A[i]), int(d[i]), _f(tau[i]), _f(s[i]), l10, l20, int(on[0.10][i]), int(on[0.20][i]),
            SPLIT_METHOD] for i in range(G)]
    fld = {"field_year": fy, "n": G, "n_train": int(train.sum()), "n_cal": int(cal.sum()), "delta": _f(delta),
           "backend": R["label"], "n_orders": len(M.plist), "lam_e10": l10, "lam_e20": l20,
           "n_recommended_cal": int((cal & rec).sum()), "split_method": SPLIT_METHOD}
    ds = np.array(g["split_dataset"])
    diag = {"n_split_differs_from_dataset": (int((sp != ds).sum()) if (ds != "none").all() else -1), "n_train_dataset": int((ds == "training").sum()),
            "cal_rate_counts": np.bincount(F.A[cal], minlength=5).tolist(), "train_rate_counts": np.bincount(F.A[train], minlength=5).tolist(),
            "n_fold_a": int(folds[0].sum()), "n_fold_b": int(folds[1].sum()),
            "candidate_set": {EPS_TAG[e]: clab[e] for e in eps_list}, "feasible_ipw": {EPS_TAG[e]: cap[e]["feasible"] for e in eps_list},
            "d_counts_cal": np.bincount(d[cal], minlength=5).tolist(), "d_counts_all": np.bincount(d, minlength=5).tolist(),
            "n_presc_cal": {EPS_TAG[e]: int((on[e] & cal).sum()) for e in eps_list},
            "n_presc_all": {EPS_TAG[e]: int(on[e].sum()) for e in eps_list},
            "backend_label_released": art["backend"], "refit_identical": refit_same,
            "t_analyse_s": round(t_an, 3), "t_field_s": round(time.perf_counter() - t0, 3), "peak_mem_mb": peak_mem_mb(), "pid": os.getpid()}
    return dec, fld, diag


def _csv_text(header, rows):
    import io
    buf = io.StringIO(); w = csv.writer(buf, lineterminator="\n"); w.writerow(header); w.writerows(rows)
    return buf.getvalue()


def do_field(task):
    """compute one field and write its part pair (DEC first, FLD last: the FLD file marks the field as done)."""
    rel_dir, fy, g, parts, prov, refit_check = task
    try:
        dec, fld, diag = run_field(rel_dir, fy, g, refit_check)
    except StopRun as ex:                                                # returned as data: picklable from a worker
        return fy, {"stop": str(ex)}
    dp = Path(parts) / f"DEC_{fy}.csv"; _atomic_write(dp, _csv_text(DEC_COLS, dec))
    rec = {"field": fld, "diag": diag, "prov": {**prov, "dec_part_sha256": _sha(dp)}}
    _atomic_write(Path(parts) / f"FLD_{fy}.json", json.dumps(rec, indent=1))
    return fy, rec


def part_ok(parts, fy, prov):
    fp, dp = Path(parts) / f"FLD_{fy}.json", Path(parts) / f"DEC_{fy}.csv"
    if not (fp.is_file() and dp.is_file()):
        return None
    try:
        rec = json.loads(fp.read_text(encoding="utf-8"))
    except ValueError:
        return None
    pv = rec.get("prov", {})
    if any(pv.get(k) != v for k, v in prov.items()) or pv.get("dec_part_sha256") != _sha(dp):
        return None
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--observed", required=True, help="the observed trial CSV (explicit path; nothing else is looked for)")
    ap.add_argument("--allowlist", required=True, help="FEATURE_ALLOWLIST.json")
    ap.add_argument("--out", required=True); ap.add_argument("--fields", default=None, help="comma list of field_year (default: all)")
    ap.add_argument("--released", default=RELEASED_DEFAULT); ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--refit-check", action="store_true", help="fit each field twice and assert identical predictions")
    a = ap.parse_args()
    assert 1 <= a.workers <= 6, "at most 6 worker processes"
    root = Path(__file__).resolve().parents[1]; out = Path(a.out).resolve()
    # [release] the original restriction of --out to the benchmark work folders (eval/, pilot/, final/) is lifted
    t0 = time.time(); started = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    try:
        R = released(a.released)
        data = load_observed(a.observed, a.allowlist)
        order = list(data)
        want = order if not a.fields else [f.strip() for f in a.fields.split(",") if f.strip()]
        assert all(f in data for f in want) and len(set(want)) == len(want), "unknown or repeated field in --fields"
        want = [f for f in order if f in set(want)]
        parts = out / "parts"; parts.mkdir(parents=True, exist_ok=True)
        prov = {"runner_sha256": _sha(__file__), "observed_sha256": _sha(a.observed), "allowlist_sha256": _sha(a.allowlist)}
        recs = {}
        for fy in want:
            r = part_ok(parts, fy, prov)
            if r is not None:
                recs[fy] = r
        todo = [fy for fy in want if fy not in recs]
        print(f"fields {len(want)} (reused parts {len(recs)}, to run {len(todo)}); workers {a.workers}", flush=True)
        tasks = [(a.released, fy, data[fy], str(parts), prov, a.refit_check) for fy in todo]
        if a.workers <= 1 or len(tasks) <= 1:
            it = map(do_field, tasks); pool = None
        else:
            import multiprocessing as mp
            pool = mp.get_context("spawn").Pool(min(a.workers, len(tasks))); it = pool.imap_unordered(do_field, tasks, chunksize=1)
        for k, (fy, rec) in enumerate(it, 1):
            if "stop" in rec:
                if pool is not None:
                    pool.terminate()
                raise StopRun(rec["stop"])
            recs[fy] = rec; f, dg = rec["field"], rec["diag"]
            print(f"{k}/{len(tasks)} {fy} n {f['n']} train {f['n_train']} cal {f['n_cal']} rec_cal {f['n_recommended_cal']} "
                  f"lam10 {f['lam_e10']} lam20 {f['lam_e20']} presc_cal {dg['n_presc_cal']['e10']}/{dg['n_presc_cal']['e20']} "
                  f"t {dg['t_field_s']}s peak {dg['peak_mem_mb']}MB", flush=True)
        if pool is not None:
            pool.close(); pool.join()
    except StopRun as ex:
        print("STOP: " + str(ex), flush=True); sys.exit(3)
    # ---- assemble (only when every requested field has its part pair)
    assert all(fy in recs for fy in want)
    dec_rows = []
    for fy in want:
        with open(parts / f"DEC_{fy}.csv", newline="", encoding="utf-8") as fh:
            rd = csv.reader(fh); hdr = next(rd); assert hdr == DEC_COLS; rows = list(rd)
        assert len(rows) == recs[fy]["field"]["n"]; dec_rows += rows
    _atomic_write(out / "DECISIONS.csv", _csv_text(DEC_COLS, dec_rows))
    _atomic_write(out / "FIELDS.csv", _csv_text(FLD_COLS, [[recs[fy]["field"][c] for c in FLD_COLS] for fy in want]))
    import sklearn, scipy, pandas  # noqa: E401
    pr, aff = priority_and_affinity()
    ts = [recs[fy]["diag"]["t_field_s"] for fy in want]
    meta = {"runner": Path(__file__).name, "version": VERSION, "started_utc": started,
            "finished_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "wall_s": round(time.time() - t0, 1),
            "workers": a.workers, "n_fields": len(want), "n_cells": len(dec_rows), "fields_reused_from_parts": len(want) - len(todo),
            "prov": prov, "released_dir": str(Path(a.released).resolve()), "released_sha256": {**PIN, **PIN_TRANSITIVE},
            "python": sys.version.split()[0], "numpy": np.__version__, "sklearn": sklearn.__version__, "scipy": scipy.__version__,
            "pandas": pandas.__version__, "lightgbm_importable": importlib.util.find_spec("lightgbm") is not None,
            "backend": R["label"], "n_orders": P_ORDERS, "eps": [0.10, 0.20], "rates": list(RATES), "base_index": BASE,
            "covariate_order": list(COVARS), "split_method": SPLIT_METHOD, "train_frac": TRAIN_FRAC,
            "omp_num_threads": os.environ.get("OMP_NUM_THREADS"), "priority_class": pr, "affinity_mask": aff,
            "peak_mem_mb_main": peak_mem_mb(), "peak_mem_mb_max_field_process": max(recs[fy]["diag"]["peak_mem_mb"] for fy in want),
            "t_field_s": {"mean": round(float(np.mean(ts)), 3), "min": min(ts), "max": max(ts), "sum": round(float(np.sum(ts)), 1)},
            "n_split_differs_from_dataset_total": int(sum(recs[fy]["diag"]["n_split_differs_from_dataset"] for fy in want)),
            "outputs_sha256": {"DECISIONS.csv": _sha(out / "DECISIONS.csv"), "FIELDS.csv": _sha(out / "FIELDS.csv")},
            "per_field": {fy: recs[fy]["diag"] for fy in want}}
    _atomic_write(out / "RUN_META.json", json.dumps(meta, indent=1))
    ne = {t: sum(recs[fy]["diag"]["n_presc_cal"][t] > 0 for fy in want) for t in ("e10", "e20")}
    print(f"DONE fields {len(want)} cells {len(dec_rows)} wall {meta['wall_s']}s; mean {meta['t_field_s']['mean']}s/field; "
          f"peak mem main {meta['peak_mem_mb_main']}MB; priority {pr} affinity {aff}; fields with a non-empty calibration map: "
          f"eps0.10 {ne['e10']}, eps0.20 {ne['e20']}; split cells differing from the dataset column {meta['n_split_differs_from_dataset_total']}")
    print("DECISIONS.csv", meta["outputs_sha256"]["DECISIONS.csv"]); print("FIELDS.csv", meta["outputs_sha256"]["FIELDS.csv"])


if __name__ == "__main__":
    main()
# VERSION b: derived from npact_runner_a.py (1b20bd39) by tools/make_eval_b.py; 5 asserted replacement(s); see that tool's docstring.
# [N-PACT code release] edited only where marked [release]: absolute paths replaced by repository-relative ones.

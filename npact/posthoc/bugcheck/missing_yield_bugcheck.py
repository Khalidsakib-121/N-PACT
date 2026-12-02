"""Read-only bug check: does v3_core._fc_cells / crc_fixedcount count a missing observed member as a failure?
Imports the FROZEN v3_core (npact/frozen/v3_core.py) read-only. Output: stdout + MISSING_YIELD_BUGCHECK.json in the output folder.
[release 1.1.0] The same toy is then run on the corrected npact/evaluation/v3/v3_core.py -> MISSING_YIELD_CORRECTED.json.
Run: python -I -B missing_yield_bugcheck.py"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1])); import _paths as PP  # noqa: E402  [release] repository-relative paths
V3 = PP.NPACT / "frozen"   # [release 1.1.0] the module the archived check examined; was the v3 folder
sys.path.insert(0, str(V3))
import v3_core as K  # noqa: E402

HERE = PP.out_dir("bugcheck")   # [release] output folder (was the code folder)
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
out = {"v3_core_sha256": sha(V3 / "v3_core.py")}

# (1) toy: one group (d = 1, a_std = 0), 10 observed members (A = d), 10 unobserved; margins 1..20; eps = 0.2
G = 20; base = 0; d = np.ones(G, int); A = np.r_[np.ones(10, int), np.zeros(10, int)]
s = np.arange(1, G + 1, dtype=float); tau = np.zeros(G); sel = np.ones(G, bool)
y_true = np.ones(G)                                   # every recorded yield is a success (Y >= tau)
miss = np.zeros(G, bool); miss[[7, 8, 9]] = True       # three observed members (high margins 8, 9, 10) have a missing yield
toy = {}; CASES = (("missing_as_-inf (production encoding)", np.where(miss, -np.inf, y_true)),
                ("missing_as_nan", np.where(miss, np.nan, y_true)),
                ("missing_imputed_as_failure (documented rule)", np.where(miss, tau - 1.0, y_true)),
                ("missing_imputed_as_success", y_true),
                ("missing_dropped (complete case)", None))
for name, Y in CASES:
    if Y is None:
        keep = ~miss
        lam = K.crc_fixedcount(s[keep], d[keep], A[keep], y_true[keep], tau[keep], sel[keep], None, base, 0.2)
    else:
        lam = K.crc_fixedcount(s, d, A, Y, tau, sel, None, base, 0.2)
    toy[name] = lam
    print(f"toy lambda-hat  {name:48s} {lam}")
out["toy_lambda_hat"] = toy
out["toy_verdict"] = ("-inf and NaN give the SAME lambda as missing-as-SUCCESS; the documented rule (failure) gives a larger lambda"
                      if toy["missing_as_-inf (production encoding)"] == toy["missing_imputed_as_success"] != toy["missing_imputed_as_failure (documented rule)"]
                      else "unexpected")
print(out["toy_verdict"])

# (2) structural: A6 prescription never recommends an atom above a_std (q50 non-decreasing in rate after the running max)
rng = np.random.default_rng(0); worst = -1
for _ in range(2000):
    R = 5; b = 3; Q = np.sort(rng.normal(0, 1, (30, R, 3)), -1); Q = np.maximum.accumulate(Q, axis=1)
    cand = np.ones(R, bool); _, dd, _ = K.prescribe(Q, np.arange(R, dtype=float), b, abs(rng.normal()), cand)
    worst = max(worst, int(dd.max()))
out["prescribe_max_d_index_with_base_3"] = worst
print("max recommended atom index over 2000 random monotone Q (a_std index 3):", worst)

# (3) henrys 2018 outcome files: missing cells by role / fold / assigned atom
R = pd.read_csv(PP.V4X / "H18_REGION_112.csv")
S = pd.read_csv(PP.PREP / "H18_SPLIT_112.csv")
h18 = {}
for tag, fn in (("primary H18_OUT_112.csv", "H18_OUT_112.csv"), ("5 m sensitivity H18_OUT_112_5M.csv", "H18_OUT_112_5M.csv")):
    p = PP.PREP / fn   # [release] data/real
    if not p.exists():
        h18[tag] = "file not found"; continue
    O = pd.read_csv(p).set_index("cell_id")
    y = O.reindex(R.cell_id).yield_bu_ac.to_numpy(float); m = ~np.isfinite(y)
    rows = [{"cell_id": c, "role": r, "fold": f, "assigned_atom": float(a)} for c, r, f, a, mm in
            zip(R.cell_id, S.role, S.fold, R.assigned_atom_native, m) if mm]
    h18[tag] = {"sha256": sha(p), "n_missing": int(m.sum()), "cells": rows}
    print(tag, int(m.sum()), rows)
out["henrys_2018_missing"] = h18
(HERE / "MISSING_YIELD_BUGCHECK.json").write_text(json.dumps(out, indent=1, default=str), encoding="utf-8")
print("written", HERE / "MISSING_YIELD_BUGCHECK.json")

# (4) [release 1.1.0] the toy on the corrected module: NaN and -inf must give the documented (failure) threshold
import importlib.util  # noqa: E402
sp = importlib.util.spec_from_file_location("v3_core_corrected", PP.V3 / "v3_core.py"); KC = importlib.util.module_from_spec(sp); sp.loader.exec_module(KC)
toy2 = {}
for name, Y in CASES:
    k = ~miss if Y is None else np.ones(G, bool); Y = y_true if Y is None else Y
    toy2[name] = KC.crc_fixedcount(s[k], d[k], A[k], Y[k], tau[k], sel[k], None, base, 0.2)
    print(f"corrected module, toy lambda-hat  {name:48s} {toy2[name]}")
doc = toy2["missing_imputed_as_failure (documented rule)"]
ok = toy2["missing_as_-inf (production encoding)"] == toy2["missing_as_nan"] == doc == toy["missing_imputed_as_failure (documented rule)"]
(HERE / "MISSING_YIELD_CORRECTED.json").write_text(json.dumps({"v3_core_sha256": sha(PP.V3 / "v3_core.py"), "toy_lambda_hat": toy2,
                                                               "missing_equals_documented_failure": ok}, indent=1), encoding="utf-8")
print("corrected module: missing = failure:", ok)
if not ok:
    sys.exit(1)
# [N-PACT code release] edits marked [release]; no algorithm, seed, threshold or formula of the archived check changed.

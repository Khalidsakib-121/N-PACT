r"""prespec_lofo.py -- BEFORE the spec freeze: fit the LOFO quadratic-plateau curve for each target field-year on the OTHER seven
field-years' observed (historical rate, yield) pairs, and list field sizes / split counts. Uses no planted outcome and runs no N-PACT
step. Output: PRESPEC_LOFO.json (its numbers are copied into PLASMODE_SPEC.md as declared parameters)."""
import sys
sys.dont_write_bytecode = True
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
import plasmode_lib as L
OUT = L.PP.out_dir("plasmode")   # [release] output folder

out = {"pins": L.check_pins(), "fields": {}, "lofo": {}}
for fy in L.FIELDS:
    F = L.load_field(fy)
    out["fields"][fy] = {"n": F["n"], "n_train": int(F["train"].sum()), "n_cal": int((~F["train"]).sum()),
                         "terciles": np.bincount(F["terc"]).tolist(),
                         "cal_per_tercile": np.bincount(F["terc"][~F["train"]], minlength=3).tolist(),
                         "hist_rates_kg": sorted(set(np.round(F["rate_kg_hist"], 1).tolist())),
                         "median_yield_bu_ac": float(np.median(F["y"]))}
for fy in L.FIELDS:
    out["lofo"][fy] = L.lofo_fit(fy)
    f = out["lofo"][fy]; print(fy, out["fields"][fy]["n"], "x0", f["x0"], "b", round(f["b"], 5), "R2 vs FE", round(f["r2_vs_fe"], 4),
                               "rel", [round(v, 4) for v in f["rel_curve_rates5"]], flush=True)
out["lib_sha256"] = L.sha(HERE / "plasmode_lib.py"); out["script_sha256"] = L.sha(__file__)
(OUT / "PRESPEC_LOFO.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

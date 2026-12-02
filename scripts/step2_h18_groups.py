"""Step 2 - real field: henrys 2018 recommendation groups, counts (k, u) and the pooled zero-failure floor 0.2045 (Table II).

Runs the archived script npact/evaluation/r5/r5_h18_group_table.py unchanged (its main()), with its input / output paths pointed at
data/real/runs/a12/henrys2018_prep/ and outputs/step2/. It reads the logged per-cell table H18_CELLS_E1.csv (112 cells: role, fold,
assigned rate A, recommended rate d_hat, margin g, target tau, yield), re-derives lambda-hat with the frozen rule (3)
(v3_core.crc_fixedcount) and asserts it equals the logged value (+inf). No model is fitted.
Usage: python -I -B scripts/step2_h18_groups.py        Runtime: < 5 s
Output: outputs/step2/H18_GROUP_TABLE.json, byte-identical to expected/step2/H18_GROUP_TABLE.json (sha256 1dfcfbe3...)."""
import json
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _repo  # noqa: E402

_repo.use_v3()
sys.path.insert(0, str(_repo.R5))
import r5_h18_group_table as M  # noqa: E402


def main():
    out = _repo.out_dir("step2") / "H18_GROUP_TABLE.json"
    if out.exists():
        out.unlink()                                     # the archived script refuses to overwrite
    M.P = _repo.PREP; M.CELLS = M.P / "H18_CELLS_E1.csv"; M.PROV = M.P / "H18_CELLS_E1_PROVENANCE.json"; M.CNT = M.P / "H18_COUNTS_E1.json"; M.OUT = out
    M.main()
    J = json.loads(out.read_text(encoding="utf-8")); al = J["selections"]["all_CAL"]
    fl = sum(Fraction(g["u"], al["U"]) / (g["k"] + 1) for g in al["groups"])
    print("\nall CAL cells:", al["n_cells"], "| recommended a lower rate:", sum(g["D"] for g in al["groups"]))
    for g in al["groups"]:
        print(f"  group recommended rate {g['recommended_rate']:>5} (native units): D = {g['D']:2d}, k = {g['k']}, u = {g['u']:2d}, observed failures = {g['S_observed_failures']}")
    print(f"  pooled zero-failure floor sum_g (u_g/U)/(k_g+1) = {fl} = {float(fl):.4f}  (> eps 0.20: lambda-hat = {al['lambda_rederived']})")
    exp = _repo.EXPECTED / "step2" / "H18_GROUP_TABLE.json"
    checks = [("74 calibration cells, 27 recommended a lower rate", al["n_cells"] == 74 and sum(g["D"] for g in al["groups"]) == 27, al["n_cells"]),
              ("pooled floor = 9/44 = 0.2045", fl == Fraction(9, 44) and round(float(fl), 4) == 0.2045, str(fl)),
              ("lambda-hat re-derived = logged = inf", al["lambda_rederived"] == al["lambda_logged"] == "inf", al["lambda_rederived"]),
              ("byte-identical to expected (sha256 %s)" % _repo.sha(exp)[:8], _repo.sha(out) == _repo.sha(exp), _repo.sha(out))]
    return _repo.report("step2", checks)


if __name__ == "__main__":
    sys.exit(main())

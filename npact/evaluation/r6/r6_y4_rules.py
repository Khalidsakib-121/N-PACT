"""R6 Y4 rule functions, shared by the Y4 implementation tie (r6_y4_tie.py) and the Y4 runner, so that the tie tests the SAME code the runs use.
NEW module (R6); no logged .py is edited.
  R3       CertiN rule (3) = the frozen v3_core.crc_fixedcount (8d22507c), unchanged: lambda-hat = min{lambda in Lambda : sum_cells (u/u+)
           (nf(lambda) + 1)/(k + 1) <= eps}, cells = (stratum x recommended rate != a_std) over sel, Lambda = the distinct finite margins of the
           recommended cells in sel plus +inf (+inf if no cell has an unobserved member).
  NOPLUS1  the same cells and grid with the +1 terms removed: sum_cells (u/u+) nf(lambda)/k, a cell with k = 0 contributes 0 (negative control).
  UNCERT   no threshold: every recommended cell is prescribed (negative control).
certin_map(rule, ...) returns (on, lambda): on = (g >= lambda) & (d != a_std) for R3 / NOPLUS1, d != a_std for UNCERT.
realized(on, d, A, fail_d, sel, base) returns (R, u+, n_cut_U, n_short_cut) with U = sel & (d != a_std) & (A != d), R = n_short_cut / u+ (0 if u+ = 0).
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent; V3 = HERE.parent / "v3"
sys.path.insert(0, str(V3))
import v3_core as K  # noqa: E402

RULES = ("R3", "NOPLUS1", "UNCERT")


def noplus1_lambda(s, d, A, Y, tau, sel, strata, base, eps):
    cells, _ = K._fc_cells(s, d, A, Y, tau, sel, strata, base); U = sum(c["u"] for c in cells)
    if U == 0:
        return K.INF
    grid = np.unique(np.concatenate([c["s"] for c in cells])) if cells else np.zeros(0)
    grid = np.asarray([g for g in grid if np.isfinite(g)], float); bound = np.zeros(len(grid))
    for c in cells:
        if c["k"] == 0:
            continue
        nf = len(c["fail_s"]) - np.searchsorted(c["fail_s"], grid, side="left")
        bound += (c["u"] / U) * nf / c["k"]
    ok = bound <= eps + 1e-12
    return float(grid[np.argmax(ok)]) if ok.any() else K.INF


def certin_map(rule, g, d, A, Y, tau, sel, strata, base, eps):
    assert rule in RULES, rule
    if rule == "UNCERT":
        return (np.asarray(d) != base), None
    f = K.crc_fixedcount if rule == "R3" else noplus1_lambda
    lam = f(g, d, A, Y, tau, sel, strata, base, eps)
    return (np.asarray(g) >= lam) & (np.asarray(d) != base), lam


def realized(on, d, A, fail_d, sel, base):
    U = sel & (np.asarray(d) != base) & (np.asarray(A) != np.asarray(d)); up = int(U.sum()); P = on & U; ns = int((P & fail_d).sum())
    return (ns / up if up else 0.0), up, int(P.sum()), ns

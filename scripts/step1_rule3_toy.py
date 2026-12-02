"""Step 1 - worked example of rule (3) (pooled fixed-count rule) and rule (4) (per-group rule) on toy recommendation groups.

Calls the implementation npact/evaluation/v3/v3_core.py (crc_fixedcount = rule (3), crc_fixedcount_percell = rule (4))
and checks every result against the closed form computed here with exact fractions:
  rule (3): lambda-hat = smallest grid margin lambda with  sum_g (u_g / U) (nf_g(lambda) + 1) / (k_g + 1) <= eps,  else +inf,
  where, per recommendation group g (recommended rate d != standard), k_g = cells observed at d (assigned A = d), u_g = cells not
  observed at d, U = sum_g u_g, nf_g(lambda) = observed failures (Y < tau) with margin s >= lambda.
Case A: two groups, no failure -> zero-failure floor 13/66 <= 0.20 -> the smallest margin is certified (every recommended cell cut).
Case B: as A with one observed failure -> the threshold moves just above the failing cell's margin.
Case C: the henrys 2018 counts of Table II (k, u) = (5, 21) and (0, 1) -> floor 9/44 = 0.2045 > 0.20 -> lambda-hat = +inf;
        rule (4) certifies the large group alone (1/6 <= 0.20) but not the singleton (1/1).
Usage: python -I -B scripts/step1_rule3_toy.py        Output: outputs/step1/STEP1_TOY.json (compared with expected/step1/STEP1_TOY.json on every
field except "implementation", which records the module sha256: expected/ was made with the archived frozen module 8d22507c)"""
import json
import math
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _repo  # noqa: E402

_repo.use_v3()
import numpy as np  # noqa: E402
import v3_core as K  # noqa: E402

EPS = 0.20
BASE = 2                       # rate atoms: 0 = lower rate L0, 1 = lower rate L1, 2 = standard rate
TAU = 50.0


def toy(groups, fail_margins=()):
    """groups: list of (recommended atom, k, u). Observed members have yield 60 (> tau) unless their margin is in fail_margins
    (yield 40 < tau); unobserved members are assigned the standard rate. Margins are distinct: 1, 2, 3, ... in group order.
    Two cells recommended the standard rate are added (margin -inf, never cut)."""
    d, A, Y, s = [], [], [], []
    m = 1.0
    for atom, k, u in groups:
        for i in range(k + u):
            d.append(atom); A.append(atom if i < k else BASE); s.append(m)
            Y.append(40.0 if (i < k and m in fail_margins) else 60.0); m += 1.0
    for _ in range(2):
        d.append(BASE); A.append(BASE); Y.append(60.0); s.append(-math.inf)
    d, A, Y, s = (np.array(v) for v in (d, A, Y, s)); tau = np.full(len(d), TAU); sel = np.ones(len(d), bool)
    return s, d, A, Y, tau, sel


def bound(groups, nf):
    U = sum(u for _, _, u in groups)
    return sum(Fraction(u, U) * Fraction(nf.get(a, 0) + 1, k + 1) for a, k, u in groups)


def case(name, groups, fail_margins=()):
    s, d, A, Y, tau, sel = toy(groups, fail_margins)
    lam = K.crc_fixedcount(s, d, A, Y, tau, sel, None, BASE, EPS)
    _, lam_g = K.crc_fixedcount_percell(s, d, A, Y, tau, sel, None, BASE, EPS)
    # closed form: scan the grid of margins (ascending); nf_g(lambda) counts observed failures with margin >= lambda
    grid = sorted(set(s[np.isfinite(s)].tolist()))
    want = math.inf
    for g in grid:
        nf = {}
        for a, k, u in groups:
            nf[a] = int(sum(1 for i in range(len(d)) if d[i] == a and A[i] == a and Y[i] < tau[i] and s[i] >= g))
        if bound(groups, nf) <= Fraction(EPS).limit_denominator(1000):
            want = g; break
    floor = bound(groups, {})
    cut = int(((s >= lam) & (d != BASE)).sum())
    assert lam == want, (name, lam, want)
    return {"groups_(atom,k,u)": [list(x) for x in groups], "observed_failure_margins": list(fail_margins),
            "zero_failure_floor": f"{floor.numerator}/{floor.denominator}", "zero_failure_floor_4dp": round(float(floor), 4),
            "lambda_hat_rule3": "inf" if math.isinf(lam) else lam, "lambda_hat_closed_form": "inf" if math.isinf(want) else want,
            "cells_cut_rule3": cut,
            "lambda_by_group_rule4": {str(int(key[1])): ("inf" if math.isinf(v) else v) for key, v in sorted(lam_g.items())}}


def main():
    res = {"eps": EPS, "implementation": "npact/evaluation/v3/v3_core.py crc_fixedcount / crc_fixedcount_percell (sha256 %s)" % _repo.sha(_repo.V3 / "v3_core.py"),
           "A_two_groups_no_failure": case("A", [(1, 5, 10), (0, 1, 1)]),
           "B_one_observed_failure": case("B", [(1, 5, 10), (0, 1, 1)], fail_margins=(3.0,)),
           "C_henrys2018_counts": case("C", [(1, 5, 21), (0, 0, 1)])}
    a, b, c = res["A_two_groups_no_failure"], res["B_one_observed_failure"], res["C_henrys2018_counts"]
    checks = [
        ("A floor 13/66 <= eps, smallest margin certified", a["zero_failure_floor"] == "13/66" and a["lambda_hat_rule3"] == 1.0 and a["cells_cut_rule3"] == 17, a),
        ("B threshold just above the failing margin 3", b["lambda_hat_rule3"] == 4.0, b["lambda_hat_rule3"]),
        ("C floor 9/44 = 0.2045 > eps, nothing certified", c["zero_failure_floor"] == "9/44" and c["zero_failure_floor_4dp"] == 0.2045 and c["lambda_hat_rule3"] == "inf", c),
        ("C rule (4): large group certified (1/6), singleton not (1/1)", c["lambda_by_group_rule4"] == {"0": "inf", "1": 1.0}, c["lambda_by_group_rule4"]),
    ]
    out = _repo.out_dir("step1") / "STEP1_TOY.json"
    out.write_text(json.dumps(res, indent=1), encoding="utf-8")
    exp = _repo.EXPECTED / "step1" / "STEP1_TOY.json"
    if exp.exists():
        want = json.loads(exp.read_text(encoding="utf-8")); keys = (set(want) | set(res)) - {"implementation"}
        checks.append(("output == expected/step1/STEP1_TOY.json (module sha256 aside)", all(want.get(k) == res.get(k) for k in keys), exp.name))
    print(json.dumps(res, indent=1))
    return _repo.report("step1", checks)


if __name__ == "__main__":
    sys.exit(main())

"""GAMMA independent cross-check (written without importing gamma_main.py or any production code).

Differences from gamma_main.py:
  * failures recomputed from the yields and targets (Y < tau, exact decimal rationals), not read from the fail columns;
  * groups/cuts rebuilt by a separate parser and a full scan of the grid;
  * the worst-case tilted risk is obtained by brute force over the vertices v in {1, Gamma}^T of the tilt box
    (Lemma S15 is attained at a vertex), not from the closed form h_Gamma;
  * the tilt-adjusted run level is found by bisection on r of (worst-case risk at r) = eps, not from eps_Gamma;
  * Gamma* is located by exact-rational bisection and then compared with GAMMA.json.
Run: python -I -B gamma_indep.py
"""
import csv
import itertools
import json
import os
from fractions import Fraction as Q

import sys  # noqa: E402  [release]
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); import _paths as PP  # noqa: E402  [release]
HERE = str(PP.out_dir("gamma"))   # [release] folder of GAMMA.json and of the output (was the code folder)
SRC = {"h18": os.environ.get("NPACT_H18R_STAGE2_CELLS") or str(PP.FROZEN_IN / "h18rules" / "H18R_STAGE2_CELLS.csv"),   # [release]
       "xs": os.environ.get("NPACT_XS_STAGE2_CELLS") or str(PP.FROZEN_IN / "crossseason" / "XS_STAGE2_CELLS.csv")}   # [release]
EPS = Q(1, 5)


def atom(s):
    return Q(s).limit_denominator(10)


def read(kind, ens=1):
    with open(SRC[kind], newline="") as f:
        rd = csv.reader(f)
        hdr = next(rd)
        ix = {n: i for i, n in enumerate(hdr)}
        out = []
        for r in rd:
            if kind == "h18":
                cal = r[ix["role"]] == "CAL"
                d, A, g = atom(r[ix[f"d_rate_e{ens}"]]), atom(r[ix["A_rate"]]), r[ix[f"g_e{ens}"]]
                tau = Q(r[ix[f"tau_e{ens}"]])
                cutrec = r[ix[f"on_e{ens}_rule4_eps0.2"]] == "1"
            else:
                cal = True
                d, A, g = atom(r[ix["dhat_rate_e1"]]), atom(r[ix["assigned_rate"]]), r[ix["margin_s_e1"]]
                tau = Q(r[ix["tau_e1"]])
                cutrec = r[ix["cut_eps0.2_e1"]] == "True"
            y = r[ix["yield_bu_ac"]]
            fail = True if y in ("", "nan", "NaN") else Q(y) < tau  # missing counts as failure (none present)
            gv = None if "inf" in g else Q(g)
            out.append((r[ix["cell_id"]], cal, d, A, gv, fail, cutrec))
    return out


def worst_mean(Gm, ones, n):
    """max over v in {1,Gm}^n of sum v_i l_i / sum v_i with `ones` losses equal to 1 (brute force)."""
    l = [1] * ones + [0] * (n - ones)
    best = Q(0)
    for v in itertools.product((Q(1), Gm), repeat=n):
        m = sum(a * b for a, b in zip(v, l)) / sum(v)
        best = max(best, m)
    return best


def setup(cells):
    lower = [c for c in cells if c[1] and c[2] != Q(752, 10)]
    rates = sorted({c[2] for c in lower})
    grp = {}
    for d in rates:
        mem = [c for c in lower if c[2] == d]
        obs = [c for c in mem if c[3] == d]
        grp[d] = dict(k=len(obs), u=len(mem) - len(obs), obs=[(c[4], c[5]) for c in obs])
    grid = sorted({c[4] for c in lower if c[4] is not None})
    return grp, grid


def fails_above(G, lam):
    return sum(1 for g, f in G["obs"] if f and g >= lam)


def lam_hat(G, grid, level):
    ok = [lam for lam in grid if Q(fails_above(G, lam) + 1, G["k"] + 1) <= level]
    return min(ok) if ok else None


def solve_level(Gm, n, target):
    """largest r in {m/n} with worst-case tilted mean <= target, together with the bisection on a continuous r:
    the per-group criterion only takes the values m/n, so the binding run level is a multiple of 1/n."""
    good = [Q(m, n) for m in range(1, n + 1) if worst_mean(Gm, m, n) <= target]
    return max(good) if good else None


def certifies(Gm, G, grid, w, cut_lam):
    """tilt-adjusted per-group rule: certify the observed cut iff the zero/at-cut criterion level m/n survives the
    worst-case tilt with share w of certifiable units: w * worst_mean(Gm, m, n) <= EPS."""
    n = G["k"] + 1
    m = fails_above(G, cut_lam) + 1
    return w * worst_mean(Gm, m, n) <= EPS


def bisect(pred, lo=Q(1), hi=Q(4), it=70):
    assert pred(lo) and not pred(hi)
    for _ in range(it):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if pred(mid) else (lo, mid)
    return lo, hi


def main():
    gj = json.load(open(os.path.join(HERE, "GAMMA.json"), encoding="utf-8"))
    ref = {(c["certificate"], c["rule"]): c for c in gj["certificates"]
           if c.get("certified_at_Gamma1") and c["eps"]["fraction"] == "1/5"}
    report, ok_all = [], True
    jobs = [("henrys2018_original_split_e1", "h18", 1, ["rule4", "CG"]),
            ("henrys2018_original_split_e2", "h18", 2, ["rule4", "CG"]),
            ("cross_season_2016to2018_e1", "xs", 1, ["rule3"])]
    for name, kind, ens, rules in jobs:
        cells = read(kind, ens)
        grp, grid = setup(cells)
        U = sum(G["u"] for G in grp.values())
        certifiable = [d for d, G in grp.items() if lam_hat(G, grid, EPS) is not None]
        assert len(certifiable) == 1, certifiable
        d = certifiable[0]; G = grp[d]
        lam = lam_hat(G, grid, EPS)
        cut_ids = sorted(c[0] for c in cells if c[2] == d and c[4] is not None and c[4] >= lam)
        rec_ids = sorted(c[0] for c in cells if c[6])
        assert cut_ids == rec_ids, name
        w = Q(G["u"], U)
        for scale, ww in (("rule", Q(1)), ("Rcert", w)):
            lo, hi = bisect(lambda Gm: certifies(Gm, G, grid, ww, lam))
            # exact candidate from the bisection bracket: smallest-denominator rational inside [lo, hi]
            cand = None
            for den in range(1, 2000):
                num = -(-lo.numerator * den // lo.denominator)  # ceil(lo*den)
                if Q(num, den) <= hi:
                    cand = Q(num, den); break
            assert certifies(cand, G, grid, ww, lam) and not certifies(cand + Q(1, 10**12), G, grid, ww, lam)
            # tilt-adjusted run (rule scale): solve the run level by brute force, re-run the rule, compare the cut
            lvl = solve_level(cand, G["k"] + 1, EPS / ww)
            lam_t = lam_hat(G, grid, lvl) if lvl is not None else None
            same = lam_t == lam
            lvl2 = solve_level(cand + Q(1, 10**9), G["k"] + 1, EPS / ww)
            lam_t2 = lam_hat(G, grid, lvl2) if lvl2 is not None else None
            for rule in rules:
                r = ref[(name, rule)]
                key = "rule_scale" if scale == "rule" else "Rcert_scale"
                main_val = r[key]["Gamma_max_same_cut"]["fraction"]
                agree = main_val == f"{cand.numerator}/{cand.denominator}"
                ok_all &= agree and same and lam_t2 is None
                report.append(dict(certificate=name, rule=rule, scale=scale, group=str(float(d)), k=G["k"], u=G["u"], U=U,
                                   S_at_cut=fails_above(G, lam), S_total=fails_above(G, min(grid)),
                                   Gamma_star_indep=f"{cand.numerator}/{cand.denominator}", Gamma_star_main=main_val,
                                   agree=agree, run_level_at_Gamma_star=str(lvl), same_cut_at_Gamma_star=same,
                                   any_cut_just_above=(lam_t2 is not None), bisect_bracket=[float(lo), float(hi)]))
    out = dict(check="independent recomputation of GAMMA.json", PASS=bool(ok_all), rows=report)
    with open(os.path.join(HERE, "GAMMA_INDEP.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1)
    for r in report:
        print(r["certificate"], r["rule"], r["scale"], "indep", r["Gamma_star_indep"], "main", r["Gamma_star_main"],
              "agree" if r["agree"] else "MISMATCH", "| same cut at Gamma*:", r["same_cut_at_Gamma_star"],
              "| any cut just above:", r["any_cut_just_above"])
    print("PASS" if ok_all else "FAIL")


if __name__ == "__main__":
    main()
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

"""H18R proof-note check (synthetic fixtures only; no field data). Exact enumeration of complete randomization on small fixtures:
R_cert = E_design[(1/U) sum_{eligible} 1{prescribed} f_i] (0 if U = 0) for
  rule3   pooled rule (3)
  rule4   per-group rule (4)
  CG      count-gated rule (3): K = {k_g + 1 >= 1/eps}, weights u_g/U_K (H18R_SPEC.md)
  CG_U    same gate, weights u_g/U (gated-out groups contribute 0 instead of their +1 term)
  CG_opt  count-only optimal gate: K = nonempty subset minimising the zero-failure pooled bound sum_K (u/U_K)/(k+1) (all counts)
  BAD_obs outcome gate (NOT covered by the proof): K = groups with no observed failure, weights u_g/U_K
  BAD_max outcome gate (NOT covered): K = the subset (weights u/U_K) whose pooled threshold cuts the most eligible cells
Exact rationals throughout. Usage: python -I -B h18r_gate_enum.py"""
import itertools
import json
import random
from fractions import Fraction
from pathlib import Path

import sys  # noqa: E402  [release]
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); import _paths as PP  # noqa: E402  [release] repository-relative paths
OUT = PP.out_dir("h18rules")   # [release] was an absolute path
INF = float("inf")


def arrangements(counts):
    ms = [r for r, c in enumerate(counts) for _ in range(c)]
    return sorted(set(itertools.permutations(ms)))


def rule_eval(name, dhat, g, f, A, eps, std):
    N = len(dhat); rates = sorted({d for d in dhat if d != std})
    grp = {}
    for d in rates:
        mem = [i for i in range(N) if dhat[i] == d]; O = [i for i in mem if A[i] == d]
        grp[d] = {"mem": mem, "O": O, "k": len(O), "u": len(mem) - len(O)}
    U = sum(v["u"] for v in grp.values())
    if U == 0:
        return Fraction(0)
    grid = sorted({g[i] for i in range(N) if dhat[i] != std}) + [INF]
    term = lambda d, lam: Fraction(sum(1 for i in grp[d]["O"] if g[i] >= lam and f[i]) + 1, grp[d]["k"] + 1)

    def pooled(keys, denom):
        if not keys or denom == 0:
            return INF
        for lam in grid:
            if sum(Fraction(grp[d]["u"], denom) * term(d, lam) for d in keys) <= eps:
                return lam
        return INF

    def UK(keys):
        return sum(grp[d]["u"] for d in keys)
    if name == "rule3":
        th = {d: pooled(rates, U) for d in rates}
    elif name == "rule4":
        th = {d: next((lam for lam in grid if term(d, lam) <= eps), INF) for d in rates}
    elif name in ("CG", "CG_U"):
        K = [d for d in rates if grp[d]["k"] + 1 >= 1 / eps]
        lam = pooled(K, UK(K) if name == "CG" else U); th = {d: (lam if d in K else INF) for d in rates}
    elif name == "CG_opt":
        best = None
        for m in range(1, len(rates) + 1):
            for K in itertools.combinations(rates, m):
                if UK(K) == 0:
                    continue
                b = sum(Fraction(grp[d]["u"], UK(K)) / (grp[d]["k"] + 1) for d in K)
                if best is None or b < best[0] or (b == best[0] and UK(K) > UK(best[1])):
                    best = (b, K)
        K = best[1] if best else ()
        lam = pooled(list(K), UK(K)); th = {d: (lam if d in K else INF) for d in rates}
    elif name == "BAD_obs":
        K = [d for d in rates if not any(f[i] for i in grp[d]["O"])]
        lam = pooled(K, UK(K)); th = {d: (lam if d in K else INF) for d in rates}
    elif name == "BAD_max":
        best = (-1, {d: INF for d in rates})
        for m in range(1, len(rates) + 1):
            for K in itertools.combinations(rates, m):
                lam = pooled(list(K), UK(K)); th_ = {d: (lam if d in K else INF) for d in rates}
                n = sum(1 for d in rates for i in grp[d]["mem"] if A[i] != d and g[i] >= th_[d])
                if n > best[0]:
                    best = (n, th_)
        th = best[1]
    else:
        raise ValueError(name)
    loss = sum(1 for d in rates for i in grp[d]["mem"] if A[i] != d and g[i] >= th[d] and f[i])
    return Fraction(loss, U)


def main():
    rng = random.Random(20261130)
    names = ("rule3", "rule4", "CG", "CG_U", "CG_opt", "BAD_obs", "BAD_max")
    configs = [((3, 3, 2), Fraction(1, 3)), ((3, 3, 2), Fraction(1, 4)), ((2, 4, 2), Fraction(1, 4)), ((4, 2, 2), Fraction(1, 2)),
               ((2, 2, 2, 1), Fraction(1, 3)), ((3, 2, 1, 1), Fraction(1, 4)), ((2, 2, 1, 1), Fraction(1, 2))]
    res = {n: {"max_ratio": 0.0, "violations": 0, "worst": None} for n in names}; nfix = 0
    for counts, eps in configs:
        R = len(counts); std = R - 1; N = sum(counts); arr = arrangements(counts)
        for _ in range(60):
            dhat = [rng.randrange(R) for _ in range(N)]
            if all(d == std for d in dhat):
                continue
            g = [rng.random() for _ in range(N)]; p = rng.choice([0.1, 0.25, 0.4, 0.6])
            f = [1 if rng.random() < p else 0 for _ in range(N)]; nfix += 1
            for n in names:
                rc = sum(rule_eval(n, dhat, g, f, A, eps, std) for A in arr) / len(arr)
                ratio = float(rc / eps)
                if rc > eps:
                    res[n]["violations"] += 1
                if ratio > res[n]["max_ratio"]:
                    res[n]["max_ratio"] = ratio; res[n]["worst"] = {"counts": counts, "eps": str(eps), "dhat": dhat, "f": f, "Rcert": str(rc)}
    out = {"fixtures": nfix, "configs": [[list(c), str(e)] for c, e in configs], "results": res}
    (OUT / "H18R_GATE_ENUM.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
    print("fixtures", nfix)
    for n in names:
        print(f"{n:8s} violations {res[n]['violations']:3d}  max R_cert/eps {res[n]['max_ratio']:.4f}")


if __name__ == "__main__":
    main()
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

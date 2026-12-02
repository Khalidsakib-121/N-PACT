"""H18R proof-note check, part 2 (synthetic only; no field data). Adversarial hill-climbing over small fixtures (recommendation map,
margins, potential failure table) to maximise exact R_cert / eps for each rule of h18r_gate_enum.py. Valid rules must stay <= 1;
an outcome-dependent gate (BAD_*) is not covered by the proof, and this search looks for a counterexample.
Usage: python -I -B h18r_gate_search.py"""
import json
import random
import sys
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parent))   # [release] was an absolute path
import h18r_gate_enum as GE  # noqa: E402

OUT = GE.PP.out_dir("h18rules")   # [release] was an absolute path


def rcert(name, fx, arr, eps, std):
    return sum(GE.rule_eval(name, fx["dhat"], fx["g"], fx["f"], A, eps, std) for A in arr) / len(arr)


def mutate(fx, rng, R, N):
    y = {k: list(v) for k, v in fx.items()}; c = rng.randrange(3); i = rng.randrange(N)
    if c == 0:
        y["f"][i] ^= 1
    elif c == 1:
        y["dhat"][i] = rng.randrange(R)
    else:
        y["g"][i] = rng.random()
    return y


def main():
    rng = random.Random(7)
    names = ("CG", "CG_U", "CG_opt", "rule3", "BAD_obs", "BAD_max")
    configs = [((2, 2, 2), Fraction(1, 3)), ((2, 2, 1, 1), Fraction(1, 2)), ((3, 2, 2), Fraction(1, 4)), ((2, 2, 2, 1), Fraction(1, 3))]
    best = {n: {"ratio": 0.0} for n in names}
    for counts, eps in configs:
        R = len(counts); std = R - 1; N = sum(counts); arr = GE.arrangements(counts)
        for n in names:
            for restart in range(3):
                fx = {"dhat": [rng.randrange(R) for _ in range(N)], "g": [rng.random() for _ in range(N)], "f": [rng.randrange(2) for _ in range(N)]}
                cur = rcert(n, fx, arr, eps, std)
                for _ in range(80):
                    y = mutate(fx, rng, R, N)
                    if all(d == std for d in y["dhat"]):
                        continue
                    v = rcert(n, y, arr, eps, std)
                    if v >= cur:
                        fx, cur = y, v
                if float(cur / eps) > best[n]["ratio"]:
                    best[n] = {"ratio": float(cur / eps), "Rcert": str(cur), "eps": str(eps), "counts": list(counts), **fx}
    (OUT / "H18R_GATE_SEARCH.json").write_text(json.dumps(best, indent=1), encoding="utf-8")
    for n in names:
        print(f"{n:8s} max R_cert/eps found {best[n]['ratio']:.4f}  (eps {best[n].get('eps')}, counts {best[n].get('counts')})")


if __name__ == "__main__":
    main()
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

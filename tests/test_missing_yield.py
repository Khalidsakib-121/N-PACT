"""Regression tests for the missing-yield correction of release 1.1.0 (see CHANGELOG.md).

Rule: a calibration cell that is OBSERVED at its recommended rate but has no recorded yield (NaN, or the -inf used by the production
callers) counts as a FAILURE in rules (3), (4) and (5) (Supplement B, Proposition S32). The frozen module scored it as a success.
The released frozen copy equals the archived original (sha256 8d22507c...) except for a project name in line 1 (docstring), removed for
anonymous review. The archived original is not shipped; ARCHIVED holds checksums that were computed from it.

  python -I -B tests/test_missing_yield.py                  all tests (must pass); exit code 0 if all pass
  python -I -B tests/test_missing_yield.py --module frozen  the missing-yield tests on the frozen module (must FAIL; exit code 1)
  python -B -m pytest -p no:cacheprovider tests             the same tests with pytest, if it is installed (it is not required)"""
import ast
import hashlib
import importlib.util
import math
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
PATHS = {"frozen": REPO / "npact" / "frozen" / "v3_core.py", "corrected": REPO / "npact" / "evaluation" / "v3" / "v3_core.py"}
SHA = {"frozen": "08e6fe2593c928edb103804a35ebffb5347a56d8a8628f3e18d5b2904c9385a9",       # released copy; the archived original is 8d22507c...
       "corrected": "4ef7c2b31679fc7a6e57461f535c0ebdd26b07669402c4f9d787cc87144f2653"}
ARCHIVED = {"line_2_to_end": "a071900e77e2aab08e855511d8104956fb065702ee699d3f5018cbab64dc5d8c", "code": "c62be97744c1a712c32b9badb886d55848ac8fde298382b6131b61280d2b8576"}      # of the archived 8d22507c...
MISSING = (np.nan, -np.inf)
N_SEEDS = 3000
_M = {}


def load(which):
    if which not in _M:
        sp = importlib.util.spec_from_file_location(f"v3_core_{which}", PATHS[which]); m = importlib.util.module_from_spec(sp)
        sp.loader.exec_module(m); _M[which] = m
    return _M[which]


def uniform_law(A):
    return 1.0


# ------------------------------------------------------------------------------------------------ the toy with known thresholds
def toy():
    """One group: recommended rate 1, standard rate 0; cells 0-9 observed (A = 1), cells 10-19 not; margins 1..20; target 0; eps 0.2.
    All recorded yields are successes; the three observed cells with margins 8, 9, 10 have no recorded yield.
    Zero failures: (0 + 1)/(10 + 1) <= 0.2, so missing = success certifies every margin (threshold 1).
    Missing = failure: 2/11 <= 0.2 < 3/11, so at most one failure may stay above the threshold (threshold 10)."""
    G = 20; d = np.ones(G, int); A = np.r_[np.ones(10, int), np.zeros(10, int)]; s = np.arange(1.0, G + 1)
    Y = np.ones(G); miss = np.zeros(G, bool); miss[[7, 8, 9]] = True
    return s, d, A, Y, np.zeros(G), np.ones(G, bool), miss


def thresholds(K, s, d, A, Y, tau, sel, strata=None, eps=0.2, base=0, law=uniform_law):
    """(rule (3) threshold, rule (4) thresholds per group, rule (5) decisions and thresholds per cell)"""
    r3 = K.crc_fixedcount(s, d, A, Y, tau, sel, strata, base, eps)
    r4 = K.crc_fixedcount_percell(s, d, A, Y, tau, sel, strata, base, eps)[1]
    on, r5 = K.crc_restricted(s, d, A, Y, tau, sel, strata, base, eps, law, return_lambda=True)
    return r3, r4, on.tolist(), r5


def check_missing_is_failure(which):
    """the assertions that the frozen module must violate and the corrected module must satisfy"""
    K = load(which); s, d, A, Y, tau, sel, miss = toy()
    want = thresholds(load("frozen"), s, d, A, np.where(miss, tau - 1.0, Y), tau, sel)      # failures given as recorded low yields
    assert want[0] == 10.0 and want[1] == {(0, 1): 10.0}
    bad = []
    for v in MISSING:
        got = thresholds(K, s, d, A, np.where(miss, v, Y), tau, sel)
        for rule, g, w in (("rule (3)", got[0], want[0]), ("rule (4)", got[1], want[1]), ("rule (5) thresholds", got[3], want[3]),
                           ("rule (5) decisions", got[2], want[2])):
            if g != w:
                bad.append(f"{rule}, missing = {v}")
    return bad


def test_missing_observed_yield_is_failure():
    assert check_missing_is_failure("corrected") == []


def test_same_check_fails_on_frozen_module():
    bad = " | ".join(check_missing_is_failure("frozen"))
    for rule in ("rule (3)", "rule (4)", "rule (5) thresholds"):
        for v in MISSING:
            assert f"{rule}, missing = {v}" in bad, (rule, v)


# ------------------------------------------------------------------------------------------------ randomized instances
def instance(seed):
    """random instance with complete yields: 2-4 rates, 1-3 strata, tied margins in half of the seeds, random calibration subset"""
    r = np.random.default_rng(seed); G = int(r.integers(8, 60)); R = int(r.integers(2, 5)); base = R - 1
    A = r.integers(0, R, G); d = r.integers(0, R, G); st = r.integers(0, r.integers(1, 4), G) if seed % 3 else None
    s = r.normal(0, 1, G); s = np.round(s, 1) if seed % 2 else s; s = np.where(d == base, -np.inf, s)
    tau = r.normal(0, 1, G); Y = tau + r.normal(r.uniform(-0.5, 2.5), 1, G)
    if seed % 5 == 0:
        Y[r.random(G) < 0.1] = tau[0]; Y[0] = tau[0]                    # yields equal to the target (a success)
    sel = r.random(G) < r.uniform(0.4, 1.0); w = r.random(R + 1)
    law = uniform_law if seed % 4 else (lambda a, w=w, t=r.integers(0, 2, G): float(w[(a * t).sum() % (R + 1)] > 0.4))
    return s, d, A, Y, tau, sel, st, float(r.choice([0.1, 0.2, 0.3, 0.5])), base, law, r


def test_complete_yields_frozen_and_corrected_identical():
    """3,000 random complete-yield instances, rules (3), (4), (5): the two modules return identical thresholds and decisions"""
    F, C = load("frozen"), load("corrected"); fin = [0, 0, 0]
    for seed in range(N_SEEDS):
        s, d, A, Y, tau, sel, st, eps, base, law, _ = instance(seed)
        a, b = (thresholds(K, s, d, A, Y, tau, sel, st, eps, base, law) for K in (F, C))
        assert a == b, seed
        fin[0] += math.isfinite(a[0]); fin[1] += any(map(math.isfinite, a[1].values())); fin[2] += any(map(math.isfinite, a[3].values()))
    assert min(fin) > 0.2 * N_SEEDS, f"too few instances with a finite threshold: {fin}"     # the comparison is not vacuous


def test_missing_yields_off_the_recommended_rate_change_nothing():
    """missing yields only at cells NOT observed at their recommendation (the henrys 2018 5 m sensitivity): identical thresholds"""
    F, C = load("frozen"), load("corrected")
    for seed in range(500):
        s, d, A, Y, tau, sel, st, eps, base, law, r = instance(seed)
        off = (A != d) & (r.random(len(d)) < 0.5)
        for v in MISSING:
            Z = np.where(off, v, Y)
            assert thresholds(F, s, d, A, Z, tau, sel, st, eps, base, law) == thresholds(C, s, d, A, Z, tau, sel, st, eps, base, law), seed


def test_random_missing_yields_match_the_definition():
    """random missing yields (both encodings): the corrected module equals the frozen module fed with recorded failures, the threshold of
    rule (3) equals an exact-fraction recomputation written here, and it is never below the frozen (missing = success) threshold"""
    F, C = load("frozen"), load("corrected"); changed = 0
    for seed in range(1000):
        s, d, A, Y, tau, sel, st, eps, base, law, r = instance(seed); miss = r.random(len(d)) < 0.25
        want = thresholds(F, s, d, A, np.where(miss, tau - 1.0, Y), tau, sel, st, eps, base, law)
        for v in MISSING:
            Z = np.where(miss, v, Y); got = thresholds(C, s, d, A, Z, tau, sel, st, eps, base, law); assert got == want, seed
            old = F.crc_fixedcount(s, d, A, Z, tau, sel, st, base, eps); assert got[0] >= old; changed += got[0] != old
        assert want[0] == rule3_exact(s, d, A, Y, miss, tau, sel, st, eps, base), seed
    assert changed > 0


def rule3_exact(s, d, A, Y, miss, tau, sel, st, eps, base):
    g = {}
    for i in range(len(d)):
        if sel[i] and d[i] != base:
            g.setdefault((0 if st is None else int(st[i]), int(d[i])), []).append(i)
    k = {c: sum(A[i] == d[i] for i in m) for c, m in g.items()}; U = sum(len(m) - k[c] for c, m in g.items())
    if U == 0:
        return math.inf
    for lam in sorted({float(s[i]) for m in g.values() for i in m}):
        b = sum(Fraction(int(len(m) - k[c]), int(U)) * Fraction(1 + sum(bool(A[i] == d[i] and s[i] >= lam and (miss[i] or Y[i] < tau[i])) for i in m),
                                                               int(k[c]) + 1) for c, m in g.items())
        if b <= Fraction(str(eps)):
            return lam
    return math.inf


# ------------------------------------------------------------------------------------------------ the files themselves
def test_module_checksums():
    for k, p in PATHS.items():
        assert hashlib.sha256(p.read_bytes()).hexdigest() == SHA[k], k


def ser(n):
    """text form of an AST; empty fields are left out, so that it does not depend on the Python version"""
    if isinstance(n, list):
        return "[" + ",".join(map(ser, n)) + "]"
    if not isinstance(n, ast.AST):
        return repr(n)
    return type(n).__name__ + "(" + ",".join(f"{k}={ser(v)}" for k, v in ast.iter_fields(n) if v not in (None, [])) + ")"


def test_frozen_copy_has_the_code_of_the_archived_original():
    """the released frozen copy: lines 2 to the end are byte-identical to the archived original, and the AST without docstrings is identical"""
    b = PATHS["frozen"].read_bytes(); t = ast.parse(b.decode("utf-8"))
    assert hashlib.sha256(b.split(b"\n", 1)[1]).hexdigest() == ARCHIVED["line_2_to_end"]
    for n in ast.walk(t):
        if isinstance(n, (ast.Module, ast.FunctionDef, ast.ClassDef)) and ast.get_docstring(n, clean=False) is not None:
            n.body = n.body[1:]
    assert hashlib.sha256(ser(t).encode("utf-8")).hexdigest() == ARCHIVED["code"]


def test_code_differs_only_in_the_two_failure_lines():
    """apart from comments and docstrings, the corrected module equals the frozen one except for `fail` in _fc_cells and crc_restricted"""
    T = {}
    for k, p in PATHS.items():
        body = ast.parse(p.read_text(encoding="utf-8")).body
        for n in ast.walk(ast.Module(body=body, type_ignores=[])):
            if isinstance(n, (ast.FunctionDef, ast.ClassDef)) and ast.get_docstring(n) is not None:
                n.body = n.body[1:]
        T[k] = body
    assert len(T["frozen"]) == len(T["corrected"])
    diff = [(a, b) for a, b in zip(T["frozen"], T["corrected"]) if ast.dump(a) != ast.dump(b)]
    assert [a.name for a, _ in diff] == ["_fc_cells", "crc_restricted"]
    for a, b in diff:
        ua, ub = ast.unparse(a).splitlines(), ast.unparse(b).splitlines(); assert len(ua) == len(ub)
        ch = [(x.strip(), y.strip()) for x, y in zip(ua, ub) if x != y]
        assert len(ch) == 1 and ch[0][0].startswith("fail = ") and ch[0][1].startswith("fail = "), ch


def main():
    if "--module" in sys.argv:
        which = sys.argv[sys.argv.index("--module") + 1]; bad = check_missing_is_failure(which)
        for b in bad:
            print(f"[FAIL] {which} module scores a missing observed yield as a success: {b}")
        print(f"{which}: " + ("FAIL" if bad else "PASS")); return 1 if bad else 0
    rc = 0; tests = [(n, f) for n, f in globals().items() if n.startswith("test_")]
    for n, f in tests:
        try:
            f(); print(f"[PASS] {n}")
        except AssertionError as e:
            rc = 1; print(f"[FAIL] {n}: {e}")
    print(f"tests: {len(tests)}, " + ("ALL PASS" if rc == 0 else "SOME FAILED")); return rc


if __name__ == "__main__":
    sys.exit(main())

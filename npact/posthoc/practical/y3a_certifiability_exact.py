"""Y3a (Oracle, R6): exact DESIGN-ONLY certifiability curves for CertiN. Post hoc, exploratory; no outcome, no field data,
no simulation endpoint is read. Writes 03_oracle/r6/outputs/Y3A_CERTIFIABILITY.json (refuses overwrite).

Source equations (frozen R5 main text, sec_method_r4.tex / sec_d6_r4.tex): pooled rule (eq:lamhat), per-group rule
(eq:lamgroup), feasibility condition sum_g (u_g/u_+)/(k_g+1) <= eps (Supp. Lemma S-lem:v3feas), D6 objective (eq:d6J).
With ZERO observed failures the criterion of (eq:lamhat) equals sum_g (u_g/u_+)/(k_g+1) at every lambda, so a zero-failure
cut is certifiable iff that design-only sum is <= eps ("zero-failure certifiable"). k* = ceil(1/eps) - 1.

Parts (all exact rational arithmetic):
 A  one group of m calibration cells, all recommended one lower rate d (planning convention, as in D6), k observed at d:
    minimum m by allocation: OPT (D6 step point k = k*), EQ_R (balanced fixed-count over R design rates, R = 2..6; the
    group's count at d is floor(m/R) or ceil(m/R) by the random remainder: 'sure' needs floor >= k*, 'possible' ceil >= k*).
 B  G groups (G = 1..8), pooled rule: exact minimum TOTAL calibration size over all group-size vectors (dynamic programme on
    c(m) = min_k u (1/(k+1) - eps), u = m - k >= 1), OPT and EQ_R allocations; per-group rule needs G * m_min.
 C  certifiability PROBABILITY over the design (D2/D3 with Step-1 balanced counts: floor(n/R) per rate, +1 on a uniformly
    random subset of n mod R rates): a group of D = floor(rho n) of the stratum's n calibration cells recommended d has
    k ~ Hypergeometric(n, n_d, D); P(zero-failure certifiable) = P(k >= k* and D - k >= 1). Grid n, R in {2,4,6},
    rho in {1, 1/2, 1/4}; minimum n with P >= 0.5 / 0.8 / 0.9.
 D  planning-model utility (ARTIFICIAL planning model, eq:d6J, one group, Delta constant): failure prob r per observed
    cell, S ~ Bin(k, r), f*(k) = max f with (f+1)/(k+1) <= eps; full-certificate probability P_all(k) = P(S <= f*(k));
    expected full-certified share of the group P_all(k) (m - k)/m; k_J = argmax_k P_all(k)(m - k) (exhaustive) vs EQ_R.
Self-tests (gating; written first into the output):
 S1 rule (eq:lamhat) implemented from the text on explicit small configurations (G <= 2, k, u <= 5, random margins) with zero
    observed failures: prescribes >= 1 cell iff the design-only sum <= eps. NEGATIVE CONTROL in the same check: the rule
    without its +1 terms must prescribe in >= 1 configuration where the sum exceeds eps.
 S2 part-B DP minimum equals brute force over all size vectors (G <= 3, m <= 16); NC: DP without +1 must differ.
 S3 hypergeometric pmf by binomial coefficients equals brute-force subset enumeration (n <= 10); NC: binomial
    (with-replacement) pmf must differ on >= 1 case.
"""
import hashlib
import itertools
import json
import sys
from fractions import Fraction as Fr
from functools import lru_cache
from math import comb, ceil
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "outputs" / "Y3A_CERTIFIABILITY.json"
NS = "R6"
assert NS == "R6"
assert not OUT.exists(), "output exists; refusing to overwrite"
EPS = {"0.20": Fr(1, 5), "0.10": Fr(1, 10)}
EPS_CONTEXT = {"0.25": Fr(1, 4), "0.05": Fr(1, 20)}
ALL_EPS = {**EPS, **EPS_CONTEXT}
RS = (2, 3, 4, 5, 6)


def kstar(eps):
    return ceil(1 / eps) - 1


def feas_sum(groups):  # groups: list of (k, u)
    U = sum(u for _, u in groups)
    if U == 0:
        return None
    return sum(Fr(u, U) / (k + 1) for k, u in groups)


# ---------------- self-tests ----------------
def rule_lamhat(groups, margins_unobs, margins_obs, eps, plus1=True):
    """Rule (eq:lamhat) with zero observed failures. Returns number of prescribed unobserved cells."""
    U = sum(u for _, u in groups)
    lam = sorted(set([m for ms in margins_unobs for m in ms] + [m for ms in margins_obs for m in ms])) + [float("inf")]
    for L in lam:  # smallest qualifying lambda
        if plus1:
            crit = sum(Fr(u, U) * Fr(0 + 1, k + 1) for k, u in groups)
        else:
            crit = sum(Fr(u, U) * (Fr(0, k) if k > 0 else Fr(0)) for k, u in groups)
        if crit <= eps:
            return sum(1 for ms in margins_unobs for m in ms if m >= L)
    return 0


rng = np.random.default_rng(np.random.SeedSequence(int.from_bytes(hashlib.sha256(f"{NS}|Y3a|S1".encode()).digest()[:16], "little")))
s1_fail, s1_nc_breach, s1_n = 0, 0, 0
for G in (1, 2):
    for ks in itertools.product(range(0, 6), repeat=G):
        for us in itertools.product(range(1, 6), repeat=G):
            groups = list(zip(ks, us))
            mu = [list(rng.normal(size=u)) for u in us]
            mo = [list(rng.normal(size=k)) for k in ks]
            for eps in ALL_EPS.values():
                s1_n += 1
                fs = feas_sum(groups)
                n4 = rule_lamhat(groups, mu, mo, eps, True)
                if (n4 >= 1) != (fs <= eps):
                    s1_fail += 1
                n0 = rule_lamhat(groups, mu, mo, eps, False)
                if n0 >= 1 and fs > eps:
                    s1_nc_breach += 1


@lru_cache(maxsize=None)
def cfun(m, eps, alloc):
    """min over allowed k of u (1/(k+1) - eps), u = m - k >= 1; None if no allowed k."""
    if alloc == "OPT":
        ks = range(0, m)
    else:
        R = int(alloc[2:])
        ks = [m // R] if m - m // R >= 1 else []
    vals = [(m - k) * (Fr(1, k + 1) - eps) for k in ks]
    return min(vals) if vals else None


def cfun_noplus1(m, eps, alloc):
    ks = range(0, m) if alloc == "OPT" else [m // int(alloc[2:])]
    vals = [(m - k) * (Fr(0) - eps) for k in ks if m - k >= 1]
    return min(vals) if vals else None


def dp_min_total(G, eps, alloc, Tmax, cf=cfun, Mmax=None):
    INF = None
    Mmax = Tmax if Mmax is None else Mmax
    best = [dict() for _ in range(G + 1)]
    best[0][0] = Fr(0)
    for g in range(1, G + 1):
        for T0, v0 in best[g - 1].items():
            for m in range(1, min(Mmax, Tmax - T0) + 1):
                c = cf(m, eps, alloc)
                if c is None:
                    continue
                T = T0 + m
                v = v0 + c
                if T not in best[g] or v < best[g][T]:
                    best[g][T] = v
    feas = sorted(T for T, v in best[G].items() if v <= 0)
    return feas[0] if feas else INF


def brute_min_total(G, eps, alloc, Mmax, cf=cfun):
    best = None
    for ms in itertools.product(range(1, Mmax + 1), repeat=G):
        cs = [cf(m, eps, alloc) for m in ms]
        if any(c is None for c in cs):
            continue
        if sum(cs) <= 0 and (best is None or sum(ms) < best):
            best = sum(ms)
    return best


s2_fail, s2_n, s2_nc_differ = 0, 0, 0
for G in (1, 2, 3):
    for eps in ALL_EPS.values():
        for alloc in ("OPT", "EQ2", "EQ4"):
            b = brute_min_total(G, eps, alloc, 16)
            d = dp_min_total(G, eps, alloc, 16 * G, Mmax=16)
            s2_n += 1
            if b != d:
                s2_fail += 1
            if dp_min_total(G, eps, alloc, 16 * G, cfun_noplus1, Mmax=16) != b:
                s2_nc_differ += 1


def hyp_pmf(n, K, D, k):
    if k < 0 or k > K or D - k < 0 or D - k > n - K:
        return Fr(0)
    return Fr(comb(K, k) * comb(n - K, D - k), comb(n, D))


s3_fail, s3_n, s3_nc_differ = 0, 0, 0
for n in range(2, 11):
    for K in range(0, n + 1):
        for D in range(1, n + 1):
            pop = [1] * K + [0] * (n - K)
            cnt = {}
            tot = 0
            for c in itertools.combinations(range(n), D):
                s = sum(pop[i] for i in c)
                cnt[s] = cnt.get(s, 0) + 1
                tot += 1
            for k in range(0, D + 1):
                s3_n += 1
                if Fr(cnt.get(k, 0), tot) != hyp_pmf(n, K, D, k):
                    s3_fail += 1
                binp = Fr(comb(D, k)) * Fr(K, n) ** k * (1 - Fr(K, n)) ** (D - k)
                if binp != hyp_pmf(n, K, D, k):
                    s3_nc_differ += 1

SELF = {"S1_n": s1_n, "S1_fail": s1_fail, "S1_nc_breach_no_plus1": s1_nc_breach,
        "S2_n": s2_n, "S2_fail": s2_fail, "S2_nc_differ": s2_nc_differ,
        "S3_n": s3_n, "S3_fail": s3_fail, "S3_nc_differ": s3_nc_differ}
SELF["PASS"] = (s1_fail == 0 and s2_fail == 0 and s3_fail == 0)
SELF["DISCRIMINATING"] = (s1_nc_breach > 0 and s2_nc_differ > 0 and s3_nc_differ > 0)
print("selftest", SELF)
if not (SELF["PASS"] and SELF["DISCRIMINATING"]):
    OUT.write_text(json.dumps({"selftest": SELF, "verdict": "SELFTEST FAIL"}, indent=1), encoding="utf-8")
    sys.exit(3)

# ---------------- part A ----------------
A = {}
for ek, eps in ALL_EPS.items():
    ks = kstar(eps)
    row = {"k_star": ks, "OPT_m_min": ks + 1}
    for R in RS:
        row[f"EQ{R}_m_min_sure"] = R * ks           # floor(m/R) >= k*, and u >= 1 holds since R >= 2
        row[f"EQ{R}_m_min_possible"] = R * (ks - 1) + 1 if ks >= 1 else 1
    A[ek] = row

# ---------------- part B ----------------
B = {}
for ek, eps in ALL_EPS.items():
    for alloc in ["OPT"] + [f"EQ{R}" for R in RS]:
        m1 = A[ek]["OPT_m_min"] if alloc == "OPT" else A[ek][f"{alloc}_m_min_sure"]
        for G in range(1, 9):
            T = dp_min_total(G, eps, alloc, G * m1)
            B[f"{ek}|{alloc}|G{G}"] = {"pooled_min_total": T, "per_group_rule_min_total": G * m1,
                                       "equal_groups_attain": T == G * m1}

# ---------------- part C ----------------
def p_cert(n, R, rho, eps):
    ks = kstar(eps)
    D = int(Fr(rho) * n) if rho != 1 else n
    if D < 1:
        return Fr(0)
    base, rem = divmod(n, R)
    tot = Fr(0)
    # the count at d is base+1 with probability rem/R (uniform subset of rem rates gets +1), else base
    for nd, w in ((base + 1, Fr(rem, R)), (base, Fr(R - rem, R))):
        if w == 0:
            continue
        p = sum(hyp_pmf(n, nd, D, k) for k in range(ks, D) if D - k >= 1)
        tot += w * p
    return tot


NGRID = list(range(5, 61)) + list(range(62, 201, 2)) + list(range(205, 401, 5))
C = {}
for ek, eps in EPS.items():
    for R in (2, 4, 6):
        for rho in ("1", "1/2", "1/4"):
            r = Fr(rho)
            curve = {n: p_cert(n, R, r, eps) for n in NGRID}
            mins = {}
            for th in ("1/2", "4/5", "9/10"):
                ok = [n for n in NGRID if curve[n] >= Fr(th)]
                mins[th] = ok[0] if ok else None
            C[f"{ek}|R{R}|rho{rho}"] = {"min_n": mins,
                                        "curve": {str(n): [str(v), float(v)] for n, v in curve.items()}}

# ---------------- part D ----------------
def fstar(k, eps):
    fs = [f for f in range(0, k + 1) if Fr(f + 1, k + 1) <= eps]
    return max(fs) if fs else None


def p_all(k, r, eps):
    f = fstar(k, eps)
    if f is None:
        return Fr(0)
    return sum(Fr(comb(k, s)) * r ** s * (1 - r) ** (k - s) for s in range(0, f + 1))


MGRID = (5, 10, 15, 20, 30, 40, 60, 80, 120, 160, 240)
RGRID = {"0.05": Fr(1, 20), "0.10": Fr(1, 10), "0.20": Fr(1, 5)}
Dd = {}
for ek, eps in EPS.items():
    for rk, r in RGRID.items():
        for m in MGRID:
            J = [(p_all(k, r, eps) * (m - k), k) for k in range(0, m)]
            Jmax = max(J)[0]
            kJ = min(k for v, k in J if v == Jmax)
            row = {"k_J": kJ, "P_all_kJ": float(p_all(kJ, r, eps)), "share_kJ": float(p_all(kJ, r, eps) * Fr(m - kJ, m)),
                   "k_J_is_step_point": kJ == ceil((fstar(kJ, eps) + 1) / eps) - 1 if fstar(kJ, eps) is not None else None}
            for R in RS:
                k = m // R
                row[f"EQ{R}_k"] = k
                row[f"EQ{R}_share"] = float(p_all(k, r, eps) * Fr(m - k, m))
            Dd[f"{ek}|r{rk}|m{m}"] = row

out = {"schema": "Y3A_CERTIFIABILITY_v1", "namespace": NS,
       "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
       "label": "post hoc, exploratory; design-only; part D uses an ARTIFICIAL planning model (not a result)",
       "selftest": SELF, "A_single_group_min_m": A, "B_groups_min_total": B, "C_probability_curves": C,
       "D_planning_utility": Dd, "verdict": "COMPUTED"}
OUT.write_text(json.dumps(out, indent=1), encoding="utf-8")
print("wrote", OUT.name, hashlib.sha256(OUT.read_bytes()).hexdigest())
sys.exit(0)

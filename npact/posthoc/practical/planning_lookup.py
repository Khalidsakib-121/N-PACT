"""Planning lookup for N-PACT trials: design-only (outcome-free) certifiability.

Post hoc, exploratory. Reads NO yield, NO field data and NO simulation endpoint.

The exact tools are taken from 03_oracle/r6/y3a_certifiability_exact.py (READ-ONLY). That file runs its own
self-tests and refuses to run when its output exists, so it is not imported. Instead its function definitions
(kstar, feas_sum, hyp_pmf, p_cert, cfun, dp_min_total) are parsed with `ast` and executed verbatim in an
isolated namespace. They are cross-checked against its archived output (03_oracle/r6/outputs/Y3A_CERTIFIABILITY.json).

Extension added here (multi-stratum pooled rule, float convolution):
  A stratified farm trial (D3 with Step-1 balanced counts within each stratum; one stratum = D2) has S equal strata.
  Each stratum has n_s calibration cells, R design rates in balanced counts (floor(n_s/R) per rate, +1 on a random
  subset of n_s mod R rates, as in y3a part C), and D = floor(rho * n_s) cells recommended ONE lower rate d.
  k_s ~ Hypergeometric(n_s, n_{s,d}, D), independent across strata; u_s = D - k_s.
  Zero-failure feasibility of the pooled rule (eq:lamhat) <=> u_+ >= 1 and sum_s u_s (1/(k_s+1) - eps) <= 0
  (Supplement Lemma S-lem:v3feas). This is an UPPER bound on the probability of any cut, given the groups.
  Planning column (ARTIFICIAL model, eq:d6J convention): each observed cell fails independently w.p. r, S_s ~ Bin(k_s, r);
  full-cut probability P_all = P(u_+ >= 1, sum_s u_s ((S_s+1)/(k_s+1) - eps) <= 0). r = 0 equals feasibility.
Self-tests (gating): T1 S=1 float == exact p_cert (Fraction) on a grid; T2 S=2 float == exact brute enumeration with
Fractions on small n; T3 real-trial groups reproduce the ledgered pooled bound 0.2045 (H18G-all-cb);
T4 cross-check of y3a functions against the archived Y3A json; NC: dropping the +1 (using k_s instead of k_s+1)
must change >= 1 probability.
Writes Updates/practical/outputs/PLANNING_LOOKUP.json and .csv files.
"""
import ast
import csv
import hashlib
import itertools
import json
import sys
from fractions import Fraction as Fr
from functools import lru_cache
from math import ceil, comb, floor
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1])); import _paths as PP  # noqa: E402  [release] repository-relative paths
Y3A = Path(__file__).resolve().parent / "y3a_certifiability_exact.py"   # [release] byte copy (was an absolute path)
Y3A_JSON = PP.FROZEN_IN / "practical" / "Y3A_CERTIFIABILITY.json.gz"   # [release] archived output, gzip copy
OUTD = PP.out_dir("practical")   # [release] output folder

# ---------- load the exact y3a functions verbatim ----------
src = Y3A.read_text(encoding="utf-8")
tree = ast.parse(src)
WANT = {"kstar", "feas_sum", "hyp_pmf", "p_cert", "cfun", "dp_min_total"}
mod = ast.Module(body=[n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in WANT], type_ignores=[])
NSY = {"Fr": Fr, "comb": comb, "ceil": ceil, "lru_cache": lru_cache}
exec(compile(mod, str(Y3A), "exec"), NSY)
kstar, feas_sum, hyp_pmf, p_cert, dp_min_total = (NSY[k] for k in ("kstar", "feas_sum", "hyp_pmf", "p_cert", "dp_min_total"))
Y3A_SHA = hashlib.sha256(Y3A.read_bytes()).hexdigest()

TRAIN_SHARE = 0.30          # V3P-train (ledger: 30%)
CELL_HA = 0.15              # 50 m x 30 m design cells on the Montana trial (DATA-hL x DATA-hW)
TOL = 1e-10                 # see the minimum-positive-sum argument in C_practical_significance.md
PMIN = 1e-15                # pmf atoms below this are dropped (mass lost reported)


@lru_cache(maxsize=None)
def hyp_vec(n, K, D):
    """float pmf of k ~ Hyp(n, K, D), computed from the exact y3a hyp_pmf."""
    lo, hi = max(0, D - (n - K)), min(K, D)
    ks = np.arange(lo, hi + 1)
    ps = np.array([float(hyp_pmf(n, K, D, int(k))) for k in ks])
    return ks, ps


def stratum_atoms(n, R, D, eps, r, plus1=True):
    """atoms (c, uzero, prob) of one stratum's contribution c = u((S+1)/(k+1) - eps)."""
    base, rem = divmod(n, R)
    cs, uz, ps = [], [], []
    for nd, w in ((base + 1, rem / R), (base, (R - rem) / R)):
        if w == 0:
            continue
        ks, pk = hyp_vec(n, nd, D)
        for k, p in zip(ks, pk):
            p = p * w
            if p < PMIN:
                continue
            k = int(k)
            u = D - k
            den = (k + 1) if plus1 else max(k, 1)
            if r == 0:
                sv, sp = [0], [1.0]
            else:
                sv = list(range(0, k + 1))
                sp = [comb(k, s) * r ** s * (1 - r) ** (k - s) for s in sv]
            for s, q in zip(sv, sp):
                pq = p * q
                if pq < PMIN:
                    continue
                num = (s + 1) if plus1 else s
                cs.append(u * (num / den - eps))
                uz.append(u == 0)
                ps.append(pq)
    cs, uz, ps = np.array(cs), np.array(uz), np.array(ps)
    # merge identical c values (rounded) to keep convolutions small
    key = np.round(cs, 11)
    order = np.lexsort((uz, key))
    key, uz, ps = key[order], uz[order], ps[order]
    brk = np.ones(len(key), bool)
    brk[1:] = (key[1:] != key[:-1]) | (uz[1:] != uz[:-1])
    idx = np.cumsum(brk) - 1
    P = np.bincount(idx, weights=ps)
    return key[brk], uz[brk], P


def combine(a, b):
    ca, za, pa = a
    cb, zb, pb = b
    c = (ca[:, None] + cb[None, :]).ravel()
    z = (za[:, None] & zb[None, :]).ravel()
    p = (pa[:, None] * pb[None, :]).ravel()
    keep = p >= PMIN * 1e-3
    c, z, p = c[keep], z[keep], p[keep]
    key = np.round(c, 11)
    order = np.lexsort((z, key))
    key, z, p = key[order], z[order], p[order]
    brk = np.ones(len(key), bool)
    brk[1:] = (key[1:] != key[:-1]) | (z[1:] != z[:-1])
    idx = np.cumsum(brk) - 1
    return key[brk], z[brk], np.bincount(idx, weights=p)


def p_feasible(n_s, S, R, rho, eps, r=0.0, plus1=True):
    """P(u_+>=1 and pooled criterion with S_s failures <= eps), S equal independent strata."""
    D = int(floor(rho * n_s + 1e-12))
    if D < 1 or n_s < R:
        return 0.0, 0.0
    at = stratum_atoms(n_s, R, D, eps, r, plus1)
    mass1 = float(at[2].sum())
    halves = [S // 2, S - S // 2]
    parts = []
    for h in halves:
        if h == 0:
            parts.append((np.array([0.0]), np.array([True]), np.array([1.0])))
            continue
        acc = at
        for _ in range(h - 1):
            acc = combine(acc, at)
        parts.append(acc)
    (c1, z1, p1), (c2, z2, p2) = parts
    # P(c1 + c2 <= TOL)
    o = np.argsort(c2)
    c2s, p2s = c2[o], np.cumsum(p2[o])
    pos = np.searchsorted(c2s, TOL - c1, side="right")
    tot = float(np.sum(p1 * np.where(pos > 0, p2s[np.maximum(pos - 1, 0)], 0.0)))
    pz = float(p1[z1].sum() * p2[z2].sum())       # all strata u = 0 (c = 0): nothing to certify
    lost = 1.0 - mass1 ** S
    return max(0.0, tot - pz), lost


# ---------------- self-tests ----------------
SELF = {}
# T1: S=1, r=0 float vs exact p_cert (y3a)
t1_fail, t1_max = 0, 0.0
for eps in (Fr(1, 5), Fr(1, 10)):
    for R in (2, 3, 4, 5, 6):
        for rho in (Fr(1), Fr(1, 2), Fr(1, 4)):
            for n in (8, 13, 20, 27, 40, 55, 80, 120, 175):
                ex = float(p_cert(n, R, rho, eps))
                fl, _ = p_feasible(n, 1, R, float(rho), float(eps))
                t1_max = max(t1_max, abs(ex - fl))
                if abs(ex - fl) > 1e-9:
                    t1_fail += 1
SELF["T1_S1_vs_exact_pcert_fail"] = t1_fail
SELF["T1_maxabs"] = t1_max


# T2: S=2 brute exact with Fractions (r=0 and r=1/10), small n
def brute2(n, R, rho, eps, r, plus1=True):
    D = int(Fr(rho) * n)
    base, rem = divmod(n, R)
    dist = {}
    for nd, w in ((base + 1, Fr(rem, R)), (base, Fr(R - rem, R))):
        if w == 0:
            continue
        for k in range(0, D + 1):
            pk = hyp_pmf(n, nd, D, k)
            if pk == 0:
                continue
            for s in range(0, k + 1):
                ps = Fr(comb(k, s)) * r ** s * (1 - r) ** (k - s) if r != 0 else (Fr(1) if s == 0 else Fr(0))
                if ps == 0:
                    continue
                dist[(k, s)] = dist.get((k, s), Fr(0)) + w * pk * ps
    tot = Fr(0)
    for (a, pa), (b, pb) in itertools.product(dist.items(), repeat=2):
        (k1, s1), (k2, s2) = a, b
        u1, u2 = D - k1, D - k2
        if u1 + u2 == 0:
            continue
        d1, d2 = (k1 + 1, k2 + 1) if plus1 else (max(k1, 1), max(k2, 1))
        n1, n2 = (s1 + 1, s2 + 1) if plus1 else (s1, s2)
        if u1 * (Fr(n1, d1) - eps) + u2 * (Fr(n2, d2) - eps) <= 0:
            tot += pa * pb
    return tot


t2_fail, t2_n, t2_max, nc_differ = 0, 0, 0.0, 0
for eps in (Fr(1, 5), Fr(1, 10)):
    for R in (2, 3, 4):
        for rho in (Fr(1), Fr(1, 2)):
            for n in (6, 9, 12, 16, 22):
                for r in (Fr(0), Fr(1, 10)):
                    t2_n += 1
                    ex = float(brute2(n, R, rho, eps, r))
                    fl, _ = p_feasible(n, 2, R, float(rho), float(eps), float(r))
                    t2_max = max(t2_max, abs(ex - fl))
                    if abs(ex - fl) > 1e-9:
                        t2_fail += 1
                    fl0, _ = p_feasible(n, 2, R, float(rho), float(eps), float(r), plus1=False)
                    if abs(fl0 - fl) > 1e-9:
                        nc_differ += 1
SELF.update({"T2_S2_vs_brute_n": t2_n, "T2_fail": t2_fail, "T2_maxabs": t2_max, "NC_no_plus1_differs": nc_differ})
# T3: real trial groups (H18G): group a D=1,k=0 (u=1); group b D=26,k=5 (u=21)
cb = feas_sum([(0, 1), (5, 21)])
SELF["T3_real_pooled_bound"] = [str(cb), float(cb)]
SELF["T3_ok"] = abs(float(cb) - 0.20454545454545453) < 1e-12
SELF["T3_one_more_observed_cell"] = [str(feas_sum([(0, 1), (6, 20)])), float(feas_sum([(0, 1), (6, 20)]))]
# T4: against archived Y3A
y3 = json.loads(__import__("gzip").open(Y3A_JSON, "rt", encoding="utf-8").read())   # [release]
t4_fail = 0
for key, rec in y3["C_probability_curves"].items():
    ek, Rk, rk = key.split("|")
    for nstr in ("20", "40", "100", "200"):
        if nstr in rec["curve"]:
            v = float(p_cert(int(nstr), int(Rk[1:]), Fr(rk[3:]), Fr(ek)))
            if abs(v - rec["curve"][nstr][1]) > 1e-12:
                t4_fail += 1
SELF["T4_vs_archived_Y3A_fail"] = t4_fail
SELF["PASS"] = t1_fail == 0 and t2_fail == 0 and SELF["T3_ok"] and t4_fail == 0
SELF["DISCRIMINATING"] = nc_differ > 0
print("selftest", SELF)
if not (SELF["PASS"] and SELF["DISCRIMINATING"]):
    (OUTD / "PLANNING_LOOKUP.json").write_text(json.dumps({"selftest": SELF, "verdict": "SELFTEST FAIL"}, indent=1))
    sys.exit(3)

# ---------------- lookup table ----------------
RATES = (3, 4, 5, 6)
STRATA = (1, 2, 3, 4)
NCELLS = (100, 150, 200, 300, 400, 500, 700, 1000)
EPSS = {"0.10": 0.10, "0.20": 0.20}
RHOS = {"1": 1.0, "1/2": 0.5, "1/4": 0.25}
RFAIL = (0.0, 0.05, 0.10)


def n_strat(N, S):
    ncal = int(floor((1 - TRAIN_SHARE) * N))
    return ncal, ncal // S


rows = []
max_lost = 0.0
for ek, eps in EPSS.items():
    ks = kstar(Fr(ek))
    for R in RATES:
        for S in STRATA:
            for rk, rho in RHOS.items():
                for N in NCELLS:
                    ncal, ns = n_strat(N, S)
                    # deterministic design-only rule-out (main text): n_cal_{s,d} + 1 < 1/eps for every s,d
                    max_per_rate = -(-ns // R)
                    ruled_out = (max_per_rate + 1) < 1 / eps - 1e-12
                    rec = {"eps": ek, "rates": R, "strata": S, "rho": rk, "cells": N, "trial_ha": round(N * CELL_HA, 1),
                           "cal_cells": ncal, "cal_per_stratum": ns, "cal_per_rate_per_stratum": ns // R,
                           "recommended_lower_per_stratum": int(floor(rho * ns + 1e-12)), "k_star": ks,
                           "sure_ruleout": ruled_out}
                    for r in RFAIL:
                        p, lost = p_feasible(ns, S, R, rho, eps, r)
                        max_lost = max(max_lost, lost)
                        rec["P_feas" if r == 0 else f"P_full_r{r:.2f}"] = round(p, 4)
                    rows.append(rec)
    print("done eps", ek)

# minimum total cells for P_feas >= 0.5 / 0.8 / 0.9 (r = 0), grid step 10 up to 3000
NGRID = list(range(20, 3001, 10))
mins = []
for ek, eps in EPSS.items():
    for R in RATES:
        for S in STRATA:
            for rk, rho in RHOS.items():
                res = {"eps": ek, "rates": R, "strata": S, "rho": rk}
                need = {0.5: None, 0.8: None, 0.9: None}
                for N in NGRID:
                    _, ns = n_strat(N, S)
                    p, _ = p_feasible(ns, S, R, rho, eps)
                    for th in need:
                        if need[th] is None and p >= th:
                            need[th] = N
                    if need[0.9] is not None:
                        break
                for th, v in need.items():
                    res[f"minN_P{int(th*100)}"] = v
                    res[f"minHa_P{int(th*100)}"] = None if v is None else round(v * CELL_HA, 1)
                # risk-control-oriented design (D6, planning convention): k* observed + >=1 unobserved per zone,
                # one zone per stratum; pooled exact minimum from y3a dp (OPT allocation)
                tmin = dp_min_total(S, Fr(ek), "OPT", S * (kstar(Fr(ek)) + 1))
                res["D6_min_cal_cells"] = tmin
                res["D6_min_total_cells"] = ceil(tmin / (1 - TRAIN_SHARE))
                mins.append(res)
    print("mins done", ek)

out = {"schema": "NPACT_PLANNING_LOOKUP_v1", "label": "post hoc, exploratory, design-only; P_full columns use an ARTIFICIAL planning failure model",
       "y3a_source_sha256": Y3A_SHA, "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
       "assumptions": {"train_share": TRAIN_SHARE, "cell_ha": CELL_HA, "strata": "equal size, one lower recommended rate per stratum",
                       "rates": "balanced within stratum (floor(n/R), +1 on random n mod R rates)", "tol": TOL, "pmin": PMIN},
       "max_mass_dropped": max_lost, "selftest": SELF, "lookup": rows, "min_cells": mins}
(OUTD / "PLANNING_LOOKUP.json").write_text(json.dumps(out, indent=1), encoding="utf-8")
with open(OUTD / "planning_lookup.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)
with open(OUTD / "planning_min_cells.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(mins[0].keys()))
    w.writeheader()
    w.writerows(mins)
print("max mass dropped", max_lost)
print("wrote", OUTD)
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

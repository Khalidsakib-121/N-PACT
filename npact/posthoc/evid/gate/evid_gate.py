"""Count-gated pooled rule on stored second-generator worlds (EVID_SPEC_T4.md; post hoc, exploratory, not blind).
Rules: (3) pooled, (4) per group, (a) and (b) count-gated pooled with the gate k >= ceil(1/eps) - 1.

  full run    : python -I -B evid_gate.py --cells <Y1_ARM_CELLS...csv.gz> --stored <H1_cheap rows_...jsonl.gz>
  compact run : python -I -B evid_gate.py --worlds EVID_T4_WORLDS.csv.gz --out <folder>
The compact file has one line per world and level: the calibration cells recommended a lower rate, in ascending order of margin. The rules
use only this order. A cell is three characters: stratum, recommended rate index, status (e/E eligible, o/O observed; capital = shortfall);
'=' joins cells with equal margins. The standard rate is index 4 and one index step is 40 kg N/ha."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
FE = {"0.1": Fraction(1, 10), "0.2": Fraction(1, 5)}; RULES = ("r3", "r4", "ga", "gb"); BASE, STEP = 4, 40.0
DIFFS = (("ga", "r3"), ("gb", "r3"), ("ga", "r4"), ("gb", "r4"), ("r4", "r3"), ("gb", "ga"))
GROUPS = {"all60": ("D1", "D2", "D3", "D4", "D5"), "D1-D4": ("D1", "D2", "D3", "D4"), "D1-D2": ("D1", "D2"), "D3-D4": ("D3", "D4"), "D5": ("D5",)}
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()


# ------------------------------------------------------------------ rules; cells = list of (margin rank, group, observed, shortfall)
def counts(cells):
    c = defaultdict(lambda: [0, 0, 0])                     # |D|, k, u
    for _, g, obs, _ in cells:
        c[g][0] += 1; c[g][1 if obs else 2] += 1
    return {g: tuple(v) for g, v in c.items()}


def gate(cnt, eps):
    """the gate sees the counts (|D|, k, u) and eps only"""
    kmin = math.ceil(1 / eps) - 1
    return frozenset(g for g, (_, k, _) in cnt.items() if k >= kmin)


def threshold(cells, cnt, K, denom, eps):
    """smallest margin rank with sum over K of (u / denom)(observed shortfalls at or above it + 1)/(k + 1) <= eps; None = defer"""
    if denom == 0 or sum(cnt[g][2] for g in K) == 0:
        return None
    L = math.lcm(*[cnt[g][1] + 1 for g in K]); w = {g: cnt[g][2] * (L // (cnt[g][1] + 1)) for g in K}; lhs = sum(w.values()); best = None
    for r in sorted({c[0] for c in cells}, reverse=True):  # descending: the left side grows, so the last passing rank is the minimum
        lhs += sum(w[g] for q, g, obs, sf in cells if q == r and obs and sf and g in K)
        if lhs * eps.denominator > eps.numerator * denom * L:
            break
        best = r
    return best


def per_group(cells, cnt, eps):
    out = {}
    for g, (_, k, _) in cnt.items():
        nf, best = 0, None
        for r in sorted({c[0] for c in cells if c[1] == g}, reverse=True):
            nf += sum(1 for q, h, obs, sf in cells if q == r and h == g and obs and sf)
            if Fraction(nf + 1, k + 1) > eps:
                break
            best = r
        out[g] = best
    return out


def decide(cells, eps, rules=RULES):
    cnt = counts(cells); U = sum(v[2] for v in cnt.values()); allg = frozenset(cnt); thr = {}
    if "r3" in rules:
        t = threshold(cells, cnt, allg, U, eps); thr["r3"] = {g: t for g in allg}
    if "r4" in rules:
        thr["r4"] = per_group(cells, cnt, eps)
    if "ga" in rules or "gb" in rules:
        K = gate(cnt, eps)
        for flip in (False, True):                         # assertion: the gate does not change when every outcome is set to 0 or to 1
            assert gate(counts([(q, g, o, flip) for q, g, o, _ in cells]), eps) == K
        for nm, den in (("ga", sum(cnt[g][2] for g in K)), ("gb", U)):
            t = threshold(cells, cnt, K, den, eps); thr[nm] = {g: (t if g in K else None) for g in allg}
    return {nm: [t[g] is not None and q >= t[g] for q, g, _, _ in cells] for nm, t in thr.items()}, cnt, U


def endpoints(cells, on, U, ncal):
    ncut = [(c, x) for c, x in zip(cells, on) if x]; el = [c for c, _ in ncut if not c[2]]
    return (sum(c[3] for c in el) / U if U else 0.0, sum(STEP * (BASE - int(c[1][1])) for c in el) / ncal, float(bool(ncut)))


# ------------------------------------------------------------------ input
def build(cells_fp, out):
    W = defaultdict(list); ncal = defaultdict(int)
    with gzip.open(cells_fp, "rt", encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            if r["cal"] != "1":
                continue
            k = (r["config"], int(r["rep"]), r["eps"]); ncal[k] += 1
            if r["g"] != "-inf":
                o = r["A_assigned"] == r["d_rec"]; assert len(r["stratum"]) == len(r["d_rec"]) == 1 and (r["in_U"] == "1") != o
                W[k].append((float(r["g"]), r["stratum"] + r["d_rec"] + ("oO" if o else "eE")[int(r["fail_d"])]))
    raw = ["config,rep,eps,n_cal,cells_by_ascending_margin"]
    for k in sorted(ncal):
        v = sorted(W[k], key=lambda x: (x[0], x[1])); s = "".join(("=" if i and v[i - 1][0] == x[0] else "") + x[1] for i, x in enumerate(v))
        raw.append(f"{k[0]},{k[1]},{k[2]},{ncal[k]},{s}")
    with open(out, "wb") as fh, gzip.GzipFile(filename="", mode="wb", fileobj=fh, compresslevel=9, mtime=0) as g:
        g.write(("\n".join(raw) + "\n").encode())


def load(fp):
    W = {}
    with gzip.open(fp, "rt", encoding="utf-8") as f:
        for r in csv.DictReader(f):
            s, i, rank, cells = r["cells_by_ascending_margin"], 0, 0, []
            while i < len(s):
                if s[i] == "=":
                    i += 1
                else:
                    rank += 1
                cells.append((rank, s[i:i + 2], s[i + 2] in "oO", s[i + 2] in "EO")); i += 3
            W[(r["config"], int(r["rep"]), r["eps"])] = (cells, int(r["n_cal"]))
    return W


# ------------------------------------------------------------------ estimator of Table S21
def tint(x):
    x = np.asarray(x, float); G = len(x); m = float(x.mean()); h = float(stats.t.ppf(0.975, G - 1)) * float(x.std(ddof=1)) / math.sqrt(G)
    return {"pt": m, "lo": m - h, "hi": m + h, "G": G}


def clustered(keys, val):
    c = defaultdict(list)
    for k in keys:
        c[(k[0].split("|")[0], k[1])].append(val(k))
    return tint([float(np.mean(v)) for _, v in sorted(c.items())])


def selftest():
    # worked example of the main text: ten cells, four observed, one shortfall at the lowest observed margin; six eligible
    o = [(0.9, 0), (0.6, 0), (0.4, 0), (0.2, 1)]; e = [1.0, 0.7, 0.5, 0.3, 0.1, -0.2]; v = sorted([(m, True, bool(f)) for m, f in o] + [(m, False, False) for m in e])
    cells = [(i + 1, "03", ob, sf) for i, (m, ob, sf) in enumerate(v)]
    on, _, U = decide(cells, Fraction(1, 5)); assert U == 6
    for nm in RULES:
        assert sum(x and not c[2] for x, c in zip(on[nm], cells)) == 4, nm
    # a stray eligible cell in a group with k = 0: (3) has floor (6/7)/5 + (1/7) = 0.314 > 0.2 and defers; (a), (b) cut the 4 eligible cells, not the stray one
    cells2 = cells + [(99, "02", False, True)]; on, _, U = decide(cells2, Fraction(1, 5)); assert U == 7 and not any(on["r3"])
    for nm in ("r4", "ga", "gb"):
        assert sum(x and not c[2] for x, c in zip(on[nm], cells2)) == 4 and not on[nm][-1], nm


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--cells"); ap.add_argument("--stored"); ap.add_argument("--worlds"); ap.add_argument("--out", default=str(HERE)); a = ap.parse_args()
    selftest(); out = Path(a.out); checks = {"selftest": "passed (worked example of the main text; stray-cell example)"}; wf = a.worlds
    if not wf:
        V = json.load(open(HERE / "T4_VALIDATION.json", encoding="utf-8")); assert V["ALL_ZERO"] and V["spec_sha256"] == sha(HERE / "EVID_SPEC_T4.md")
        assert "RELAXED VALIDATION CONDITION (Task 4)" in (HERE / "FREEZE_LOG.md").read_text(encoding="utf-8") and sha(a.cells) == V["inputs"][Path(a.cells).name]
        wf = out / "EVID_T4_WORLDS.csv.gz"; build(a.cells, wf)
    W = load(wf); assert len(W) == 6000
    if a.stored:                                           # rules (3) and (4) of THIS script against the stored rows, before any gated rule is run
        assert sha(a.stored) == V["inputs"][Path(a.stored).name]; nb = nc = 0; seen = set()
        with gzip.open(a.stored, "rt", encoding="utf-8") as f:
            for line in f:
                if line.startswith('{"policy": "V3-CRC",') or line.startswith('{"policy": "V3-CRC-percell"'):
                    r = json.loads(line); k = (r["config"], r["rep"], str(r["eps"])); nm = "r3" if r["policy"] == "V3-CRC" else "r4"
                    if k in W and (k, nm) not in seen:
                        seen.add((k, nm)); cells, ncal = W[k]; on, _, U = decide(cells, FE[k[2]], (nm,)); R, N, _ = endpoints(cells, on[nm], U, ncal)
                        for x, y in ((R, r["true_fail_unobs"] or 0.0), (N, r["n_saved_cert"]), (sum(on[nm]) / ncal, r["true_prescribed_share_cal"])):
                            nc += 1; nb += abs(x - y) > 1e-9
        assert len(seen) == 12000 and nb == 0, nb
        checks["rules_3_and_4_against_stored_rows"] = {"numbers_compared": nc, "mismatches": nb}
    E = {}; sub = out_K = 0; info = {}
    for k, (cells, ncal) in W.items():
        eps = FE[k[2]]; on, cnt, U = decide(cells, eps); K = gate(cnt, eps); E[k] = {nm: endpoints(cells, on[nm], U, ncal) for nm in RULES}
        sub += any(x and not y for x, y in zip(on["ga"], on["gb"])); out_K += any(x and c[1] not in K for nm in ("ga", "gb") for x, c in zip(on[nm], cells))
        info[k] = (bool(cnt), sum(cnt[g][2] for g in K) > 0, 0 < len(K) < len(cnt))
    checks.update(world_levels=len(W), ga_cuts_not_in_gb=sub, gated_cuts_outside_K=out_K, gate_outcome_free_assertion="passed in all world-level pairs"); assert sub == out_K == 0
    J = {}; G_rows, C_rows = [], []; cfgs = sorted({k[0] for k in W}); assert len(cfgs) == 60 and all(sum(k[0] == c for k in W) == 100 for c in cfgs)
    for e in FE:
        pc = {}
        for c in cfgs:
            ks = sorted(k for k in W if k[0] == c and k[2] == e); pc[c] = {}
            for nm in RULES:
                pc[c][nm] = [tint([E[k][nm][q] for k in ks]) for q in range(3)]
            for x, y in DIFFS:
                pc[c][f"{x}-{y}"] = [tint([E[k][x][q] - E[k][y][q] for k in ks]) for q in range(3)]
            C_rows.append({"config": c, "eps": e, **{f"{q}_{nm}{s}": pc[c][nm][i][t] for nm in RULES for i, q in enumerate("RNP") for s, t in (("", "pt"), ("_lo", "lo"), ("_hi", "hi"))}})
        for gn, ds in GROUPS.items():
            ks = sorted(k for k in W if k[2] == e and k[0].split("|")[1] in ds); cs = [c for c in cfgs if c.split("|")[1] in ds]; o = {"n_configs": len(cs), "n_worlds": len(ks), "rules": {}, "diffs": {}}
            o["share_worlds_with_recommended_cells"] = float(np.mean([info[k][0] for k in ks])); o["share_worlds_gate_keeps_eligible_cells"] = float(np.mean([info[k][1] for k in ks]))
            o["share_worlds_gate_keeps_some_but_not_all_groups"] = float(np.mean([info[k][2] for k in ks]))
            for nm in RULES:
                z = {q: clustered(ks, lambda k: E[k][nm][i]) for i, q in enumerate("RNP")}; eps = float(e)
                z.update(cfg_R_upper_above_eps=sum(pc[c][nm][0]["hi"] > eps for c in cs), cfg_R_lower_above_eps=sum(pc[c][nm][0]["lo"] > eps for c in cs), cfg_R_mean_above_eps=sum(pc[c][nm][0]["pt"] > eps for c in cs),
                         cfg_max_R_mean=max(pc[c][nm][0]["pt"] for c in cs), cfg_max_R_upper=max(pc[c][nm][0]["hi"] for c in cs), cfg_ever_prescribes=sum(pc[c][nm][2]["pt"] > 0 for c in cs))
                o["rules"][nm] = z
                G_rows.append({"eps": e, "group": gn, "row": nm, **{f"{q}{s}": z[q][t] for q in "RNP" for s, t in (("", "pt"), ("_lo", "lo"), ("_hi", "hi"))}})
            for x, y in DIFFS:
                d = f"{x}-{y}"; z = {q: clustered(ks, lambda k: E[k][x][i] - E[k][y][i]) for i, q in enumerate("RNP")}
                z.update(cfg_N_more=sum(pc[c][d][1]["lo"] > 0 for c in cs), cfg_N_less=sum(pc[c][d][1]["hi"] < 0 for c in cs), worlds_N_more=sum(E[k][x][1] > E[k][y][1] + 1e-12 for k in ks), worlds_N_less=sum(E[k][x][1] < E[k][y][1] - 1e-12 for k in ks))
                o["diffs"][d] = z
                G_rows.append({"eps": e, "group": gn, "row": d, **{f"{q}{s}": z[q][t] for q in "RNP" for s, t in (("", "pt"), ("_lo", "lo"), ("_hi", "hi"))}})
            J.setdefault(e, {})[gn] = o
    res = {"what": "Count-gated pooled rule on 3,000 stored second-generator worlds (post hoc, exploratory, not blind)", "rules": {"r3": "rule (3), pooled", "r4": "rule (4), per group", "ga": "gated (a)", "gb": "gated (b)"},
           "estimands": {"R": "share of all eligible cells that are cut and fall short", "N": "kg N/ha saved on eligible cells", "P": "share of worlds with at least one calibration cell cut"},
           "D5": "outside Theorem 1 and Proposition S12a; empirical only", "spec_sha256": "12d67d4240c9517e84916ede51e0d09b020012a08ab621cdfcc495c4c83e06dd", "checks": checks, "results": J}
    (out / "EVID_T4.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    for nm, rows in (("EVID_T4_GROUPS.csv", G_rows), ("EVID_T4_CONFIGS.csv", C_rows)):
        with open(out / nm, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows([{k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()} for r in rows])
    print(json.dumps(checks))
    fm = lambda z, d: f"{z['pt']:.{d}f} [{z['lo']:.{d}f}, {z['hi']:.{d}f}]"
    for e in J:
        for gn, o in J[e].items():
            print(f"== eps {e} {gn} configs {o['n_configs']} worlds {o['n_worlds']} rec {o['share_worlds_with_recommended_cells']:.3f} gateU {o['share_worlds_gate_keeps_eligible_cells']:.3f} partial {o['share_worlds_gate_keeps_some_but_not_all_groups']:.3f}")
            for nm, z in o["rules"].items():
                print(f"  {nm}: R {fm(z['R'], 4)} N {fm(z['N'], 2)} P {fm(z['P'], 3)} | cfg R up>eps {z['cfg_R_upper_above_eps']} lo>eps {z['cfg_R_lower_above_eps']} mean>eps {z['cfg_R_mean_above_eps']} maxmean {z['cfg_max_R_mean']:.3f} maxup {z['cfg_max_R_upper']:.3f} presc {z['cfg_ever_prescribes']}")
            for d, z in o["diffs"].items():
                print(f"  {d}: R {fm(z['R'], 4)} N {fm(z['N'], 2)} P {fm(z['P'], 3)} | cfg more {z['cfg_N_more']} less {z['cfg_N_less']} worlds more {z['worlds_N_more']} less {z['worlds_N_less']}")


if __name__ == "__main__":
    main()

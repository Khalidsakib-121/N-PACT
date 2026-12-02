"""R4 / A12 POST-RUN INFERENCE (production build; DEV-R4-36). NEW module: the frozen summariser eadee388 is NOT edited or replaced
(its normal / CR1 output stays descriptive, R2). Reads ONLY the canonical CSVs written by v3_a12_export.py (the same inputs the
Oracle's clean-room build reads) and emits the layout A12_INFER_LAYOUT_b (schema A12_INFER_CLEANROOM_v3) as A12_INFER.json.
Rule citations: A12 = shared/protocols/V3_amendment_A12.md (45c97442) by section / line; R = DEV-R4-38 (cc310b5a); P = DEV-R4-38b
(279e4902); C = DEV-R4-38c; G = DEV-R4-38g (52efffd9, output conventions); DEV-R4-38h; DEV-R4-38i (validity[] = records consulted by a guard; holm_order by Holm step; one stop record per STOP contrast); DEV-R4-38k (exact stop reasons).
  statistic     theta_hat = mean over clusters of the cluster mean of the finite world deltas (A12 s6 l.196; R1); G = clusters present.
  t             t_{G-1} interval on the cluster means, SD ddof 1; two-sided t p-value (A12 l.197; R2).
  Holm          per family on the t p-values; sorted by (p, A12 reporting order) (P8); step k rejects iff p_(k) <= alpha/(m-k+1); stops at
                the first non-rejection (R2); alpha_j = alpha/(m-k+1) for a rejected step k, = the stopping step's level for every
                retained hypothesis (A12 l.202; R3). Families: H1 6 contrasts (A12 l.206), H2 4 (l.207-211), H5 2 (l.426-428).
  intervals     1 - alpha_j and unadjusted 95% (A12 l.202; R3); TOST: the 1 - 2 alpha_j t interval strictly inside (-1, +1) (A12 l.203; P6).
  BCa           R5 exactly: clusters sorted by (geometry string, int rep) (P2); rng = default_rng(SeedSequence(int.from_bytes(sha256(tag)[:16],
                'little'))), tag = f"V4-A12-boot|{hyp}|{contrast}|{set}|{eps}|{metric}" (P1); idx = rng.integers(0, G, size=(10000, G));
                theta* = cm[idx].mean(axis=1); z0 with half ties; jackknife acceleration; np.quantile(..., method='linear').
  sign test     on the cluster means, zeros dropped, exact binomial, doubling two-sided p (R6).
  agreement     STRICT (R4): t at 1 - alpha_j, BCa at 1 - alpha_j and the sign test (p <= alpha_j, sign(n+ - n-)) all on the side of theta_hat.
  cases         A12 s8 l.229-242: reject & agree & theta > 0 -> GAIN (if validity holds), < 0 -> LOSS; reject & not agree -> UNSTABLE;
                no reject & TOST -> NO_MATERIAL_CHANGE; else INCONCLUSIVE; G < 2 -> INCONCLUSIVE with null intervals (P7).
  validity      per (arm / method, config, eps): validity_hi = mean + 1.96 SD(ddof 1)/sqrt(n_reps) of R_cert; meets iff <= eps + 0.01
                (A12 s8 l.228; P3). H1 (R9, P5, C): CertiN failing in the set -> STOP (exit 3); comparator failing -> M_SAVES_LESS_WHILE_
                EXCEEDING if theta_hat >= 0 else M_SAVES_MORE_WHILE_EXCEEDING, for every Holm outcome. H2 (R13): T failing in any of the 8
                -> STOP; GAIN with nfail > 0 -> B7_GAIN_WITH_VALIDITY_FAILURE. H5 (A12 l.429; R18; P4; C): nfail_e20 > 0 ->
                H5_GAIN_NO_CLAIM_VALIDITY for the primary whatever Holm says (full record kept); nfail_e10 > 0 -> H5_SECONDARY_VALIDITY_FAIL.
  guards        negative control: leak iff the unadjusted 95% t lower bound > 0 at either eps (A12 l.248; R17).
  descriptive   Table A (R12; P9): theta_hat of each method's own N_saved over (geometry, rep) clusters; exceed counts on R_cert (all
                methods) and R_pool (group B) (R10; P9); H5 learning (R21; P10): worlds as clusters, level and paired D6 - D2.
  claim_eligible  = case in {GAIN, LOSS} (the two claim cases of A12 s8; H5: only the primary may reach the abstract, A12 l.429).
Modes: run --inputs <csv dir> --out <dir> [--figfeed <dir> --calib <V4_CALIB_RUNNER.json>] ; selftest (mock, via mock_a12_rows.py)."""
import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
ALPHA, B_BOOT, EQM, TOL, ZV = 0.05, 10000, 1.0, 0.01, 1.96
SCHEMA = "A12_INFER_CLEANROOM_v4"                                         # layout A12_INFER_LAYOUT_c (clean-room _c a6da9f31)
GROUP_B = ("IPW-CRC", "P13", "V3-LTT-GREG")
HYP_OF_SET = {"A": "H1", "B": "H1", "P8": "H2", "H5": "H5"}
STOP_EXIT = 3


# ============================================================ inputs
def read_inputs(d):
    d = Path(d); rd = lambda n: pd.read_csv(d / n, dtype=str, keep_default_na=False)
    X = {n: rd(n) for n in ("contrasts.csv", "deltas.csv", "validity.csv", "learning.csv", "M.csv", "E.csv")}
    f = lambda s: s.map(lambda v: float(v) if v != "" else math.nan)
    X["deltas.csv"]["delta"] = f(X["deltas.csv"]["delta"]); X["deltas.csv"]["rep"] = X["deltas.csv"]["rep"].astype(int)
    X["validity.csv"]["R_cert"] = f(X["validity.csv"]["R_cert"]); X["validity.csv"]["rep"] = X["validity.csv"]["rep"].astype(int)
    X["learning.csv"]["value"] = f(X["learning.csv"]["value"]); X["learning.csv"]["rep"] = X["learning.csv"]["rep"].astype(int)
    for n in ("M.csv", "E.csv"):
        X[n]["value"] = f(X[n]["value"]); X[n]["rep"] = X[n]["rep"].astype(int)
    X["contrasts.csv"]["order"] = X["contrasts.csv"]["order"].astype(int); X["contrasts.csv"]["primary"] = X["contrasts.csv"]["primary"] == "true"
    for n in ("contrasts.csv", "deltas.csv", "validity.csv", "M.csv", "E.csv"):           # DEV-R4-38b P1: canonical eps strings only
        assert set(X[n]["eps"]) <= {"0.10", "0.20"}, (n, "non-canonical eps", sorted(set(X[n]["eps"]) - {"0.10", "0.20"}))
    assert set(X["learning.csv"]["design"]) <= {"D2", "D6@0.10", "D6@0.20"}, "non-canonical learning design strings"
    return X, {n: sha(d / n) for n in X}


def cluster_means(rows):
    """R1 / P2: finite world deltas -> cluster mean per (geometry, int rep), clusters sorted by (geometry, rep); n dropped worlds."""
    fin = rows[np.isfinite(rows.delta.to_numpy())]
    g = fin.groupby(["geometry", "rep"], sort=False).delta.mean()
    keys = sorted(g.index, key=lambda k: (str(k[0]), int(k[1])))
    return np.array([g.loc[k] for k in keys], float), keys, int(len(rows) - len(fin)), fin


# ============================================================ statistics
def t_int(cm, level):
    G = len(cm); m = float(np.mean(cm)); sd = float(np.std(cm, ddof=1)); se = sd / math.sqrt(G)
    q = float(stats.t.ppf(1 - (1 - level) / 2, G - 1)); return m - q * se, m + q * se


def t_core(cm):
    G = len(cm); m = float(np.mean(cm)); sd = float(np.std(cm, ddof=1)); se = sd / math.sqrt(G)
    p = (0.0 if m != 0 else 1.0) if se == 0 else float(2 * stats.t.sf(abs(m) / se, G - 1))
    return m, se, p


def boot_means(cm, tag):
    """R5: one stream per contrast; theta* = cm[idx].mean(axis=1) (rows are independent, so the row chunking does not change values)."""
    G = len(cm); rng = np.random.default_rng(np.random.SeedSequence(int.from_bytes(hashlib.sha256(tag.encode()).digest()[:16], "little")))
    idx = rng.integers(0, G, size=(B_BOOT, G)); th = np.empty(B_BOOT)
    for i in range(0, B_BOOT, 1000):
        th[i:i + 1000] = cm[idx[i:i + 1000]].mean(axis=1)
    return th


def bca(cm, th, level):
    """R5: z0 with half ties; jackknife acceleration of the mean of the cluster means; linear quantiles."""
    G = len(cm); t0 = float(np.mean(cm)); B = len(th)
    z0 = stats.norm.ppf((np.sum(th < t0) + 0.5 * np.sum(th == t0)) / B)
    jk = (cm.sum() - cm) / (G - 1); d = jk.mean() - jk; den = 6.0 * (np.sum(d ** 2)) ** 1.5
    a = float(np.sum(d ** 3) / den) if den > 0 else 0.0
    al = 1 - level; out = []
    for z in (stats.norm.ppf(al / 2), stats.norm.ppf(1 - al / 2)):
        out.append(float(stats.norm.cdf(z0 + (z0 + z) / (1 - a * (z0 + z)))))
    lo, hi = np.quantile(th, out, method="linear"); return float(lo), float(hi)


def sign_test(cm):
    """R6: zeros dropped; n = n+ + n-; X ~ Bin(n, 1/2); p = min(1, 2 min(P(X <= n-), P(X >= n-)))."""
    npos, nneg, nz = int(np.sum(cm > 0)), int(np.sum(cm < 0)), int(np.sum(cm == 0)); n = npos + nneg
    p = 1.0 if n == 0 else float(min(1.0, 2 * min(stats.binom.cdf(nneg, n, 0.5), stats.binom.sf(nneg - 1, n, 0.5))))
    return npos, nneg, nz, p


def holm(recs):
    """R2 / R3 / P8: recs carry p_t and order; sets holm_step, alpha_j, reject; returns j_stop (first non-rejection step, None if all
    rejected) and the adjusted Holm p (for the figure feed only)."""
    m = len(recs); srt = sorted(recs, key=lambda r: (float(f"{r['_p']:.12g}"), r["order"])); j_stop = None          # DEV-R4-38g G1
    for k, r in enumerate(srt, 1):
        r["holm_step"] = k
        if j_stop is None and r["_p"] <= ALPHA / (m - k + 1):
            r["reject"] = True; r["alpha_j"] = ALPHA / (m - k + 1)
        else:
            if j_stop is None:
                j_stop = k
            r["reject"] = False
    for r in srt:
        if not r["reject"]:
            r["alpha_j"] = ALPHA / (m - j_stop + 1)
    run = 0.0
    for k, r in enumerate(srt, 1):
        run = max(run, min(1.0, (m - k + 1) * r["_p"])); r["_p_holm"] = run
    return j_stop


# ============================================================ validity
def validity_table(X):
    """A12 s8 l.228 / P3: per (arm, config, eps) on R_cert, from validity.csv (H2 arms, H5 designs) and E.csv (H1 methods, R_cert)."""
    V = X["validity.csv"][["arm", "config", "eps", "rep", "R_cert"]].rename(columns={"R_cert": "value"})
    E = X["E.csv"]; E = E[E.target == "R_cert"].rename(columns={"method": "arm"})[["arm", "config", "eps", "rep", "value"]]
    out = {}
    for (arm, cfg, e), g in pd.concat([V, E], ignore_index=True).groupby(["arm", "config", "eps"], sort=True):
        out[(arm, cfg, e)] = vrow(arm, cfg, e, g.value.to_numpy(float))
    return out


def vrow(arm, cfg, e, x):
    x = x[np.isfinite(x)]; n = len(x); mu = float(x.mean()) if n else math.nan; sd = float(x.std(ddof=1)) if n > 1 else math.nan
    hi = mu + ZV * sd / math.sqrt(n) if n > 1 else math.inf
    return {"arm": arm, "config": cfg, "eps": e, "n_reps": n, "mean": mu, "sd": sd, "validity_hi": hi, "meets": bool(hi <= float(e) + TOL)}


# ============================================================ contrast records
FIELDS = ("family", "contrast", "order", "primary", "eps", "set", "metric", "G", "n_worlds_dropped", "theta_hat", "se", "p_t", "holm_step", "alpha_j",
          "reject", "t_lo_aj", "t_hi_aj", "t_lo_95", "t_hi_95", "tost_lo", "tost_hi", "tost_equiv", "bca_lo_aj", "bca_hi_aj", "bca_lo_95", "bca_hi_95",
          "sign_npos", "sign_nneg", "sign_nzero", "sign_p", "agree_t", "agree_bca", "agree_sign_test", "agree_sign", "valid_arm", "valid_ref", "nfail",
          "ncfg", "case", "claim_eligible", "notes")


def base_record(c, D):
    rows = D[(D.family == c.family) & (D.contrast == c.contrast) & (D.set == c.set) & (D.eps == c.eps) & (D.metric == c.metric)]
    cm, keys, ndrop, fin = cluster_means(rows); G = len(cm)
    r = {k: None for k in FIELDS}; r.update(family=c.family, contrast=c.contrast, order=int(c.order), primary=bool(c.primary), eps=c.eps, set=c.set,
                                            metric=c.metric, G=G, n_worlds_dropped=ndrop, notes=[])
    r["_cm"], r["_nw"], r["_keys"], r["_fin"] = cm, int(len(fin)), keys, fin
    if G < 2:                                                               # P7 (outside) / DEV-R4-38d (in-family: STOP); p = 1 in Holm
        r["_p"] = 1.0; r["theta_hat"] = float(cm.mean()) if G else None; r["notes"].append("G < 2: null intervals")
        return r
    m, se, p = t_core(cm); r.update(theta_hat=m, se=se, p_t=p); r["_p"] = p
    r["t_lo_95"], r["t_hi_95"] = t_int(cm, 0.95)
    tag = f"V4-A12-boot|{HYP_OF_SET[c.set]}|{c.contrast}|{c.set}|{c.eps}|{c.metric}"; r["_th"] = boot_means(cm, tag)
    r["bca_lo_95"], r["bca_hi_95"] = bca(cm, r["_th"], 0.95)
    r["sign_npos"], r["sign_nneg"], r["sign_nzero"], r["sign_p"] = sign_test(cm)
    return r


def finish_tested(r):
    """alpha_j known: 1 - alpha_j intervals, TOST, strict agreement (R4). G < 2: everything null (DEV-R4-38d / layout_c)."""
    if r["G"] < 2:
        return
    aj = r["alpha_j"]; cm = r["_cm"]
    r["t_lo_aj"], r["t_hi_aj"] = t_int(cm, 1 - aj); r["tost_lo"], r["tost_hi"] = t_int(cm, 1 - 2 * aj)
    r["tost_equiv"] = bool(r["tost_lo"] > -EQM and r["tost_hi"] < EQM)                      # P6: strictly inside (-1, +1)
    r["bca_lo_aj"], r["bca_hi_aj"] = bca(cm, r["_th"], 1 - aj)
    s = 1 if r["theta_hat"] > 0 else (-1 if r["theta_hat"] < 0 else 0)
    side = lambda lo, hi: 1 if lo > 0 else (-1 if hi < 0 else 0)
    r["agree_t"] = bool(s != 0 and side(r["t_lo_aj"], r["t_hi_aj"]) == s)
    r["agree_bca"] = bool(s != 0 and side(r["bca_lo_aj"], r["bca_hi_aj"]) == s)
    r["agree_sign_test"] = bool(s != 0 and r["sign_p"] <= aj and np.sign(r["sign_npos"] - r["sign_nneg"]) == s)
    r["agree_sign"] = bool(r["agree_t"] and r["agree_bca"] and r["agree_sign_test"])


def classify(r):
    """A12 s8 l.229-242 (+ P7). Returns GAIN / LOSS / UNSTABLE / NO_MATERIAL_CHANGE / INCONCLUSIVE (GAIN before validity gating)."""
    if r["G"] < 2:
        return "INCONCLUSIVE"
    if r["reject"]:
        if not r["agree_sign"]:
            return "UNSTABLE"
        return "GAIN" if r["theta_hat"] > 0 else "LOSS"
    return "NO_MATERIAL_CHANGE" if r["tost_equiv"] else "INCONCLUSIVE"


USED = set()                                                                 # DEV-R4-38i (1): validity records consulted by a guard


def meets_all(VT, arm, cfgs, e):
    USED.update((arm, c, e) for c in cfgs)
    miss = [c for c in cfgs if (arm, c, e) not in VT]
    assert not miss, ("validity rows missing", arm, e, miss[:3])
    return [VT[(arm, c, e)]["meets"] for c in cfgs]


# ============================================================ families
def run_family(F, recs, VT, stop):
    j_stop = holm(recs) if recs else None
    for r in recs:
        finish_tested(r); cfgs = r["_cfgs"]; e = r["eps"]; k = classify(r)
        if r["G"] < 2:                                                      # DEV-R4-38d: in-family G < 2 -> STOP BEFORE any override
            stop.append({"family": F, "contrast": r["contrast"], "set": r["set"], "eps": e, "metric": r["metric"], "reason": "38d: insufficient clusters: probable missing data"})
            r["case"] = "STOP"; r["claim_eligible"] = None                          # DEV-R4-38g G3 / G5
            continue
        if F == "H1":                                                       # R9, P5, C
            arm_ok, ref = meets_all(VT, "CertiN", cfgs, e), meets_all(VT, r["_ref"], cfgs, e)
            r["valid_arm"], r["valid_ref"] = all(arm_ok), all(ref); r["nfail"] = int(sum(not x for x in ref)); r["ncfg"] = len(cfgs)
            if not r["valid_arm"]:
                k = "STOP"; stop.append({"family": F, "contrast": r["contrast"], "set": r["set"], "eps": e, "metric": r["metric"], "reason": "R9: CertiN fails the validity guard"})
            elif not r["valid_ref"]:
                k = "M_SAVES_LESS_WHILE_EXCEEDING" if r["theta_hat"] is not None and r["theta_hat"] >= 0 else "M_SAVES_MORE_WHILE_EXCEEDING"
        elif F == "H2":                                                     # R13
            a, t = meets_all(VT, r["_test"], cfgs, e), meets_all(VT, "T", cfgs, e)
            r["valid_arm"], r["valid_ref"] = all(a), all(t); r["nfail"] = int(sum((not x) and y for x, y in zip(a, t))); r["ncfg"] = len(cfgs)
            if not r["valid_ref"]:
                k = "STOP"; stop.append({"family": F, "contrast": r["contrast"], "set": r["set"], "eps": e, "metric": r["metric"], "reason": "R13: T fails the validity guard"})
            elif k == "GAIN" and r["nfail"] > 0:
                k = "B7_GAIN_WITH_VALIDITY_FAILURE"
        elif F == "H5":                                                     # A12 l.429, R18, P4, C
            d6, d2 = meets_all(VT, "D6", cfgs, e), meets_all(VT, "D2", cfgs, e)
            r["nfail"] = int(sum((not x) and y for x, y in zip(d6, d2))); r["ncfg"] = len(cfgs); r["valid_arm"] = r["nfail"] == 0; r["valid_ref"] = all(d2)
            if not r["valid_ref"]:
                r["notes"].append(f"D2 fails the criterion in {sum(not y for y in d2)} configuration(s); A12 l.429 conditions on nfail only")
            if r["nfail"] > 0:
                k = "H5_GAIN_NO_CLAIM_VALIDITY" if r["primary"] else "H5_SECONDARY_VALIDITY_FAIL"
        r["case"] = k; r["claim_eligible"] = None if k == "STOP" else (k in ("GAIN", "LOSS"))       # DEV-R4-38g G5
    for r in recs:                                                          # DEV-R4-38g G3 / 38h: every STOP record (38d, R9, R13)
        if r["case"] == "STOP":
            for f in STOP_NULL:
                r[f] = None
            if r["G"] == 0:
                r["theta_hat"] = None
    return j_stop


STOP_NULL = ("se", "p_t", "reject", "t_lo_aj", "t_hi_aj", "t_lo_95", "t_hi_95", "tost_lo", "tost_hi", "tost_equiv", "bca_lo_aj", "bca_hi_aj", "bca_lo_95",
             "bca_hi_95", "sign_npos", "sign_nneg", "sign_nzero", "sign_p", "agree_t", "agree_bca", "agree_sign_test", "agree_sign", "valid_arm", "valid_ref",
             "nfail", "ncfg", "claim_eligible")                              # DEV-R4-38g G3 / 38h: kept = ids, G, n_worlds_dropped, theta_hat (G >= 1), holm_step, alpha_j, case, notes
OUTSIDE_FIELDS = ("family", "contrast", "order", "primary", "eps", "set", "metric", "G", "n_worlds_dropped", "theta_hat", "se", "t_lo_95", "t_hi_95",
                  "bca_lo_95", "bca_hi_95", "sign_npos", "sign_nneg", "sign_nzero", "sign_p")       # DEV-R4-38g G9 (layout d D7)


def public(r):
    out = {}
    for k in FIELDS:
        v = r.get(k)
        out[k] = "; ".join(v) if k == "notes" else v
    return out


def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return None if not math.isfinite(float(o)) else float(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


def infer(inputs):
    X, in_sha = read_inputs(inputs); C, D = X["contrasts.csv"], X["deltas.csv"]; USED.clear()
    VT = validity_table(X); stop = []; fams = {}; recs_by_f = {}
    for c in C.itertuples(index=False):
        r = base_record(c, D); r["_cfgs"] = c.configs.split(";"); r["_test"], r["_ref"] = c.arm_test, c.arm_ref
        recs_by_f.setdefault(c.family, []).append(r)
    for F in ("H1", "H2", "H5"):
        recs = sorted(recs_by_f.get(F, []), key=lambda r: r["order"])
        exp = {"H1": 6, "H2": 4, "H5": 2}[F]; assert len(recs) in (0, exp), (F, len(recs))
        j = run_family(F, recs, VT, stop)
        hs = sorted(recs, key=lambda r: (float(f"{r['_p']:.12g}"), r["order"]))     # DEV-R4-38i (2): holm_order[j] = tested at Holm step j+1 (G1 key)
        fams[F] = {"alpha": ALPHA, "m": len(recs), "holm_order": [{"contrast": r["contrast"], "set": r["set"], "eps": r["eps"], "metric": r["metric"]} for r in hs], "j_stop": j,
                   "contrasts": [public(r) for r in recs]}
        if F == "H5":
            for r in recs:
                fams[F]["nfail_e20" if r["eps"] == "0.20" else "nfail_e10"] = None if r["case"] == "STOP" else r["nfail"]      # G3
    NC = [{"family": "negative_control", "contrast": r["contrast"], "set": r["set"], "eps": r["eps"], "metric": r["metric"], "G": r["G"],      # DEV-R4-38g G8 / G10
           "n_worlds_dropped": r["n_worlds_dropped"], "theta_hat": r["theta_hat"], "t_lo_95": r["t_lo_95"], "t_hi_95": r["t_hi_95"],
           "leak": bool(r["t_lo_95"] is not None and r["t_lo_95"] > 0)} for r in sorted(recs_by_f.get("negative_control", []), key=lambda r: r["order"])]
    OUT = [{k: r.get(k) for k in OUTSIDE_FIELDS} for r in sorted(recs_by_f.get("outside", []), key=lambda r: r["order"])]          # DEV-R4-38g G9
    # ---- H5 learning (R21, P10)
    L = X["learning.csv"]; HL = []
    if len(L):
        assert L.rep.between(1000, 1199).all() or L.rep.max() <= 1199, "P10: learning reps must be <= 1199"
        for met in ("IMSE", "atom_id_share"):
            for des in ("D2", "D6@0.10", "D6@0.20"):
                x = L[(L.metric == met) & (L.design == des)]; v = x.value.to_numpy(float); v = v[np.isfinite(v)]
                lo, hi = t_int(v, 0.95) if len(v) > 1 else (math.nan, math.nan)
                HL.append({"metric": met, "design": des, "kind": "level", "n": len(v), "mean": float(v.mean()) if len(v) else None, "t_lo_95": lo, "t_hi_95": hi})
            base = L[(L.metric == met) & (L.design == "D2")].set_index(["geometry", "rep"]).value
            for des in ("D6@0.10", "D6@0.20"):
                t6 = L[(L.metric == met) & (L.design == des)].set_index(["geometry", "rep"]).value; ix = sorted(set(t6.index) & set(base.index), key=lambda k: (k[0], k[1]))
                v = np.array([t6.loc[k] - base.loc[k] for k in ix], float); v = v[np.isfinite(v)]
                lo, hi = t_int(v, 0.95) if len(v) > 1 else (math.nan, math.nan)
                HL.append({"metric": met, "design": f"{des} - D2", "kind": "paired", "n": len(v), "mean": float(v.mean()) if len(v) else None, "t_lo_95": lo, "t_hi_95": hi})
    # ---- Table A (R12, P9) and exceed counts (R10, P9)
    TA = []
    for (m, s, e), g in X["M.csv"].groupby(["method", "set", "eps"], sort=True):
        gg = g.rename(columns={"value": "delta"}); cm, *_ = cluster_means(gg)
        lo, hi = t_int(cm, 0.95) if len(cm) > 1 else (math.nan, math.nan)
        TA.append({"method": m, "set": s, "eps": e, "G": len(cm), "theta_hat": float(cm.mean()) if len(cm) else None, "t_lo_95": lo, "t_hi_95": hi})
    EC = []
    for (m, s, e, tg), g in X["E.csv"].groupby(["method", "set", "eps", "target"], sort=True):
        if tg == "R_pool" and m not in GROUP_B:
            continue
        vs = [vrow(m, c, e, gc.value.to_numpy(float)) for c, gc in g.groupby("config", sort=True)]
        EC.append({"method": m, "set": s, "eps": e, "target": tg, "n_exceed": int(sum(not v["meets"] for v in vs)), "n_cfg": len(vs)})
    res = {"schema": SCHEMA, "script_sha256": sha(Path(__file__)), "inputs": {"sha256": in_sha},
           "settings": {"alpha": ALPHA, "B": B_BOOT, "equivalence_margin": EQM, "validity_tol": TOL, "validity_z": ZV,
                        "boot_tag": "V4-A12-boot|{hyp}|{contrast}|{set}|{eps}|{metric}", "rulings": ["DEV-R4-38 cc310b5a", "DEV-R4-38b 279e4902", "DEV-R4-38c"],
                        "a12_sha": "45c97442"},
           "validity": [VT[k] for k in sorted(USED)], "families": fams, "negative_control": NC, "nc_leak_any": bool(any(x["leak"] for x in NC)),   # 38i (1): validity = records a guard consulted
           "outside_family": OUT, "h5_learning": HL, "stop": stop, "table_a": TA, "exceed_counts": EC,
           "deltas_without_contrast": sorted({"|".join(k) for k in D[["family", "contrast", "set", "eps", "metric"]].drop_duplicates().itertuples(index=False, name=None)}
                                             - {"|".join(k) for k in C[["family", "contrast", "set", "eps", "metric"]].itertuples(index=False, name=None)})}      # G12
    return clean(res), recs_by_f, X


def run(inputs, out, figfeed=None, calib=None):
    res, recs, X = infer(inputs); out = Path(out); out.mkdir(parents=True, exist_ok=True)
    fp = out / "A12_INFER.json"; fp.write_text(json.dumps(res, indent=1), encoding="utf-8")
    if figfeed:
        write_figfeed(res, recs, X, Path(figfeed), calib)
    print("A12_INFER.json", sha(fp), "| stops:", len(res["stop"]))
    if res["stop"]:
        sys.exit(STOP_EXIT)
    return res


# ============================================================ figure feed (gen_a12_figs contract; R22-R24)
DISPLAY = {"CertiN": "CertiN", "V3-CRC-percell": "CertiN per-group (rule 4)", "IPW-CRC": "IPW-CRC", "P13": "i.i.d. CRC (P13)", "V3-LTT-GREG": "LTT-GREG",
           "P14": "Harm-event control (P14)", "P6": "Coverage band (P6)", "P1": "Uncertified (P1)"}
FIGMET = {"N_saved": "n_saved", "deferral_share": "deferred_share"}


def write_figfeed(res, recs, X, od, calib):
    od.mkdir(parents=True, exist_ok=True)
    # ---- 1. risk-utility (R22 one own-target estimand per method; R23 geometry ALL = A-field, B separate; design ALL; knob K0 / K10 / ALL)
    M, E = X["M.csv"], X["E.csv"]; RU = []
    for (m, s, e), g in M.groupby(["method", "set", "eps"], sort=True):
        tg = "R_pool" if m in GROUP_B else "R_cert"
        for kn in ("K0_base", "K10_binary_candidates", "ALL"):
            gk = g if kn == "ALL" else g[g.config.str.endswith("|" + kn)]
            cm, *_ = cluster_means(gk.rename(columns={"value": "delta"})); lo, hi = t_int(cm, 0.95) if len(cm) > 1 else (math.nan, math.nan)
            ek = E[(E.method == m) & (E.set == s) & (E.eps == e) & (E.target == tg)]
            ek = ek if kn == "ALL" else ek[ek.config.str.endswith("|" + kn)]
            vs = [vrow(m, c, e, gc.value.to_numpy(float)) for c, gc in ek.groupby("config", sort=True)]
            RU.append({"method": DISPLAY.get(m, m), "knob": kn, "design": "ALL", "geometry": "ALL" if s == "A" else "B", "eps": float(e),
                       "R": min(v["n_reps"] for v in vs), "n_configs": len(vs), "n_saved_mean": float(cm.mean()), "n_saved_lo": lo, "n_saved_hi": hi,
                       "prescribed_share_mean": "", "deferred_share_mean": "", "risk_estimand": tg, "risk_mean": float(np.mean([v["mean"] for v in vs])),
                       "risk_hi": max(v["validity_hi"] for v in vs), "meets_criterion": all(v["meets"] for v in vs),
                       "criterion_label": "simulation verification criterion (upper bound <= eps + 0.01)", "n_configs_exceeding": int(sum(not v["meets"] for v in vs)),
                       "geometry_set": "A-field (4 layouts)" if s == "A" else "geometry B (2 layouts)"})
    pd.DataFrame(RU).to_csv(od / "A12_RISK_UTILITY.csv", index=False, lineterminator="\n", na_rep="nan")
    # ---- 2. paired EO (+ clusters): H2 family + outside H2 rows + NC (R24); unadjusted 95% t interval (labelled); Holm marks from infer (R2)
    PE, PC = [], []
    allr = [r for F in ("H2", "outside", "negative_control") for r in recs.get(F, []) if r["set"] == "P8" and r["metric"] in FIGMET]
    for r in allr:
        cn = {"TS-T@zero": "NC_rhoS0"}.get(r["contrast"], r["contrast"])
        if cn not in ("TS-T", "TPS-T", "TP-T", "NC_rhoS0"):
            continue
        fam = r["family"] == "H2"; sens = "negative_control" if cn == "NC_rhoS0" else "primary"
        PE.append({"contrast": cn, "sensitivity": sens, "eps": float(r["eps"]), "metric": FIGMET[r["metric"]], "n_worlds": r["_nw"], "n_clusters": r["G"],
                   "mean_diff": r["theta_hat"], "ci_lo": r["t_lo_95"], "ci_hi": r["t_hi_95"], "ci_level": 0.95, "ci_method": "cluster-t on cluster means (unadjusted 95%)",
                   "p_raw": r["p_t"], "p_holm": r["_p_holm"] if fam else math.nan, "holm_family": "H2 (A12 s7; DEV-R4-38 R2)" if fam else "",
                   "significant_holm": bool(fam and r["reject"])})
        fin = r["_fin"]; cnt = fin.groupby(["geometry", "rep"]).size()
        if r["metric"] == "N_saved" and cnt.nunique() == 1:                 # world-weighted identity of gen_a12_figs l.117 holds only when balanced
            for (g, rep), n in sorted(cnt.items(), key=lambda kv: (kv[0][0], kv[0][1])):
                PC.append({"contrast": cn, "sensitivity": sens, "eps": float(r["eps"]), "metric": "n_saved", "geometry": g, "rep": int(rep), "n_worlds": int(n),
                           "diff": float(fin[(fin.geometry == g) & (fin.rep == rep)].delta.mean())})
    pd.DataFrame(PE).to_csv(od / "A12_PAIRED_EO.csv", index=False, lineterminator="\n", na_rep="nan"); pd.DataFrame(PC).to_csv(od / "A12_PAIRED_EO_CLUSTERS.csv", index=False, lineterminator="\n", na_rep="nan")
    # ---- 3. value of imagery: TS - T per geometry (descriptive 95% t over reps) and pooled, labels zero / calibrated / v11like
    cal = json.loads(Path(calib).read_text(encoding="utf-8")) if calib else {}
    RK = {"zero": "rho_S_zero", "calibrated": "rho_S", "v11like": "rho_S_v11_like"}; VI = []
    for r in allr:
        lab = {"TS-T": "calibrated", "TS-T@zero": "zero", "TS-T@v11like": "v11like"}.get(r["contrast"])
        if lab is None:
            continue
        for geo in [None] + sorted(r["_fin"].geometry.unique()):
            fin = r["_fin"] if geo is None else r["_fin"][r["_fin"].geometry == geo]
            cm, *_ = cluster_means(fin); lo, hi = t_int(cm, 0.95) if len(cm) > 1 else (math.nan, math.nan)
            rho = math.nan if geo is None else float(cal.get(geo.split(":", 1)[1], {}).get(RK[lab], math.nan))
            VI.append({"rho_S": rho, "geometry": "ALL" if geo is None else geo, "rho_S_label": lab, "eps": float(r["eps"]), "metric": FIGMET[r["metric"]],
                       "n_worlds": int(len(fin)), "mean_diff": float(cm.mean()), "ci_lo": lo, "ci_hi": hi, "ci_level": 0.95, "ci_method": "cluster-t on cluster means (unadjusted 95%)",
                       "required_trial_cells": "", "required_trial_note": "not an endpoint (A12 s7 l.221; DEV-R4-19 b)"})
    pd.DataFrame(VI).to_csv(od / "A12_VALUE_OF_IMAGERY.csv", index=False, lineterminator="\n", na_rep="nan")
    (od / "FIGFEED_META.json").write_text(json.dumps({n: sha(od / n) for n in ("A12_RISK_UTILITY.csv", "A12_PAIRED_EO.csv", "A12_PAIRED_EO_CLUSTERS.csv", "A12_VALUE_OF_IMAGERY.csv")}
                                                     | {"infer_json_script": res["script_sha256"]}, indent=1), encoding="utf-8")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=("run",)); ap.add_argument("--inputs", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--figfeed"); ap.add_argument("--calib"); a = ap.parse_args()
    run(a.inputs, a.out, a.figfeed, a.calib)

"""R4 / A12 CANONICAL-INPUT EXPORTER (DEV-R4-36; rulings DEV-R4-38 cc310b5a, DEV-R4-38b 279e4902, DEV-R4-39). NEW module.
Turns the RAW runner rows (layout: ROW_SCHEMA_A12.md) into the canonical CSVs that BOTH inference builds read (v3_a12_infer.py and the
Oracle's clean-room), so the two builds differ only in inference code. No statistic is computed here: only pairing, the composite CertiN,
the R_cert null -> 0 convention and the canonical strings (DEV-R4-38b P1).
Inputs (--rows <root>): <root>/H1_cheap, H1_costly, H2_cheap, pureS2_fix (DEV-R4-39 fix block), H5 (rows_*.jsonl.gz).
Outputs (--out <dir>):
  contrasts.csv  family, contrast, order, arm_test, arm_ref, eps, set, metric, configs (';'), primary
  deltas.csv     family, contrast, set, eps, metric, config, geometry, rep, delta   (one row per WORLD; empty delta = undefined)
  validity.csv   arm, config, eps, rep, R_cert            (H2 arms T/TS/TP/TPS at calibrated rho on P8; H5 designs D2 / D6 on H5)
  learning.csv   design, metric, geometry, rep, value      (H5; reps <= 1199 only)
  M.csv          method, set, eps, config, geometry, rep, value   (H1: the world's own N_saved)
  E.csv          method, set, config, eps, target, rep, value     (H1: realized R_cert / R_pool per rep)
  EXPORT_META.json  input file shas, row counts, dropped/undefined counts, code sha (no endpoint value)
Rules applied (citations: A12 = V3_amendment_A12.md 45c97442; R = DEV-R4-38; P = DEV-R4-38b):
  keep-first dedupe on (hyp, stage, config, rep, arm, rho_label, eps, policy), files sorted by name (ROW_SCHEMA_A12 s1);
  R_cert = true_fail_unobs with null -> 0 (A12 s8 l.228); R_pool = true_risk_cal (R10);
  CertiN = V3-CRC on D1-D4, V3-CRC-D5cert on D5 (A12 l.127; R8); H1 uses stage 'cheap' rows for CertiN and groups A-E (R = 500); DEV-R4-53: the costly baselines P9, P9-full, P10, P11 (stage 'costly',
  R = 100) go into M.csv / E.csv as CONTEXT only (common reps 1000-1099 asserted), never into a contrast;
  H2 family / guards on policy V3-CRC (CertiN; D2 / D3 only, so rule (3)); pure-S2 = TS - T at label pureS2 from pureS2_fix ONLY (DEV-R4-39);
  38e: prediction skill (pinball50, brier) as OUTSIDE-family H2 contrasts (arm - T on P8); H5 rows carry NO skill field (frozen run_world), so
  there is no H5 skill contrast (reported in EXPORT_META.json);
  H5 all-CAL N_saved = n_saved_all_cal, asserted equal to true_n_saved_cal within 1e-9 (R20); learning reps <= 1199 (R21, P10).
  PAIRING (A12 s10 'pairing mismatch: stop'): every world of a contrast's set must have both rows; a missing row is a STOP (exit 3).
Modes: export --rows <root> --out <dir>."""
import argparse
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path

import pandas as pd

sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
A_FIELD = ("A-field:sec1east_2017", "A-field:sec1west_2016", "A-field:sec1west_2019", "A-field:sec35middle_2018")
B_GEOMS = ("B:6D7C", "B:B0CF")
E2 = lambda e: f"{float(e):.2f}"                                              # P1: eps "0.10" / "0.20"
H1_METHODS = {"CertiN": None, "V3-CRC-percell": None, "IPW-CRC": None, "P13": None, "V3-LTT-GREG": None, "P14": None, "P6": None, "P1": None}
COSTLY = ("P9", "P9-full", "P10", "P11")                                       # DEV-R4-53: context only (table_a, exceed_counts)
H1_CONTRASTS = (("CertiN-IPWCRC", "IPW-CRC"), ("CertiN-iidCRC", "P13"), ("CertiN-LTTGREG", "V3-LTT-GREG"))      # A12 s7 order; P1 ids
H2_METRIC_COL = {"N_saved": "true_n_saved_cal", "N_saved_cert": "n_saved_cert", "deferral_share": "true_deferred_share_cal",
                 "prescribed_share": "true_prescribed_share_cal", "pinball50": "pinball50_cal", "brier": "brier_cal"}   # 38e: skill, outside only
H2_FAMILY = (("TS-T", "TS", "0.20", True), ("TS-T", "TS", "0.10", False), ("TPS-T", "TPS", "0.20", False), ("TP-T", "TP", "0.20", False))   # A12 s7 l.207-211
KEEP = ("hyp", "stage", "config", "rep", "arm", "rho_label", "eps", "policy", "true_fail_unobs", "true_risk_cal", "true_n_saved_cal", "n_saved_cert",
        "true_deferred_share_cal", "true_prescribed_share_cal", "pinball50_cal", "brier_cal")


class Stop(SystemExit):
    def __init__(self, msg):
        print("STOP:", msg); super().__init__(3)


def num(v):
    """JSON number -> float; null / string / non-finite -> NaN (ROW_SCHEMA_A12 s0)."""
    if v is None or isinstance(v, (str, bool)):
        return math.nan
    v = float(v)
    return v if math.isfinite(v) else math.nan


def read_lines(d):
    files = sorted(Path(d).glob("rows_*.jsonl.gz")) if Path(d).exists() else []
    for p in files:
        try:
            with gzip.open(p, "rt", encoding="utf-8") as fh:
                for line in fh:
                    yield p.name, json.loads(line)
        except (EOFError, OSError):
            continue
    return


DUPS = {}                                                                    # per folder: identical duplicates dropped (DEV-R4-48)


def _h(r):
    return hashlib.sha256(json.dumps(r, sort_keys=True, default=str).encode()).hexdigest()


def load_flat(d, files_seen):
    """keep-first on the data-line key; a duplicate key MUST be field-identical to the first occurrence (asserted; else STOP).
    Duplicates can only arise when a run was hard-killed between a task's rows and its meta line and the task was resumed (DEV-R4-48)."""
    rows, seen = [], {}; nd = 0
    for fn, r in read_lines(d):
        files_seen.add((Path(d).name, fn))
        if r.get("_meta"):
            continue
        k = (r["hyp"], r["stage"], r["config"], int(r["rep"]), r["arm"], str(r["rho_label"]), E2(r["eps"]), r["policy"])
        if k in seen:
            if seen[k] != _h(r):
                raise Stop(f"NON-identical duplicate data line for key {k} in {Path(d).name}/{fn}")
            nd += 1; continue
        seen[k] = _h(r); rows.append({**{c: r.get(c) for c in KEEP}, "rep": int(r["rep"]), "eps": E2(r["eps"])})
    DUPS[Path(d).name] = nd
    D = pd.DataFrame(rows, columns=KEEP)
    for c in KEEP[8:]:
        D[c] = [num(v) for v in D[c]] if len(D) else D[c]
    if len(D):
        D["geometry"] = D.config.str.split("|").str[0]; D["design"] = D.config.str.split("|").str[1]
    return D


def paired(X, test_sel, ref_sel, col, worlds, ctx):
    """world-level Delta = test - ref on `worlds` (list of (config, rep)); STOP if a row is missing (A12 s10)."""
    a = X[test_sel].set_index(["config", "rep"])[col]; b = X[ref_sel].set_index(["config", "rep"])[col]
    assert a.index.is_unique and b.index.is_unique, ("duplicate world rows", ctx)
    miss = [w for w in worlds if w not in a.index or w not in b.index]
    if miss:
        raise Stop(f"pairing mismatch in {ctx}: {len(miss)} worlds lack a row (first {miss[:3]})")
    out = []
    for w in worlds:
        d = a.loc[w] - b.loc[w]
        out.append((w[0], w[1], d if math.isfinite(d) else math.nan))
    return out


def export(root, out):
    root, out = Path(root), Path(out); out.mkdir(parents=True, exist_ok=True); files = set(); meta = {"undefined_worlds": {}}
    C, DL, V, LR, M, E = [], [], [], [], [], []
    fmt = lambda v: "" if (v is None or (isinstance(v, float) and not math.isfinite(v))) else repr(float(v))

    # ------------------------------------------------------------------ H1 (A12 s5, s7; R8-R12)
    H1 = load_flat(root / "H1_cheap", files)
    if len(H1):
        H1 = H1[(H1.hyp == "H1") & (H1.stage == "cheap")]
        assert set(H1.arm) == {"TPS"} and set(H1.rho_label) == {"calibrated"}, "H1 rows: arm TPS, calibrated only"
        assert set(H1.geometry) <= set(A_FIELD) | set(B_GEOMS), sorted(set(H1.geometry))
        for g in set(H1.geometry) & set(B_GEOMS):                             # R7: one mine per B geometry (mine id = the layout id)
            assert g.split(":", 1)[1] in ("6D7C", "B0CF"), g
        d5 = H1.design == "D5"
        cert = H1[((H1.policy == "V3-CRC") & ~d5) | ((H1.policy == "V3-CRC-D5cert") & d5)].assign(policy="CertiN")      # R8
        H1x = pd.concat([H1, cert], ignore_index=True)
        H1x["R_cert"] = H1x.true_fail_unobs.fillna(0.0)
        for sname, geos in (("A", A_FIELD), ("B", B_GEOMS)):
            S = H1x[H1x.geometry.isin(geos)]
            if not len(S):
                continue
            cfgs = sorted(S.config.unique()); n_exp = 40 if sname == "A" else 20
            assert len(cfgs) == n_exp, (sname, len(cfgs))                         # R9 / R12: 40 A-field, 20 B configurations
            for e in ("0.10", "0.20"):
                Se = S[S.eps == e]; reps = sorted(Se.rep.unique()); worlds = [(c, r) for c in cfgs for r in reps]
                for m in H1_METHODS:
                    Sm = Se[Se.policy == m].set_index(["config", "rep"])
                    miss = [w for w in worlds if w not in Sm.index]
                    if miss:
                        raise Stop(f"H1 {m} set {sname} eps {e}: {len(miss)} worlds without a row")
                    for (c, r), row in Sm.loc[worlds].iterrows():
                        g = c.split("|")[0]
                        M.append([m, sname, e, c, g, r, fmt(row.true_n_saved_cal)])
                        E.append([m, sname, c, e, "R_cert", r, fmt(row.R_cert)]); E.append([m, sname, c, e, "R_pool", r, fmt(row.true_risk_cal)])
                for order, (cname, mpol) in enumerate(H1_CONTRASTS, 1):
                    fam = "H1" if e == "0.20" else "outside"                       # A12 s7 l.206: the eps 0.10 contrasts are secondary
                    o = order + (0 if sname == "A" else 3)                         # reporting order: A ipw, iid, ltt, then B
                    C.append([fam, cname, o, "CertiN", mpol, e, sname, "N_saved", ";".join(cfgs), fam == "H1" and sname == "A"])     # A-field primary, B secondary (A12 l.206)
                    for c, r, d in paired(Se, Se.policy == "CertiN", Se.policy == mpol, "true_n_saved_cal", worlds, f"H1 {cname} {sname} {e}"):
                        DL.append([fam, cname, sname, e, "N_saved", c, c.split("|")[0], r, fmt(d)])
        meta["h1_percell_designs"] = sorted(H1[H1.policy == "V3-CRC-percell"].design.unique())       # R8: where rule (4) is defined
    # ------------------------------------------------------------------ H1 costly baselines as CONTEXT (DEV-R4-53; A12 l.134, R = 100)
    HC = load_flat(root / "H1_costly", files)
    if len(HC):
        HC = HC[(HC.hyp == "H1") & (HC.stage == "costly") & HC.policy.isin(COSTLY)].copy()
        HC["R_cert"] = HC.true_fail_unobs.fillna(0.0)
        for sname, geos in (("A", A_FIELD), ("B", B_GEOMS)):
            S = HC[HC.geometry.isin(geos)]
            if not len(S):
                continue
            cfgs = sorted(S.config.unique()); assert len(cfgs) == (40 if sname == "A" else 20), (sname, "costly configs", len(cfgs))
            for e in ("0.10", "0.20"):
                Se = S[S.eps == e]
                common = sorted(set.intersection(*[set(Se[(Se.policy == m) & (Se.config == c)].rep) for m in COSTLY for c in cfgs]))   # common reps
                assert common == list(range(1000, 1100)), (sname, e, "costly common reps must be exactly 1000-1099", common[:3], len(common))
                worlds = [(c, r) for c in cfgs for r in common]
                for m in COSTLY:
                    Sm = Se[(Se.policy == m) & Se.rep.isin(common)].set_index(["config", "rep"])
                    miss = [w for w in worlds if w not in Sm.index]
                    if miss:
                        raise Stop(f"H1 costly {m} set {sname} eps {e}: {len(miss)} worlds without a row")
                    for (c, r), row in Sm.loc[worlds].iterrows():
                        M.append([m, sname, e, c, c.split("|")[0], r, fmt(row.true_n_saved_cal)])
                        E.append([m, sname, c, e, "R_cert", r, fmt(row.R_cert)])      # DEV-R4-53: R_cert ONLY (no own risk target)
        meta["h1_costly_reps"] = "1000-1099 (common to P9, P9-full, P10, P11; DEV-R4-53)"

    # ------------------------------------------------------------------ H2 (A12 s7 l.207-221, s8 l.248; R13-R17; DEV-R4-39)
    H2 = load_flat(root / "H2_cheap", files); FX = load_flat(root / "pureS2_fix", files)
    if len(H2):
        H2 = H2[(H2.hyp == "H2") & (H2.policy == "V3-CRC") & (H2.rho_label != "pureS2")]           # pure-S2 ONLY from the fix block
        FX = FX[(FX.hyp == "H2") & (FX.policy == "V3-CRC") & (FX.rho_label == "pureS2")] if len(FX) else FX
        X = pd.concat([H2, FX], ignore_index=True); X["R_cert"] = X.true_fail_unobs.fillna(0.0)
        cfgs = sorted(c for c in X.config.unique()); assert len(cfgs) == 8 and all(c.split("|")[0] in A_FIELD and c.split("|")[1] in ("D2", "D3") and c.endswith("|K0_base") for c in cfgs), cfgs
        reps = sorted(X.rep.unique()); worlds = [(c, r) for c in cfgs for r in reps]
        specs = []                                                                # (family, contrast, order, test arm, label, eps, metric, primary)
        for o, (cn, arm, e, prim) in enumerate(H2_FAMILY, 1):
            specs.append(("H2", cn, o, arm, "calibrated", e, "N_saved", prim))
        k = 0
        for cn, arm in (("TS-T", "TS"), ("TPS-T", "TPS"), ("TP-T", "TP")):
            for e in ("0.10", "0.20"):
                for mt in H2_METRIC_COL:
                    if any(s[1] == cn and s[5] == e and s[6] == mt for s in specs):
                        continue
                    k += 1; specs.append(("outside", cn, k, arm, "calibrated", e, mt, False))
        for e in ("0.10", "0.20"):
            k += 1; specs.append(("negative_control", "TS-T@zero", k, "TS", "zero", e, "N_saved", False))          # R17
        for cn, lab in (("TS-T@zero", "zero"), ("TS-T@pureS2", "pureS2"), ("TS-T@v11like", "v11like")):
            for e in ("0.10", "0.20"):
                for mt in H2_METRIC_COL:
                    if cn == "TS-T@zero" and mt == "N_saved":
                        continue
                    k += 1; specs.append(("outside", cn, k, "TS", lab, e, mt, False))
        for fam, cn, o, arm, lab, e, mt, prim in specs:
            Xe = X[(X.eps == e) & (X.rho_label == lab)]
            C.append([fam, cn, o, arm, "T", e, "P8", mt, ";".join(cfgs), prim])
            res = paired(Xe, Xe.arm == arm, Xe.arm == "T", H2_METRIC_COL[mt], worlds, f"H2 {cn} {e} {mt}")
            meta["undefined_worlds"][f"H2|{cn}|{e}|{mt}"] = sum(1 for _, _, d in res if not math.isfinite(d))
            DL += [[fam, cn, "P8", e, mt, c, c.split("|")[0], r, fmt(d)] for c, r, d in res]
        for arm in ("T", "TS", "TP", "TPS"):                                      # R13 / R15 validity set (calibrated, P8, both eps)
            for lab_arm in (arm,):
                for e in ("0.10", "0.20"):
                    Xa = X[(X.rho_label == "calibrated") & (X.arm == lab_arm) & (X.eps == e)].set_index(["config", "rep"])
                    miss = [w for w in worlds if w not in Xa.index]
                    if miss:
                        raise Stop(f"H2 validity {arm} {e}: {len(miss)} worlds without a row")
                    V += [[arm, c, e, r, fmt(Xa.loc[(c, r), "R_cert"])] for c, r in worlds]
        for lab in ("calibrated", "zero", "v11like", "pureS2"):                  # R16: dropped (undefined) deferral worlds per arm
            for arm in sorted(X[X.rho_label == lab].arm.unique()):
                for e in ("0.10", "0.20"):
                    s = X[(X.rho_label == lab) & (X.arm == arm) & (X.eps == e)].true_deferred_share_cal
                    meta["undefined_worlds"][f"H2|deferral_share|{lab}|{arm}|{e}"] = int(s.isna().sum())

    # ------------------------------------------------------------------ H5 (A12 s13 l.422-430; R18-R21; P10)
    h5 = {}
    h5h = {}; nd5 = 0
    for fn, r in read_lines(root / "H5"):
        files.add(("H5", fn)); k = (r["config"], int(r["rep"])); hr = _h({x: v for x, v in r.items() if x != "t_total_s"})     # runtime excluded
        if k in h5:
            if h5h[k] != hr:
                raise Stop(f"NON-identical duplicate H5 world {k} in H5/{fn}")
            nd5 += 1; continue
        h5[k] = r; h5h[k] = hr                                                    # keep-first per world, identical duplicates only
    DUPS["H5"] = nd5
    if h5:
        cfgs = sorted({c for c, _ in h5}); assert len(cfgs) == 4 and all(c.split("|")[0] in A_FIELD and c.endswith("|D2|K0_base") for c in cfgs), cfgs
        reps = sorted({r for _, r in h5}); worlds = [(c, r) for c in cfgs for r in reps]
        miss = [w for w in worlds if w not in h5]
        if miss:
            raise Stop(f"H5: {len(miss)} worlds missing (first {miss[:3]})")
        maxdiff = 0.0
        for o, e in enumerate(("0.20", "0.10"), 1):                               # A12 l.427-428: primary e20, secondary e10
            C.append(["H5", "D6-D2", o, "D6", "D2", e, "H5", "N_saved_cert", ";".join(cfgs), e == "0.20"])
            C.append(["outside", "D6-D2", 10 + o, "D6", "D2", e, "H5", "N_saved", ";".join(cfgs), False])        # 'includes design-assigned cells'
            for c, r in worlds:
                w = h5[(c, r)]; a, b = w["D6"][e if e in w["D6"] else str(float(e))], w["D2"][e if e in w["D2"] else str(float(e))]
                for x in (a, b):
                    maxdiff = max(maxdiff, abs(num(x["n_saved_all_cal"]) - num(x["true_n_saved_cal"])))
                g = c.split("|")[0]
                d1 = num(a["n_saved_cert"]) - num(b["n_saved_cert"]); d2 = num(a["n_saved_all_cal"]) - num(b["n_saved_all_cal"])
                DL.append(["H5", "D6-D2", "H5", e, "N_saved_cert", c, g, r, fmt(d1)]); DL.append(["outside", "D6-D2", "H5", e, "N_saved", c, g, r, fmt(d2)])
                for arm, x in (("D2", b), ("D6", a)):
                    rc = num(x["true_fail_unobs"]); V.append([arm, c, e, r, fmt(0.0 if math.isnan(rc) and x["true_fail_unobs"] is None else rc)])
        assert maxdiff <= 1e-9, ("R20: n_saved_all_cal != true_n_saved_cal", maxdiff)
        meta["h5_allcal_max_abs_diff"] = maxdiff
        meta["h5_skill_contrasts"] = "not available: the frozen v3_a12_h5.run_world rows carry no pinball50 / brier field (DEV-R4-38e H5 part unfillable)"
        for c, r in worlds:                                                       # R21 / P10: learning on reps 1000-1199 only
            w = h5[(c, r)]; comp = bool(w["learning_computed"]); assert comp == (r <= 1199), ("learning gate", c, r)
            if not comp:
                continue
            g = c.split("|")[0]
            for des, L in (("D2", w["D2"]["learning"]), ("D6@0.10", w["D6"]["0.1"]["learning"] if "0.1" in w["D6"] else w["D6"]["0.10"]["learning"]),
                           ("D6@0.20", w["D6"]["0.2"]["learning"] if "0.2" in w["D6"] else w["D6"]["0.20"]["learning"])):
                assert L["computed"] is True, ("learning not computed", c, r, des)
                LR.append([des, "IMSE", g, r, fmt(num(L["imse"]))]); LR.append([des, "atom_id_share", g, r, fmt(num(L["atom_id_share"]))])

    # ------------------------------------------------------------------ write
    W = {"contrasts.csv": (C, ["family", "contrast", "order", "arm_test", "arm_ref", "eps", "set", "metric", "configs", "primary"]),
         "deltas.csv": (DL, ["family", "contrast", "set", "eps", "metric", "config", "geometry", "rep", "delta"]),
         "validity.csv": (V, ["arm", "config", "eps", "rep", "R_cert"]), "learning.csv": (LR, ["design", "metric", "geometry", "rep", "value"]),
         "M.csv": (M, ["method", "set", "eps", "config", "geometry", "rep", "value"]), "E.csv": (E, ["method", "set", "config", "eps", "target", "rep", "value"])}
    shas = {}
    CANON_EPS, CANON_DES = {"0.10", "0.20"}, {"D2", "D6@0.10", "D6@0.20"}          # DEV-R4-38b P1: the BCa seed tag uses these exact strings
    for name, (rows, cols) in W.items():
        df = pd.DataFrame(rows, columns=cols)
        if "eps" in df.columns:
            bad = set(df["eps"].map(str)) - CANON_EPS
            assert not bad, (name, "non-canonical eps strings", sorted(bad))
        if name == "learning.csv":
            bad = set(df["design"].map(str)) - CANON_DES
            assert not bad, (name, "non-canonical design strings", sorted(bad))
        if name == "contrasts.csv":
            df["primary"] = df.primary.map(lambda v: "true" if v else "false")
        p = out / name; df.to_csv(p, index=False, lineterminator="\n"); shas[name] = sha(p)
    meta.update({"identical_duplicates_dropped": dict(DUPS), "outputs_sha256": shas, "n_rows": {k: len(v[0]) for k, v in W.items()}, "input_files": sorted(f"{a}/{b}" for a, b in files),
                 "input_sha256": {f"{a}/{b}": sha(root / a / b) for a, b in sorted(files)}, "code_sha256": sha(Path(__file__))})
    (out / "EXPORT_META.json").write_text(json.dumps(meta, indent=1, default=str), encoding="utf-8")
    return shas


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=("export",)); ap.add_argument("--rows", required=True); ap.add_argument("--out", required=True)
    a = ap.parse_args(); print(json.dumps(export(a.rows, a.out), indent=1))

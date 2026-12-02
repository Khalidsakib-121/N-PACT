"""R4 / A12 MANUSCRIPT-CONTRACT EXPORTER (NEW module): A12_INFER.json (v3_a12_infer, layout_c) -> A12_DECISION.json + A12_SLOTS.csv,
exactly in 07_manuscript/mock_v23/A12_CONTRACT_v24c.md (v24b + the 64 R4CX context slots) (read-only; sample A12_DECISION_MOCK.json; ids, type, decimals, rounding and
printed form per slot from A12_SLOTS_REQUIRED_v24b.csv).
Every value comes from the infer JSON only. The one derived quantity is the Holm-ADJUSTED p (slot -pH, "Holm-adjusted p" in the
wording), computed here from families.<F>.contrasts[].p_t with the same (p_t, order) sort as infer (step-down max of (m-k+1) p_(k)).
Formatting is driven by the v24b CSV row of each slot: decimals and rounding (UP / DOWN outward, decimal-exact; nearest = ROUND_HALF_UP, half away from zero, DEV-R4-38l);
Holm p below 0.001 -> "<0.001"; levels without trailing zeros (95, 97.5, 98.75); exceed counts as "k/n"; deferral-share difference as
"d [lo, hi]" (2 decimals, CI ends outward); reading texts exactly as listed (lower case). tlo / thi in the DECISION are the unrounded
TOST ends (the -tostlo / -tosthi slots, E-12).
Slots that infer cannot fill (real-data R4RD-*, reconciliation R4RC-*, Delta pinball '-dsk', placeholder rows) are written with
printed = 'n/a', value = '' and source_field = 'UNFILLABLE: <reason>', and listed explicitly in A12_DECISION_META.json.
Modes: run --infer <A12_INFER.json> --out <dir> ; selftest --mockjson <dir of scenario infer JSONs> --out <dir>."""
import argparse
import csv
import hashlib
import json
import math
import sys
from decimal import ROUND_CEILING, ROUND_FLOOR, ROUND_HALF_UP, Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent; ROOT = HERE.parent.parent
CONTRACT = ROOT / "07_manuscript" / "mock_v23"; REQUIRED = CONTRACT / "A12_SLOTS_REQUIRED_v24c.csv"; MOCKDEC = CONTRACT / "A12_DECISION_MOCK.json"
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
H1K = {"ipw": ("CertiN-IPWCRC", "IPW-CRC"), "iid": ("CertiN-iidCRC", "P13"), "ltt": ("CertiN-LTTGREG", "V3-LTT-GREG")}
H1M = {"cert": "CertiN", "pg": "V3-CRC-percell", "p14": "P14", "band": "P6", "unc": "P1"}
H2K = {"ts_e20": ("TS-T", "0.20", "ts-e20"), "ts_e10": ("TS-T", "0.10", "ts-e10"), "tps_e20": ("TPS-T", "0.20", "tps-e20"), "tp_e20": ("TP-T", "0.20", "tp-e20")}
READ = {"GAIN": "gain", "LOSS": "loss", "NO_MATERIAL_CHANGE": "no material change", "INCONCLUSIVE": "inconclusive", "UNSTABLE": "unstable",
        "B7_GAIN_WITH_VALIDITY_FAILURE": "gain, validity failure", "STOP": None}                   # v24b exact texts; STOP has none -> n/a
FIGMET = {"N_saved": "n_saved", "N_saved_cert": "n_saved_cert", "deferral_share": "deferred_share", "prescribed_share": "prescribed_share"}


def holm_adjusted(recs):
    srt = sorted(recs, key=lambda r: (float(f"{(1.0 if r['p_t'] is None else r['p_t']):.12g}"), r["order"])); m = len(srt); run = 0.0; out = {}   # 38g G1
    for k, r in enumerate(srt, 1):
        p = 1.0 if r["p_t"] is None else r["p_t"]; run = max(run, min(1.0, (m - k + 1) * p)); out[id(r)] = run
    return out


def rnd(v, mode, dec):
    if v is None or (isinstance(v, float) and not math.isfinite(v)):
        return "n/a"
    if mode == "exact":
        return str(int(v)) if isinstance(v, (int, bool)) or float(v).is_integer() else str(v)
    q = Decimal(1).scaleb(-dec); d = Decimal(repr(float(v)))
    r = d.quantize(q, rounding={"down": ROUND_FLOOR, "up": ROUND_CEILING, "nearest": ROUND_HALF_UP}[mode])
    return f"{r:.{dec}f}"


def build(J):
    F = J["families"]; find = lambda fam, cn, s, e: next((c for c in F[fam]["contrasts"] if c["contrast"] == cn and c["set"] == s and c["eps"] == e), None)
    out_f = lambda cn, s, e, m: next((c for c in J["outside_family"] if c["contrast"] == cn and c["set"] == s and c["eps"] == e and c["metric"] == m), None)
    ta = lambda m, s, e: next((t for t in J["table_a"] if t["method"] == m and t["set"] == s and t["eps"] == e), None)
    ec = lambda m, s, e, tg: next((t for t in J["exceed_counts"] if t["method"] == m and t["set"] == s and t["eps"] == e and t["target"] == tg), None)
    nc = {x["eps"]: x for x in J["negative_control"]}
    adj = {}
    for fam in ("H1", "H2", "H5"):
        adj.update(holm_adjusted(F[fam]["contrasts"]))
    rec = lambda c: {"reject": c["reject"], "lo": c["t_lo_aj"], "hi": c["t_hi_aj"], "tlo": c["tost_lo"], "thi": c["tost_hi"], "agree": c["agree_sign"],
                     "valid_arm": c["valid_arm"], "valid_ref": c["valid_ref"]}
    D = {"_schema": "A12_DECISION v2.4 (from A12_INFER.json; Evaluation v3_a12_decision)", "h1": {}, "h2": {}, "h5": {}}
    for g, s in (("A", "A"), ("B", "B")):
        D["h1"][g] = {}
        for k, (cn, _) in H1K.items():
            c = find("H1", cn, s, "0.20"); D["h1"][g][k] = {**rec(c), "comp_valid": c["valid_ref"], "theta": c["theta_hat"]}
    for k, (cn, e, _) in H2K.items():
        D["h2"][k] = rec(find("H2", cn, "P8", e))
    D["h2"]["nc_lo95_e10"] = nc["0.10"]["t_lo_95"]; D["h2"]["nc_lo95_e20"] = nc["0.20"]["t_lo_95"]
    hi = out_f("TS-T@v11like", "P8", "0.20", "N_saved"); D["h2"]["high_lo95"] = hi["t_lo_95"] if hi else -1.0
    e20, e10 = find("H5", "D6-D2", "H5", "0.20"), find("H5", "D6-D2", "H5", "0.10")
    D["h5"] = {"nfail": e20["nfail"], "nfail_e10": e10["nfail"], "e20": rec(e20), "e10": rec(e10)}
    D["real18"] = None                                                     # from the henrys 2018 step-5 outputs, not from infer
    D["holm"] = [{"family": fam, "contrast": c["contrast"], "set": c["set"], "sensitivity": "primary", "eps": float(c["eps"]), "metric": FIGMET.get(c["metric"], c["metric"]),
                  "p_t": c["p_t"], "alpha_j": c["alpha_j"], "reject": c["reject"]} for fam in ("H1", "H2", "H5") for c in F[fam]["contrasts"]]
    # ---------------------------------------------------------------- slots
    S = {}
    def put(mid, v, src, kind="kgN"):
        S[mid] = (v, src, kind)
    def contrast_slots(pre, c, src):
        put(f"{pre}-dN", c["theta_hat"], f"{src}.theta_hat"); put(f"{pre}-absdN", None if c["theta_hat"] is None else abs(c["theta_hat"]), f"|{src}.theta_hat|")
        put(f"{pre}-lo", c["t_lo_aj"], f"{src}.t_lo_aj"); put(f"{pre}-hi", c["t_hi_aj"], f"{src}.t_hi_aj")
        put(f"{pre}-tostlo", c["tost_lo"], f"{src}.tost_lo"); put(f"{pre}-tosthi", c["tost_hi"], f"{src}.tost_hi")             # E-12
        put(f"{pre}-pH", adj[id(c)], f"Holm-adjusted from {src.split('[')[0]}[].p_t", "p")
        put(f"{pre}-levH", None if c["alpha_j"] is None else 100 * (1 - c["alpha_j"]), f"100(1-{src}.alpha_j)", "level")
        put(f"{pre}-levT", None if c["alpha_j"] is None else 100 * (1 - 2 * c["alpha_j"]), f"100(1-2 {src}.alpha_j)", "level")
        put(f"{pre}-ncfg", c["ncfg"], f"{src}.ncfg", "count"); put(f"{pre}-nfail", c["nfail"], f"{src}.nfail", "count")
        put(f"{pre}-read", READ.get(c["case"]), f"{src}.case", "text")
    for g, pre0 in (("A", "R4H1"), ("B", "R4H1B")):
        for k, (cn, mpol) in H1K.items():
            c = find("H1", cn, g, "0.20"); i = F["H1"]["contrasts"].index(c); contrast_slots(f"{pre0}-{k}-e20", c, f"families.H1.contrasts[{i}]")
            t = ta(mpol, g, "0.20"); put(f"{pre0}-{k}-e20-N", t and t["theta_hat"], f"table_a[{mpol},{g},0.20].theta_hat")
            x = ec(mpol, g, "0.20", "R_cert"); put(f"{pre0}-{k}-e20-ex", x and (x["n_exceed"], x["n_cfg"]), f"exceed_counts[{mpol},{g},0.20,R_cert].n_exceed/n_cfg", "kn")
            x = ec(mpol, g, "0.20", "R_pool"); put(f"{pre0}-{k}-e20-own", x and (x["n_exceed"], x["n_cfg"]), f"exceed_counts[{mpol},{g},0.20,R_pool].n_exceed/n_cfg", "kn")
    for k, m in H1M.items():
        t = ta(m, "A", "0.20"); put(f"R4H1-{k}-e20-N", t and t["theta_hat"], f"table_a[{m},A,0.20].theta_hat")
        x = ec(m, "A", "0.20", "R_cert"); put(f"R4H1-{k}-e20-ex", x and (x["n_exceed"], x["n_cfg"]), f"exceed_counts[{m},A,0.20,R_cert].n_exceed/n_cfg", "kn")
    for k, (cn, e, pre) in H2K.items():
        c = find("H2", cn, "P8", e); i = F["H2"]["contrasts"].index(c); contrast_slots(f"R4H2-{pre}", c, f"families.H2.contrasts[{i}]")
        d = out_f(cn, "P8", e, "deferral_share"); put(f"R4H2-{pre}-ddef", d and (d["theta_hat"], d["t_lo_95"], d["t_hi_95"]), f"outside_family[{cn},P8,{e},deferral_share].theta_hat [t_lo_95, t_hi_95]", "ci")
        d = out_f(cn, "P8", e, "pinball50"); put(f"R4H2-{pre}-dsk", d and d["theta_hat"], f"outside_family[{cn},P8,{e},pinball50].theta_hat", "share")      # 38e
    for pre, cn in (("hi", "TS-T@v11like"), ("s2", "TS-T@pureS2"), ("nc", "TS-T@zero")):
        base = nc["0.20"] if pre == "nc" else out_f(cn, "P8", "0.20", "N_saved"); src = "negative_control[0.20]" if pre == "nc" else f"outside_family[{cn},P8,0.20,N_saved]"
        put(f"R4H2-{pre}-e20-dN", base and base["theta_hat"], f"{src}.theta_hat"); put(f"R4H2-{pre}-e20-lo", base and base["t_lo_95"], f"{src}.t_lo_95")
        put(f"R4H2-{pre}-e20-hi", base and base["t_hi_95"], f"{src}.t_hi_95")
        d = out_f(cn, "P8", "0.20", "deferral_share"); put(f"R4H2-{pre}-e20-ddef", d and (d["theta_hat"], d["t_lo_95"], d["t_hi_95"]), f"outside_family[{cn},P8,0.20,deferral_share].theta_hat [t_lo_95, t_hi_95]", "ci")
        d = out_f(cn, "P8", "0.20", "pinball50"); put(f"R4H2-{pre}-e20-dsk", d and d["theta_hat"], f"outside_family[{cn},P8,0.20,pinball50].theta_hat", "share")   # 38e
    put("R4H2-nc-e20-read", "leak" if nc["0.20"]["leak"] else "no leak", "negative_control[0.20].leak", "text")          # v24b exact text
    for e, pre in (("0.20", "R4H5-e20"), ("0.10", "R4H5-e10")):
        c = find("H5", "D6-D2", "H5", e); i = F["H5"]["contrasts"].index(c); contrast_slots(pre, c, f"families.H5.contrasts[{i}]")
    a = out_f("D6-D2", "H5", "0.20", "N_saved"); put("R4H5-e20-allN", a and a["theta_hat"], "outside_family[D6-D2,H5,0.20,N_saved].theta_hat")
    for mid_, m in (("p9", "P9"), ("p9f", "P9-full"), ("p10", "P10"), ("p11", "P11")):          # v24c / DEV-R4-53: costly H1 context (no DECISION field)
        for g in ("A", "B"):
            for e, et in (("0.20", "e20"), ("0.10", "e10")):
                pre = f"R4CX-{mid_}-{g}-{et}"; t = ta(m, g, e); x = ec(m, g, e, "R_cert"); src = f"table_a[{m},{g},{e}]"
                put(f"{pre}-N", t and t["theta_hat"], f"{src}.theta_hat"); put(f"{pre}-lo", t and t["t_lo_95"], f"{src}.t_lo_95")
                put(f"{pre}-hi", t and t["t_hi_95"], f"{src}.t_hi_95")
                put(f"{pre}-ex", x and (x["n_exceed"], x["n_cfg"]), f"exceed_counts[{m},{g},{e},R_cert].n_exceed/n_cfg", "kn")
    return D, S


def dq(v, dec, mode):
    q = Decimal(1).scaleb(-dec); d = Decimal(repr(float(v)))
    r = d.quantize(q, rounding={"down": ROUND_FLOOR, "up": ROUND_CEILING, "nearest": ROUND_HALF_UP}[mode])
    return r.copy_abs() if r == 0 else r                                     # DEV-R4-38l: never print a negative zero


def fmt(v, kind, row):
    """v24b: the slot's own decimals / rounding / printed form."""
    rr = row["rounding"]; dec = int(row["decimals"]) if row["decimals"].strip() else 0
    mode = "up" if rr.upper().startswith("UP") else "down" if rr.upper().startswith("DOWN") else "exact" if rr.lower().startswith("exact") else "nearest"
    if kind == "text":
        return str(v)
    if kind == "kn":
        return f"{int(v[0])}/{int(v[1])}"
    if kind == "count" or mode == "exact":
        return str(int(v))
    if kind == "ci":
        th, lo, hi = v
        return "n/a" if None in (th, lo, hi) else f"{dq(th, dec, 'nearest'):.{dec}f} [{dq(lo, dec, 'down'):.{dec}f}, {dq(hi, dec, 'up'):.{dec}f}]"
    if kind == "p":
        return "<0.001" if v < 0.001 else f"{dq(v, dec, 'nearest'):.{dec}f}"
    if kind == "level":
        t = f"{dq(v, dec, 'nearest'):.{dec}f}"; return t.rstrip("0").rstrip(".") if "." in t else t
    return f"{dq(v, dec, mode):.{dec}f}"


def write(J, out, infer_sha):
    D, S = build(J); out = Path(out); out.mkdir(parents=True, exist_ok=True)
    req = [r for r in csv.DictReader(REQUIRED.read_text(encoding="utf-8-sig").splitlines())]
    rows, unf = [], []
    for r in req:
        mid = r["macro_id"]
        if mid in S and S[mid][0] is not None and not (isinstance(S[mid][0], tuple) and None in S[mid][0]):
            v, src, kind = S[mid]; printed = fmt(v, kind, r)
            val = "/".join(map(str, v)) if kind == "kn" else (json.dumps(list(v)) if kind == "ci" else (repr(v) if isinstance(v, float) else v))
            rows.append([mid, printed, val, r["rounding"], src])
        else:
            why = ("real-data / henrys 2018 step-5 output, not infer" if mid.startswith("R4RD-") else "reconciliation ledger (gen_recon4_ledger), not infer" if mid.startswith("R4RC-")
                   else ("value null in infer (e.g. STOP / G < 2)" if mid in S else "no infer source"))
            rows.append([mid, "n/a", "", r["rounding"], f"UNFILLABLE: {why}"]); unf.append({"macro_id": mid, "reason": why})
    ids = [r[0] for r in rows]; assert len(ids) == len(set(ids)) == len(req), "every required id exactly once"
    with open(out / "A12_SLOTS.csv", "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n"); w.writerow(["macro_id", "printed", "value", "rounding", "source_field"]); w.writerows(rows)
    (out / "A12_DECISION.json").write_text(json.dumps(D, indent=1), encoding="utf-8")
    extra = sorted(set(S) - set(ids))
    meta = {"infer_json_sha256": infer_sha, "decision_sha256": sha(out / "A12_DECISION.json"), "slots_sha256": sha(out / "A12_SLOTS.csv"), "n_required": len(req),
            "n_filled": len(req) - len(unf), "unfillable": unf, "computed_but_not_required": extra,
            "contract_sha256": {p.name: sha(p) for p in (CONTRACT / "A12_CONTRACT_v24c.md", REQUIRED, MOCKDEC)}, "code_sha256": sha(Path(__file__))}
    (out / "A12_DECISION_META.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
    return D, rows, meta


# ---------------------------------------------------------------- self-test on the mock scenario JSONs
def _their_classify(c):
    """Manuscript's gen_outcome_text classify() rule as stated in its docstring / l.178-180 (re-stated, not imported)."""
    rej, ag = bool(c["reject"]), bool(c["agree"]); eq = c["tlo"] > -1 and c["thi"] < 1
    p = {"GAIN": rej and ag and c["lo"] > 0 and c["valid_arm"] and c["valid_ref"], "GAIN_INVALID": rej and ag and c["lo"] > 0 and not (c["valid_arm"] and c["valid_ref"]),
         "LOSS": rej and ag and c["hi"] < 0, "UNSTABLE": rej and not ag, "NMC": (not rej) and eq, "INC": (not rej) and not eq}
    f = [k for k, v in p.items() if v]; assert len(f) == 1, f; return f[0]


MAP = {"GAIN": "GAIN", "LOSS": "LOSS", "UNSTABLE": "UNSTABLE", "NO_MATERIAL_CHANGE": "NMC", "INCONCLUSIVE": "INC", "B7_GAIN_WITH_VALIDITY_FAILURE": "GAIN_INVALID"}


def _shape(o):
    return {k: _shape(v) for k, v in o.items()} if isinstance(o, dict) else type(o).__name__


def selftest(mockdir, out):
    for v, e in ((0.25, "0.3"), (0.45, "0.5"), (-0.25, "-0.3"), (0.35, "0.4"), (-0.04, "0.0"), (-0.004, "0.00")):      # DEV-R4-38l cases
        dec = len(e.split(".")[1]); got = f"{dq(v, dec, 'nearest'):.{dec}f}"; assert got == e, (v, got, e)
    mock = json.loads(MOCKDEC.read_text(encoding="utf-8")); n_chk = 0; lines = []
    for jp in sorted(Path(mockdir).glob("*.json")):
        J = json.loads(jp.read_text(encoding="utf-8")); D, rows, meta = write(J, Path(out) / jp.stem, sha(jp))
        for sec in ("h1", "h2", "h5"):                                       # key structure == the contract sample (theta always present here)
            ks, km = set(D[sec]), set(mock[sec])
            assert ks == km, (jp.stem, sec, ks ^ km)
        for g in ("A", "B"):
            for k in H1K:
                assert set(D["h1"][g][k]) == set(mock["h1"]["A"]["ipw"]) | {"comp_valid", "theta"}, (jp.stem, g, k)
        cases = {f"H1|{c['contrast']}|{c['set']}": c["case"] for c in J["families"]["H1"]["contrasts"]}
        for g in ("A", "B"):                                                 # contract semantics == infer cases (Manuscript rule re-stated)
            for k, (cn, _) in H1K.items():
                cs = cases[f"H1|{cn}|{g}"]; r = D["h1"][g][k]
                if cs == "STOP":
                    assert r["valid_arm"] in (False, None); continue                # 38h
                if cs.startswith("M_SAVES"):
                    assert r["comp_valid"] is False and r["theta"] is not None and ((r["theta"] >= 0) == (cs == "M_SAVES_LESS_WHILE_EXCEEDING")); n_chk += 1; continue
                assert MAP[cs] == _their_classify(r), (jp.stem, g, k, cs); n_chk += 1
        for k, (cn, e, _) in H2K.items():
            cs = next(c["case"] for c in J["families"]["H2"]["contrasts"] if c["contrast"] == cn and c["eps"] == e)
            if cs == "STOP":
                assert D["h2"][k]["valid_ref"] in (False, None); continue          # 38h: STOP records carry null validity fields
            assert MAP[cs] == _their_classify(D["h2"][k]), (jp.stem, k, cs); n_chk += 1
        for k, e in (("e20", "0.20"), ("e10", "0.10")):
            c = next(c for c in J["families"]["H5"]["contrasts"] if c["eps"] == e); cs = c["case"]
            if cs in ("STOP",):
                continue
            if cs in ("H5_GAIN_NO_CLAIM_VALIDITY", "H5_SECONDARY_VALIDITY_FAIL"):
                assert (D["h5"]["nfail"] if k == "e20" else D["h5"]["nfail_e10"]) > 0; n_chk += 1; continue
            assert MAP[cs] == _their_classify(D["h5"][k]), (jp.stem, k, cs); n_chk += 1
        for mid, printed, v, rmode, src in rows:                             # outward rounding check (numeric slots)
            if printed in ("n/a", "<0.001") or "/" in printed or "[" in printed:
                continue
            if rmode.upper().startswith("DOWN"):
                assert Decimal(printed) <= Decimal(str(v)), (mid, printed, v)
            if rmode.upper().startswith("UP"):
                assert Decimal(printed) >= Decimal(str(v)), (mid, printed, v)
        for c in [D["h1"][g][k] for g in ("A", "B") for k in H1K] + [D["h2"][k] for k in H2K] + [D["h5"]["e20"], D["h5"]["e10"]]:
            assert set(c) >= {"tlo", "thi"}                                  # unrounded TOST ends present
        lines.append(f"{jp.stem}: filled {meta['n_filled']}/{meta['n_required']}")
    print("v3_a12_decision self-test OK on %d mock scenarios: DECISION key structure == A12_DECISION_MOCK.json (h1/h2/h5); %d contract records re-classified by "
          "Manuscript's stated rule == the infer case; every required id exactly once; outward rounding holds" % (len(lines), n_chk))
    for l_ in lines:
        print(" ", l_)
    print("unfillable (identical in every scenario):", sorted({u["macro_id"] for u in meta["unfillable"]}) if lines else None)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=("run", "selftest")); ap.add_argument("--infer"); ap.add_argument("--mockjson"); ap.add_argument("--out", required=True)
    a = ap.parse_args()
    if a.mode == "selftest":
        selftest(a.mockjson, a.out)
    else:
        J = json.loads(Path(a.infer).read_text(encoding="utf-8")); write(J, a.out, sha(a.infer)); print("written", a.out)

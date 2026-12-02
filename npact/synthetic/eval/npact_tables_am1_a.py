r"""npact_tables_am1_a.py  VERSION a   (N-PACT V7 synthetic benchmark, Amendment 1; EVALUATION agent)

Scorer-side table builder. Reads only frozen run outputs (DECISIONS / SCORES / SCORES_CMP csv); every number is computed here.

size5:  TABLE_SIZE5.csv, one row per response scenario x information level x field size (100, 150, 300, 600, 1200) x eps
        from final/run (108 fields) and final/amend1/run (72 fields). Columns: fields; nonempty (fields with at least one
        calibration cell prescribed); share_cut_mean; N_saved_mean (kg N/ha, all calibration cells); oracle_saved_mean (the
        known-truth reference); Rcert_max, Rcert_mean, se_max; viol_3se (R_cert_mc > eps + 3 s.e.); empty (fields with an
        empty map) and, over those fields, the design-only feasibility term at the REALIZED assignment:
            T = sum_d (u_d / u+) / (k_d + 1),  d over the lower rates 0..3; among calibration cells (method's split):
            D_d = cells recommended rate d, k_d = cells of D_d assigned d, u_d = |D_d| - k_d, u+ = sum_d u_d
        computed here from DECISIONS.csv (split, a_index, d_index) alone -- no yield enters -- and asserted equal to the
        scorer's feas_term. Rule (3) can prescribe only if T <= eps. empty_design_only = empty maps with T > eps (+1e-12, the
        rule's tolerance); empty_observed_failures = empty maps with T <= eps (the observed failures keep the bound above eps);
        empty_no_eligible = empty maps with u+ = 0 (T undefined; not in the mean / range).
cmp:    TABLE_CMP.csv, one row per scope (final = the 108 fields pooled over 300 / 600 / 1200 cells; small = the 72 fields of
        100 / 150 cells) x method (NPACT, IPWCRC, IIDCRC, LTTGREG) x response scenario x information level x eps, plus ALL rows.
        Columns: fields; nonempty; cand_check_failed (fields where the design-only candidate check fails; comparators only);
        share_cut_mean; N_saved_mean; diff_npact_minus_method_mean (paired by field, kg N/ha) with npact_more / npact_less /
        equal (field counts; |difference| <= 1e-9 kg N/ha counts as equal); Rcert_max; Rcert_mean; se_max; above_eps; viol_3se; viol_3se_fields (field:z of each); loss_gt_delta_share (share
        of the method's cut calibration cells whose true loss against their own standard-rate yield exceeds delta; cells
        pooled over the fields of the row); n_cut_cells. Also prints every comparator row above eps by more than 3 s.e.

Usage: python -I npact_tables_am1_a.py size5 --final <final/run> --small <final/amend1/run> --out <TABLE_SIZE5.csv>
       python -I npact_tables_am1_a.py cmp --final <final/run> --small <final/amend1/run> --cmp-final <dir> --cmp-small <dir> --out <TABLE_CMP.csv>
"""
import sys

sys.dont_write_bytecode = True
import argparse  # noqa: E402
import csv  # noqa: E402
import hashlib  # noqa: E402
import io  # noqa: E402
import math  # noqa: E402
import os  # noqa: E402
from pathlib import Path  # noqa: E402

RESP = ("surplus", "heterogeneous", "limited"); LEV = ("high", "low"); EPS = (0.1, 0.2); BASE = 4
TOL = 1e-9          # kg N/ha: paired differences within TOL count as equal (the two scorers sum in different orders)


def _sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def _read(p):
    with open(p, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh))


def mean(v):
    v = list(v); return sum(v) / len(v) if v else float("nan")


def r6(x):
    return "" if x is None or (isinstance(x, float) and x != x) else (round(x, 6) if isinstance(x, float) else x)


def split_scen(s):
    resp, lev = s.rsplit("_", 1); assert resp in RESP and lev in LEV, s
    return resp, lev


def zval(r):
    se = float(r["R_cert_mc_se"]); dlt = float(r["R_cert_mc"]) - float(r["eps"])
    return dlt / se if se > 0 else (math.inf if dlt > 0 else -math.inf)


def write(out, cols, rows):
    out = Path(out).resolve(); root = Path(__file__).resolve().parents[1]
    # [release] the original restriction of the output folder to the benchmark work folders is lifted
    buf = io.StringIO(); w = csv.writer(buf, lineterminator="\n"); w.writerow(cols); w.writerows([[r6(r.get(c)) for c in cols] for r in rows])
    tmp = Path(str(out) + ".tmp")
    with open(tmp, "w", encoding="utf-8", newline="") as fh:
        fh.write(buf.getvalue())
    os.replace(tmp, out); print(buf.getvalue()); print(out.name, "sha256", _sha(out))


def feas_terms(dec_path):
    """{field: (T or None, u+)} from DECISIONS.csv alone."""
    cnt = {}
    for r in _read(dec_path):
        if r["split"] != "calibration":
            continue
        d = int(r["d_index"])
        if d == BASE:
            continue
        c = cnt.setdefault(r["field_year"], {}).setdefault(d, [0, 0]); c[0] += 1; c[1] += int(int(r["a_index"]) == d)
    out = {}
    for fy, g in cnt.items():
        U = sum(n - k for n, k in g.values())
        out[fy] = ((sum(((n - k) / U) / (k + 1) for _, (n, k) in sorted(g.items())) if U else None), U)
    return out


def size5(a):
    rows_in = []
    for tag, d in (("final", a.final), ("small", a.small)):
        S = _read(Path(d) / "SCORES.csv"); ft = feas_terms(Path(d) / "DECISIONS.csv")
        print(f"{tag}: SCORES {_sha(Path(d) / 'SCORES.csv')[:16]} DECISIONS {_sha(Path(d) / 'DECISIONS.csv')[:16]} rows {len(S)}")
        for r in S:
            T, U = ft.get(r["field_year"], (None, 0)); assert U == int(r["u_plus"]), (tag, r["field_year"])
            if T is not None:
                assert abs(T - float(r["feas_term"])) < 1e-12, (tag, r["field_year"], T, r["feas_term"])
            rows_in.append({**r, "_T": T})
    out = []
    for resp in RESP:
        for lev in LEV:
            for n in (100, 150, 300, 600, 1200):
                for eps in EPS:
                    G = [r for r in rows_in if split_scen(r["scenario"]) == (resp, lev) and int(r["n"]) == n and float(r["eps"]) == eps]
                    assert len(G) == 6, (resp, lev, n, eps, len(G))
                    E = [r for r in G if not int(r["nonempty"])]; Td = [r["_T"] for r in E if r["_T"] is not None]
                    out.append({"response_scenario": resp, "information_level": lev, "n": n, "eps": eps, "fields": len(G),
                                "nonempty": sum(int(r["nonempty"]) for r in G), "share_cut_mean": mean(float(r["share_cut_cal"]) for r in G),
                                "N_saved_mean": mean(float(r["n_saved_cal"]) for r in G), "oracle_saved_mean": mean(float(r["oracle_saved_cal"]) for r in G),
                                "Rcert_max": max(float(r["R_cert_mc"]) for r in G), "Rcert_mean": mean(float(r["R_cert_mc"]) for r in G),
                                "se_max": max(float(r["R_cert_mc_se"]) for r in G), "viol_3se": sum(zval(r) > 3 for r in G), "empty": len(E),
                                "feas_term_empty_mean": mean(Td) if Td else None, "feas_term_empty_min": min(Td) if Td else None,
                                "feas_term_empty_max": max(Td) if Td else None,
                                "empty_design_only": sum(t > eps + 1e-12 for t in Td), "empty_observed_failures": sum(t <= eps + 1e-12 for t in Td),
                                "empty_no_eligible": sum(r["_T"] is None for r in E)})
    cols = list(out[0]); write(a.out, cols, out)
    for eps in EPS:
        for n in (100, 150, 300, 600, 1200):
            G = [r for r in out if r["n"] == n and r["eps"] == eps]
            print(f"eps {eps} n {n}: fields {sum(r['fields'] for r in G)} nonempty {sum(r['nonempty'] for r in G)} empty {sum(r['empty'] for r in G)} "
                  f"design-only {sum(r['empty_design_only'] for r in G)} observed-failures {sum(r['empty_observed_failures'] for r in G)} "
                  f"no-eligible {sum(r['empty_no_eligible'] for r in G)} viol_3se {sum(r['viol_3se'] for r in G)}")


def cmp_(a):
    out = []; viol = []
    for scope, dn, dc in (("final", a.final, a.cmp_final), ("small", a.small, a.cmp_small)):
        SN = _read(Path(dn) / "SCORES.csv"); SC = _read(Path(dc) / "SCORES_CMP.csv")
        print(f"{scope}: SCORES {_sha(Path(dn) / 'SCORES.csv')[:16]} SCORES_CMP {_sha(Path(dc) / 'SCORES_CMP.csv')[:16]} rows {len(SN)} / {len(SC)}")
        assert all(int(r["lam_check_equal"]) and int(r["presc_check_equal"]) and int(r["npact_control_equal"]) for r in SC), scope
        npx = {(r["field_year"], float(r["eps"])): r for r in SN}
        allr = [{**r, "method": "NPACT", "candidate_check_passed": "1", "n_presc_cal": r["n_presc_cal"]} for r in SN] + SC
        assert len(SC) == 3 * len(SN)
        for r in SC:
            assert r["scenario"] == npx[(r["field_year"], float(r["eps"]))]["scenario"] and r["oracle_saved_cal"] == npx[(r["field_year"], float(r["eps"]))]["oracle_saved_cal"]
            if zval(r) > 3:
                viol.append((scope, r["field_year"], r["scenario"], r["n"], r["method"], r["eps"], r["R_cert_mc"], r["R_cert_mc_se"], zval(r)))
        for mth in ("NPACT", "IPWCRC", "IIDCRC", "LTTGREG"):
            for resp in RESP + ("ALL",):
                for lev in (LEV if resp != "ALL" else ("ALL",)):
                    for eps in EPS:
                        G = [r for r in allr if r["method"] == mth and float(r["eps"]) == eps and (resp == "ALL" or split_scen(r["scenario"]) == (resp, lev))]
                        assert len(G) == (len(SN) // 2 if resp == "ALL" else len(SN) // 12), (scope, mth, resp, lev, eps, len(G))
                        dif = [float(npx[(r["field_year"], eps)]["n_saved_cal"]) - float(r["n_saved_cal"]) for r in G]
                        w = [int(r["n_presc_cal"]) for r in G]; W = sum(w)
                        lg = sum(float(r["share_true_loss_gt_delta"]) * k for r, k in zip(G, w) if k) / W if W else None
                        cmpr = mth != "NPACT"
                        out.append({"scope": scope, "method": mth, "response_scenario": resp, "information_level": lev, "eps": eps, "fields": len(G),
                                    "nonempty": sum(int(r["nonempty"]) for r in G),
                                    "cand_check_failed": sum(1 - int(r["candidate_check_passed"]) for r in G) if cmpr else None,
                                    "share_cut_mean": mean(float(r["share_cut_cal"]) for r in G), "N_saved_mean": mean(float(r["n_saved_cal"]) for r in G),
                                    "diff_npact_minus_method_mean": mean(dif) if cmpr else None,
                                    "npact_more": sum(x > TOL for x in dif) if cmpr else None, "npact_less": sum(x < -TOL for x in dif) if cmpr else None,
                                    "equal": sum(abs(x) <= TOL for x in dif) if cmpr else None,
                                    "Rcert_max": max(float(r["R_cert_mc"]) for r in G), "Rcert_mean": mean(float(r["R_cert_mc"]) for r in G),
                                    "se_max": max(float(r["R_cert_mc_se"]) for r in G), "above_eps": sum(float(r["R_cert_mc"]) > eps for r in G),
                                    "viol_3se": sum(zval(r) > 3 for r in G),
                                    "viol_3se_fields": ";".join(f"{r['field_year']}:z={zval(r):.2f}" for r in G if zval(r) > 3),
                                    "loss_gt_delta_share": lg, "n_cut_cells": W})
    write(a.out, list(out[0]), out)
    print(f"comparator rows above eps by more than 3 s.e.: {len(viol)}")
    for v in sorted(viol, key=lambda t: -t[-1]):
        print("  " + " ".join(str(x) for x in v[:8]) + f" z {v[8]:.1f}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=("size5", "cmp")); ap.add_argument("--final", required=True)
    ap.add_argument("--small", required=True); ap.add_argument("--cmp-final"); ap.add_argument("--cmp-small"); ap.add_argument("--out", required=True)
    a_ = ap.parse_args(); {"size5": size5, "cmp": cmp_}[a_.mode](a_)
# [N-PACT code release] edited only where marked [release]: absolute paths replaced by repository-relative ones.

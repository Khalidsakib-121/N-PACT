r"""npact_runner_cmp_a.py  VERSION a   (N-PACT V7 synthetic benchmark, Amendment 1 A1.2; EVALUATION agent)

Comparator runner: decisions of the paper's three fixed risk-control alternatives, from the SAME released
v3_analysis.analyse call as the frozen N-PACT run. Observed table only; the truth table is never opened (the audit hook of
npact_runner_b, imported here by path with its sha256 pinned, refuses it).

Mapping (final/amend1/CMP_META.json, logged before this script first ran; asserted here):
  IPWCRC = released policy "IPW-CRC", IIDCRC = "P13", LTTGREG = "V3-LTT-GREG".
Per field: the field is built exactly as in npact_runner_b.run_field (hash split, FieldData, tag), and analyse is called with
the released comparator registry v3_comparators.make_comparators({"skip": SKIP}) where SKIP holds every registered name except
P13, so the only policy added to the released list is P13. Then
  (1) the V3-CRC decisions (split, a_index, d, tau, margin, lambda-hat and prescription at both eps, delta, n_train, n_cal)
      are compared with the frozen DECISIONS.csv / FIELDS.csv given on the command line, as exact text; any difference STOPS
      the run (exit code 3);
  (2) for each method and eps: lambda = the row's lambda_hat (full calibration set), deployed map from
      art['per_eps'][eps]['deployed'][name]; asserted: same d as N-PACT, on == (s >= lambda) & (d != a_std), and the
      threshold recomputed directly with the released functions (v3_core.ht_terms + crc; v3_comparators.p13_policy;
      v3_core.ppi_terms + ltt_ppi; 'defer all' when the design-only candidate check fails) equals lambda exactly. These are
      the calls the scorer repeats in every re-draw.
Outputs (INTERFACE_v2): DECISIONS_CMP.csv (d_index_cmp = N-PACT's d, margin_cmp = N-PACT's margin; extra columns q10_d,
q50_d, q90_d = the model's quantile predictions at the recommended rate, needed by the LTT-GREG surrogate), FIELDS_CMP.csv
(field x method x eps: lam, candidate_check_passed, n_presc_cal; extra: candidate_set, B_ipw, n_fold), RUN_CMP_META.json.
Resumable: parts_cmp/DECC_<field>.csv + FLDC_<field>.json (reused only for the same script / input shas).

Usage: python -I npact_runner_cmp_a.py --observed <csv> --allowlist <json> --frozen-decisions <DECISIONS.csv>
           --frozen-fields <FIELDS.csv> --cmp-meta <CMP_META.json> --out <dir> [--fields FY001,..] [--workers 1..6]
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys  # noqa: E402

sys.dont_write_bytecode = True
import argparse  # noqa: E402
import csv  # noqa: E402
import hashlib  # noqa: E402
import importlib.util  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402

VERSION = "a"
HERE = Path(__file__).resolve().parent
RB_SHA = "b57877ed4aef44ec0a45b667ab2092f5c81658a790fe27864bcc5b7604187850"      # eval/npact_runner_b.py of this release [release 1.1.0]; the final-run runner was fa3b7d5f (release 1.0.0 still pinned it and could not start)


def _sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def _load_rb():
    p = HERE / "npact_runner_b.py"; got = _sha(p)
    assert got == RB_SHA, f"npact_runner_b.py sha256 {got} != pinned {RB_SHA}"
    spec = importlib.util.spec_from_file_location("npact_runner_b", p); m = importlib.util.module_from_spec(spec)
    sys.modules["npact_runner_b"] = m; spec.loader.exec_module(m)
    return m


RB = _load_rb()                # import installs the truth-file audit hook (also in every spawned worker)
BASE = RB.BASE
METHODS = (("IPWCRC", "IPW-CRC"), ("IIDCRC", "P13"), ("LTTGREG", "V3-LTT-GREG"))
SKIP = ("P1", "P2", "P3", "P4", "P5", "P6", "P8", "P9", "P10", "P11", "P12", "P9-full", "P14")       # everything but P13
TAGS = {0.10: "e10", 0.20: "e20"}
DEC_COLS = ["field_year", "design_cell_id", "split", "a_index", "d_index_cmp", "tau", "margin_cmp"] + \
           [f"presc_{c}_{t}" for c, _ in METHODS for t in ("e10", "e20")] + ["q10_d", "q50_d", "q90_d"]
FLD_COLS = ["field_year", "method", "eps", "lam", "candidate_check_passed", "n_presc_cal", "candidate_set", "B_ipw", "n_fold"]


def run_field(rel_dir, fy, g, frozen_rows, frozen_field):
    R = RB.released(rel_dir); K, VA, SPL, RN, SD = (R[k] for k in ("K", "VA", "SPL", "RN", "SD"))
    import v3_comparators as VC
    assert Path(VC.__file__).resolve().parent == Path(rel_dir).resolve()
    _f = RB._f; t0 = time.perf_counter()
    ids = g["id"]; G = len(ids); rates = np.asarray(RB.RATES, float)
    train, fold = SPL.hash_split(fy, ids, RB.TRAIN_FRAC)
    RN._CTX["ids"] = np.asarray(ids); RN._CTX["key"] = fy
    F = VA.FieldData(tag=f"v7synth|{fy}", X=g["X"], rates=rates, A=g["A"].astype(int), Y=g["Y"], pi=np.full((G, 5), RB.PI),
                     train=train.copy(), base=BASE, cost_ratio=K.COST_RATIO_T_HA_PER_KG_HA, price_per_yield_unit=SD.USD_PER_T,
                     group=None, crc_strata=None, xy=None, N_pop=G)
    cal = F.cal; cap = {}; registry = VC.make_comparators({"skip": SKIP})

    def comparators(F_, ctx):                                            # the released registry: adds P13 only
        out = registry(F_, ctx); assert [p.name for p in out] == ["P13"], [p.name for p in out]
        cap[ctx["eps"]] = {"B": float(ctx["B"]), "feasible": bool(ctx["feasible"]), "cand": ctx["cand"].copy()}
        return out
    rows, art = VA.analyse(F, SD.B_N, comparators=comparators, want_cov=False, want_frontier=False)
    eps_list = tuple(K.EPS); pe = art["per_eps"]; Q = art["Q"]; delta = float(art["delta"])
    tau, d, s = pe[eps_list[0]]["tau"], pe[eps_list[0]]["d"], pe[eps_list[0]]["s"]
    for e in eps_list[1:]:
        if not (np.array_equal(tau, pe[e]["tau"]) and np.array_equal(d, pe[e]["d"]) and np.array_equal(s, pe[e]["s"])):
            raise RB.StopRun(f"{fy}: tau / d / s differ between eps values")
    assert art["backend"] == f"sklearn-HGB symmetrised P={RB.P_ORDERS}" and Q.shape == (G, 5, 3)
    # ---- (1) V3-CRC must equal the frozen N-PACT run exactly (text comparison)
    lam_v3 = {}; on_v3 = {}
    for e in eps_list:
        rr = [r for r in rows if r["policy"] == "V3-CRC" and r["eps"] == e]; assert len(rr) == 1
        lam_v3[e] = float(rr[0]["lambda_hat"]); on_v3[e] = np.asarray(pe[e]["deployed"]["V3-CRC"][1], bool)
    sp = np.where(train, "training", "calibration"); bad = []
    if len(frozen_rows) != G:
        bad.append(f"rows {len(frozen_rows)} != {G}")
    else:
        for i, fr in enumerate(frozen_rows):
            mine = (ids[i], sp[i], str(int(F.A[i])), str(int(d[i])), _f(tau[i]), _f(s[i]), _f(lam_v3[0.10]), _f(lam_v3[0.20]),
                    str(int(on_v3[0.10][i])), str(int(on_v3[0.20][i])))
            theirs = tuple(fr[c] for c in ("design_cell_id", "split", "a_index", "d_index", "tau", "margin", "lam_e10", "lam_e20", "presc_e10", "presc_e20"))
            if mine != theirs:
                bad.append(f"cell {ids[i]}: {mine} != {theirs}")
    ff = (str(G), str(int(train.sum())), str(int(cal.sum())), _f(delta), _f(lam_v3[0.10]), _f(lam_v3[0.20]))
    if ff != tuple(frozen_field[c] for c in ("n", "n_train", "n_cal", "delta", "lam_e10", "lam_e20")):
        bad.append(f"field row {ff}")
    if bad:
        raise RB.StopRun(f"{fy}: V3-CRC decisions differ from the frozen run ({len(bad)} differences; first: {bad[0]})")
    # ---- (2) the three comparators
    folds = K.eval_folds(cal, f"V3-evalfold|{F.tag}"); n_fold = int(min(folds[0].sum(), folds[1].sum()))
    h = K.ht_terms(d, tau, F.A, F.Y, F.pi, F.base); f_, g_ = K.ppi_terms(Q, d, tau, F.A, F.pi, F.base)
    lam, on, fld = {}, {}, []
    for e in eps_list:
        feas, B = cap[e]["feasible"], cap[e]["B"]; assert cap[e]["cand"].all(), f"{fy}: candidate restriction"
        for code, name in METHODS:
            rr = [r for r in rows if r["policy"] == name and r["eps"] == e]; assert len(rr) == 1, (name, len(rr))
            lm = float(rr[0]["lambda_hat"]); dd, o = pe[e]["deployed"][name]; o = np.asarray(o, bool)
            assert bool(rr[0]["feasible"]) == feas and rr[0]["n_fold"] == n_fold and float(rr[0]["B"]) == B
            assert np.array_equal(dd, d) and np.array_equal(o, (s >= lm) & (d != BASE)), f"{fy} {name}: not a threshold on N-PACT's d / margin"
            if code == "IPWCRC":
                l2 = K.crc(s, h, cal, B, e - SD.B_N) if feas else K.INF
            elif code == "IIDCRC":
                l2 = VC.p13_policy(F, {"d": d, "s": s, "tau": tau, "feasible": feas, "eps_prime": e - SD.B_N}).choose(cal)
            else:
                l2 = K.ltt_ppi(s, h, f_, g_, cal, e) if feas else K.INF
            assert l2 == lm, f"{fy} {name} eps {e}: direct threshold {l2} != analyse {lm}"
            assert feas or lm == K.INF
            lam[(code, e)] = lm; on[(code, e)] = o
            fld.append({"field_year": fy, "method": code, "eps": _f(e), "lam": _f(lm), "candidate_check_passed": int(feas),
                        "n_presc_cal": int((o & cal).sum()), "candidate_set": rr[0]["candidate_set"], "B_ipw": _f(B), "n_fold": n_fold})
    qd = Q[np.arange(G), d]
    dec = [[fy, ids[i], sp[i], int(F.A[i]), int(d[i]), _f(tau[i]), _f(s[i])] + [int(on[(c, e)][i]) for c, _ in METHODS for e in eps_list]
           + [_f(qd[i, 0]), _f(qd[i, 1]), _f(qd[i, 2])] for i in range(G)]
    diag = {"n": G, "n_cal": int(cal.sum()), "t_field_s": round(time.perf_counter() - t0, 3), "peak_mem_mb": RB.peak_mem_mb(), "pid": os.getpid(),
            "v3crc_equal_frozen": True}
    return dec, fld, diag


def do_field(task):
    rel_dir, fy, g, frozen_rows, frozen_field, parts, prov = task
    try:
        dec, fld, diag = run_field(rel_dir, fy, g, frozen_rows, frozen_field)
    except RB.StopRun as ex:
        return fy, {"stop": str(ex)}
    dp = Path(parts) / f"DECC_{fy}.csv"; RB._atomic_write(dp, RB._csv_text(DEC_COLS, dec))
    rec = {"fields": fld, "diag": diag, "prov": {**prov, "dec_part_sha256": _sha(dp)}}
    RB._atomic_write(Path(parts) / f"FLDC_{fy}.json", json.dumps(rec, indent=1))
    return fy, rec


def part_ok(parts, fy, prov):
    fp, dp = Path(parts) / f"FLDC_{fy}.json", Path(parts) / f"DECC_{fy}.csv"
    if not (fp.is_file() and dp.is_file()):
        return None
    try:
        rec = json.loads(fp.read_text(encoding="utf-8"))
    except ValueError:
        return None
    pv = rec.get("prov", {})
    return rec if all(pv.get(k) == v for k, v in prov.items()) and pv.get("dec_part_sha256") == _sha(dp) else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--observed", required=True); ap.add_argument("--allowlist", required=True)
    ap.add_argument("--frozen-decisions", required=True); ap.add_argument("--frozen-fields", required=True)
    ap.add_argument("--cmp-meta", required=True); ap.add_argument("--out", required=True); ap.add_argument("--fields", default=None)
    ap.add_argument("--released", default=RB.RELEASED_DEFAULT); ap.add_argument("--workers", type=int, default=1)
    a = ap.parse_args(); assert 1 <= a.workers <= 6
    root = HERE.parent; out = Path(a.out).resolve()
    # [release] the original restriction of --out to the benchmark work folders is lifted
    t0 = time.time()
    cm = json.loads(Path(a.cmp_meta).read_text(encoding="utf-8"))["mapping"]
    assert {c: cm[c]["released_policy_name"] for c in cm} == dict(METHODS), "CMP_META mapping != this script's mapping"
    try:
        R = RB.released(a.released)
        data = RB.load_observed(a.observed, a.allowlist); order = list(data)
        want = order if not a.fields else [f for f in order if f in {x.strip() for x in a.fields.split(",")}]
        fdec = {}
        with open(a.frozen_decisions, newline="", encoding="utf-8") as fh:
            for r in csv.DictReader(fh):
                fdec.setdefault(r["field_year"], []).append(r)
        with open(a.frozen_fields, newline="", encoding="utf-8") as fh:
            ffld = {r["field_year"]: r for r in csv.DictReader(fh)}
        assert set(fdec) == set(ffld) == set(order), "frozen run and observed table list different fields"
        parts = out / "parts_cmp"; parts.mkdir(parents=True, exist_ok=True)
        prov = {"runner_cmp_sha256": _sha(__file__), "runner_b_sha256": RB_SHA, "observed_sha256": _sha(a.observed),
                "frozen_decisions_sha256": _sha(a.frozen_decisions), "frozen_fields_sha256": _sha(a.frozen_fields), "cmp_meta_sha256": _sha(a.cmp_meta)}
        recs = {fy: r for fy in want for r in [part_ok(parts, fy, prov)] if r is not None}
        todo = [fy for fy in want if fy not in recs]
        print(f"fields {len(want)} (reused parts {len(recs)}, to run {len(todo)}); workers {a.workers}", flush=True)
        tasks = [(a.released, fy, data[fy], fdec[fy], ffld[fy], str(parts), prov) for fy in todo]
        if a.workers <= 1 or len(tasks) <= 1:
            it = map(do_field, tasks); pool = None
        else:
            import multiprocessing as mp
            pool = mp.get_context("spawn").Pool(min(a.workers, len(tasks))); it = pool.imap_unordered(do_field, tasks, chunksize=1)
        for k, (fy, rec) in enumerate(it, 1):
            if "stop" in rec:
                if pool is not None:
                    pool.terminate()
                raise RB.StopRun(rec["stop"])
            recs[fy] = rec
            print(f"{k}/{len(tasks)} {fy} n {rec['diag']['n']} cal {rec['diag']['n_cal']} " + " ".join(
                f"{r['method']}@{float(r['eps']):.2f}:{'ok' if r['candidate_check_passed'] else 'CHK-FAIL'}/{r['n_presc_cal']}" for r in rec["fields"])
                + f" t {rec['diag']['t_field_s']}s", flush=True)
        if pool is not None:
            pool.close(); pool.join()
    except RB.StopRun as ex:
        print("STOP: " + str(ex), flush=True); sys.exit(3)
    dec_rows = []
    for fy in want:
        with open(parts / f"DECC_{fy}.csv", newline="", encoding="utf-8") as fh:
            rd = csv.reader(fh); assert next(rd) == DEC_COLS; rows = list(rd)
        assert len(rows) == recs[fy]["diag"]["n"]; dec_rows += rows
    RB._atomic_write(out / "DECISIONS_CMP.csv", RB._csv_text(DEC_COLS, dec_rows))
    RB._atomic_write(out / "FIELDS_CMP.csv", RB._csv_text(FLD_COLS, [[r[c] for c in FLD_COLS] for fy in want for r in recs[fy]["fields"]]))
    pr, aff = RB.priority_and_affinity(); ts = [recs[fy]["diag"]["t_field_s"] for fy in want]
    allf = [r for fy in want for r in recs[fy]["fields"]]
    meta = {"runner": Path(__file__).name, "version": VERSION, "finished_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "wall_s": round(time.time() - t0, 1), "workers": a.workers, "n_fields": len(want), "n_cells": len(dec_rows), "prov": prov,
            "methods": dict(METHODS), "skip_in_registry": list(SKIP), "backend": R["label"], "priority_class": pr, "affinity_mask": aff,
            "v3crc_equal_frozen_all_fields": all(recs[fy]["diag"]["v3crc_equal_frozen"] for fy in want),
            "t_field_s": {"mean": round(float(np.mean(ts)), 3), "max": max(ts), "sum": round(float(np.sum(ts)), 1)},
            "candidate_check_failed_rows": {m: {t: sum(1 for r in allf if r["method"] == m and r["eps"] == e and not r["candidate_check_passed"])
                                                for e, t in (("0.1", "e10"), ("0.2", "e20"))} for m, _ in METHODS},
            "nonempty_cal_maps": {m: {t: sum(1 for r in allf if r["method"] == m and r["eps"] == e and r["n_presc_cal"] > 0)
                                      for e, t in (("0.1", "e10"), ("0.2", "e20"))} for m, _ in METHODS},
            "outputs_sha256": {"DECISIONS_CMP.csv": _sha(out / "DECISIONS_CMP.csv"), "FIELDS_CMP.csv": _sha(out / "FIELDS_CMP.csv")}}
    RB._atomic_write(out / "RUN_CMP_META.json", json.dumps(meta, indent=1))
    print(f"DONE fields {len(want)} cells {len(dec_rows)} wall {meta['wall_s']}s; V3-CRC equal to the frozen run in every field: "
          f"{meta['v3crc_equal_frozen_all_fields']}; candidate check failed (fields) {meta['candidate_check_failed_rows']}; "
          f"non-empty calibration maps {meta['nonempty_cal_maps']}")
    print("DECISIONS_CMP.csv", meta["outputs_sha256"]["DECISIONS_CMP.csv"]); print("FIELDS_CMP.csv", meta["outputs_sha256"]["FIELDS_CMP.csv"])


if __name__ == "__main__":
    main()
# [N-PACT code release] edited only where marked [release]: absolute paths replaced by repository-relative ones.

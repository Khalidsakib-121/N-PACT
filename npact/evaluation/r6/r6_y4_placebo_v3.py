"""[v3 = r6_y4_placebo_v2.py 45cd8987 with ONE change, the R4SET9 builder IDENTITY test (builder_identity): v2 required exact float
  equality and STOPPED in the job preflight (22:23:39Z) on 'builder != pool sec35middle_2018'. Diagnostic r6/diag/r6_y4_builder_diag.py
  (e8d6a541): the ONLY differences are one slope_deg value in sec35middle_2018 and one in sec1west_2019, |diff| <= 4.4e-16 (1 ulp; CSV
  float parsing), NaN patterns and every other column / field-year exact, PY35 source exact. v3 keeps the STOP but tests: NaN patterns
  EQUAL and every finite |builder - export| <= 1e-12 * max(1, |export|); it records per file / field-year the number of non-exact values and
  the max |diff| (returned in the identity dict). No other line changes: the builder, the covariates used, populations, laws, learner, rules,
  endpoints and outputs are those of v2. No v2 run exists (v2 stopped in the smoke).]
[v2 = r6_y4_placebo.py 93fd0488 + shared/protocols/r6_specs/Y3_Y4_SPEC_AMENDMENT_2.md (61577a78; pinned):
  item 1 (L2 small-stratum counts) CONFIRMS the v1 code reading (CAL: max(n//2, 9) if n >= 10, max(n//2, 4) if 5 <= n <= 9, n//2 if n <= 4;
    TRAIN n//2; feasibility is per UNIT) - k_rule / draw_assignment / feasibility are unchanged;
  item 2 (wall) CHANGES the main loop: a unit still running at the wall is STOPPED (pool terminated), its partial draws stay stored and a
    '_unit' line {status: 'not run (budget)', partial: true, completed_draws: n} is written; every later unit is 'not run (budget)'. Partial
    units are never summarized (the summary module reads the '_unit' status lines; only the completed-draw count is reported).]
R6 Y4 runner: real-yield sharp-null placebo + harm table (+ optional planted plasmode) per shared/protocols/r6_specs/Y4_SPEC_FILLED_v1.md
(c258fefe; pinned) and Y4_SPEC_AMENDMENT_1 (c906abb7; Sec. 9 only, not used here). NEW module (R6). POST HOC, EXPLORATORY. Every
potential-outcome table is ARTIFICIAL; the laws are DECLARED (never the original trial law). The henrys 2018 verdict and every label are unchanged.
Inputs: the byte copies in shared/fixtures/r6/y4_source/ (manifest Y4_SOURCE_MANIFEST.json f0c14a02; every used file sha-asserted against it),
plus 06_evaluation/v3/runs/a12/covariates_r4/PREV_YIELD_sec35middle_2018.csv (ab2fe4ed; only for the R4SET9 builder identity on the pool).
UNITS (spec Sec. 5, fixed order): U1 henrys_2018 B L1, U2 henrys_2018 A L1, U3 henrys_2018 B L2, U4 henrys_2018 A L2, U5 sec1east_2019 B L1,
  U6 henrys_2016 B L1, U7 sec1east_2017 B L1, U8 sec1west_2016 B L1, U9 sec1west_2019 B L1, U10 sec35middle_2018 B L1, U11 sec35middle_2016 B L1,
  U12 sec1east_2019 A L1; then the reserve list in its order. Regions: henrys_2018 = H18_REGION_112; henrys_2016 = the A3 design-stable core;
  the others = all keepF2 cells. Population A = cells at a_std with a yield; B = all cells with a yield (cells without yield removed first).
PIPELINE per draw t (spec Sec. 2-4, 6):
  covariates R4SET9 [rate_std, elev_m, slope_deg, northness, eastness, ndvi_pre_median, ls_ndvi_pre_median, prevseason_peak_ndvi, prev_yield_median];
    henrys_2018: H18_COV_R4SET9; the 4 DEV fields: TRAIN_POOL_DEV_R4SET9; henrys_2016 / sec35middle_2016 / sec1east_2019: BUILT from COV + LS
    (+ PREV_YIELD for henrys_2018) exactly as v3_a12_v4real_export / v3_realdata.cell_table (absent columns NaN). IDENTITY (STOP): the builder
    reproduces H18_COV_R4SET9 and TRAIN_POOL_DEV_R4SET9 on all their cells (NaN-equal, covariate columns; v3: values to 1e-12 relative).
  split: TRAIN iff sha256('V4-split|<field>|<cell_id>')[:8]/2^64 < 0.3 (v3_a12_split.hash_split, key = field), per population; henrys_2018
    asserted against H18_SPLIT_112 on its cells. No folds: the rule uses the whole CAL.
  arms {a_std, d_L}, d_L = the largest design rate strictly below a_std in that field-year; candidates {d_L} (+ a_std).
  law (rng = SeedSequence(sha256('R6|Y4|<field>|<pop>|<law>|<t>')[:16] little-endian); consumption order: L1 TRAIN permutation, then CAL
    permutation; L2 per tercile stratum 0, 1, 2: TRAIN permutation then CAL permutation; the first m cells of each permutation get d_L):
    TRAIN m = floor(n_T / 2); CAL k_C = max(floor(n_C/2), 9) if n_C >= 10; max(floor(n_C/2), 4) if 5 <= n_C < 10 (eps 0.20 only);
    L2 strata with n_C,s <= 4 get k = floor(n_C,s / 2)  (amendment 2 item 1).
    eps feasibility (outcome-free): L1 eps 0.10 iff n_C >= 10, eps 0.20 iff n_C >= 5; L2 eps 0.10 iff some stratum n_C,s >= 10, 0.20 iff >= 5.
  tables: T0 Y(d) = Yobs for both arms; T1 Y(d_L) = Yobs - Delta, Y(a_std) = Yobs, Delta = 2 * delta0, delta0 = 0.05 * median(Yobs of the
    population); T2 (--t2, U1 only) Y(d_L) = Yobs - Delta * 1{elev_m < median elev_m of the population}. T0/T1(/T2) share the assignment.
  learner: v3_a12_symm.SymQM on [rate_std] + 8 covariates, orders = the FIRST 16 of perms(9, 64, 'V4-perm') (DEVIATION P = 16, stated);
    training = the population's TRAIN cells at their drawn arm with the table's outcome + the DEV pool (TRAIN_POOL_DEV_R4SET9 with
    TRAIN_POOL_DEV_YIELD; the target field-year's own cells removed); refitted per table. Predictions at rate_std {d_L/a_std, 1}.
  rule: delta = 0.05 * median(TRAIN drawn yields under the table); tau = q50(u, a_std) - delta; v3_core.prescribe with candidates {d_L, a_std};
    CertiN rule (3) = r6_y4_rules.certin_map('R3', ...) on CAL with the law's strata (L1 none; L2 terciles).
  endpoints per draw x table x eps: R (= n_short_cut/u+, 0 if u+ = 0), u+, n_cut_U, n_short_cut, n_std_short_cut, nonempty (>= 1 CAL cell
    prescribed), prescribed and deferral shares on CAL, nominal saving = (a_std - d_L) [kg N/ha] x CAL prescribed share (policy output only).
  NC-i (T1, every draw): cut every CAL cell recommended d_L, same fit.  NC-ii (T1, draws t < 500): refit on TRAIN + CAL cells at their drawn
    arm (breaks (P)), then rule (3) WITHOUT +1 (r6_y4_rules 'NOPLUS1').  P16-vs-P64 (U1, T0, t < 100): the same draw at P = 64; identical
    prescribed CAL set recorded per eps.
WALL: --wall-hours (default 8.0), amendment 2 item 2: no new unit starts after the wall; a unit still running at the wall is stopped and
  reported 'not run (budget)' (partial draws stored, flagged, never summarized).
OUTPUTS (06_evaluation/r6/runs/y4/; resumable per (unit, t); new part files per launch): Y4_DRAWS_part<UTC>.jsonl.gz (per draw x table x eps
  + NC rows; '_unit' lines with feasibility and sizes), Y4_CELLS_part<UTC>.csv.gz (t < 100 per unit: cell_id, role, stratum, A, d_hat, g, tau,
  Y(d_hat) < tau, Y(a_std) < tau, per table). Summaries (U95, PASS, NC discrimination) are a separate module.
  smoke: python -I -W ignore r6/r6_y4_placebo.py smoke    (builder identity; 2 draws of U1 and of U7, both tables, NC-i, NC-ii, P64 check)
  run:   python -I -W ignore r6/r6_y4_placebo.py run --spec <Y4 spec> --spec-sha <sha256> --workers 20 [--units U1,U2,...] [--wall-hours 8]
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import argparse  # noqa: E402
import gzip  # noqa: E402
import hashlib  # noqa: E402
import json  # noqa: E402
import multiprocessing as mp  # noqa: E402
import sys  # noqa: E402
import time  # noqa: E402
import traceback  # noqa: E402
import zlib  # noqa: E402
from pathlib import Path  # noqa: E402

HERE = Path(__file__).resolve().parent; EV = HERE.parent; V3 = EV / "v3"; ROOT = EV.parent
sys.path.insert(0, str(V3)); sys.path.insert(0, str(HERE))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

SRC = ROOT / "shared" / "fixtures" / "r6" / "y4_source"; MAN = SRC / "Y4_SOURCE_MANIFEST.json"
SPEC4 = ROOT / "shared" / "protocols" / "r6_specs" / "Y4_SPEC_FILLED_v1.md"; AMD4 = ROOT / "shared" / "protocols" / "r6_specs" / "Y4_SPEC_AMENDMENT_1.md"
PY35 = V3 / "runs" / "a12" / "covariates_r4" / "PREV_YIELD_sec35middle_2018.csv"
AMD42 = ROOT / "shared" / "protocols" / "r6_specs" / "Y3_Y4_SPEC_AMENDMENT_2.md"
PINS = {MAN: "f0c14a02", SPEC4: "c258fefe", AMD4: "c906abb7", AMD42: "61577a78", PY35: "ab2fe4ed", HERE / "r6_y4_rules.py": "c1660c7a", V3 / "v3_core.py": "8d22507c",
        V3 / "v3_a12_symm.py": "7a3b0834", V3 / "v3_a12_split.py": "b8dfa2ef"}
OUTD = HERE / "runs" / "y4"
COLS = ["rate_std", "elev_m", "slope_deg", "northness", "eastness", "ndvi_pre_median", "ls_ndvi_pre_median", "prevseason_peak_ndvi", "prev_yield_median"]
DEV = ["sec1west_2016", "sec35middle_2018", "sec1west_2019", "sec1east_2017"]
H18_ATOMS = [0.0, 17.8, 42.9, 75.2, 88.2]; H18_BASE = 75.2; LB = 1.12085
UNITS = [("U1", "henrys_2018", "B", "L1"), ("U2", "henrys_2018", "A", "L1"), ("U3", "henrys_2018", "B", "L2"), ("U4", "henrys_2018", "A", "L2"),
         ("U5", "sec1east_2019", "B", "L1"), ("U6", "henrys_2016", "B", "L1"), ("U7", "sec1east_2017", "B", "L1"), ("U8", "sec1west_2016", "B", "L1"),
         ("U9", "sec1west_2019", "B", "L1"), ("U10", "sec35middle_2018", "B", "L1"), ("U11", "sec35middle_2016", "B", "L1"), ("U12", "sec1east_2019", "A", "L1"),
         ("R1", "sec1east_2019", "B", "L2"), ("R2", "sec1west_2016", "A", "L1"), ("R3", "sec1west_2019", "A", "L1"), ("R4", "sec1east_2017", "A", "L1"),
         ("R5", "sec35middle_2018", "A", "L1"), ("R6", "sec35middle_2016", "A", "L1"), ("R7", "henrys_2016", "A", "L1")]
N_DRAWS, N_NC2, N_P64, N_CELLS = 2000, 500, 100, 100
EPS = (0.1, 0.2)
CELL_COLS = ("unit", "t", "table", "cell_id", "role", "stratum", "A", "d_hat", "g", "tau", "fail_dhat", "fail_std")
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
_W = {}


def r6rng(tag):
    assert tag.startswith("R6|"), tag
    h = hashlib.sha256(tag.encode()).digest()
    return np.random.default_rng(np.random.SeedSequence(int.from_bytes(h[:16], "little")))


def src(rel):
    """a y4_source file, sha-asserted against the relayed manifest."""
    p = SRC / rel; m = _W.setdefault("man", json.loads(MAN.read_text(encoding="utf-8")))
    files = m.get("files", m); key = rel.replace("\\", "/")
    want = next((v for k, v in (files.items() if isinstance(files, dict) else []) if k.replace("\\", "/").endswith(key)), None)
    want = want.get("sha256") if isinstance(want, dict) else want
    assert want and sha(p) == want, f"source sha {rel}"
    return p


# ------------------------------------------------------------------------------------------------ covariates (R4SET9 builder + identity)
def build_r4set9(fy, cell_ids):
    cov = pd.read_csv(src(f"runs/covariates/COV_{fy}.csv"))
    ls = SRC / "runs" / "covariates" / f"LS_{fy}.csv"
    if fy == "henrys_2018":
        cov = cov.merge(pd.read_csv(src("runs/a12/henrys2018_prep/LS_henrys_2018.csv")), on="cell_id", how="left")
        cov = cov.merge(pd.read_csv(src("runs/a12/henrys2018_prep/PREV_YIELD_henrys_2018.csv"))[["cell_id", "prev_yield_median"]], on="cell_id", how="left")
    elif ls.exists():
        cov = cov.merge(pd.read_csv(src(f"runs/covariates/LS_{fy}.csv")), on="cell_id", how="left")
    if fy == "sec35middle_2018":
        assert "prev_yield_median" not in cov or cov.prev_yield_median.isna().all()
        cov["prev_yield_median"] = cov.cell_id.map(pd.read_csv(PY35).set_index("cell_id").prev_yield_median)
    for c in COLS[1:]:
        if c not in cov:
            cov[c] = np.nan
    X = cov.set_index("cell_id").reindex(list(cell_ids))[COLS[1:]].to_numpy(float)
    return X


def _ident(built, export, what):
    """v3: NaN patterns equal (STOP otherwise) and every finite |built - export| <= 1e-12 * max(1, |export|) (STOP otherwise)."""
    b = np.asarray(built, float); e = np.asarray(export, float); assert b.shape == e.shape, f"shape {what}"
    nb, ne = np.isnan(b), np.isnan(e); assert np.array_equal(nb, ne), f"builder NaN pattern != {what}"
    m = ~nb; d = np.abs(b[m] - e[m]); assert bool((d <= 1e-12 * np.maximum(1.0, np.abs(e[m]))).all()), f"builder != {what} (beyond 1e-12)"
    return {"n_values": int(b.size), "n_nonexact": int((d > 0).sum()), "max_abs_diff": float(d.max()) if d.size else 0.0}


def builder_identity():
    H = pd.read_csv(src("runs/a12/v4_real_export/H18_COV_R4SET9.csv"), na_values=["NaN"])
    out = {"H18_COV_R4SET9_rows": len(H), "tolerance": "NaN-equal; |diff| <= 1e-12 * max(1, |export|)",
           "H18_COV_R4SET9": _ident(build_r4set9("henrys_2018", H.cell_id), H[COLS[1:]].to_numpy(float), "H18_COV_R4SET9")}
    P = pd.read_csv(src("runs/a12/v4_real_export/TRAIN_POOL_DEV_R4SET9.csv"), na_values=["NaN"]); out["pool_rows"] = len(P); out["pool"] = {}
    for fy, g in P.groupby("field_year", sort=False):
        out["pool"][fy] = _ident(build_r4set9(fy, g.cell_id), g[COLS[1:]].to_numpy(float), f"pool {fy}")
    return out


# ------------------------------------------------------------------------------------------------ populations
def population(fy, pop):
    """cell ids, observed yields, standard-rate flag, a_std / d_L (native and kg/ha), elev terciles, R4SET9 covariates, split."""
    import v3_a12_split as SPL
    if fy == "henrys_2018":
        R = pd.read_csv(src("runs/a12/v4_real_export/H18_REGION_112.csv")); O = pd.read_csv(src("runs/a12/henrys2018_prep/H18_OUT_112.csv")).set_index("cell_id")
        ids = R.cell_id.to_numpy(); y = O.loc[ids, "yield_bu_ac"].to_numpy(float); miss = O.loc[ids, "missing"].astype(bool).to_numpy() | ~np.isfinite(y)
        is_std = np.isclose(R.assigned_atom_native.to_numpy(float), H18_BASE); atoms = np.array(H18_ATOMS); a_std = H18_BASE
        lbs = {a: a for a in H18_ATOMS}                                   # henrys 2018: native = lbs N/ac (the frozen primary reading)
    else:
        C = pd.read_csv(src("runs/design_cells/V3_CELLS.csv")); C = C[(C.field_year == fy) & C.keepF2.astype(bool)]
        if fy == "henrys_2016":
            Rg = pd.read_csv(src("runs/a2_checks/V3_ANALYSIS_REGION_A3.csv"))[["cell_id", "in_design_stable_core"]]
            C = C.merge(Rg, on="cell_id", how="left"); C = C[C.in_design_stable_core.fillna(False).astype(bool)]
        O = pd.read_csv(src(f"runs/outcomes/OUT_{fy}.csv"))[["cell_id", "yield_bu_ac"]].set_index("cell_id")
        ids = C.cell_id.to_numpy(); y = O.reindex(ids).yield_bu_ac.to_numpy(float); miss = ~np.isfinite(y); is_std = C.is_base.astype(bool).to_numpy()
        At = pd.read_csv(src("runs/design_cells/V3_CELLS_ATOMS.csv")); At = At[At.field_year == fy]
        atoms = np.sort(At.atom_native.to_numpy(float)); a_std = float(At[At.is_base.astype(bool)].atom_native.iloc[0])
        lbs = dict(zip(At.atom_native.astype(float), At.atom_lbsN.astype(float)))      # native atom -> lbs N/ac (v3_realdata: x 1.12085 = kg N/ha)
    keep = ~miss & (is_std if pop == "A" else np.ones(len(ids), bool)); ids, y = ids[keep], y[keep]
    below = atoms[atoms < a_std - 1e-12]; assert len(below), fy; d_L = float(below.max())
    X = build_r4set9(fy, ids); el = X[:, 0]; q = np.quantile(el, [1 / 3, 2 / 3]); terc = np.digitize(el, q)
    tr, _ = SPL.hash_split(fy, list(map(str, ids)), 0.3)
    if fy == "henrys_2018":
        S = pd.read_csv(src("runs/a12/henrys2018_prep/H18_SPLIT_112.csv")).set_index("cell_id")
        assert (np.where(tr, "TRAIN", "CAL") == S.loc[ids, "role"].to_numpy()).all(), "henrys_2018 split != H18_SPLIT_112"
    return {"ids": ids, "y": y, "X": X, "terc": terc, "train": np.asarray(tr, bool), "a_std": a_std, "d_L": d_L,
            "gap_kg": (lbs[a_std] - lbs[d_L]) * LB, "elev_med": float(np.median(el)), "delta0": 0.05 * float(np.median(y))}


def k_rule(n, eps_ok_min):
    if n >= 10:
        return max(n // 2, 9)
    if n >= 5:
        return max(n // 2, 4)
    return n // 2


def feasibility(P, law):
    cal = ~P["train"]
    if law == "L1":
        nC = int(cal.sum()); return {"0.1": nC >= 10, "0.2": nC >= 5, "n_C": nC}
    ns = [int((cal & (P["terc"] == s)).sum()) for s in (0, 1, 2)]
    return {"0.1": any(n >= 10 for n in ns), "0.2": any(n >= 5 for n in ns), "n_C_strata": ns}


def draw_assignment(P, law, rng):
    """returns A (0 = d_L, 1 = a_std) over the population."""
    n = len(P["ids"]); A = np.ones(n, int); tr = P["train"]
    groups = [np.ones(n, bool)] if law == "L1" else [P["terc"] == s for s in (0, 1, 2)]
    for gm in groups:
        for role in (tr, ~tr):
            idx = np.flatnonzero(gm & role)
            m = len(idx) // 2 if role is tr else k_rule(len(idx), None)
            A[rng.permutation(idx)[:m]] = 0
    return A


def tables(P, A, with_t2):
    Y0 = P["y"]; D = 2 * P["delta0"]
    T = {"T0": (Y0.copy(), Y0.copy()), "T1": (Y0 - D, Y0.copy())}
    if with_t2:
        T["T2"] = (Y0 - D * (P["X"][:, 0] < P["elev_med"]), Y0.copy())
    return T                                                              # table -> (Y(d_L), Y(a_std))


def fit_predict(Xtr, ytr, Xall, rates_std, P_orders):
    import v3_a12_symm as SY
    M = SY.SymQM(Xtr, ytr, SY.perms(9, 64, "V4-perm")[:P_orders]); return M.predict_grid(Xall, rates_std)


def one_draw(unit, P, law, t, pool, with_t2, want_cells, do_p64):
    import v3_core as K
    import r6_y4_rules as RL
    fy, pop = unit[1], unit[2]; rng = r6rng(f"R6|Y4|{fy}|{pop}|{law}|{t}"); A = draw_assignment(P, law, rng)
    n = len(A); tr = P["train"]; cal = ~tr; rates_std = np.array([P["d_L"] / P["a_std"], 1.0]); base = 1
    strata = None if law == "L1" else P["terc"]; feas = feasibility(P, law); out, cells, extra = [], [], {}
    for tb, (YdL, Ystd) in tables(P, A, with_t2 and unit[0] == "U1").items():
        Yobs = np.where(A == 0, YdL, Ystd)
        Xtr = np.r_[np.c_[rates_std[A[tr]], P["X"][tr]], pool[0]]; ytr = np.r_[Yobs[tr], pool[1]]
        Q = fit_predict(Xtr, ytr, P["X"], rates_std, 16)
        delta = K.DELTA_FRAC * float(np.median(Yobs[tr])); cand = np.array([True, True])
        tau, d, g = K.prescribe(Q, rates_std, base, delta, cand)
        Ypot = np.where(d == 0, YdL, Ystd); fail_d = Ypot < tau; fail_std = Ystd < tau
        for eps in EPS:
            if not feas[str(eps)]:
                continue
            for rule, nm in (("R3", "CertiN"), ("UNCERT", "NC-i")):
                if nm == "NC-i" and tb != "T1":
                    continue
                on, lam = RL.certin_map(rule, g, d, A, Yobs, tau, cal, strata, base, eps)
                R, up, ncut, ns = RL.realized(on, d, A, fail_d, cal, base); P_ = on & cal & (d != base) & (A != d)
                rec = cal & (d != base)
                out.append({"unit": unit[0], "t": t, "table": tb, "eps": eps, "rule": nm, "R": R, "u_plus": up, "n_cut_U": ncut, "n_short_cut": ns,
                            "n_std_short_cut": int((P_ & fail_std).sum()), "nonempty": bool((on & cal).sum() >= 1), "prescribed_share": float(on[cal].mean()),
                            "deferral_share": float(1 - on[rec].mean()) if rec.any() else None, "nominal_saving_kg": P["gap_kg"] * float(on[cal].mean()),
                            "lambda_hat": lam})
                if do_p64 and tb == "T0" and nm == "CertiN":
                    extra[(eps, "p16")] = on & cal
        if want_cells:
            role = np.where(tr, "TRAIN", "CAL")
            cells += [(unit[0], t, tb, str(P["ids"][i]), role[i], int(P["terc"][i]), int(A[i]), int(d[i]), repr(float(g[i])), repr(float(tau[i])),
                       int(fail_d[i]), int(fail_std[i])) for i in range(n)]
        if tb == "T1" and t < N_NC2:                                      # NC-ii: leakage refit + no +1
            Xl = np.r_[Xtr, np.c_[rates_std[A[cal]], P["X"][cal]]]; yl = np.r_[ytr, Yobs[cal]]
            Ql = fit_predict(Xl, yl, P["X"], rates_std, 16); dl_ = K.DELTA_FRAC * float(np.median(Yobs[tr]))
            taul, dl, gl = K.prescribe(Ql, rates_std, base, dl_, cand); faill = np.where(dl == 0, YdL, Ystd) < taul
            for eps in EPS:
                if feas[str(eps)]:
                    on, lam = RL.certin_map("NOPLUS1", gl, dl, A, Yobs, taul, cal, strata, base, eps)
                    R, up, ncut, ns = RL.realized(on, dl, A, faill, cal, base)
                    out.append({"unit": unit[0], "t": t, "table": "T1", "eps": eps, "rule": "NC-ii", "R": R, "u_plus": up, "n_cut_U": ncut, "n_short_cut": ns,
                                "nonempty": bool((on & cal).sum() >= 1), "prescribed_share": float(on[cal].mean()), "lambda_hat": lam})
        if do_p64 and tb == "T0":
            Q64 = fit_predict(Xtr, ytr, P["X"], rates_std, 64); tau64, d64, g64 = K.prescribe(Q64, rates_std, base, delta, cand)
            for eps in EPS:
                if feas[str(eps)]:
                    on64, _ = RL.certin_map("R3", g64, d64, A, Yobs, tau64, cal, strata, base, eps)
                    out.append({"unit": unit[0], "t": t, "table": "T0", "eps": eps, "rule": "P64-agreement",
                                "identical_prescribed_set": bool(np.array_equal(on64 & cal, extra[(eps, "p16")]))})
    return out, cells


def _init(units):
    _W["P"] = {}; _W["units"] = units


def get_pop(unit):
    k = (unit[1], unit[2])
    if k not in _W["P"]:
        P = population(unit[1], unit[2]); Pl = pd.read_csv(src("runs/a12/v4_real_export/TRAIN_POOL_DEV_R4SET9.csv"), na_values=["NaN"])
        Yp = pd.read_csv(src("runs/a12/v4_real_export/TRAIN_POOL_DEV_YIELD.csv")); Pl = Pl.merge(Yp, on=["field_year", "cell_id"], how="left", validate="one_to_one")
        assert np.isfinite(Pl.yield_bu_ac).all() and len(Pl) == 369
        Pl = Pl[Pl.field_year != unit[1]]; _W["P"][k] = (P, (Pl[COLS].to_numpy(float), Pl.yield_bu_ac.to_numpy(float)))
    return _W["P"][k]


def task(args):
    unit, t, with_t2 = args
    try:
        P, pool = get_pop(unit)
        out, cells = one_draw(unit, P, unit[3], t, pool, with_t2, t < N_CELLS, unit[0] == "U1" and t < N_P64)
        return {"unit": unit[0], "t": t, "rows": out, "cells": cells}
    except Exception:
        return {"unit": unit[0], "t": t, "error": traceback.format_exc()}


def read_parts(pattern):
    for fp in sorted(OUTD.glob(pattern)):
        with gzip.open(fp, "rt", encoding="utf-8") as f:
            while True:
                try:
                    l = f.readline()
                except (EOFError, OSError, zlib.error):
                    break
                if not l:
                    break
                try:
                    yield json.loads(l)
                except json.JSONDecodeError:
                    break


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("mode", choices=("smoke", "run"))
    ap.add_argument("--spec"); ap.add_argument("--spec-sha"); ap.add_argument("--workers", type=int, default=20)
    ap.add_argument("--units", default="all"); ap.add_argument("--wall-hours", type=float, default=8.0); ap.add_argument("--t2", action="store_true")
    ap.add_argument("--draws", type=int, default=N_DRAWS, help="preflight only: fewer draws per unit"); ap.add_argument("--outd", default=""); a = ap.parse_args()
    global OUTD
    if a.outd:
        OUTD = Path(a.outd).resolve()
    for p, pre in PINS.items():
        assert sha(p).startswith(pre), f"pin {p.name}"
    ident = builder_identity(); print("R4SET9 builder identity PASS", ident, flush=True)
    if a.mode == "smoke":
        _init(UNITS); res = []
        for u in (UNITS[0], UNITS[6]):
            P, pool = get_pop(u); f = feasibility(P, u[3])
            for t in (0, 1):
                t0 = time.perf_counter(); rows, cells = one_draw(u, P, u[3], t, pool, False, True, u[0] == "U1")
                res.append({"unit": u[0], "t": t, "n_pop": len(P["ids"]), "n_train": int(P["train"].sum()), "feas": f, "rules": sorted({r["rule"] for r in rows}),
                            "n_rows": len(rows), "n_cells": len(cells), "s": round(time.perf_counter() - t0, 1)}); print(res[-1], flush=True)
        od = OUTD / "smoke"; od.mkdir(parents=True, exist_ok=True); fp = od / "Y4_SMOKE.json"; assert not fp.exists()
        fp.write_text(json.dumps({"script_sha256": sha(Path(__file__)), "builder_identity": ident, "smoke": res}, indent=1), encoding="utf-8")
        print("Y4_SMOKE.json", sha(fp)); return 0
    assert a.spec and a.spec_sha and sha(a.spec) == a.spec_sha, "the logged Y4 spec (path + sha) is required"
    assert a.workers <= 20
    units = UNITS if a.units == "all" else [u for u in UNITS if u[0] in set(a.units.split(","))]
    done = {(r["unit"], r["t"]) for r in read_parts("Y4_DRAWS_part*.jsonl.gz") if r.get("_draw_done")}
    OUTD.mkdir(parents=True, exist_ok=True); ts = time.strftime("%Y%m%dT%H%M%SZ", time.gmtime())
    DR, CE = OUTD / f"Y4_DRAWS_part{ts}.jsonl.gz", OUTD / f"Y4_CELLS_part{ts}.csv.gz"; assert not DR.exists() and not CE.exists()
    t_start = time.time(); wall = a.wall_hours * 3600; probs = 0
    with mp.get_context("spawn").Pool(a.workers, initializer=_init, initargs=(units,), maxtasksperchild=200) as pool, \
            gzip.open(DR, "wt", encoding="utf-8") as fz, gzip.open(CE, "wt", encoding="utf-8") as fc:
        fc.write(",".join(CELL_COLS) + "\n")
        for u in units:
            P = population(u[1], u[2]); f = feasibility(P, u[3])
            info = {"_unit": True, "unit": u[0], "field": u[1], "pop": u[2], "law": u[3], "n_pop": len(P["ids"]), "n_train": int(P["train"].sum()), "feasible": f}
            if not (f["0.1"] or f["0.2"]):
                fz.write(json.dumps({**info, "status": "infeasible by design"}) + "\n"); fz.flush(); continue
            if time.time() - t_start > wall:
                fz.write(json.dumps({**info, "status": "not run (budget)"}) + "\n"); fz.flush(); continue
            todo = [(u, t, a.t2) for t in range(a.draws) if (u[0], t) not in done]
            fz.write(json.dumps({**info, "status": "started", "to_run": len(todo)}) + "\n"); fz.flush(); n = 0
            for res in pool.imap_unordered(task, todo, chunksize=1):
                if time.time() - t_start > wall:                          # amendment 2 item 2: a unit running at the wall is stopped
                    pool.terminate()
                    fz.write(json.dumps({**info, "status": "not run (budget)", "partial": True,
                                         "completed_draws": n + len([1 for (uu, _t) in done if uu == u[0]])}) + "\n")
                    for u2 in units[units.index(u) + 1:]:
                        fz.write(json.dumps({"_unit": True, "unit": u2[0], "field": u2[1], "pop": u2[2], "law": u2[3], "status": "not run (budget)"}) + "\n")
                    fz.flush(); print(f"WALL reached in {u[0]} after {n} draws: stopped; later units not run (budget)", flush=True)
                    return 0
                n += 1
                if "error" in res:
                    probs += 1; fz.write(json.dumps({"_problem": True, "unit": res["unit"], "t": res["t"], "error": res["error"][-2000:]}) + "\n"); fz.flush()
                    pool.terminate(); print("STOP (error)", flush=True); return 3
                for r in res["rows"]:
                    fz.write(json.dumps(r, default=str) + "\n")
                fz.write(json.dumps({"_draw_done": True, "unit": res["unit"], "t": res["t"]}) + "\n")
                for c in res["cells"]:
                    fc.write(",".join(str(x) for x in c) + "\n")
                fz.flush(); fc.flush()
                if n % 250 == 0:
                    print(f"{u[0]}: {n}/{len(todo)} draws, {time.time() - t_start:.0f}s", flush=True)
            fz.write(json.dumps({"_unit_done": True, "unit": u[0], "complete": n == len(todo)}) + "\n"); fz.flush()
    print(f"run done, problems {probs}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())

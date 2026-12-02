"""H18R stage 1 (H18R_SPEC.md v1, sha256 5ac6705e...; OUTCOME-FREE for the 74 henrys 2018 CAL cells).
Regenerates the production per-cell table on the ORIGINAL split (38 TRAIN / 74 CAL) through the XS self-check code path
(xs_common.fit_predict_many + v3_a12_h18 loaders + v3_core.prescribe), then the recommendation groups, counts and count-only
(zero-failure) bounds for rule (3), rule (4) and the count-gated rule CG at eps 0.20 / 0.10.
TRAIN yields are read as in production ((P) allows them); the CAL rows of the outcome file are dropped at parse, before any
value is converted. An audit hook refuses the production cell / verdict / count files and every stage-2 output.
Usage: python -I -B h18r_stage1.py"""
import sys

sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[1] / "crossseason"))   # [release] was an absolute path
import json  # noqa: E402
import os  # noqa: E402
import re  # noqa: E402
import time  # noqa: E402
from fractions import Fraction  # noqa: E402
from pathlib import Path  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

import xs_common as X  # noqa: E402

HERE = Path(__file__).resolve().parent   # [release] code + spec folder
OUT = X.PP.out_dir("h18rules")   # [release] output folder (was an absolute path)
SPEC_SHA = "5ac6705edd402272c3b9fefd1f9897af9947497b42a11d0ba254e3830f51d17c"
OUTF = X.PREP / "H18_OUT_112.csv"; OUT_SHA = "b152cbd67d16c9289a3083f486fb896b82b0f09a37d04b9cf095666c9f4e908d"
GROUP_TABLE = X.PP.FROZEN_IN / "henrys2018" / "H18_GROUP_TABLE.json"   # [release] byte copy of the step-2 output (sha 1dfcfbe3)
DELTA_SELFCHECK = 3.3069225000000007          # printed by xs_selfcheck.py (xs_selfcheck_stdout.txt)
EPS = ("0.2", "0.1")
BLOCK = re.compile(r"(H18_CELLS|H18_VERDICT|H18_COUNTS|H18_OUT_112_5M|XS_SELFCHECK\.json|XS_STAGE2|H18R_STAGE2)", re.I)


def _hook(event, args):
    if event == "open" and args and isinstance(args[0], (str, bytes, os.PathLike)) and BLOCK.search(os.fsdecode(args[0])):
        raise PermissionError(f"H18R stage 1: blocked open of {args[0]!r}")


def train_yields(cells, tr):
    """y (112,) with TRAIN yields as production (O.reindex(cells).yield_bu_ac) and NaN for every CAL cell (never parsed as numbers)."""
    assert X.sha(OUTF) == OUT_SHA
    raw = pd.read_csv(OUTF, dtype=str, usecols=["cell_id", "yield_bu_ac"])
    keep = set(cells[tr].tolist()); raw = raw[raw.cell_id.isin(keep)]          # CAL rows dropped here, as strings
    assert len(raw) == 38 and set(raw.cell_id) == keep
    ytr = pd.to_numeric(raw.set_index("cell_id").yield_bu_ac, errors="coerce")
    y = pd.Series(np.nan, index=cells); y.loc[ytr.index] = ytr.to_numpy(float)
    return y.to_numpy(float)


def groups(d, A, sel):
    out = []
    for r in sorted(set(d[sel & (d != X.BASE)].tolist())):
        mem = sel & (d == r); D = int(mem.sum()); k = int((mem & (A == r)).sum())
        out.append({"rate": float(X.ATOMS[r]), "idx": int(r), "D": D, "k": k, "u": D - k})
    return out


def count_only(gr, eps_s):
    """zero-failure (count-only) bounds: rule (3), rule (4) per group, CG (gate k + 1 >= 1/eps, integers / exact rationals)."""
    eps = Fraction(eps_s); U = sum(g["u"] for g in gr); res = {"U": U}
    b3 = (sum(Fraction(g["u"], U) / (g["k"] + 1) for g in gr) if U else None)
    res["rule3"] = {"bound": (float(b3) if b3 is not None else None), "bound_exact": str(b3), "feasible": bool(b3 is not None and b3 <= eps)}
    res["rule4"] = [{"rate": g["rate"], "bound": float(Fraction(1, g["k"] + 1)), "feasible": bool(Fraction(1, g["k"] + 1) <= eps)} for g in gr]
    K = [g for g in gr if (g["k"] + 1) >= 1 / eps]; UK = sum(g["u"] for g in K)
    kmin = int(-(-Fraction(1) // eps)) - 1                                          # ceil(1/eps) - 1
    assert all((g["k"] >= kmin) == (g in K) for g in gr)
    bk = (sum(Fraction(g["u"], UK) / (g["k"] + 1) for g in K) if UK else None)
    res["CG"] = {"gate_k_min": kmin, "kept_rates": [g["rate"] for g in K], "U_kept": UK,
                 "bound_kept_scale": (float(bk) if bk is not None else None), "bound_kept_exact": str(bk),
                 "bound_Rcert_scale": (float(Fraction(UK, U) * bk) if bk is not None else None),
                 "bound_Rcert_exact": (str(Fraction(UK, U) * bk) if bk is not None else None),
                 "feasible": bool(bk is not None and bk <= eps)}
    return res


def main():
    sys.addaudithook(_hook)
    try:
        open(X.PREP / "H18_CELLS_E1.csv").close(); raise SystemExit("audit hook not active")
    except PermissionError:
        pass
    import v3_a12_h18 as H
    import v3_core as K
    t0 = time.time(); pins = X.check_pins(); assert X.sha(HERE / "H18R_SPEC.md") == SPEC_SHA, "spec changed after freeze"
    cells, A, Xh, tr, fo = H.load_design(); Xp, yp = H.load_pool()
    y = train_yields(cells, tr); assert not np.isfinite(y[~tr]).any()
    miss_tr = tr & ~np.isfinite(y); train_ok = tr & np.isfinite(y)
    delta = 0.05 * float(np.median(y[train_ok])); assert abs(delta - DELTA_SELFCHECK) < 1e-12, delta
    cal = ~tr; fa, fb = cal & (fo == "a"), cal & (fo == "b"); n_fold = int(min(fa.sum(), fb.sum()))
    pi_atoms = np.array([X.COUNTS[a] / 112 for a in X.ATOMS]); rate_std = X.ATOMS[A] / X.ATOMS[X.BASE]
    Xtr = np.r_[np.c_[rate_std[train_ok], Xh[train_ok]], Xp]; ytr = np.r_[y[train_ok], yp]
    with X.make_pool() as pool:
        Q = X.fit_predict_many({e: (Xtr, ytr, X.orders(e), Xh, X.ATOMS / X.ATOMS[X.BASE]) for e in (1, 2)}, pool)
    cand, _, feas, clabel = K.candidate_atoms(pi_atoms, X.BASE, 0.2, n_fold)
    cand01, _, feas01, clabel01 = K.candidate_atoms(pi_atoms, X.BASE, 0.1, n_fold)
    assert feas and [float(a) for a in X.ATOMS[cand] if a < X.ATOMS[X.BASE]] == [17.8, 42.9]
    assert np.array_equal(cand, cand01), "eps 0.10 candidate set differs"
    np.savez(OUT / "H18R_STAGE1_Q.npz", Q1=Q[1], Q2=Q[2])
    tab = pd.DataFrame({"cell_id": cells, "role": np.where(tr, "TRAIN", "CAL"), "fold": fo, "A_idx": A, "A_rate": X.ATOMS[A]})
    out = {"stage": "1 (outcome-free for CAL)", "spec_sha256": SPEC_SHA, "pins": pins, "outcome_file_sha256": OUT_SHA,
           "n_train": int(tr.sum()), "n_cal": int(cal.sum()), "folds": [int(fa.sum()), int(fb.sum())], "delta": delta,
           "train_missing": int(miss_tr.sum()), "candidate_set": clabel, "candidate_set_eps0.1": clabel01,
           "candidate_eps0.1_feasible_at_fold": bool(feas01), "ensembles": {}}
    for e in (1, 2):
        tau, d, s = K.prescribe(Q[e], X.ATOMS / X.ATOMS[X.BASE], X.BASE, delta, cand)
        obs = (d != X.BASE) & (A == d); elig = (d != X.BASE) & (A != d)
        tab[f"d_idx_e{e}"] = d; tab[f"d_rate_e{e}"] = X.ATOMS[d]; tab[f"g_e{e}"] = s; tab[f"tau_e{e}"] = tau
        tab[f"obs_at_rec_e{e}"] = obs.astype(int); tab[f"eligible_e{e}"] = elig.astype(int)
        grid = np.unique(s[cal & (d != X.BASE) & np.isfinite(s)])
        rec = {"Lambda_size_finite": int(len(grid)), "recommended_cal": int((cal & (d != X.BASE)).sum()),
               "recommended_train": int((tr & (d != X.BASE)).sum()), "selections": {}}
        for nm, sel in (("CAL", cal), ("fold_a", fa), ("fold_b", fb)):
            gr = groups(d, A, sel); rec["selections"][nm] = {"groups": gr, "count_only": {f"eps{x}": count_only(gr, x) for x in EPS}}
        rec["train_groups"] = [{"rate": float(X.ATOMS[r]), "n_train_recommended": int((tr & (d == r)).sum())} for r in sorted(set(d[d != X.BASE].tolist()))]
        out["ensembles"][str(e)] = rec
    g1 = {g["rate"]: (g["D"], g["k"], g["u"]) for g in out["ensembles"]["1"]["selections"]["CAL"]["groups"]}
    assert g1 == {17.8: (1, 0, 1), 42.9: (26, 5, 21)}, g1
    GT = json.loads(GROUP_TABLE.read_text(encoding="utf-8")); chk = {}
    for nm, sel in GT["selections"].items():
        mine = {"fold_a": "fold_a", "fold_b": "fold_b"}.get(nm, "CAL" if "cal" in nm.lower() or "deploy" in nm.lower() or "all" in nm.lower() else None)
        if mine is None:
            continue
        a = {float(g["recommended_rate"]): (g["D"], g["k"], g["u"]) for g in sel["groups"]}
        b = {g["rate"]: (g["D"], g["k"], g["u"]) for g in out["ensembles"]["1"]["selections"][mine]["groups"]}
        chk[nm] = a == b
    assert chk and all(chk.values()), chk
    out["group_table_check"] = chk
    tab.to_csv(OUT / "H18R_STAGE1_CELLS.csv", index=False, float_format="%.17g")
    out.update({"created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "wall_s": round(time.time() - t0, 1),
                "outputs_sha256": {f: X.sha(OUT / f) for f in ("H18R_STAGE1_Q.npz", "H18R_STAGE1_CELLS.csv")},
                "code_sha256": {"h18r_stage1.py": X.sha(Path(__file__))}})
    (OUT / "H18R_STAGE1.json").write_text(json.dumps(out, indent=1, default=str), encoding="utf-8")
    for e in ("1", "2"):
        r = out["ensembles"][e]
        print("e" + e, "CAL groups", r["selections"]["CAL"]["groups"])
        for x in EPS:
            c = r["selections"]["CAL"]["count_only"][f"eps{x}"]
            print("  eps", x, "rule3", c["rule3"], "| rule4", c["rule4"], "| CG", c["CG"])
        for nm in ("fold_a", "fold_b"):
            print("  ", nm, r["selections"][nm]["groups"], {x: (r["selections"][nm]["count_only"][f"eps{x}"]["rule4"], r["selections"][nm]["count_only"][f"eps{x}"]["CG"]["feasible"]) for x in EPS})
    print("group table check", chk, "delta", delta, "wall", out["wall_s"])


if __name__ == "__main__":
    main()
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

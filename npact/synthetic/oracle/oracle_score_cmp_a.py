#!/usr/bin/env python
r"""oracle_score_cmp_a.py  (VERSION a)

Clean-room (separate) scorer for Amendment 1, item A1.2: the three fixed risk-control alternatives
(IPWCRC, IIDCRC, LTTGREG) on the synthetic benchmark.

Sources used: protocol/AMENDMENT_1.md (A1.2), protocol/INTERFACE_v2_comparators.md, protocol/INTERFACE_v1.md
(sections 4-6) and the plain-text paper and supplement (paper/v7_main_text.txt, paper/v7_supp_text.txt).
No other scorer and no method source code was read.

Usage
  python -I oracle_score_cmp_a.py --decisions-cmp DECISIONS_CMP.csv --fields-cmp FIELDS_CMP.csv --fields FIELDS.csv
         --truth EVALUATOR_ONLY_fixed_potential_outcomes.csv --manifest design_manifest.json
         --out ORACLE_SCORES_CMP.csv [--M 2000] [--se-ddof 1] [--overwrite] [--quiet]
  python -I oracle_score_cmp_a.py --selftest

Part 1 (every method): from the per-cell prescription columns presc_<M>_e10 / presc_<M>_e20 and the truth table.
  C = calibration cells of the field; d_i = d_index_<M> when that column exists, else d_index_cmp (4 = none).
  cut_i   = the method's prescription flag of the cell.
  fail_i  = 1{ Y_i(d_i) < tau_i } for d_i != 4 (potential yield at the recommended rate, strict <).
  eligible cells = { i in C : d_i != 4, a_i != d_i };  u+ = their number.
  R_realized = #{ eligible i : cut_i = 1, fail_i = 1 } / u+   (0 if u+ = 0).
  nonempty, share_cut_cal, n_saved_cal, mean_true_loss, share_true_loss_gt_delta, oracle_saved_cal: INTERFACE_v1
  section 5 items 2-4 and 7 with cut_i in place of N-PACT's prescription (delta from FIELDS.csv).

Part 2 (re-draw estimate R_cert_mc): only for IPWCRC, the one rule that the paper text states completely.
  Supplement Lemma S7 / Proposition S8, cells as clusters, and Supplement I, instance CE-A ("(2k + 2)/41 <= 0.2"
  with N = 40 calibration cells and B = 2), give, for one stratum with pi = 0.2 for every rate (B = 1/pi = 5):
     lambda-hat = the smallest lambda in Lambda with
                  ( B * #{ i in C : d_i != 4, a_i = d_i, margin_i >= lambda, fail_i = 1 } + B ) / (n_cal + 1) <= eps,
     lambda-hat = +inf if no lambda in Lambda qualifies (Supplement A, remark after Lemma S7);
     the cell is prescribed d_i when d_i != 4 and margin_i >= lambda-hat (family S of Supplement A.2).
  Main text IV-C: the alternatives "prescribe only when the design-only candidate check n+1 >= B/eps passes", n being
  the size of the smaller calibration fold.  The fold rule is not in the interface files, so the flag
  candidate_check_passed of FIELDS_CMP.csv is taken as given; it does not depend on the assignment, so it is the same
  in every re-draw (0 -> lambda-hat = +inf in every draw).
  Readings chosen where the text is silent: Lambda = the distinct finite margins of the calibration cells with
  d_i != 4 (the grid of rule (3); any grid that contains these margins gives the same calibration map); the
  comparison is made on the single quotient above with the tolerance 1e-12 of INTERFACE_v1, which equals the exact
  rational comparison (a tie counts as "<=").
  Re-draws: INTERFACE_v1 section 6 exactly (cells ordered by design_cell_id as text, same seed, rng.permutation).
  In each draw R is the N-PACT quantity: #{ eligible i : margin_i >= lambda-hat, fail_i = 1 } / u+  (0 if u+ = 0).
  IIDCRC and LTTGREG: the text does not state their threshold rules completely (see the hand-back report);
  their R_cert_mc, R_cert_mc_se and share_draws_nonempty cells hold the text "not recomputed".

Output: one row per field x method x eps: the SCORES_CMP columns of INTERFACE_v2 plus two trailing check columns
(IPWCRC only): rule_reproduces_presc (1 if the rule above, applied to the realized assignment, gives exactly the
calibration cells flagged in presc_IPWCRC_<eps>) and rule_lam_equal (1 if its lambda-hat equals FIELDS_CMP lam).
Exit code 0 = scored, 1 = self-test failed, 2 = input error.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np
import pandas as pd

VERSION = "a"
RATES = (20.4, 40.0, 60.0, 80.0, 97.3)
RATE = np.asarray(RATES)
STD = 4
EPS_LEVELS = (0.10, 0.20)
EPS_TAG = {0.10: "e10", 0.20: "e20"}
METHODS = ("IPWCRC", "IIDCRC", "LTTGREG")
RECOMPUTED = ("IPWCRC",)
NOT_RECOMPUTED = "not recomputed"
B_IPW = 5.0                      # 1 / pi with pi = 0.2 for every rate
MIN_SMALL_FOLD = {0.10: 49, 0.20: 24}     # n + 1 >= B / eps
TOL = 1e-12
CHUNK_CELLS = 2_000_000
OUT_COLUMNS = [
    "field_year", "scenario", "n", "n_cal", "method", "eps", "nonempty", "share_cut_cal", "n_saved_cal", "R_realized",
    "u_plus", "R_cert_mc", "R_cert_mc_se", "share_draws_nonempty", "mean_true_loss", "share_true_loss_gt_delta",
    "oracle_saved_cal", "delta", "rule_reproduces_presc", "rule_lam_equal",
]
REALIZED_KEYS = ("nonempty", "share_cut_cal", "n_saved_cal", "R_realized", "u_plus", "mean_true_loss",
                 "share_true_loss_gt_delta")


class ScoreError(Exception):
    """Input that the interface does not allow, or an internal cross-check that failed."""


# --------------------------------------------------------------------------------------------------
# Part 1: realized quantities from a prescription column
# --------------------------------------------------------------------------------------------------
def presc_column(method, eps, _mut=None):
    """Name of the prescription column.  _mut plants a wrong column (self-test only)."""
    tag = EPS_TAG[eps]
    if _mut == "col_eps":
        tag = "e20" if tag == "e10" else "e10"
    if _mut == "col_method":
        method = METHODS[(METHODS.index(method) + 1) % len(METHODS)]
    return f"presc_{method}_{tag}"


def realized_loops(d, a, tau, Y, cut, delta):
    """Reference: plain Python loops over the calibration cells (lists)."""
    nc = len(d)
    count, u_plus, n_cut, saved, losses = 0, 0, 0, 0.0, []
    for i in range(nc):
        recommended = d[i] != STD
        fail = recommended and Y[i][d[i]] < tau[i]
        if recommended and a[i] != d[i]:
            u_plus += 1
            if cut[i] == 1 and fail:
                count += 1
        if cut[i] == 1:
            n_cut += 1
            saved += 97.3 - RATES[d[i]]
            losses.append(Y[i][STD] - Y[i][d[i]])
    return {
        "nonempty": int(n_cut > 0), "share_cut_cal": n_cut / nc, "n_saved_cal": saved / nc,
        "R_realized": count / u_plus if u_plus > 0 else 0.0, "u_plus": u_plus,
        "mean_true_loss": sum(losses) / n_cut if n_cut else math.nan,
        "share_true_loss_gt_delta": sum(1 for v in losses if v > delta) / n_cut if n_cut else math.nan,
    }


def realized_fast(d, a, tau, Y, cut, delta, _mut=None):
    """The same quantities with numpy.  _mut plants an error (self-test only):
    "elig_all" (observed members kept in the eligible set), "le_fail" (<= in fail), "ge_loss" (>= delta)."""
    d = np.asarray(d, dtype=np.int64)
    a = np.asarray(a, dtype=np.int64)
    tau = np.asarray(tau, dtype=np.float64)
    Y = np.asarray(Y, dtype=np.float64)
    cutb = np.asarray(cut) == 1
    nc = int(d.size)
    rec = d != STD
    y_rec = Y[np.arange(nc), d]
    y_std = Y[:, STD]
    fail = rec & ((y_rec <= tau) if _mut == "le_fail" else (y_rec < tau))
    elig = rec if _mut == "elig_all" else (rec & (a != d))
    u_plus = int(np.count_nonzero(elig))
    count = int(np.count_nonzero(elig & cutb & fail))
    n_cut = int(np.count_nonzero(cutb))
    loss = (y_std - y_rec)[cutb]
    big = (loss >= delta) if _mut == "ge_loss" else (loss > delta)
    return {
        "nonempty": int(n_cut > 0), "share_cut_cal": n_cut / nc,
        "n_saved_cal": float(np.mean(np.where(cutb, RATE[STD] - RATE[d], 0.0))),
        "R_realized": count / u_plus if u_plus > 0 else 0.0, "u_plus": u_plus,
        "mean_true_loss": float(np.mean(loss)) if n_cut else math.nan,
        "share_true_loss_gt_delta": float(np.mean(big)) if n_cut else math.nan,
    }


def oracle_saved(Y, delta):
    Y = np.asarray(Y, dtype=np.float64)
    ok = Y >= (Y[:, STD] - delta)[:, None]
    lowest = np.where(ok.any(axis=1), ok.argmax(axis=1), STD)
    return float(np.mean(RATE[STD] - RATE[lowest]))


# --------------------------------------------------------------------------------------------------
# Part 2: the inverse-probability-weighted rule (IPWCRC), reference versions and the vectorised path
# --------------------------------------------------------------------------------------------------
def ipw_loops(d, margin, fail, assign, eps, B=B_IPW, gate=True):
    """Plain Python loops over every candidate lambda.  Lists over the calibration cells.
    Returns (lambda-hat, R, u+, numerator count of R)."""
    n = len(d)
    lam_set = sorted({margin[i] for i in range(n) if d[i] != STD and math.isfinite(margin[i])})
    lam = math.inf
    if gate:
        for cand in lam_set:
            c = 0
            for i in range(n):
                if d[i] != STD and assign[i] == d[i] and margin[i] >= cand and fail[i] == 1:
                    c += 1
            if (B * c + B) / (n + 1) <= eps + TOL:
                lam = cand
                break
    u_plus, count = 0, 0
    for i in range(n):
        if d[i] != STD and assign[i] != d[i]:
            u_plus += 1
            if margin[i] >= lam and fail[i] == 1:
                count += 1
    return lam, (count / u_plus if u_plus > 0 else 0.0), u_plus, count


def ipw_masks(d, margin, fail, assign, eps, B=B_IPW, gate=True):
    """The same definition with boolean masks; the run-time cross-check of the vectorised path."""
    d = np.asarray(d)
    margin = np.asarray(margin, dtype=np.float64)
    assign = np.asarray(assign)
    rec = d != STD
    n = int(d.size)
    obs_fail = rec & (assign == d) & (np.asarray(fail) == 1)
    lam = math.inf
    if gate:
        for cand in sorted(set(margin[rec & np.isfinite(margin)].tolist())):
            c = int(np.count_nonzero(obs_fail & (margin >= cand)))
            if (B * c + B) / (n + 1) <= eps + TOL:
                lam = cand
                break
    elig = rec & (assign != d)
    u_plus = int(np.count_nonzero(elig))
    count = int(np.count_nonzero(elig & (margin >= lam) & (np.asarray(fail) == 1)))
    return lam, (count / u_plus if u_plus > 0 else 0.0), u_plus, count


class IpwStructure:
    """Assignment-free structure of one field's calibration cells for the inverse-probability rule.

    _mut plants an error (self-test only): "gt_rule" (> in the rule), "gt_cut" (> in R), "B1" (loss bound 1
    instead of B), "den_n" (denominator n instead of n + 1), "allmembers" (R counts observed members too).
    """

    def __init__(self, d, margin, fail, B=B_IPW, _mut=None):
        if _mut not in (None, "gt_rule", "gt_cut", "B1", "den_n", "allmembers"):
            raise ValueError(f"unknown mutation {_mut!r}")
        self._mut = _mut
        self.B = 1.0 if _mut == "B1" else float(B)
        self.d = np.asarray(d, dtype=np.int64)
        self.margin = np.asarray(margin, dtype=np.float64)
        self.fail = np.asarray(fail, dtype=np.int64)
        self.n = int(self.d.size)
        rec = self.d != STD
        if np.any(~np.isfinite(self.margin[rec])):
            raise ScoreError("a calibration cell with a recommended lower rate has a non-finite margin")
        self.rec_idx = np.flatnonzero(rec)
        self.lam_grid = np.unique(self.margin[rec])
        fl = np.flatnonzero(rec & (self.fail == 1))
        fl = fl[np.argsort(-self.margin[fl], kind="stable")]             # short cells, margin descending
        asc = self.margin[fl][::-1]
        t_ge = fl.size - np.searchsorted(asc, self.lam_grid, side="left")
        t_gt = fl.size - np.searchsorted(asc, self.lam_grid, side="right")
        self.fail_desc = fl
        self.t_rule = t_gt if _mut == "gt_rule" else t_ge
        self.t_cut = t_gt if _mut == "gt_cut" else t_ge

    def evaluate(self, A, eps_list, gate=True):
        """A: (m, n_cal) assignments.  Returns ({eps: (lambda-hat[m], R[m], count[m])}, u+[m])."""
        A = np.asarray(A)
        if A.ndim != 2 or A.shape[1] != self.n:
            raise ValueError("assignment batch has the wrong shape")
        m, L = A.shape[0], int(self.lam_grid.size)
        u_plus = self.rec_idx.size - np.count_nonzero(A[:, self.rec_idx] == self.d[self.rec_idx][None, :], axis=1)
        fl = self.fail_desc
        cs = np.zeros((m, fl.size + 1), dtype=np.int64)
        if fl.size:
            cs[:, 1:] = np.cumsum(A[:, fl] == self.d[fl][None, :], axis=1, dtype=np.int64)
        C = cs[:, self.t_rule]                                           # observed short cells with margin >= lambda_j
        bound = (self.B * C + self.B) / (self.n if self._mut == "den_n" else self.n + 1)
        pos = u_plus > 0
        safe = np.where(pos, u_plus, 1)
        rows = np.arange(m)
        out = {}
        for eps in eps_list:
            if L == 0 or not gate:
                out[eps] = (np.full(m, np.inf), np.zeros(m), np.zeros(m, dtype=np.int64))
                continue
            ok = bound <= eps + TOL
            has = ok.any(axis=1)
            j = ok.argmax(axis=1)
            lam = np.where(has, self.lam_grid[j], np.inf)
            t = self.t_cut[j]
            num = t if self._mut == "allmembers" else t - cs[rows, t]
            num = np.where(has, num, 0)
            out[eps] = (lam, np.where(has & pos, num / safe, 0.0), num)
        return out, u_plus


def redraw_seed(field_year):
    return int.from_bytes(hashlib.sha256((field_year + ":redraw:v1").encode()).digest()[:8], "big")


def mc_redraw(field_year, a, struct, gates, M):
    """INTERFACE_v1 section 6: one set of M draws per field, used for every eps.  gates = {eps: bool}.
    Returns ({eps: lambda-hat[M]}, {eps: R[M]}, the first two assignments)."""
    a = np.asarray(a, dtype=np.int64)
    n = int(a.size)
    eps_list = tuple(gates)
    chunk = max(1, min(M, CHUNK_CELLS // max(int(struct.lam_grid.size), n, 1)))
    rng = np.random.default_rng(redraw_seed(field_year))
    lam_out = {e: np.empty(M, dtype=np.float64) for e in eps_list}
    R_out = {e: np.empty(M, dtype=np.float64) for e in eps_list}
    first, done = None, 0
    while done < M:
        m = min(chunk, M - done)
        P = np.empty((m, n), dtype=np.int64)
        for r in range(m):
            P[r] = rng.permutation(n)
        A = a[P]
        if done == 0:
            first = A[:2].copy()
        for e in eps_list:
            res, _ = struct.evaluate(A, (e,), gate=gates[e])
            lam_out[e][done:done + m] = res[e][0]
            R_out[e][done:done + m] = res[e][1]
        done += m
    return lam_out, R_out, first


def mc_summary(R, lam, ddof=1):
    M = int(R.size)
    se = float(np.std(R, ddof=ddof) / math.sqrt(M)) if M > ddof else float("nan")
    return float(np.mean(R)), se, float(np.mean(np.isfinite(lam)))


# --------------------------------------------------------------------------------------------------
# File reading and scoring
# --------------------------------------------------------------------------------------------------
def _floats(values, column, path):
    out = np.empty(len(values), dtype=np.float64)
    for i, v in enumerate(values):
        try:
            out[i] = float(v)
        except (TypeError, ValueError):
            raise ScoreError(f"{path}: column {column}, data row {i + 1}: cannot read {v!r} as a number") from None
    return out


def _ints(values, column, path, allowed):
    f = _floats(values, column, path)
    if np.any(~np.isfinite(f)) or np.any(f != np.round(f)):
        raise ScoreError(f"{path}: column {column} has a value that is not a whole number")
    out = f.astype(np.int64)
    extra = sorted(set(out.tolist()) - set(allowed))
    if extra:
        raise ScoreError(f"{path}: column {column} has values outside {sorted(allowed)}: {extra[:5]}")
    return out


def _need(frame, columns, path):
    missing = [c for c in columns if c not in frame.columns]
    if missing:
        raise ScoreError(f"{path}: missing column(s) {missing}")


def _eps_level(text, path):
    try:
        v = float(text)
    except ValueError:
        v = math.nan
    for e in EPS_LEVELS:
        if abs(v - e) <= 1e-9:
            return e
    raise ScoreError(f"{path}: eps value {text!r} is neither 0.10 nor 0.20")


def scenario_map(manifest):
    """field_year -> scenario_label from the manifest's "primary" list ("NA" where not given)."""
    out, seen = {}, set()
    prim = manifest.get("primary") if isinstance(manifest, dict) else None
    if isinstance(prim, list):
        for item in prim:
            if isinstance(item, dict):
                seen.update(str(k) for k in item)
                if "field_year" in item:
                    lab = item.get("scenario_label")
                    out[str(item["field_year"])] = "NA" if lab is None else str(lab)
            elif isinstance(item, (list, tuple)) and len(item) == 2:
                seen.add("<pair>")
                out[str(item[0])] = "NA" if item[1] is None else str(item[1])
    elif isinstance(prim, dict):
        for key, val in prim.items():
            if isinstance(val, dict):
                seen.update(str(k) for k in val)
            lab = val.get("scenario_label") if isinstance(val, dict) else val
            out[str(key)] = "NA" if lab is None else str(lab)
    return out, f"{type(prim).__name__}, item keys {sorted(seen)}"


def score(decisions_cmp, fields_cmp, fields, truth, manifest, out, M=2000, se_ddof=1, overwrite=False, quiet=False):
    t0 = time.time()

    def say(*parts):
        if not quiet:
            print(*parts)

    out = Path(out)
    if out.exists() and not overwrite:
        raise ScoreError(f"{out} exists; give a new --out name or pass --overwrite")
    if M < 1:
        raise ScoreError("--M must be at least 1")

    dec = pd.read_csv(decisions_cmp, dtype=str, keep_default_na=False)
    presc_cols = [presc_column(mth, e) for mth in METHODS for e in EPS_LEVELS]
    _need(dec, ["field_year", "design_cell_id", "split", "a_index", "d_index_cmp", "tau", "margin_cmp"] + presc_cols,
          decisions_cmp)
    ycols = [f"Y_potential_rate_{r}_t_ha" for r in range(5)]
    head = pd.read_csv(truth, dtype=str, keep_default_na=False, nrows=0)
    _need(head, ["design_cell_id"] + ycols, truth)
    keys = ["field_year", "design_cell_id"] if "field_year" in head.columns else ["design_cell_id"]
    tr = pd.read_csv(truth, dtype=str, keep_default_na=False, usecols=keys + ycols)
    if dec.duplicated(keys).any():
        raise ScoreError(f"{decisions_cmp}: repeated {keys}")
    if tr.duplicated(keys).any():
        raise ScoreError(f"{truth}: repeated {keys}")
    merged = dec.merge(tr, on=keys, how="left", indicator=True, sort=False)
    if len(merged) != len(dec):
        raise ScoreError("join of decisions and truth changed the number of rows")
    lost = merged["_merge"] != "both"
    if lost.any():
        raise ScoreError(f"{int(lost.sum())} decision row(s) have no truth row, e.g. {merged.loc[lost, keys].iloc[0].tolist()}")

    fld = pd.read_csv(fields, dtype=str, keep_default_na=False)
    _need(fld, ["field_year", "delta"], fields)
    if fld.duplicated(["field_year"]).any():
        raise ScoreError(f"{fields}: repeated field_year")
    fld = fld.set_index("field_year")
    fc = pd.read_csv(fields_cmp, dtype=str, keep_default_na=False)
    _need(fc, ["field_year", "method", "eps", "lam", "candidate_check_passed", "n_presc_cal"], fields_cmp)
    meta = {}
    for rec_ in fc.to_dict("records"):
        key = (rec_["field_year"], rec_["method"], _eps_level(rec_["eps"], fields_cmp))
        if key in meta:
            raise ScoreError(f"{fields_cmp}: repeated row {key}")
        meta[key] = (float(_floats([rec_["lam"]], "lam", fields_cmp)[0]),
                     int(_ints([rec_["candidate_check_passed"]], "candidate_check_passed", fields_cmp, (0, 1))[0]),
                     float(_floats([rec_["n_presc_cal"]], "n_presc_cal", fields_cmp)[0]))
    with open(manifest, "r", encoding="utf-8") as fh:
        scen, scen_shape = scenario_map(json.load(fh))

    a_all = _ints(merged["a_index"].tolist(), "a_index", decisions_cmp, range(5))
    tau_all = _floats(merged["tau"].tolist(), "tau", decisions_cmp)
    d_of, m_of, own = {}, {}, []
    d_cmp = _ints(merged["d_index_cmp"].tolist(), "d_index_cmp", decisions_cmp, range(5))
    m_cmp = _floats(merged["margin_cmp"].tolist(), "margin_cmp", decisions_cmp)
    for mth in METHODS:
        if f"d_index_{mth}" in merged.columns:
            d_of[mth] = _ints(merged[f"d_index_{mth}"].tolist(), f"d_index_{mth}", decisions_cmp, range(5))
            own.append(f"d_index_{mth}")
        else:
            d_of[mth] = d_cmp
        if f"margin_{mth}" in merged.columns:
            m_of[mth] = _floats(merged[f"margin_{mth}"].tolist(), f"margin_{mth}", decisions_cmp)
            own.append(f"margin_{mth}")
        else:
            m_of[mth] = m_cmp
    presc = {c: _ints(merged[c].tolist(), c, decisions_cmp, (0, 1)) for c in presc_cols}
    Y_all = np.column_stack([_floats(merged[c].tolist(), c, truth) for c in ycols])
    ids_all = merged["design_cell_id"].tolist()
    split_all = merged["split"].tolist()
    odd = sorted(set(split_all) - {"training", "calibration"})
    if odd:
        raise ScoreError(f"{decisions_cmp}: split has values other than training|calibration: {odd[:5]}")
    where = merged.groupby("field_year", sort=False).indices

    rows, notes, tally = [], [], {"presc_ok": 0, "presc_bad": 0, "lam_ok": 0, "lam_bad": 0}
    if all(s.isdigit() for s in ids_all):
        notes.append("NOTE: every design_cell_id is all digits; calibration cells are ordered as TEXT "
                     "(INTERFACE_v1 section 6: ascending string order), so '10' comes before '9'")
    for fy in sorted(where):
        idx = np.asarray(where[fy])
        if fy not in fld.index:
            raise ScoreError(f"{fields}: no row for field_year {fy!r}")
        delta = float(_floats([fld.at[fy, "delta"]], "delta", fields)[0])
        if not math.isfinite(delta):
            raise ScoreError(f"{fields}: delta of {fy!r} is not finite")
        cal = np.asarray(sorted((int(i) for i in idx if split_all[i] == "calibration"), key=lambda i: ids_all[i]),
                         dtype=np.int64)
        n, n_cal = int(idx.size), int(cal.size)
        if n_cal == 0:
            raise ScoreError(f"field {fy!r} has no calibration cell")
        a_c, tau_c, Y_c = a_all[cal], tau_all[cal], Y_all[cal]
        if np.any(~np.isfinite(tau_c)) or np.any(~np.isfinite(Y_c)):
            raise ScoreError(f"field {fy!r}: non-finite tau or potential yield on a calibration cell")
        saved_oracle = oracle_saved(Y_c, delta)
        if (n_cal + 1) % 25 == 0:
            notes.append(f"NOTE {fy}: n_cal + 1 = {n_cal + 1} is a multiple of 25, so the inverse-probability bound can "
                         "equal eps exactly; a tie is accepted here")

        for mth in METHODS:
            d_c, m_c = d_of[mth][cal], m_of[mth][cal]
            rec = d_c != STD
            fail_c = (rec & (Y_c[np.arange(n_cal), d_c] < tau_c)).astype(np.int64)
            mc = None
            if mth in RECOMPUTED:
                st = IpwStructure(d_c, m_c, fail_c)
                gates = {}
                for eps in EPS_LEVELS:
                    if (fy, mth, eps) not in meta:
                        raise ScoreError(f"{fields_cmp}: no row for {(fy, mth, eps)}")
                    gates[eps] = meta[(fy, mth, eps)][1] == 1
                mc = mc_redraw(fy, a_c, st, gates, M)
            for eps in EPS_LEVELS:
                col = presc_column(mth, eps)
                cut_c = presc[col][cal]
                if np.any((cut_c == 1) & ~rec):
                    raise ScoreError(f"field {fy!r}: {col} = 1 on a calibration cell whose recommended rate index is 4")
                vals = realized_fast(d_c, a_c, tau_c, Y_c, cut_c, delta)
                row = {"field_year": fy, "scenario": scen.get(fy, "NA"), "n": n, "n_cal": n_cal, "method": mth, "eps": eps}
                row.update(vals)
                row.update({"oracle_saved_cal": saved_oracle, "delta": delta, "rule_reproduces_presc": "",
                            "rule_lam_equal": ""})
                info = meta.get((fy, mth, eps))
                if info is None:
                    notes.append(f"FIELDS_CMP: no row for {fy} {mth} eps {eps}")
                else:
                    lam_run, passed, n_presc = info
                    n_cut = int(np.count_nonzero(cut_c == 1))
                    if n_presc != n_cut:
                        notes.append(f"FIELDS_CMP MISMATCH {fy} {mth} eps {eps}: n_presc_cal differs from the count of "
                                     "flagged calibration cells")
                    if passed == 0 and n_cut > 0:
                        notes.append(f"GATE MISMATCH {fy} {mth} eps {eps}: candidate_check_passed = 0 but cells are flagged")
                    if passed == 1 and n_cal // 2 < MIN_SMALL_FOLD[eps]:
                        notes.append(f"GATE NOTE {fy} {mth} eps {eps}: candidate_check_passed = 1 although half of n_cal is "
                                     f"below {MIN_SMALL_FOLD[eps]} (n + 1 >= B/eps cannot hold for the smaller fold)")
                    if passed == 0 and n_cal // 2 >= MIN_SMALL_FOLD[eps]:
                        notes.append(f"GATE NOTE {fy} {mth} eps {eps}: candidate_check_passed = 0 although half of n_cal is "
                                     f"at least {MIN_SMALL_FOLD[eps]} (the fold rule is not in the interface; information only)")
                    mine_all = ((d_of[mth][idx] != STD) & (m_of[mth][idx] >= lam_run)).astype(np.int64)
                    bad = int(np.count_nonzero(mine_all != presc[col][idx]))
                    if bad:
                        notes.append(f"LAM/PRESC NOTE {fy} {mth} eps {eps}: {bad} of {n} cells differ from "
                                     "(recommended lower rate and margin >= FIELDS_CMP lam)")
                if mc is None:
                    row.update({"R_cert_mc": NOT_RECOMPUTED, "R_cert_mc_se": NOT_RECOMPUTED,
                                "share_draws_nonempty": NOT_RECOMPUTED})
                else:
                    lam_mc, R_mc, first = mc
                    real, up = st.evaluate(a_c[None, :], (eps,), gate=gates[eps])
                    lam = float(real[eps][0][0])
                    ref = ipw_masks(d_c, m_c, fail_c, a_c, eps, gate=gates[eps])
                    if not (ref[0] == lam and ref[1] == float(real[eps][1][0]) and ref[2] == int(up[0])):
                        raise ScoreError(f"internal cross-check failed on the realized assignment of {fy!r}, eps {eps}")
                    for r in range(first.shape[0]):
                        ref = ipw_masks(d_c, m_c, fail_c, first[r], eps, gate=gates[eps])
                        if not (ref[0] == lam_mc[eps][r] and ref[1] == R_mc[eps][r]):
                            raise ScoreError(f"internal cross-check failed on re-draw {r + 1} of {fy!r}, eps {eps}")
                    same_map = bool(np.array_equal((rec & (m_c >= lam)).astype(np.int64), cut_c))
                    same_lam = info is not None and info[0] == lam
                    tally["presc_ok" if same_map else "presc_bad"] += 1
                    tally["lam_ok" if same_lam else "lam_bad"] += 1
                    if not same_map:
                        notes.append(f"RULE MISMATCH {fy} {mth} eps {eps}: the rule stated in the paper text does not give "
                                     f"the flagged calibration cells of {col}")
                    mean_R, se_R, share_ne = mc_summary(R_mc[eps], lam_mc[eps], se_ddof)
                    row.update({"R_cert_mc": mean_R, "R_cert_mc_se": se_R, "share_draws_nonempty": share_ne,
                                "rule_reproduces_presc": int(same_map), "rule_lam_equal": int(same_lam)})
                rows.append(row)

    frame = pd.DataFrame(rows, columns=OUT_COLUMNS)
    frame.to_csv(out, index=False, lineterminator="\n")
    for line in notes:
        say(line)
    say(f"oracle_score_cmp_{VERSION}: {len(where)} fields, {len(rows)} rows, M = {M}, se ddof = {se_ddof}; "
        f"per-method recommendation/margin columns found: {own if own else 'none (d_index_cmp, margin_cmp for all)'}")
    say(f"re-draw estimate recomputed for {list(RECOMPUTED)}; {NOT_RECOMPUTED} for {[m for m in METHODS if m not in RECOMPUTED]}")
    say(f"IPWCRC rule check on the realized assignment: calibration map reproduced in {tally['presc_ok']} of "
        f"{tally['presc_ok'] + tally['presc_bad']} rows; lambda-hat equal to FIELDS_CMP lam in {tally['lam_ok']} of "
        f"{tally['lam_ok'] + tally['lam_bad']} rows")
    say(f"scenario labels: {sum(1 for fy in where if scen.get(fy, 'NA') != 'NA')} of {len(where)} fields have a label "
        f"other than 'NA' (manifest 'primary': {scen_shape})")
    say(f"wrote {out}  sha256 {hashlib.sha256(out.read_bytes()).hexdigest()}  ({time.time() - t0:.1f} s)")
    return frame


# --------------------------------------------------------------------------------------------------
# Self-test
# --------------------------------------------------------------------------------------------------
class _Checks:
    def __init__(self):
        self.total = 0
        self.failed = 0

    def __call__(self, label, cond, detail=""):
        self.total += 1
        if not cond:
            self.failed += 1
        print(f"  [{'ok' if cond else 'FAIL'}] {label}" + (f" -- {detail}" if detail else ""))
        return bool(cond)


def _shake(a, rng):
    b = a.copy()
    if rng.random() < 0.5:
        return b[rng.permutation(b.size)]
    for _ in range(int(rng.integers(1, 7))):
        i, j = (int(v) for v in rng.integers(0, b.size, 2))
        b[i], b[j] = b[j], b[i]
    return b


def _st_a(chk):
    print("(a) inverse-probability rule: vectorised path against plain loops over every candidate lambda")
    rng = np.random.default_rng(20261123)
    n_fix, n_extra = 300, 5
    muts = ("gt_rule", "gt_cut", "B1", "den_n", "allmembers")
    stat = {"cmp": 0, "finite": 0, "inf": 0, "uplus0": 0, "tie": 0, "exact_eps": 0, "bad": 0, "bad_masks": 0, "bad_gate": 0}
    hits = {m: 0 for m in muts}
    for _ in range(n_fix):
        n = int(rng.choice([19, 23, 24, 30, 48, 49, 60, 99, 120]))
        d = rng.choice(5, size=n, p=[0.25, 0.2, 0.15, 0.1, 0.3])
        style = int(rng.integers(0, 3))
        margin = (np.round(rng.normal(0.0, 1.0, n), 1) if style == 0 else
                  rng.integers(-2, 3, n) * 0.5 if style == 1 else rng.normal(0.0, 1.0, n))
        margin = np.where(d == STD, -np.inf, margin)
        fail = (rng.random(n) < float(rng.choice([0.0, 0.03, 0.1, 0.4, 1.0]))).astype(np.int64)
        a = np.where(rng.random(n) < float(rng.choice([0.2, 0.2, 0.5, 1.0])), d, rng.integers(0, 5, n))
        A = np.stack([a] + [_shake(a, rng) for _ in range(n_extra)])
        fast, up = IpwStructure(d, margin, fail).evaluate(A, EPS_LEVELS)
        off, _ = IpwStructure(d, margin, fail).evaluate(A, EPS_LEVELS, gate=False)
        mut = {m: IpwStructure(d, margin, fail, _mut=m).evaluate(A, EPS_LEVELS)[0] for m in muts}
        dl, ml, fl = d.tolist(), margin.tolist(), fail.tolist()
        for r in range(A.shape[0]):
            al = A[r].tolist()
            for eps in EPS_LEVELS:
                want = ipw_loops(dl, ml, fl, al, eps)
                lam, R, u_plus, cnt = want
                stat["cmp"] += 1
                stat["finite" if math.isfinite(lam) else "inf"] += 1
                stat["uplus0"] += int(u_plus == 0)
                stat["tie"] += int(math.isfinite(lam) and np.count_nonzero((d != STD) & (margin == lam)) >= 2)
                if math.isfinite(lam):
                    c = sum(1 for i in range(n) if dl[i] != STD and al[i] == dl[i] and ml[i] >= lam and fl[i] == 1)
                    stat["exact_eps"] += int(Fraction(5 * c + 5, n + 1) == Fraction(str(eps)))
                got = (float(fast[eps][0][r]), float(fast[eps][1][r]), int(up[r]), int(fast[eps][2][r]))
                stat["bad"] += int(got != want)
                stat["bad_masks"] += int(ipw_masks(d, margin, fail, A[r], eps) != want)
                g0 = ipw_loops(dl, ml, fl, al, eps, gate=False)
                stat["bad_gate"] += int((float(off[eps][0][r]), float(off[eps][1][r])) != (math.inf, 0.0) or g0[0] != math.inf)
                for m in muts:
                    hits[m] += int((float(mut[m][eps][0][r]), float(mut[m][eps][1][r])) != (lam, R))
    print(f"  fixtures {n_fix}, assignments per fixture {n_extra + 1}, eps levels 2 -> comparisons {stat['cmp']}: "
          f"finite lambda-hat {stat['finite']}, +inf {stat['inf']}, u+ = 0 {stat['uplus0']}, lambda-hat on a tied margin "
          f"{stat['tie']}, bound exactly equal to eps at lambda-hat {stat['exact_eps']}")
    chk("vectorised path equals the plain loops (lambda-hat, R, u+, count) in every comparison", stat["bad"] == 0,
        f"mismatches {stat['bad']}")
    chk("mask version (run-time cross-check) equals the plain loops in every comparison", stat["bad_masks"] == 0,
        f"mismatches {stat['bad_masks']}")
    chk("candidate check failed -> lambda-hat = +inf and R = 0 in both versions", stat["bad_gate"] == 0)
    chk("branches exercised (finite, +inf, u+ = 0, ties in margins, bound exactly at eps)",
        min(stat["finite"], stat["inf"], stat["uplus0"], stat["tie"], stat["exact_eps"]) >= 30)
    for m in muts:
        chk(f"random fixtures discriminate: planted error {m!r} changes the result somewhere", hits[m] > 0,
            f"{hits[m]} of {stat['cmp']} comparisons differ")

    # the n + 1 denominator and the tie: no short cell observed, so the bound is B/(n + 1)
    res = {}
    for n in (23, 24, 48, 49):
        d = [0] * n
        a = [1] * n
        res[n] = tuple(ipw_loops(d, [0.5] * n, [0] * n, a, eps)[0] for eps in EPS_LEVELS)
    chk("zero-failure condition: 5/(n+1) <= eps holds from n = 24 (eps 0.20) and n = 49 (eps 0.10), not one cell earlier",
        res[23] == (math.inf, math.inf) and res[24] == (math.inf, 0.5) and res[48] == (math.inf, 0.5) and res[49] == (0.5, 0.5),
        f"lambda-hat (eps 0.10, eps 0.20): {res}")

    # Supplement I, instance CE-A: 40 calibration cells, two rates, Bernoulli pi = 1/2 (B = 2), four cells recommended
    # the lower rate and all short there; the paper prints R_cert = Pr(k <= 3) = 15/16 (main text: 0.94).
    for label, margins4 in (("equal margins", [1.0] * 4), ("distinct margins", [1.0, 2.0, 3.0, 4.0])):
        d = [0] * 4 + [STD] * 36
        margin = margins4 + [-math.inf] * 36
        fail = [1] * 4 + [0] * 36
        total, pool_max, all_four = Fraction(0), Fraction(0), True
        for bits in itertools.product((0, STD), repeat=4):
            assign = list(bits) + [STD] * 36
            lam, R, u_plus, cnt = ipw_loops(d, margin, fail, assign, 0.20, B=2.0)
            k = bits.count(0)
            total += Fraction(cnt, u_plus) if u_plus else 0
            n_presc = sum(1 for i in range(4) if margin[i] >= lam)
            pool_max = max(pool_max, Fraction(n_presc, 40))
            if label == "equal margins":
                all_four &= (n_presc == 4) == (k <= 3)
            vec, _ = IpwStructure(d, margin, fail, B=2.0).evaluate(np.asarray([assign]), (0.20,))
            all_four &= float(vec[0.20][0][0]) == lam and float(vec[0.20][1][0]) == R
        chk(f"paper instance CE-A ({label}): R_cert = 15/16 exactly, own pool risk at most 4/40, prescribes iff k <= 3",
            total / 16 == Fraction(15, 16) and pool_max <= Fraction(4, 40) and all_four,
            f"R_cert = {total / 16}, largest pool risk {pool_max}")


def _st_b(chk):
    print("(b) realized quantities from a prescription column: numpy version against plain loops, and planted errors")
    rng = np.random.default_rng(77)
    muts = ("elig_all", "le_fail", "ge_loss")
    bad, n_cmp, hits = 0, 0, {m: 0 for m in muts}
    for _ in range(400):
        n = int(rng.integers(6, 60))
        d = rng.choice(5, size=n, p=[0.25, 0.2, 0.15, 0.1, 0.3])
        a = np.where(rng.random(n) < 0.3, d, rng.integers(0, 5, n))
        Y = rng.integers(2, 9, (n, 5)).astype(np.float64)                # whole numbers: exact ties occur
        tau = rng.integers(2, 9, n).astype(np.float64)
        cut = ((d != STD) & (rng.random(n) < float(rng.choice([0.0, 0.3, 0.8])))).astype(np.int64)
        delta = float(rng.choice([1.0, 2.0]))
        want = realized_loops(d.tolist(), a.tolist(), tau.tolist(), Y.tolist(), cut.tolist(), delta)
        got = realized_fast(d, a, tau, Y, cut, delta)
        n_cmp += 1
        for k in REALIZED_KEYS:
            x, y = got[k], want[k]
            bad += int(not ((math.isnan(x) and math.isnan(y)) or abs(x - y) <= 1e-12))
        for m in muts:
            alt = realized_fast(d, a, tau, Y, cut, delta, _mut=m)
            hits[m] += int(any(not ((math.isnan(alt[k]) and math.isnan(got[k])) or alt[k] == got[k]) for k in REALIZED_KEYS))
    chk(f"numpy version equals the plain loops on {n_cmp} random fixtures (all seven quantities, 1e-12)", bad == 0,
        f"mismatches {bad}")
    for m in muts:
        chk(f"random fixtures discriminate: planted error {m!r} changes a quantity somewhere", hits[m] > 0,
            f"{hits[m]} of {n_cmp} fixtures differ")

    # hand-built fixture (delta = 1):
    # cell  d  a  tau  Y(d)  Y(4)  cut   role
    #  1    0  0   5    4     6     1    observed at its rate: not eligible; short; loss 2
    #  2    0  1   5    4     5     1    eligible, cut, short -> counts in R; loss 1 (= delta)
    #  3    1  2   5    5     7     1    eligible, cut, Y(d) = tau -> not short; loss 2
    #  4    1  3   5    3     6     0    eligible, short, not cut
    #  5    4  4   5    -     6     0    no lower rate recommended
    #  6    2  0   5    6     6     0    eligible, not short, not cut
    d = [0, 0, 1, 1, 4, 2]
    a = [0, 1, 2, 3, 4, 0]
    tau = [5.0] * 6
    Y = [[4, 9, 9, 9, 6], [4, 9, 9, 9, 5], [9, 5, 9, 9, 7], [9, 3, 9, 9, 6], [9, 9, 9, 9, 6], [9, 9, 6, 9, 6]]
    cut = [1, 1, 1, 0, 0, 0]
    good = realized_fast(d, a, tau, Y, cut, 1.0)
    hand = {"nonempty": 1, "share_cut_cal": 3 / 6, "n_saved_cal": (76.9 + 76.9 + 57.3) / 6, "R_realized": 1 / 4, "u_plus": 4,
            "mean_true_loss": 5 / 3, "share_true_loss_gt_delta": 2 / 3}
    chk("hand fixture: u+ = 4, R = 1/4, share cut 3/6, mean loss 5/3, share above delta 2/3 (numpy and loops)",
        all(abs(good[k] - hand[k]) <= 1e-12 for k in REALIZED_KEYS)
        and all(abs(realized_loops(d, a, tau, Y, cut, 1.0)[k] - hand[k]) <= 1e-12 for k in REALIZED_KEYS),
        f"R {good['R_realized']}, u+ {good['u_plus']}")
    alt = realized_fast(d, a, tau, Y, cut, 1.0, _mut="elig_all")
    chk("planted 'wrong eligible set' (observed members kept) changes R and u+",
        (alt["R_realized"], alt["u_plus"]) == (2 / 5, 5) and alt["R_realized"] != good["R_realized"],
        f"planted R {alt['R_realized']}, u+ {alt['u_plus']} vs correct {good['R_realized']}, {good['u_plus']}")
    alt = realized_fast(d, a, tau, Y, cut, 1.0, _mut="le_fail")
    chk("planted '<=' in fail (cell with Y(d) = tau) changes R", alt["R_realized"] == 2 / 4,
        f"planted {alt['R_realized']} vs correct {good['R_realized']}")
    alt = realized_fast(d, a, tau, Y, cut, 1.0, _mut="ge_loss")
    chk("planted '>=' in the loss share (cell with loss = delta) changes it", alt["share_true_loss_gt_delta"] == 1.0,
        f"planted {alt['share_true_loss_gt_delta']} vs correct {good['share_true_loss_gt_delta']}")
    cols = {"presc_IPWCRC_e10": [0, 0, 0, 0, 0, 0], "presc_IPWCRC_e20": cut, "presc_IIDCRC_e10": [0, 1, 0, 0, 0, 0],
            "presc_IIDCRC_e20": [1, 1, 1, 1, 0, 0], "presc_LTTGREG_e10": [0, 0, 0, 0, 0, 0], "presc_LTTGREG_e20": [0, 1, 1, 0, 0, 0]}
    base = realized_fast(d, a, tau, Y, cols[presc_column("IPWCRC", 0.20)], 1.0)
    w_eps = realized_fast(d, a, tau, Y, cols[presc_column("IPWCRC", 0.20, _mut="col_eps")], 1.0)
    w_mth = realized_fast(d, a, tau, Y, cols[presc_column("IPWCRC", 0.20, _mut="col_method")], 1.0)
    chk("planted 'wrong prescription column' (other eps, other method) changes the output",
        base == good and w_eps["share_cut_cal"] != base["share_cut_cal"] and w_mth["share_cut_cal"] != base["share_cut_cal"]
        and presc_column("IPWCRC", 0.20) == "presc_IPWCRC_e20",
        f"share cut: correct {base['share_cut_cal']}, other eps {w_eps['share_cut_cal']}, other method {w_mth['share_cut_cal']}")

    # the same '>=' / '>' question inside the rule, on tied margins (n = 49, eps 0.20: bound = (5c + 5)/50)
    d = [0] * 49
    a = [0] * 10 + [1] * 39
    margin = [1.0] * 2 + [0.0] * 8 + [2.0] + [1.0] * 20 + [0.0] * 18
    fail = [1, 1] + [0] * 8 + [1] * 39
    good = ipw_loops(d, margin, fail, a, 0.20)[:2]
    st = {m: IpwStructure(d, margin, fail, _mut=m).evaluate(np.asarray([a]), (0.20,))[0][0.20] for m in (None, "gt_rule", "gt_cut")}
    pair = {m: (float(v[0][0]), float(v[1][0])) for m, v in st.items()}
    chk("rule on tied margins: correct lambda-hat 2.0, R 1/39; planted '>' in the rule or in R changes the output",
        good == (2.0, 1 / 39) and pair[None] == good and pair["gt_rule"] != good and pair["gt_cut"] != good,
        f"correct {pair[None]}, '>' in rule {pair['gt_rule']}, '>' in R {pair['gt_cut']}")


def _txt(x):
    return repr(float(x))


def _st_c(chk, work):
    print("(c) file path: synthetic interface-v2 files -> command line -> ORACLE_SCORES_CMP.csv, against plain loops")
    work.mkdir(exist_ok=True)
    rng = np.random.default_rng(909090)
    M = 48
    #        field_year    cells  label     delta  candidate check (e10, e20)  tau shift (larger = more short cells)
    spec = [("CMP_A_2020", 240, "S_alpha", 0.60, (1, 1), -0.55),
            ("CMP_B_2021", 60, "S_beta", 0.25, (0, 0), -0.55),
            ("CMP_C_2022", 120, None, 0.40, (0, 1), -0.55),
            ("CMP_D_2023", 400, "S_alpha", 0.90, (1, 1), -0.20)]
    names = [s[0] for s in spec]
    world, dec_rows, truth_rows, field_rows, fcmp_rows = {}, [], [], [], []
    for fy, n, label, delta, gate, shift in spec:
        ids = [f"c{j}" for j in range(1, n + 1)]
        split = [("training", "calibration")[int(v) % 2] for v in rng.permutation(n)]
        d = rng.choice(5, size=n, p=[0.35, 0.2, 0.1, 0.05, 0.3])
        d_ltt = np.where(rng.random(n) < 0.15, np.minimum(d + 1, STD), d)      # LTTGREG has its own recommendation
        a = rng.permutation(np.repeat(np.arange(5), n // 5))
        Y = 3.0 + 0.25 * np.arange(5)[None, :] + rng.normal(0.0, 0.3, (n, 5))
        tau = Y[np.arange(n), d] + rng.normal(shift, 0.3, n)
        margin = np.where(d == STD, -np.inf, np.round(rng.normal(0.2, 0.5, n), 2))
        m_ltt = np.where(d_ltt == STD, -np.inf, np.round(rng.normal(0.0, 0.5, n), 2))
        cal = sorted([i for i in range(n) if split[i] == "calibration"], key=lambda i: ids[i])
        dl, ml, al = [int(d[i]) for i in cal], [float(margin[i]) for i in cal], [int(a[i]) for i in cal]
        tl, Yl = [float(tau[i]) for i in cal], [[float(v) for v in Y[i]] for i in cal]
        fl = [1 if (dl[j] != STD and Yl[j][dl[j]] < tl[j]) else 0 for j in range(len(cal))]
        lam = {"IPWCRC": {e: ipw_loops(dl, ml, fl, al, e, gate=bool(gate[k]))[0] for k, e in enumerate(EPS_LEVELS)}}
        rec_m = sorted(v for v in ml if math.isfinite(v))
        lam["IIDCRC"] = {0.10: rec_m[(3 * len(rec_m)) // 4] if gate[0] else math.inf,
                         0.20: rec_m[len(rec_m) // 3] if gate[1] else math.inf}
        lam["LTTGREG"] = {0.10: 0.55 if gate[0] else math.inf, 0.20: -0.10 if gate[1] else math.inf}
        dm = {"IPWCRC": (d, margin), "IIDCRC": (d, margin), "LTTGREG": (d_ltt, m_ltt)}
        flags = {(mth, e): ((dm[mth][0] != STD) & (dm[mth][1] >= lam[mth][e])).astype(int) for mth in METHODS for e in EPS_LEVELS}
        world[fy] = (ids, split, a, tau, Y, dm, flags, delta, n, label, gate, cal)
        for i in range(n):
            dec_rows.append([fy, ids[i], split[i], int(a[i]), int(d[i]), _txt(tau[i]), "-inf" if d[i] == STD else _txt(margin[i])]
                            + [int(flags[(mth, e)][i]) for mth in METHODS for e in EPS_LEVELS]
                            + [int(d_ltt[i]), "-inf" if d_ltt[i] == STD else _txt(m_ltt[i])])
            truth_rows.append([fy, ids[i]] + [_txt(v) for v in Y[i]] + [_txt(rng.normal())])
        field_rows.append([fy, n, n - len(cal), len(cal), _txt(delta)])
        for mth in METHODS:
            for k, e in enumerate(EPS_LEVELS):
                fcmp_rows.append([fy, mth, ("0.10", "0.2")[k], _txt(lam[mth][e]), gate[k], int(sum(flags[(mth, e)][i] for i in cal))])
    for rows in (dec_rows, truth_rows, fcmp_rows):
        order = rng.permutation(len(rows))
        rows[:] = [rows[i] for i in order]
    dec_head = (["field_year", "design_cell_id", "split", "a_index", "d_index_cmp", "tau", "margin_cmp"]
                + [presc_column(mth, e) for mth in METHODS for e in EPS_LEVELS] + ["d_index_LTTGREG", "margin_LTTGREG"])
    p = {k: work / v for k, v in (("dec", "DECISIONS_CMP.csv"), ("fcmp", "FIELDS_CMP.csv"), ("fld", "FIELDS.csv"),
                                  ("tru", "EVALUATOR_ONLY_fixed_potential_outcomes.csv"), ("man", "design_manifest.json"),
                                  ("out", "ORACLE_SCORES_CMP.csv"), ("bad", "DECISIONS_CMP_tampered.csv"),
                                  ("out2", "ORACLE_SCORES_CMP_tampered.csv"))}

    def dump(path, head, rows):
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(head)
            w.writerows(rows)

    dump(p["dec"], dec_head, dec_rows)
    dump(p["tru"], ["field_year", "design_cell_id"] + [f"Y_potential_rate_{r}_t_ha" for r in range(5)] + ["latent_z"], truth_rows)
    dump(p["fld"], ["field_year", "n", "n_train", "n_cal", "delta"], field_rows)
    dump(p["fcmp"], ["field_year", "method", "eps", "lam", "candidate_check_passed", "n_presc_cal"], fcmp_rows)
    p["man"].write_text(json.dumps({"primary": [{"field_year": s[0], "scenario_label": s[2]} for s in spec if s[2] is not None]}),
                        encoding="utf-8")

    def expected(fy, mth, eps):
        ids, split, a, tau, Y, dm, flags, delta, n, label, gate, cal = world[fy]
        d, margin = dm[mth]
        dl, ml, al = [int(d[i]) for i in cal], [float(margin[i]) for i in cal], [int(a[i]) for i in cal]
        tl, Yl = [float(tau[i]) for i in cal], [[float(v) for v in Y[i]] for i in cal]
        cut = [int(flags[(mth, eps)][i]) for i in cal]
        want = {"scenario": "NA" if label is None else label, "n": n, "n_cal": len(cal), "method": mth, "eps": eps}
        want.update(realized_loops(dl, al, tl, Yl, cut, delta))
        want["oracle_saved_cal"] = sum(97.3 - RATES[min(r for r in range(5) if Yl[j][r] >= Yl[j][4] - delta)]
                                       for j in range(len(cal))) / len(cal)
        want["delta"] = delta
        if mth != "IPWCRC":
            want.update({"R_cert_mc": NOT_RECOMPUTED, "R_cert_mc_se": NOT_RECOMPUTED, "share_draws_nonempty": NOT_RECOMPUTED,
                         "rule_reproduces_presc": "", "rule_lam_equal": ""})
            return want
        fl = [1 if (dl[j] != STD and Yl[j][dl[j]] < tl[j]) else 0 for j in range(len(cal))]
        g = bool(gate[EPS_LEVELS.index(eps)])
        rg = np.random.default_rng(int.from_bytes(hashlib.sha256((fy + ":redraw:v1").encode()).digest()[:8], "big"))
        Rs, finite = [], []
        for _ in range(M):
            perm = rg.permutation(len(cal))
            x = ipw_loops(dl, ml, fl, [al[q] for q in perm], eps, gate=g)
            Rs.append(x[1])
            finite.append(math.isfinite(x[0]))
        mean = sum(Rs) / M
        want.update({"R_cert_mc": mean, "R_cert_mc_se": math.sqrt(sum((r - mean) ** 2 for r in Rs) / (M - 1)) / math.sqrt(M),
                     "share_draws_nonempty": sum(finite) / M, "rule_reproduces_presc": 1, "rule_lam_equal": 1})
        return want

    def close(x, y):
        if isinstance(y, str):
            return x == y
        x = float(x) if x != "" else math.nan
        if math.isnan(y) or math.isnan(x):
            return math.isnan(y) and math.isnan(x)
        return abs(x - y) <= 1e-12

    def read_out(path):
        with open(path, newline="", encoding="utf-8") as fh:
            rd = csv.DictReader(fh)
            return rd.fieldnames, {(r["field_year"], r["method"], float(r["eps"])): r for r in rd}

    base = ["--fields-cmp", str(p["fcmp"]), "--fields", str(p["fld"]), "--truth", str(p["tru"]), "--manifest", str(p["man"]),
            "--M", str(M), "--overwrite", "--quiet"]
    rc = main(["--decisions-cmp", str(p["dec"])] + base + ["--out", str(p["out"])])
    head, got = read_out(p["out"])
    all_keys = sorted((fy, mth, e) for fy in names for mth in METHODS for e in EPS_LEVELS)
    chk("command line returns 0 and writes the specified columns, one row per field x method x eps",
        rc == 0 and head == OUT_COLUMNS and sorted(got) == all_keys)
    worst = []
    for key in all_keys:
        want = expected(*key)
        worst += [f"{key}/{k}: got {got[key][k]!r}, want {v!r}" for k, v in want.items() if not close(got[key][k], v)]
    chk("every output value equals the plain-loop computation (per-method recommendation column, re-draws, 'not recomputed')",
        not worst, "; ".join(worst[:4]))
    for key in all_keys:
        r = got[key]
        print(f"      {key[0]} {key[1]:8s} eps {key[2]}: cut {round(float(r['share_cut_cal']) * int(r['n_cal']))} of {r['n_cal']}, "
              f"u+ {r['u_plus']}, R {float(r['R_realized']):.4f}, R_cert_mc {r['R_cert_mc'] if r['R_cert_mc'] == NOT_RECOMPUTED else format(float(r['R_cert_mc']), '.4f')}, "
              f"draws non-empty {r['share_draws_nonempty']}")
    ipw = [got[k] for k in all_keys if k[1] == "IPWCRC"]
    shares = {mth: tuple(got[(fy, mth, e)]["share_cut_cal"] for fy in names for e in EPS_LEVELS) for mth in METHODS}
    d10, d20 = got[("CMP_D_2023", "IPWCRC", 0.10)], got[("CMP_D_2023", "IPWCRC", 0.20)]
    chk("fixture is not degenerate: IPWCRC rows with a non-empty and with an empty map, positive R_cert_mc, positive realized R, "
        "three methods with different maps, a gated-off field, u+ differing between methods, and a field whose "
        "inverse-probability threshold is interior and differs between the two eps",
        0.0 < float(d10["share_cut_cal"]) < float(d20["share_cut_cal"]) and float(d10["R_cert_mc"]) != float(d20["R_cert_mc"])
        and {r["nonempty"] for r in ipw} == {"0", "1"} and any(float(r["R_cert_mc"]) > 0 for r in ipw)
        and any(float(r["R_realized"]) > 0 for r in got.values()) and len(set(shares.values())) == 3
        and got[("CMP_B_2021", "IPWCRC", 0.20)]["share_draws_nonempty"] == "0.0"
        and got[("CMP_D_2023", "LTTGREG", 0.20)]["u_plus"] != got[("CMP_D_2023", "IPWCRC", 0.20)]["u_plus"])
    chk("refuses to overwrite an existing output without --overwrite (exit 2)",
        main(["--decisions-cmp", str(p["dec"])] + [x for x in base if x != "--overwrite"] + ["--out", str(p["out"])]) == 2)

    # the rule check must be able to fail: un-flag one prescribed calibration cell of the IPWCRC e20 column in field A
    col = dec_head.index("presc_IPWCRC_e20")
    cal_ids = {world["CMP_A_2020"][0][i] for i in world["CMP_A_2020"][11]}
    bad_rows, done = [r[:] for r in dec_rows], False
    for r in bad_rows:
        if not done and r[0] == "CMP_A_2020" and r[1] in cal_ids and r[col] == 1:
            r[col], done = 0, True
    dump(p["bad"], dec_head, bad_rows)
    rc = main(["--decisions-cmp", str(p["bad"])] + base + ["--out", str(p["out2"])])
    _, got2 = read_out(p["out2"])
    flags = {k: r["rule_reproduces_presc"] for k, r in got2.items()}
    key = ("CMP_A_2020", "IPWCRC", 0.20)
    chk("one changed IPWCRC flag sets rule_reproduces_presc = 0 in that row only, and moves its share_cut_cal",
        done and rc == 0 and flags[key] == "0" and sum(1 for v in flags.values() if v == "0") == 1
        and got2[key]["share_cut_cal"] != got[key]["share_cut_cal"])


def selftest():
    print(f"SELFTEST oracle_score_cmp_{VERSION}.py (clean-room scorer; numpy {np.__version__}, pandas {pd.__version__})")
    chk = _Checks()
    _st_a(chk)
    _st_b(chk)
    _st_c(chk, Path(__file__).resolve().parent / "_selftest_io_cmp_a")
    print(f"SELFTEST RESULT: {'PASS' if chk.failed == 0 else 'FAIL'} ({chk.total - chk.failed} of {chk.total} checks ok)")
    return 0 if chk.failed == 0 else 1


def main(argv=None):
    p = argparse.ArgumentParser(description="Clean-room (separate) scorer for the three risk-control alternatives (A1.2).")
    p.add_argument("--selftest", action="store_true")
    p.add_argument("--decisions-cmp")
    p.add_argument("--fields-cmp")
    p.add_argument("--fields")
    p.add_argument("--truth")
    p.add_argument("--manifest")
    p.add_argument("--out")
    p.add_argument("--M", type=int, default=2000)
    p.add_argument("--se-ddof", type=int, choices=(0, 1), default=1)
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--quiet", action="store_true")
    args = p.parse_args(argv)
    if args.selftest:
        return selftest()
    absent = [name for name in ("decisions_cmp", "fields_cmp", "fields", "truth", "manifest", "out") if getattr(args, name) is None]
    if absent:
        p.error("missing argument(s): " + ", ".join("--" + name.replace("_", "-") for name in absent))
    try:
        score(args.decisions_cmp, args.fields_cmp, args.fields, args.truth, args.manifest, args.out, M=args.M,
              se_ddof=args.se_ddof, overwrite=args.overwrite, quiet=args.quiet)
    except ScoreError as err:
        if not args.quiet:
            print("ERROR:", err)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())

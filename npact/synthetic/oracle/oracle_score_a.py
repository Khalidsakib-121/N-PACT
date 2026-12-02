#!/usr/bin/env python
r"""oracle_score_a.py  (VERSION a)

Clean-room (separate) scorer for the N-PACT synthetic validation, file interface v1.

Sources used: protocol/INTERFACE_v1.md (sections 2-6) and protocol/PAPER_DEFINITIONS_excerpt.txt
(Section III-B: rule (3), the realized share R, Theorem 1).  No other scorer and no method source
code was read.  Rule (3) is implemented here from the written definition with plain numpy.

Usage
  python -I oracle_score_a.py --decisions DECISIONS.csv --truth EVALUATOR_ONLY_fixed_potential_outcomes.csv
         --manifest design_manifest.json --fields FIELDS.csv --out ORACLE_SCORES.csv [--M 2000]
         [--se-ddof 1] [--redraw-stream restart] [--overwrite]
  python -I oracle_score_a.py --selftest

Definitions (C = calibration cells of one field; rate index 0..4 = 20.4, 40, 60, 80, 97.3 kg N/ha; 4 = standard)
  fail_i  = 1{ Y_i(d_i) < tau_i } for d_i != 4, from the POTENTIAL yield at the recommended rate (strict <).
  D_d     = { i in C : d_i = d }, d in {0,1,2,3};  O_d = { i in D_d : A_i = d };  k_d = |O_d|;
  u_d     = |D_d| - k_d;  u+ = sum_d u_d.
  Lambda  = the distinct finite margins of ALL calibration cells with d_i != 4 (observed or not), ascending.
            It does not depend on the assignment (the groups D_d are fixed; only O_d changes).
  rule (3): lambda-hat = the smallest lambda in Lambda with
            sum_d (u_d/u+) * ( #{ i in O_d : margin_i >= lambda, fail_i = 1 } + 1 ) / (k_d + 1) <= eps + 1e-12.
  R       = (1/u+) * sum_d #{ i in D_d \ O_d : margin_i >= lambda-hat, fail_i = 1 }.

Edge cases (handled as the specification states them)
  * u+ = 0                      -> lambda-hat = +inf and R = 0.
  * no lambda in Lambda qualifies, or Lambda is empty -> lambda-hat = +inf (nothing prescribed, R = 0).
  * k_d = 0                     -> the group contributes (u_d/u+) * (0 + 1)/(0 + 1) = u_d/u+.
  * empty group (|D_d| = 0)     -> u_d = 0, contributes 0.
  * ties                        -> "margin >= lambda": a cell whose margin equals lambda is prescribed / counted.
  * d_i = 4                     -> in no group, never prescribed, its margin (-inf) is not in Lambda.
  * a calibration cell with d_i != 4 and a non-finite margin violates the interface: the run stops (exit 2).

Readings chosen where the interface is silent (each is listed in the hand-back report)
  * items 2-5 and 7 use the lambda-hat recomputed HERE (not the runner's columns);
  * the standard error uses the sample standard deviation (ddof = 1); --se-ddof 0 gives the other reading;
  * the M re-draws are generated once per field and used for both eps (--redraw-stream restart);
    "continue" instead uses draws 1..M for eps 0.10 and M+1..2M for eps 0.20 on one stream;
  * mean_true_loss and share_true_loss_gt_delta are empty (NaN) when no calibration cell is prescribed;
  * design_cell_id is read as text and ordered by Python string comparison (code points).

Output: one row per field x eps, columns OUT_COLUMNS.  Exit code 0 = scored, 1 = self-test failed, 2 = input error.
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
STD = 4
GROUPS = (0, 1, 2, 3)
EPS_LEVELS = (0.10, 0.20)
EPS_COLUMN = {0.10: "e10", 0.20: "e20"}
TOL = 1e-12
CHUNK_CELLS = 2_000_000
MUTATIONS = (None, "gt_rule", "gt_cut", "dropgroup", "allmembers", "noplus1")
OUT_COLUMNS = [
    "field_year", "scenario", "n", "n_cal", "eps", "lam", "lam_check_equal", "nonempty", "share_cut_cal",
    "n_saved_cal", "R_realized", "u_plus", "R_cert_mc", "R_cert_mc_se", "share_draws_nonempty",
    "mean_true_loss", "share_true_loss_gt_delta", "shortfall_at_std_cal", "oracle_saved_cal", "delta",
]


class ScoreError(Exception):
    """Input that the interface does not allow, or an internal cross-check that failed."""


# --------------------------------------------------------------------------------------------------
# Reference implementations, written directly from rule (3) and item 5
# --------------------------------------------------------------------------------------------------
def rule3_loops(d, margin, fail, assign, eps, plus_one=True):
    """Plain Python loops over every candidate lambda.  Arguments: lists over the calibration cells.

    plus_one=False is the NEGATIVE CONTROL (numerator and denominator without +1; a group with
    k_d = 0 then contributes 0, the paper's convention for the observed failure rate).
    Returns (lambda-hat, R, u+, numerator count of R).
    """
    n = len(d)
    lam_set = sorted({margin[i] for i in range(n) if d[i] != STD and math.isfinite(margin[i])})
    D = {g: [i for i in range(n) if d[i] == g] for g in GROUPS}
    O = {g: [i for i in D[g] if assign[i] == g] for g in GROUPS}
    k = {g: len(O[g]) for g in GROUPS}
    u = {g: len(D[g]) - k[g] for g in GROUPS}
    u_plus = sum(u[g] for g in GROUPS)
    lam = math.inf
    if u_plus > 0:
        for cand in lam_set:
            total = 0.0
            for g in GROUPS:
                c = 0
                for i in O[g]:
                    if margin[i] >= cand and fail[i] == 1:
                        c += 1
                if plus_one:
                    total += (u[g] / u_plus) * (c + 1) / (k[g] + 1)
                else:
                    total += (u[g] / u_plus) * ((c / k[g]) if k[g] > 0 else 0.0)
            if total <= eps + TOL:
                lam = cand
                break
    count = 0
    if u_plus > 0:
        for g in GROUPS:
            for i in D[g]:
                if assign[i] != g and margin[i] >= lam and fail[i] == 1:
                    count += 1
    R = count / u_plus if u_plus > 0 else 0.0
    return lam, R, u_plus, count


def rule3_masks(d, margin, fail, assign, eps):
    """The same definition with boolean masks (still one pass over every candidate lambda).

    Used at run time as a cross-check of the vectorised path on the realized assignment and on the
    first re-draws of every field.  Returns (lambda-hat, R, u+, numerator count of R).
    """
    d = np.asarray(d)
    margin = np.asarray(margin, dtype=np.float64)
    assign = np.asarray(assign)
    failing = np.asarray(fail) == 1
    lam_set = sorted(set(margin[(d != STD) & np.isfinite(margin)].tolist()))
    in_D = {g: d == g for g in GROUPS}
    in_O = {g: in_D[g] & (assign == g) for g in GROUPS}
    k = {g: int(np.count_nonzero(in_O[g])) for g in GROUPS}
    u = {g: int(np.count_nonzero(in_D[g])) - k[g] for g in GROUPS}
    u_plus = sum(u[g] for g in GROUPS)
    lam = math.inf
    if u_plus > 0:
        for cand in lam_set:
            at_or_above = failing & (margin >= cand)
            total = 0.0
            for g in GROUPS:
                c = int(np.count_nonzero(in_O[g] & at_or_above))
                total += (u[g] / u_plus) * (c + 1) / (k[g] + 1)
            if total <= eps + TOL:
                lam = cand
                break
    count = 0
    if u_plus > 0:
        at_or_above = failing & (margin >= lam)
        for g in GROUPS:
            count += int(np.count_nonzero(in_D[g] & ~in_O[g] & at_or_above))
    R = count / u_plus if u_plus > 0 else 0.0
    return lam, R, u_plus, count


# --------------------------------------------------------------------------------------------------
# Vectorised path (many assignments at once)
# --------------------------------------------------------------------------------------------------
class CalStructure:
    """Assignment-free structure of one field's calibration cells.

    For each group the failing members are sorted once by margin (descending); for a batch of
    assignments the count of observed failing members with margin >= lambda_j is then a cumulative
    sum read at a fixed position t[j], for every candidate lambda_j at once.

    _mut plants a deliberate error (self-test only): "gt_rule" (> in rule (3)), "gt_cut" (> in R),
    "dropgroup" (group 3 left out of the sum), "allmembers" (R counts all group members),
    "noplus1" (the +1 terms removed; this is the negative control of the theorem check).
    """

    def __init__(self, d, margin, fail, _mut=None):
        if _mut not in MUTATIONS:
            raise ValueError(f"unknown mutation {_mut!r}")
        self._mut = _mut
        self.d = np.asarray(d, dtype=np.int64)
        self.margin = np.asarray(margin, dtype=np.float64)
        self.fail = np.asarray(fail, dtype=np.int64)
        self.n = int(self.d.size)
        rec = self.d != STD
        if np.any(~np.isfinite(self.margin[rec])):
            raise ScoreError("a calibration cell with d_index != 4 has a non-finite margin")
        self.lam_grid = np.unique(self.margin[rec])          # Lambda: distinct, ascending
        self.members, self.fail_desc, self.t_rule, self.t_cut = {}, {}, {}, {}
        for g in GROUPS:
            mem = np.flatnonzero(self.d == g)
            fl = mem[self.fail[mem] == 1]
            fl = fl[np.argsort(-self.margin[fl], kind="stable")]        # failing members, margin descending
            asc = self.margin[fl][::-1]
            t_ge = fl.size - np.searchsorted(asc, self.lam_grid, side="left")    # failing with margin >= lambda_j
            t_gt = fl.size - np.searchsorted(asc, self.lam_grid, side="right")   # failing with margin >  lambda_j
            self.members[g] = mem
            self.fail_desc[g] = fl
            self.t_rule[g] = t_gt if _mut == "gt_rule" else t_ge
            self.t_cut[g] = t_gt if _mut == "gt_cut" else t_ge

    def evaluate(self, A, eps_list):
        """A: integer array (m, n_cal), one assignment per row.

        Returns ({eps: (lambda-hat[m], R[m], numerator count[m])}, u+[m]).
        """
        A = np.asarray(A)
        if A.ndim != 2 or A.shape[1] != self.n:
            raise ValueError("assignment batch has the wrong shape")
        m = A.shape[0]
        L = int(self.lam_grid.size)
        ks, us, cs = {}, {}, {}
        u_plus = np.zeros(m, dtype=np.int64)
        for g in GROUPS:
            mem = self.members[g]
            k = np.count_nonzero(A[:, mem] == g, axis=1).astype(np.int64)
            ks[g] = k
            us[g] = mem.size - k
            u_plus = u_plus + us[g]
            fl = self.fail_desc[g]
            c = np.zeros((m, fl.size + 1), dtype=np.int64)
            if fl.size:
                c[:, 1:] = np.cumsum(A[:, fl] == g, axis=1, dtype=np.int64)
            cs[g] = c            # cs[g][r, t] = observed members among the t failing members with the largest margins
        pos = u_plus > 0
        safe = np.where(pos, u_plus, 1)
        bound = np.zeros((m, L), dtype=np.float64)
        for g in GROUPS:
            if self._mut == "dropgroup" and g == 3:
                continue
            w = us[g] / safe
            C = cs[g][:, self.t_rule[g]]                                 # (m, L)
            if self._mut == "noplus1":
                kk = ks[g]
                ratio = np.where((kk > 0)[:, None], C / np.maximum(kk, 1)[:, None], 0.0)
                bound = bound + w[:, None] * ratio
            else:
                bound = bound + w[:, None] * (C + 1) / (ks[g] + 1)[:, None]
        rows = np.arange(m)
        out = {}
        for eps in eps_list:
            if L == 0:
                out[eps] = (np.full(m, np.inf), np.zeros(m), np.zeros(m, dtype=np.int64))
                continue
            ok = (bound <= eps + TOL) & pos[:, None]
            has = ok.any(axis=1)
            j = ok.argmax(axis=1)                                        # first (smallest) qualifying lambda
            lam = np.where(has, self.lam_grid[j], np.inf)
            num = np.zeros(m, dtype=np.int64)
            for g in GROUPS:
                t = self.t_cut[g][j]                                     # all failing members with margin >= lambda-hat
                if self._mut == "allmembers":
                    num = num + t
                else:
                    num = num + (t - cs[g][rows, t])                     # ... that were NOT observed at d
            num = np.where(has, num, 0)
            out[eps] = (lam, np.where(has, num / safe, 0.0), num)
        return out, u_plus


def redraw_seed(field_year):
    return int.from_bytes(hashlib.sha256((field_year + ":redraw:v1").encode()).digest()[:8], "big")


def mc_redraw(field_year, a, struct, eps_list, M, stream="restart"):
    """Interface section 6.  a = realized a_index of the calibration cells ordered by design_cell_id.

    Returns ({eps: lambda-hat[M]}, {eps: R[M]}, {eps: the first two assignments used for that eps}).
    """
    a = np.asarray(a, dtype=np.int64)
    n = int(a.size)
    chunk = max(1, min(M, CHUNK_CELLS // max(int(struct.lam_grid.size), n, 1)))
    blocks = [tuple(eps_list)] if stream == "restart" else [(e,) for e in eps_list]
    rng = np.random.default_rng(redraw_seed(field_year))
    lam_out = {e: np.empty(M, dtype=np.float64) for e in eps_list}
    R_out = {e: np.empty(M, dtype=np.float64) for e in eps_list}
    first = {}
    for block in blocks:
        done = 0
        while done < M:
            m = min(chunk, M - done)
            P = np.empty((m, n), dtype=np.int64)
            for r in range(m):
                P[r] = rng.permutation(n)
            A = a[P]
            res, _ = struct.evaluate(A, block)
            for e in block:
                lam_out[e][done:done + m] = res[e][0]
                R_out[e][done:done + m] = res[e][1]
                if done == 0:
                    first[e] = A[:2].copy()
            done += m
    return lam_out, R_out, first


def mc_summary(R, lam, ddof=1):
    M = int(R.size)
    mean = float(np.mean(R))
    se = float(np.std(R, ddof=ddof) / math.sqrt(M)) if M > ddof else float("nan")
    return mean, se, float(np.mean(np.isfinite(lam)))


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


def scenario_map(manifest):
    """field_year -> scenario_label from the manifest's "primary" list ("NA" where not given).

    Accepted item shapes: {"field_year": ..., "scenario_label": ...} or a [field_year, scenario_label] pair;
    a mapping {field_year: label} or {field_year: {"scenario_label": ...}} is accepted as well.
    Returns (map, a short description of the shape that was found: key names only).
    """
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


def score(decisions, truth, manifest, fields, out, M=2000, se_ddof=1, stream="restart", overwrite=False, quiet=False):
    t0 = time.time()

    def say(*parts):
        if not quiet:
            print(*parts)

    out = Path(out)
    if out.exists() and not overwrite:
        raise ScoreError(f"{out} exists; give a new --out name or pass --overwrite")
    if M < 1:
        raise ScoreError("--M must be at least 1")

    dec = pd.read_csv(decisions, dtype=str, keep_default_na=False)
    _need(dec, ["field_year", "design_cell_id", "split", "a_index", "d_index", "tau", "margin",
                "lam_e10", "lam_e20", "presc_e10", "presc_e20"], decisions)
    ycols = [f"Y_potential_rate_{r}_t_ha" for r in range(5)]
    head = pd.read_csv(truth, dtype=str, keep_default_na=False, nrows=0)
    _need(head, ["design_cell_id"] + ycols, truth)
    keys = ["field_year", "design_cell_id"] if "field_year" in head.columns else ["design_cell_id"]
    tr = pd.read_csv(truth, dtype=str, keep_default_na=False, usecols=keys + ycols)
    if dec.duplicated(keys).any():
        raise ScoreError(f"{decisions}: repeated {keys}")
    if tr.duplicated(keys).any():
        raise ScoreError(f"{truth}: repeated {keys}")
    merged = dec.merge(tr, on=keys, how="left", indicator=True, sort=False)
    if len(merged) != len(dec):
        raise ScoreError("join of decisions and truth changed the number of rows")
    lost = merged["_merge"] != "both"
    if lost.any():
        ex = merged.loc[lost, keys].iloc[0].tolist()
        raise ScoreError(f"{int(lost.sum())} decision row(s) have no truth row, e.g. {ex}")

    fld = pd.read_csv(fields, dtype=str, keep_default_na=False)
    _need(fld, ["field_year", "delta"], fields)
    if fld.duplicated(["field_year"]).any():
        raise ScoreError(f"{fields}: repeated field_year")
    fld = fld.set_index("field_year")
    with open(manifest, "r", encoding="utf-8") as fh:
        scen, scen_shape = scenario_map(json.load(fh))

    a_all = _ints(merged["a_index"].tolist(), "a_index", decisions, range(5))
    d_all = _ints(merged["d_index"].tolist(), "d_index", decisions, range(5))
    tau_all = _floats(merged["tau"].tolist(), "tau", decisions)
    mar_all = _floats(merged["margin"].tolist(), "margin", decisions)
    lam_run = {e: _floats(merged["lam_" + EPS_COLUMN[e]].tolist(), "lam_" + EPS_COLUMN[e], decisions) for e in EPS_LEVELS}
    presc_run = {e: _ints(merged["presc_" + EPS_COLUMN[e]].tolist(), "presc_" + EPS_COLUMN[e], decisions, (0, 1))
                 for e in EPS_LEVELS}
    Y_all = np.column_stack([_floats(merged[c].tolist(), c, truth) for c in ycols])
    ids_all = merged["design_cell_id"].tolist()
    split_all = merged["split"].tolist()
    odd = sorted(set(split_all) - {"training", "calibration"})
    if odd:
        raise ScoreError(f"{decisions}: split has values other than training|calibration: {odd[:5]}")
    where = merged.groupby("field_year", sort=False).indices
    rate = np.asarray(RATES)

    rows, n_lam_bad, n_presc_bad, notes = [], 0, 0, []
    if all(s.isdigit() for s in ids_all):
        notes.append("NOTE: every design_cell_id is all digits; calibration cells are ordered as TEXT "
                     "(interface section 6: ascending string order), so '10' comes before '9'")
    for fy in sorted(where):
        idx = np.asarray(where[fy])
        if fy not in fld.index:
            raise ScoreError(f"{fields}: no row for field_year {fy!r}")
        delta = float(_floats([fld.at[fy, "delta"]], "delta", fields)[0])
        if not math.isfinite(delta):
            raise ScoreError(f"{fields}: delta of {fy!r} is not finite")
        cal = sorted((int(i) for i in idx if split_all[i] == "calibration"), key=lambda i: ids_all[i])
        cal = np.asarray(cal, dtype=np.int64)
        n, n_cal = int(idx.size), int(cal.size)
        if n_cal == 0:
            raise ScoreError(f"field {fy!r} has no calibration cell")
        a_c, d_c, tau_c, m_c, Y_c = a_all[cal], d_all[cal], tau_all[cal], mar_all[cal], Y_all[cal]
        rec = d_c != STD
        if np.any(~np.isfinite(m_c[rec])):
            raise ScoreError(f"field {fy!r}: a calibration cell with d_index != 4 has a non-finite margin")
        if np.any(~np.isfinite(tau_c)) or np.any(~np.isfinite(Y_c)):
            raise ScoreError(f"field {fy!r}: non-finite tau or potential yield on a calibration cell")
        if np.any(m_c[~rec] != -np.inf):
            notes.append(f"NOTE {fy}: {int(np.count_nonzero(m_c[~rec] != -np.inf))} calibration cell(s) with d_index = 4 "
                         "have a margin other than -inf (ignored: such cells are never prescribed)")
        pick = np.arange(n_cal)
        y_rec = Y_c[pick, d_c]                       # potential yield at the recommended rate
        y_std = Y_c[:, STD]
        fail_c = np.where(rec, y_rec < tau_c, False).astype(np.int64)

        st = CalStructure(d_c, m_c, fail_c)
        real, up = st.evaluate(a_c[None, :], EPS_LEVELS)
        lam_mc, R_mc, first = mc_redraw(fy, a_c, st, EPS_LEVELS, M, stream)

        shortfall_std = float(np.mean(y_std < tau_c))
        ok_rate = Y_c >= (y_std - delta)[:, None]
        lowest = np.where(ok_rate.any(axis=1), ok_rate.argmax(axis=1), STD)
        oracle_saved = float(np.mean(rate[STD] - rate[lowest]))

        for eps in EPS_LEVELS:
            lam = float(real[eps][0][0])
            R_real = float(real[eps][1][0])
            u_plus = int(up[0])
            ref = rule3_masks(d_c, m_c, fail_c, a_c, eps)
            if not (ref[0] == lam and ref[1] == R_real and ref[2] == u_plus):
                raise ScoreError(f"internal cross-check failed on the realized assignment of {fy!r}, eps {eps}")
            for r in range(first[eps].shape[0]):
                ref = rule3_masks(d_c, m_c, fail_c, first[eps][r], eps)
                if not (ref[0] == lam_mc[eps][r] and ref[1] == R_mc[eps][r]):
                    raise ScoreError(f"internal cross-check failed on re-draw {r + 1} of {fy!r}, eps {eps}")

            run_vals = np.unique(lam_run[eps][idx])
            equal = int(run_vals.size == 1 and float(run_vals[0]) == lam)
            if not equal:
                n_lam_bad += 1
                if run_vals.size != 1:
                    notes.append(f"LAM MISMATCH {fy} eps {eps}: the runner's column is not constant within the field")
                else:
                    gap = abs(float(run_vals[0]) - lam) if math.isfinite(lam) and math.isfinite(float(run_vals[0])) else math.inf
                    notes.append(f"LAM MISMATCH {fy} eps {eps}: |runner - recomputed| = {gap!r}")
            mine = ((d_all[idx] != STD) & (mar_all[idx] >= lam)).astype(np.int64)
            bad = int(np.count_nonzero(mine != presc_run[eps][idx]))
            if bad:
                n_presc_bad += 1
                notes.append(f"PRESC MISMATCH {fy} eps {eps}: {bad} of {n} cells differ from presc_{EPS_COLUMN[eps]}")

            cut = rec & (m_c >= lam)
            n_cut = int(np.count_nonzero(cut))
            loss = (y_std - y_rec)[cut]
            mean_R, se_R, share_ne = mc_summary(R_mc[eps], lam_mc[eps], se_ddof)
            rows.append({
                "field_year": fy,
                "scenario": scen.get(fy, "NA"),
                "n": n,
                "n_cal": n_cal,
                "eps": eps,
                "lam": lam,
                "lam_check_equal": equal,
                "nonempty": int(n_cut > 0),
                "share_cut_cal": n_cut / n_cal,
                "n_saved_cal": float(np.mean(np.where(cut, rate[STD] - rate[d_c], 0.0))),
                "R_realized": R_real,
                "u_plus": u_plus,
                "R_cert_mc": mean_R,
                "R_cert_mc_se": se_R,
                "share_draws_nonempty": share_ne,
                "mean_true_loss": float(np.mean(loss)) if n_cut else float("nan"),
                "share_true_loss_gt_delta": float(np.mean(loss > delta)) if n_cut else float("nan"),
                "shortfall_at_std_cal": shortfall_std,
                "oracle_saved_cal": oracle_saved,
                "delta": delta,
            })

        for col, mine_val in (("n", n), ("n_cal", n_cal), ("n_recommended_cal", int(np.count_nonzero(rec)))):
            if col in fld.columns:
                try:
                    same = float(fld.at[fy, col]) == mine_val
                except ValueError:
                    same = False
                if not same:
                    notes.append(f"FIELDS MISMATCH {fy}: {col} in the fields file differs from the decisions file")

    frame = pd.DataFrame(rows, columns=OUT_COLUMNS)
    frame.to_csv(out, index=False, lineterminator="\n")
    for line in notes:
        say(line)
    say(f"oracle_score_{VERSION}: {len(where)} fields, {len(rows)} rows, M = {M}, se ddof = {se_ddof}, "
        f"re-draw stream = {stream}")
    say(f"lambda check: {len(rows) - n_lam_bad} of {len(rows)} rows equal the runner's value; "
        f"prescription columns: {len(rows) - n_presc_bad} of {len(rows)} rows agree")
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


def _random_fixture(rng):
    n = int(rng.integers(12, 41))
    groups = rng.choice(4, size=3, replace=False)
    d = rng.choice(groups, size=n)
    d = np.where(rng.random(n) < float(rng.choice([0.0, 0.15, 0.4])), STD, d)
    style = int(rng.integers(0, 3))
    if style == 0:
        margin = np.round(rng.normal(0.0, 1.0, n), 1)          # some ties
    elif style == 1:
        margin = rng.integers(-2, 3, n) * 0.5                   # heavy ties
    else:
        margin = rng.normal(0.0, 1.0, n)                        # distinct
    margin = np.where(d == STD, -np.inf, margin)
    fail = (rng.random(n) < float(rng.choice([0.0, 0.05, 0.2, 0.6, 1.0]))).astype(np.int64)
    a = np.where(rng.random(n) < float(rng.choice([0.2, 0.7, 0.9, 0.97, 1.0])), d, rng.integers(0, 5, n))
    return d.astype(np.int64), margin.astype(np.float64), fail, a.astype(np.int64)


def _shake(a, rng):
    """Another assignment with the same rate counts: a full permutation, or a few random swaps."""
    b = a.copy()
    if rng.random() < 0.5:
        return b[rng.permutation(b.size)]
    for _ in range(int(rng.integers(1, 7))):
        i, j = (int(v) for v in rng.integers(0, b.size, 2))
        b[i], b[j] = b[j], b[i]
    return b


def _st_a(chk):
    print("(a) brute force: vectorised lambda-hat and R against plain loops over every candidate lambda")
    rng = np.random.default_rng(20261122)
    n_fix, n_perm = 400, 5
    muts = ("gt_rule", "gt_cut", "dropgroup", "allmembers", "noplus1")
    stat = {"cmp": 0, "finite": 0, "inf": 0, "uplus0": 0, "k0": 0, "tie": 0, "bad": 0, "bad_masks": 0, "bad_noplus1": 0}
    hits = {m: 0 for m in muts}
    for _ in range(n_fix):
        d, margin, fail, a = _random_fixture(rng)
        A = np.stack([a] + [_shake(a, rng) for _ in range(n_perm)])
        fast, up = CalStructure(d, margin, fail).evaluate(A, EPS_LEVELS)
        mut = {m: CalStructure(d, margin, fail, _mut=m).evaluate(A, EPS_LEVELS)[0] for m in muts}
        dl, ml, fl = d.tolist(), margin.tolist(), fail.tolist()
        for r in range(A.shape[0]):
            al = A[r].tolist()
            k0 = any(np.any(d == g) and not np.any((d == g) & (A[r] == g)) for g in GROUPS)
            for eps in EPS_LEVELS:
                lam, R, u_plus, cnt = rule3_loops(dl, ml, fl, al, eps)
                stat["cmp"] += 1
                stat["finite" if math.isfinite(lam) else "inf"] += 1
                stat["uplus0"] += int(u_plus == 0)
                stat["k0"] += int(k0 and u_plus > 0)
                stat["tie"] += int(math.isfinite(lam) and np.count_nonzero((d != STD) & (margin == lam)) >= 2)
                got = (float(fast[eps][0][r]), float(fast[eps][1][r]), int(up[r]), int(fast[eps][2][r]))
                stat["bad"] += int(got != (lam, R, u_plus, cnt))
                stat["bad_masks"] += int(rule3_masks(d, margin, fail, A[r], eps) != (lam, R, u_plus, cnt))
                lam0, R0, _, _ = rule3_loops(dl, ml, fl, al, eps, plus_one=False)
                stat["bad_noplus1"] += int((float(mut["noplus1"][eps][0][r]), float(mut["noplus1"][eps][1][r])) != (lam0, R0))
                for m in muts:
                    hits[m] += int((float(mut[m][eps][0][r]), float(mut[m][eps][1][r])) != (lam, R))
    print(f"  fixtures {n_fix}, assignments per fixture {n_perm + 1}, eps levels 2 -> comparisons {stat['cmp']}: "
          f"finite lambda-hat {stat['finite']}, +inf {stat['inf']}, u+ = 0 {stat['uplus0']}, "
          f"a non-empty group with k_d = 0 {stat['k0']}, lambda-hat on a tied margin {stat['tie']}")
    chk("vectorised path equals the plain loops (lambda-hat, R, u+, count) in every comparison", stat["bad"] == 0,
        f"mismatches {stat['bad']}")
    chk("mask version (run-time cross-check) equals the plain loops in every comparison", stat["bad_masks"] == 0,
        f"mismatches {stat['bad_masks']}")
    chk("no-plus-one variant of the vectorised path equals its plain-loop definition", stat["bad_noplus1"] == 0,
        f"mismatches {stat['bad_noplus1']}")
    chk("both branches exercised (finite and +inf, u+ = 0, k_d = 0, ties)",
        min(stat["finite"], stat["inf"], stat["uplus0"], stat["k0"], stat["tie"]) >= 50)
    for m in muts:
        chk(f"random fixtures discriminate: planted error {m!r} changes the result somewhere", hits[m] > 0,
            f"{hits[m]} of {stat['cmp']} comparisons differ")

    # paper's worked example: 100 eligible cells, five cut, all five short -> joint share 5/100
    d = [0] * 109
    a = [0] * 9 + [1] * 100
    margin = [2.0] * 4 + [-1.0] * 5 + [2.0] * 5 + [-1.0] * 95
    fail = [0] * 4 + [1] * 5 + [1] * 5 + [0] * 95
    lam, R, u_plus, cnt = rule3_loops(d, margin, fail, a, 0.20)
    f_out, f_up = CalStructure(d, margin, fail).evaluate(np.asarray([a]), (0.20,))
    cut_eligible = sum(1 for i in range(109) if a[i] != 0 and margin[i] >= lam)
    chk("paper example: five of one hundred eligible cells cut, all five short -> R = 5/100 <= 0.20",
        lam == 2.0 and u_plus == 100 and cut_eligible == 5 and cnt == 5 and R == 5 / 100 and R <= 0.20
        and float(f_out[0.20][1][0]) == 5 / 100 and float(f_out[0.20][0][0]) == 2.0 and int(f_up[0]) == 100,
        f"lambda-hat {lam}, u+ {u_plus}, eligible cut {cut_eligible}, short {cnt}, R {R}")

    # u+ = 0: every recommended cell was observed at its recommended rate
    d = [0, 0, 1, 1, 4, 4]
    lam, R, u_plus, _ = rule3_loops(d, [0.5, 0.1, 0.3, 0.2, -math.inf, -math.inf], [0, 0, 0, 0, 0, 0], d, 0.20)
    f_out, f_up = CalStructure(d, [0.5, 0.1, 0.3, 0.2, -math.inf, -math.inf], [0] * 6).evaluate(np.asarray([d]), (0.20,))
    chk("u+ = 0 -> lambda-hat = +inf and R = 0", lam == math.inf and R == 0.0 and u_plus == 0
        and float(f_out[0.20][0][0]) == math.inf and float(f_out[0.20][1][0]) == 0.0 and int(f_up[0]) == 0)

    # k_d = 0 convention: group 1 (one cell, not observed) contributes (1/10) * (0+1)/(0+1) = 0.1;
    # group 0 (k = 19, u = 9, no failure) contributes (9/10) * 1/20 = 0.045 -> 0.145: passes 0.20, not 0.10.
    d = [0] * 28 + [1]
    a = [0] * 19 + [2] * 9 + [2]
    margin = [1.0] * 29
    fail = [0] * 29
    l20 = rule3_loops(d, margin, fail, a, 0.20)[0]
    l10 = rule3_loops(d, margin, fail, a, 0.10)[0]
    f_out, _ = CalStructure(d, margin, fail).evaluate(np.asarray([a]), EPS_LEVELS)
    chk("k_d = 0 group contributes u_d/u+ (bound 0.145: finite at eps 0.20, +inf at eps 0.10)",
        l20 == 1.0 and l10 == math.inf and float(f_out[0.20][0][0]) == 1.0 and float(f_out[0.10][0][0]) == math.inf)
    return None


def _st_b(chk):
    eps, M = 0.20, 50000
    print(f"(b) theorem check with a negative control in the same run (eps = {eps}, {M} uniform re-draws per population)")
    rng = np.random.default_rng(31)
    d2 = np.array([0] * 14 + [1] * 14 + [4] * 2)
    m2 = np.round(rng.normal(0.0, 1.0, 30), 1)
    m2[d2 == STD] = -np.inf
    f2 = (rng.random(30) < 0.8).astype(np.int64)
    d1 = np.zeros(30, dtype=np.int64)
    m1 = rng.permutation(30) * 0.1
    f1 = np.ones(30, dtype=np.int64)
    pops = [
        ("P1", "two groups of 14 (+2 deferred), rate counts 10/10/4/3/3, 80% short, tied margins",
         d2, m2, f2, np.repeat(np.arange(5), [10, 10, 4, 3, 3]), None, None, True),
        ("P2", "two groups of 14 (+2 deferred), equal rate counts 6x5, 80% short, tied margins",
         d2, m2, f2, np.repeat(np.arange(5), 6), None, None, True),
        ("P3", "one group of 30, rate counts 4/8/6/6/6 (k = 4 always), all short, distinct margins",
         d1, m1, f1, np.repeat(np.arange(5), [4, 8, 6, 6, 6]), 1 / 5, 1 / 5, False),
        ("P4", "one group of 30, equal rate counts 6x5 (k = 6 always), all short, distinct margins",
         d1, m1, f1, np.repeat(np.arange(5), 6), 1 / 7, 2 / 7, True),
    ]
    n_breach = 0
    for key, text, d, margin, fail, a, exact3, exact0, must_breach in pops:
        print(f"  {key}: {text}; short among recommended cells {int(fail[d != STD].sum())}/{int((d != STD).sum())}")
        name = "SELFTEST:" + key
        res = {}
        for label, mutation in (("rule (3)", None), ("no +1 (negative control)", "noplus1")):
            st = CalStructure(d, margin, fail, _mut=mutation)
            lam, R, _ = mc_redraw(name, a, st, (eps,), M)
            mean, se, share = mc_summary(R[eps], lam[eps], 1)
            z = (mean - eps) / se if se > 0 else (math.inf if mean > eps else -math.inf)
            res[label] = (mean, se, z, share, lam[eps], R[eps])
            print(f"      {label:26s} E[R] estimate {mean:.5f}  (se {se:.5f}; (est - eps)/se = {z:+.1f}; "
                  f"share of draws with a non-empty map {share:.3f})")
        # the draws and both rules, re-done literally for the first 200 draws
        rg = np.random.default_rng(int.from_bytes(hashlib.sha256((name + ":redraw:v1").encode()).digest()[:8], "big"))
        dl, ml, fl = d.tolist(), margin.tolist(), fail.tolist()
        same = True
        for r in range(200):
            am = a[rg.permutation(30)].tolist()
            x3 = rule3_loops(dl, ml, fl, am, eps)
            x0 = rule3_loops(dl, ml, fl, am, eps, plus_one=False)
            same &= (x3[0], x3[1]) == (res["rule (3)"][4][r], res["rule (3)"][5][r])
            same &= (x0[0], x0[1]) == (res["no +1 (negative control)"][4][r], res["no +1 (negative control)"][5][r])
        chk(f"{key}: first 200 re-draws (seed formula, rng.permutation) and both rules equal the plain loops", same)
        mean, se, z, share = res["rule (3)"][:4]
        chk(f"{key}: rule (3) estimate <= eps within Monte Carlo error (est <= eps + 3 se)", mean <= eps + 3 * se,
            f"{mean:.5f} vs {eps}")
        if exact3 is not None:
            chk(f"{key}: rule (3) estimate matches the closed form {exact3:.5f} within 4 se (two-sided)",
                abs(mean - exact3) <= 4 * se, f"difference {mean - exact3:+.5f}")
        mean0, se0, z0, _ = res["no +1 (negative control)"][:4]
        if exact0 is not None:
            chk(f"{key}: no-+1 estimate matches the closed form {exact0:.5f} within 4 se (two-sided)",
                abs(mean0 - exact0) <= 4 * se0, f"difference {mean0 - exact0:+.5f}")
        if must_breach:
            hit = chk(f"{key}: NEGATIVE CONTROL breaches eps clearly ((est - eps)/se >= 5)", z0 >= 5,
                      f"{mean0:.5f} vs {eps}, z = {z0:+.1f}")
            n_breach += int(hit)
        else:
            print(f"      (no breach is expected on {key}: with k = 4 the two rules select the same threshold)")
    chk("the same check that passes rule (3) fails the negative control (at least one clear breach)", n_breach >= 1,
        f"{n_breach} population(s) breached")

    print("  exact enumeration of every assignment (plain loops, exact fractions):")
    rng = np.random.default_rng(57)
    m9 = (rng.permutation(9) * 0.25).tolist()
    d14 = [0] * 7 + [1] * 7
    m14 = np.round(rng.normal(0.0, 1.0, 14), 1).tolist()
    f14 = (rng.random(14) < 0.85).astype(int).tolist()
    cases = [
        ("E1", "9 cells, one group, all short, rate 0 x4 / rate 4 x5", [0] * 9, m9, [1] * 9, (0, 4), 4,
         Fraction(1, 5), Fraction(1, 5)),
        ("E2", "9 cells, one group, all short, rate 0 x5 / rate 4 x4", [0] * 9, m9, [1] * 9, (0, 4), 5,
         Fraction(1, 6), Fraction(1, 3)),
        ("E3", f"14 cells, two groups of 7, {sum(f14)} short, tied margins, rate 0 x7 / rate 1 x7", d14, m14, f14, (0, 1), 7,
         None, None),
    ]
    for key, text, d, margin, fail, (r_in, r_out), n_in, want3, want0 in cases:
        n = len(d)
        tot3, tot0, count = Fraction(0), Fraction(0), 0
        batch = []
        for comb in itertools.combinations(range(n), n_in):
            am = [r_out] * n
            for i in comb:
                am[i] = r_in
            batch.append(am)
            x3 = rule3_loops(d, margin, fail, am, eps)
            x0 = rule3_loops(d, margin, fail, am, eps, plus_one=False)
            tot3 += Fraction(x3[3], x3[2]) if x3[2] > 0 else 0
            tot0 += Fraction(x0[3], x0[2]) if x0[2] > 0 else 0
            count += 1
        e3, e0 = tot3 / count, tot0 / count
        fo, fu = CalStructure(d, margin, fail).evaluate(np.asarray(batch), (eps,))
        fast3 = sum((Fraction(int(c), int(u)) for c, u in zip(fo[eps][2], fu) if u > 0), Fraction(0)) / count
        print(f"      {key}: {text}; {count} assignments: rule (3) E[R] = {e3} = {float(e3):.5f}; "
              f"no +1 E[R] = {e0} = {float(e0):.5f}")
        chk(f"{key}: exact E[R] under rule (3) <= 1/5, and the vectorised path gives the same fraction",
            e3 <= Fraction(1, 5) and fast3 == e3)
        if want3 is not None:
            chk(f"{key}: exact values equal the closed forms {want3} (rule (3)) and {want0} (no +1)",
                e3 == want3 and e0 == want0)
        if key != "E1":
            chk(f"{key}: NEGATIVE CONTROL breaches exactly (E[R] without +1 > 1/5)", e0 > Fraction(1, 5))

    # The two one-group Monte Carlo populations again, now exactly.  R depends only on which cells receive
    # rate 0, and under the uniform design that set is a uniform k-subset: every k-subset is enumerated once.
    for key, text, k_obs, want3, want0 in (("E4", "population P3 (30 cells, k = 4)", 4, Fraction(1, 5), Fraction(1, 5)),
                                           ("E5", "population P4 (30 cells, k = 6)", 6, Fraction(1, 7), Fraction(2, 7))):
        combos = np.array(list(itertools.combinations(range(30), k_obs)), dtype=np.int64)
        exact = {}
        for mutation in (None, "noplus1"):
            st = CalStructure(d1, m1, f1, _mut=mutation)
            total = 0
            for s in range(0, combos.shape[0], 100000):
                part = combos[s:s + 100000]
                A = np.full((part.shape[0], 30), STD, dtype=np.int64)
                np.put_along_axis(A, part, 0, axis=1)
                o, up = st.evaluate(A, (eps,))
                if not np.all(up == 30 - k_obs):
                    raise AssertionError("u+ is not constant in a one-group enumeration")
                total += int(o[eps][2].sum())
            exact[mutation] = Fraction(total, (30 - k_obs) * combos.shape[0])
        print(f"      {key}: {text}; {combos.shape[0]} subsets (vectorised path): rule (3) E[R] = {exact[None]}; "
              f"no +1 E[R] = {exact['noplus1']}")
        chk(f"{key}: exact E[R] equals the closed forms {want3} (rule (3)) and {want0} (no +1)",
            exact[None] == want3 and exact["noplus1"] == want0)
    return None


def _st_c(chk):
    print("(c) planted errors on fixtures built to expose them (eps = 0.20)")
    eps = 0.20

    def run(d, margin, fail, a, mutation=None):
        o, _ = CalStructure(d, margin, fail, _mut=mutation).evaluate(np.asarray([a]), (eps,))
        return float(o[eps][0][0]), float(o[eps][1][0])

    # c1: ties.  Observed: two short cells at margin 1.0, seven sound cells at 0.0 (k = 9).
    #     Not observed: one short cell at 2.0, three short at 1.0, two short at 0.0 (u = 6).
    #     Correct: 0.0 -> 3/10, 1.0 -> 3/10, 2.0 -> 1/10: lambda-hat = 2.0 (a margin held by an unobserved cell only), R = 1/6.
    d = [0] * 15
    a = [0] * 9 + [1] * 6
    margin = [1.0, 1.0] + [0.0] * 7 + [2.0] + [1.0] * 3 + [0.0] * 2
    fail = [1, 1] + [0] * 7 + [1] * 6
    good, ref = run(d, margin, fail, a), rule3_loops(d, margin, fail, a, eps)[:2]
    chk("c1 correct result is lambda-hat 2.0, R 1/6 (loops and vectorised path)", good == (2.0, 1 / 6) and ref == good,
        f"{good}")
    bad = run(d, margin, fail, a, "gt_rule")
    chk("c1 planted '>' in rule (3) changes the output", bad != good, f"planted {bad} vs correct {good}")
    bad = run(d, margin, fail, a, "gt_cut")
    chk("c1 planted '>' in the count of R changes the output", bad != good, f"planted {bad} vs correct {good}")
    obs_only = sorted({margin[i] for i in range(15) if a[i] == 0})
    chk("c1 lambda-hat is not a margin of any observed cell (Lambda must use all recommended calibration cells)",
        good[0] not in obs_only, f"observed-cell margins {obs_only}")

    # c2: group weight.  Group 0: k = 9 sound observed cells, u = 2 short.  Group 3: three short cells, none observed.
    #     Correct bound = (2/5)(1/10) + (3/5)(1/1) = 0.64 at every lambda -> +inf, R = 0.
    d = [0] * 11 + [3] * 3
    a = [0] * 9 + [1] * 2 + [1] * 3
    margin = [1.0] * 11 + [1.5] * 3
    fail = [0] * 9 + [1] * 2 + [1] * 3
    good, ref = run(d, margin, fail, a), rule3_loops(d, margin, fail, a, eps)[:2]
    chk("c2 correct result is lambda-hat +inf, R 0 (loops and vectorised path)", good == (math.inf, 0.0) and ref == good,
        f"{good}")
    bad = run(d, margin, fail, a, "dropgroup")
    chk("c2 planted 'one group's weight dropped' changes the output", bad != good, f"planted {bad} vs correct {good}")

    # c3: R over unobserved members only.  k = 19 with one short observed cell; u = 4 with one short cell.
    #     Bound at 1.0 = (1+1)/20 = 0.1 -> lambda-hat = 1.0; R = 1/4 (all members would give 2/4).
    d = [0] * 23
    a = [0] * 19 + [1] * 4
    margin = [1.0] * 23
    fail = [1] + [0] * 18 + [1] + [0] * 3
    good, ref = run(d, margin, fail, a), rule3_loops(d, margin, fail, a, eps)[:2]
    chk("c3 correct result is lambda-hat 1.0, R 1/4 (loops and vectorised path)", good == (1.0, 0.25) and ref == good,
        f"{good}")
    bad = run(d, margin, fail, a, "allmembers")
    chk("c3 planted 'all group members in R' changes the output", bad != good, f"planted {bad} vs correct {good}")
    return None


def _txt(x):
    return repr(float(x))


def _st_d(chk, work):
    print("(d) file path: synthetic interface-v1 files -> command line -> ORACLE_SCORES.csv, against plain loops")
    work.mkdir(exist_ok=True)
    rng = np.random.default_rng(424242)
    M = 64
    #        field_year   cells  P(a = d)  label     tau shift  delta
    spec = [("FLD_A_2020", 64, 0.96, "S_alpha", -0.35, 0.20),
            ("FLD_B_2021", 40, 1.00, "S_beta", -0.35, 0.25),
            ("FLD_C_2022", 50, 0.55, None, -0.35, 0.30),
            ("FLD_D_2023", 400, 0.90, "S_alpha", -0.30, 0.90)]
    names = [s[0] for s in spec]
    dec_rows, truth_rows, field_rows, world = [], [], [], {}

    def cal_lists(fy, numeric=False):
        ids, split, d, a, tau, margin, Y = world[fy][:7]
        key = (lambda i: int(ids[i][1:])) if numeric else (lambda i: ids[i])
        cal = sorted([i for i in range(len(ids)) if split[i] == "calibration"], key=key)
        dl = [int(d[i]) for i in cal]
        ml = [float(margin[i]) for i in cal]
        al = [int(a[i]) for i in cal]
        tl = [float(tau[i]) for i in cal]
        Yl = [[float(v) for v in Y[i]] for i in cal]
        fl = [1 if (dl[j] != STD and Yl[j][dl[j]] < tl[j]) else 0 for j in range(len(cal))]
        return dl, ml, al, tl, Yl, fl

    for fy, n, p_match, label, shift, delta in spec:
        ids = [f"c{j}" for j in range(1, n + 1)]                 # text order differs from numeric order
        split = [("training", "calibration")[int(v) % 2] for v in rng.permutation(n)]
        d = rng.choice([0, 1, 4], size=n, p=[0.70, 0.15, 0.15])
        a = np.where(rng.random(n) < p_match, d, rng.integers(0, 5, n))
        Y = 3.0 + 0.25 * np.arange(5)[None, :] + rng.normal(0.0, 0.3, (n, 5))
        tau = Y[np.arange(n), d] + rng.normal(shift, 0.3, n)
        margin = np.where(d == STD, -np.inf, np.round(rng.normal(0.2, 0.5, n), 2))
        world[fy] = (ids, split, d, a, tau, margin, Y, delta, n, label)
        dl, ml, al, tl, Yl, fl = cal_lists(fy)
        lam = {e: rule3_loops(dl, ml, fl, al, e)[0] for e in EPS_LEVELS}
        for i in range(n):
            presc = [int(d[i] != STD and margin[i] >= lam[e]) for e in EPS_LEVELS]
            dec_rows.append([fy, ids[i], split[i], int(a[i]), int(d[i]), _txt(tau[i]),
                             "-inf" if d[i] == STD else _txt(margin[i]), _txt(lam[0.10]), _txt(lam[0.20])] + presc)
            truth_rows.append([fy, ids[i]] + [_txt(v) for v in Y[i]] + [_txt(rng.normal())])
        field_rows.append([fy, n, n - len(dl), len(dl), _txt(delta), "selftest", 16, _txt(lam[0.10]), _txt(lam[0.20]),
                           sum(1 for v in dl if v != STD)])
    for j in range(5):                                           # a field that is in the truth table only
        truth_rows.append(["FLD_X_1999", f"c{j}"] + [_txt(3.0 + j)] * 5 + ["0.0"])
    for rows in (dec_rows, truth_rows):
        order = rng.permutation(len(rows))
        rows[:] = [rows[i] for i in order]
    p_dec, p_tru, p_fld = work / "DECISIONS.csv", work / "EVALUATOR_ONLY_fixed_potential_outcomes.csv", work / "FIELDS.csv"
    p_man, p_out = work / "design_manifest.json", work / "ORACLE_SCORES.csv"
    dec_head = ["field_year", "design_cell_id", "split", "a_index", "d_index", "tau", "margin", "lam_e10", "lam_e20",
                "presc_e10", "presc_e20"]

    def dump(path, head, rows):
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, lineterminator="\n")
            w.writerow(head)
            w.writerows(rows)

    dump(p_dec, dec_head, dec_rows)
    dump(p_tru, ["field_year", "design_cell_id"] + [f"Y_potential_rate_{r}_t_ha" for r in range(5)] + ["latent_z"], truth_rows)
    dump(p_fld, ["field_year", "n", "n_train", "n_cal", "delta", "backend", "n_orders", "lam_e10", "lam_e20",
                 "n_recommended_cal"], field_rows)
    p_man.write_text(json.dumps({"primary": [{"field_year": s[0], "scenario_label": s[3]} for s in spec
                                             if s[3] is not None], "other": {"note": "selftest"}}), encoding="utf-8")

    def expected(fy, eps, skip=0, numeric=False):
        dl, ml, al, tl, Yl, fl = cal_lists(fy, numeric)
        delta, n, label = world[fy][7:]
        nc = len(dl)
        lam, R, u_plus, _ = rule3_loops(dl, ml, fl, al, eps)
        cut = [dl[j] != STD and ml[j] >= lam for j in range(nc)]
        losses = [Yl[j][4] - Yl[j][dl[j]] for j in range(nc) if cut[j]]
        rg = np.random.default_rng(int.from_bytes(hashlib.sha256((fy + ":redraw:v1").encode()).digest()[:8], "big"))
        Rs, finite = [], []
        for m in range(skip + M):
            perm = rg.permutation(nc)
            if m < skip:
                continue
            x = rule3_loops(dl, ml, fl, [al[p] for p in perm], eps)
            Rs.append(x[1])
            finite.append(math.isfinite(x[0]))
        mean = sum(Rs) / M
        sd = math.sqrt(sum((r - mean) ** 2 for r in Rs) / (M - 1))
        return {
            "scenario": "NA" if label is None else label, "n": n, "n_cal": nc, "eps": eps, "lam": lam, "lam_check_equal": 1,
            "nonempty": int(any(cut)), "share_cut_cal": sum(cut) / nc,
            "n_saved_cal": sum((97.3 - RATES[dl[j]]) if cut[j] else 0.0 for j in range(nc)) / nc,
            "R_realized": R, "u_plus": u_plus, "R_cert_mc": mean, "R_cert_mc_se": sd / math.sqrt(M),
            "share_draws_nonempty": sum(finite) / M,
            "mean_true_loss": sum(losses) / len(losses) if losses else math.nan,
            "share_true_loss_gt_delta": sum(1 for v in losses if v > delta) / len(losses) if losses else math.nan,
            "shortfall_at_std_cal": sum(1 for j in range(nc) if Yl[j][4] < tl[j]) / nc,
            "oracle_saved_cal": sum(97.3 - RATES[min(r for r in range(5) if Yl[j][r] >= Yl[j][4] - delta)]
                                    for j in range(nc)) / nc,
            "delta": delta,
        }

    def close(x, y):
        if isinstance(y, str):
            return x == y
        x = float(x) if x != "" else math.nan
        if math.isnan(y) or math.isnan(x):
            return math.isnan(y) and math.isnan(x)
        return x == y if math.isinf(y) or math.isinf(x) else abs(x - y) <= 1e-12

    def read_out(path):
        with open(path, newline="", encoding="utf-8") as fh:
            rd = csv.DictReader(fh)
            return rd.fieldnames, {(r["field_year"], float(r["eps"])): r for r in rd}

    base = ["--decisions", str(p_dec), "--truth", str(p_tru), "--manifest", str(p_man), "--fields", str(p_fld),
            "--M", str(M), "--overwrite", "--quiet"]
    rc = main(base + ["--out", str(p_out)])
    head, got = read_out(p_out)
    chk("command line returns 0 and writes exactly the specified columns, one row per field x eps",
        rc == 0 and head == OUT_COLUMNS and sorted(got) == sorted((fy, e) for fy in names for e in EPS_LEVELS))
    worst = []
    for (fy, eps), row in sorted(got.items()):
        want = expected(fy, eps)
        worst += [f"{fy}/{eps}/{k}: got {row[k]!r}, want {v!r}" for k, v in want.items() if not close(row[k], v)]
    chk("every output value equals the plain-loop computation (text ids order, seed formula, truth-side items)", not worst,
        "; ".join(worst[:4]))
    lams = [float(r["lam"]) for r in got.values()]
    for key in sorted(got):
        r = got[key]
        print(f"      {key[0]} eps {key[1]}: lambda-hat {r['lam']}, prescribed calibration cells "
              f"{round(float(r['share_cut_cal']) * int(r['n_cal']))} of {r['n_cal']}, u+ {r['u_plus']}, "
              f"share with true loss > delta {r['share_true_loss_gt_delta'] or 'empty'}, "
              f"share of draws non-empty {r['share_draws_nonempty']}")
    rich = [r for r in got.values() if r["share_true_loss_gt_delta"] != ""
            and float(r["share_cut_cal"]) * int(r["n_cal"]) >= 20 and 0.0 < float(r["share_true_loss_gt_delta"]) < 1.0]
    chk("fixture is not degenerate: finite and +inf thresholds, non-empty and empty maps, scenario 'NA' present, "
        "a row with >= 20 prescribed cells and a mixed loss share, two distinct finite thresholds in one field",
        any(math.isfinite(v) for v in lams) and any(math.isinf(v) for v in lams)
        and {r["nonempty"] for r in got.values()} == {"0", "1"} and got[("FLD_C_2022", 0.10)]["scenario"] == "NA"
        and len(rich) >= 1 and math.isfinite(float(got[("FLD_D_2023", 0.10)]["lam"]))
        and got[("FLD_D_2023", 0.10)]["lam"] != got[("FLD_D_2023", 0.20)]["lam"])
    chk("the comparison discriminates the cell order: numeric order of the ids gives a different R_cert_mc",
        any(expected(fy, e, numeric=True)["R_cert_mc"] != expected(fy, e)["R_cert_mc"]
            for fy in ("FLD_A_2020", "FLD_D_2023") for e in EPS_LEVELS))
    chk("refuses to overwrite an existing output without --overwrite (exit 2)",
        main([x for x in base if x != "--overwrite"] + ["--out", str(p_out)]) == 2)

    # the lambda check must be able to fail: change the runner's lam_e20 in one field
    bad_rows = [r[:] for r in dec_rows]
    for r in bad_rows:
        if r[0] == "FLD_A_2020":
            r[8] = "123.25"
    p_bad, p_out2 = work / "DECISIONS_tampered.csv", work / "ORACLE_SCORES_tampered.csv"
    dump(p_bad, dec_head, bad_rows)
    rc = main(["--decisions", str(p_bad)] + base[2:] + ["--out", str(p_out2)])
    _, got2 = read_out(p_out2)
    flags = {k: r["lam_check_equal"] for k, r in got2.items()}
    chk("a changed lam_e20 in one field sets lam_check_equal = 0 there and nowhere else",
        rc == 0 and flags[("FLD_A_2020", 0.20)] == "0" and sum(1 for v in flags.values() if v == "0") == 1)

    # option readings: --redraw-stream continue (eps 0.20 uses draws M+1..2M) and --se-ddof 0
    p_out3 = work / "ORACLE_SCORES_continue.csv"
    rc = main(base + ["--out", str(p_out3), "--redraw-stream", "continue", "--se-ddof", "0"])
    _, got3 = read_out(p_out3)
    okc = rc == 0
    for fy in names:
        w10, w20 = expected(fy, 0.10), expected(fy, 0.20, skip=M)
        okc &= close(got3[(fy, 0.10)]["R_cert_mc"], w10["R_cert_mc"]) and close(got3[(fy, 0.20)]["R_cert_mc"], w20["R_cert_mc"])
        okc &= close(got3[(fy, 0.20)]["share_draws_nonempty"], w20["share_draws_nonempty"])
        okc &= abs(float(got3[(fy, 0.10)]["R_cert_mc_se"]) - w10["R_cert_mc_se"] * math.sqrt((M - 1) / M)) <= 1e-12
    chk("--redraw-stream continue and --se-ddof 0 behave as documented", okc)
    return None


def _st_e(chk):
    print("(e) timing on one synthetic field (n_cal = 1500, M = 2000, both eps)")
    rng = np.random.default_rng(5)
    n = 1500
    d = rng.choice(5, size=n, p=[0.2, 0.25, 0.2, 0.15, 0.2])
    margin = np.where(d == STD, -np.inf, rng.normal(0.0, 1.0, n))
    fail = (rng.random(n) < 0.05).astype(np.int64)
    a = rng.permutation(np.repeat(np.arange(5), n // 5))
    t0 = time.time()
    st = CalStructure(d, margin, fail)
    lam, R, _ = mc_redraw("SELFTEST:TIMING", a, st, EPS_LEVELS, 2000)
    sec = time.time() - t0
    print(f"  {sec:.1f} s for one field (candidate thresholds {st.lam_grid.size}); x48 fields = about {48 * sec / 60:.1f} min; "
          f"share of draws with a non-empty map: {np.mean(np.isfinite(lam[0.10])):.3f} / {np.mean(np.isfinite(lam[0.20])):.3f}")
    chk("one field of this size takes under 60 s", sec < 60.0)
    # the draws are processed in chunks here: re-do, literally, the draws on both sides of the chunk boundary
    chunk = max(1, min(2000, CHUNK_CELLS // max(int(st.lam_grid.size), n, 1)))
    probe = {0, 1, chunk - 1, chunk, chunk + 1, 1999}
    rg = np.random.default_rng(int.from_bytes(hashlib.sha256(("SELFTEST:TIMING" + ":redraw:v1").encode()).digest()[:8], "big"))
    same = True
    for r in range(2000):
        perm = rg.permutation(n)
        if r in probe:
            for eps in EPS_LEVELS:
                x = rule3_masks(d, margin, fail, a[perm], eps)
                same &= (x[0], x[1]) == (float(lam[eps][r]), float(R[eps][r]))
    chk(f"re-draws {sorted(v + 1 for v in probe)} (chunk size {chunk}) equal the mask reference at both eps",
        same and 1 < chunk < 2000)
    return None


def selftest():
    print(f"SELFTEST oracle_score_{VERSION}.py (clean-room scorer; numpy {np.__version__}, pandas {pd.__version__})")
    chk = _Checks()
    _st_a(chk)
    _st_b(chk)
    _st_c(chk)
    _st_d(chk, Path(__file__).resolve().parent / "_selftest_io_a")
    _st_e(chk)
    print(f"SELFTEST RESULT: {'PASS' if chk.failed == 0 else 'FAIL'} ({chk.total - chk.failed} of {chk.total} checks ok)")
    return 0 if chk.failed == 0 else 1


def main(argv=None):
    p = argparse.ArgumentParser(description="Clean-room (separate) scorer for N-PACT synthetic validation, interface v1.")
    p.add_argument("--selftest", action="store_true")
    p.add_argument("--decisions")
    p.add_argument("--truth")
    p.add_argument("--manifest")
    p.add_argument("--fields")
    p.add_argument("--out")
    p.add_argument("--M", type=int, default=2000)
    p.add_argument("--se-ddof", type=int, choices=(0, 1), default=1)
    p.add_argument("--redraw-stream", choices=("restart", "continue"), default="restart")
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--quiet", action="store_true")
    args = p.parse_args(argv)
    if args.selftest:
        return selftest()
    absent = [name for name in ("decisions", "truth", "manifest", "fields", "out") if getattr(args, name) is None]
    if absent:
        p.error("missing argument(s): " + ", ".join("--" + name for name in absent))
    try:
        score(args.decisions, args.truth, args.manifest, args.fields, args.out, M=args.M, se_ddof=args.se_ddof,
              stream=args.redraw_stream, overwrite=args.overwrite, quiet=args.quiet)
    except ScoreError as err:
        if not args.quiet:
            print("ERROR:", err)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())

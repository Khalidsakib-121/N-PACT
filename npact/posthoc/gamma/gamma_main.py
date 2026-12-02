"""GAMMA (post hoc): largest within-group selection tilt Gamma under which the real certified cuts survive.

Implements Supplement Proposition S16 (prop:v3gamma, supp_theory.tex): under (P) and (F_Gamma) the procedure run at
level r has risk <= h_Gamma(r), h_Gamma(x) = Gamma x / (1 + (Gamma - 1) x); running at
eps_Gamma = eps / (Gamma - (Gamma - 1) eps) certifies eps.  The tilt-adjusted rule is therefore the same rule with eps
replaced by eps_Gamma.  Extension to rule (4) and to the count-gated rule CG: same proof, group by group
(Lemma S15 per group; Jensen only inside a pooled set), with the count-gate factor U_K/U of Prop. S12a (derivation in
J_gamma_tolerance.md).

Exact rationals throughout (fractions.Fraction); margins are only compared, never rounded.
Run: python -I -B gamma_main.py   (reads two stage-2 cell files read-only; writes GAMMA.json here)
"""
import csv
import hashlib
import json
import math
import os
import sys
from fractions import Fraction as F

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__)))); import _paths as PP  # noqa: E402  [release]
HERE = str(PP.out_dir("gamma"))   # [release] output folder (was the code folder)
UPD = str(PP.REPO / "data")   # [release] input names are recorded relative to data/
H18 = os.environ.get("NPACT_H18R_STAGE2_CELLS") or str(PP.FROZEN_IN / "h18rules" / "H18R_STAGE2_CELLS.csv")   # [release] frozen stage-2 cells by default
XS = os.environ.get("NPACT_XS_STAGE2_CELLS") or str(PP.FROZEN_IN / "crossseason" / "XS_STAGE2_CELLS.csv")   # [release] frozen stage-2 cells by default
INF = math.inf
ASTD = F("75.2")


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def rate(s):
    # rates are stored as 42.899999999999999 etc.; map to the atom (one decimal)
    return F(str(round(float(s), 1)))


def odds(x):
    return x / (1 - x)


def h(G, x):
    return G * x / (1 + (G - 1) * x)


def eps_gamma(eps, G):
    return eps / (G - (G - 1) * eps)


# ---------------------------------------------------------------- data
def load_h18(ens):
    rows = list(csv.DictReader(open(H18, newline="")))
    cells = []
    for r in rows:
        d = rate(r[f"d_rate_e{ens}"])
        g = float(r[f"g_e{ens}"])
        cells.append(dict(id=r["cell_id"], cal=(r["role"] == "CAL"), A=rate(r["A_rate"]), d=d, g=g,
                          fail=(r[f"fail_e{ens}"] == "1"), obs=(r[f"obs_at_rec_e{ens}"] == "1"),
                          rec={"rule4": r[f"on_e{ens}_rule4_eps0.2"] == "1", "CG": r[f"on_e{ens}_CG_eps0.2"] == "1",
                               "rule3": r[f"on_e{ens}_rule3_eps0.2"] == "1"}))
    return cells


def load_xs():
    rows = list(csv.DictReader(open(XS, newline="")))
    cells = []
    for r in rows:
        d = F(r["dhat_rate_e1"])
        cells.append(dict(id=r["cell_id"], cal=True, A=F(r["assigned_rate"]), d=d, g=float(r["margin_s_e1"]),
                          fail=(r["short_vs_tau_e1"] == "True"), obs=(r["observed_at_rec_e1"] == "True"),
                          rec={"rule3": r["cut_eps0.2_e1"] == "True"}))
    return cells


def groups(cells):
    out = {}
    for c in cells:
        if not c["cal"] or c["d"] == ASTD:
            continue
        G = out.setdefault(c["d"], dict(D=0, k=0, u=0, obs=[]))
        G["D"] += 1
        if c["A"] == c["d"]:
            G["k"] += 1
            G["obs"].append((c["g"], c["fail"]))
            assert c["obs"]
        else:
            G["u"] += 1
            assert not c["obs"]
    return out


def grid(cells):
    return sorted({c["g"] for c in cells if c["cal"] and c["d"] != ASTD and math.isfinite(c["g"])}) + [INF]


def S_at(G, lam):
    return sum(1 for g, f in G["obs"] if f and g >= lam)


def crit_g(G, lam):  # (k R_hat(lam) + 1)/(k + 1)
    return F(S_at(G, lam) + 1, G["k"] + 1)


# ---------------------------------------------------------------- rules at an arbitrary exact level r
def rule4(gr, L, r):
    return {d: next(l for l in L if (l == INF or crit_g(G, l) <= r)) for d, G in gr.items()}


def gate(gr, r):  # K_r = {k + 1 >= 1/r}, in exact arithmetic
    return [d for d, G in gr.items() if (G["k"] + 1) * r >= 1]


def pooled(gr, L, r, K, weights="UK"):
    U = sum(G["u"] for G in gr.values())
    UK = sum(gr[d]["u"] for d in K)
    if UK == 0:
        return INF
    den = UK if weights == "UK" else U
    for l in L:
        if l == INF or sum(F(gr[d]["u"], den) * crit_g(gr[d], l) for d in K) <= r:
            return l


def rule_thresholds(name, gr, L, r, gate_level=None):
    if name == "rule4":
        return rule4(gr, L, r)
    if name == "rule3":
        lam = pooled(gr, L, r, list(gr))
        return {d: lam for d in gr}
    if name == "CG":
        K = gate(gr, r if gate_level is None else gate_level)
        lam = pooled(gr, L, r, K)
        return {d: (lam if d in K else INF) for d in gr}
    raise ValueError(name)


def cut(cells, lam):
    on = [c for c in cells if c["d"] != ASTD and c["d"] in lam and c["g"] >= lam[c["d"]]]
    return dict(cal_total=sum(c["cal"] for c in on), cal_eligible=sum(c["cal"] and not c["obs"] for c in on),
                cal_observed=sum(c["cal"] and c["obs"] for c in on), other=sum(not c["cal"] for c in on),
                ids=sorted(c["id"] for c in on))


# ---------------------------------------------------------------- Gamma thresholds
def fr(x):
    return None if x is None else dict(fraction=f"{x.numerator}/{x.denominator}", decimal=float(x))


def gamma_from_x(eps, x):
    """largest Gamma >= 1 with eps_Gamma >= x, i.e. h_Gamma(x) <= eps: Gamma = odds(eps)/odds(x)."""
    if x > eps:
        return None  # not certified even at Gamma = 1
    if x == 0:
        return "unbounded"
    return odds(eps) / odds(x)


def gamma_Rcert(eps, x, w):
    """largest Gamma with w * h_Gamma(x) <= eps (w = U_K/U, the count-measurable share of certifiable groups)."""
    t = eps / w
    if t >= 1:
        return "unbounded"
    return gamma_from_x(t, x)


def analyse(label, cells, rule, eps, ens_note):
    gr = groups(cells)
    L = grid(cells)
    U = sum(G["u"] for G in gr.values())
    lam = rule_thresholds(rule, gr, L, eps)
    base = cut(cells, lam)
    # reproduce the recorded cut
    rec_ids = sorted(c["id"] for c in cells if c["rec"].get(rule))
    assert rec_ids == base["ids"], (label, rule, "cut does not reproduce the stage-2 record")
    cert_groups = [d for d in gr if lam[d] != INF]
    res = dict(certificate=label, rule=rule, eps=fr(eps), ensemble=ens_note,
               groups={str(float(d)): dict(D=G["D"], k=G["k"], u=G["u"], S_observed_failures=S_at(G, -INF),
                                           lambda_hat=(lam[d] if lam[d] != INF else "inf"))
                       for d, G in gr.items()},
               U=U, cut_at_Gamma1=dict((k, v) for k, v in base.items() if k != "ids"), cut_ids=base["ids"])
    if not cert_groups:
        res.update(certified_at_Gamma1=False, note="nothing certified at Gamma = 1; no Gamma >= 1 applies")
        return res
    res["certified_at_Gamma1"] = True
    # rule-scale criterion at the cut (x*), the smallest criterion over lambdas with a non-empty eligible cut,
    # and the zero-failure (count-only) criterion
    per = {}
    for d in cert_groups:
        G = gr[d]
        if rule == "rule4":
            xs = crit_g(G, lam[d])
            ne = [l for l in L if l != INF and any(c["cal"] and not c["obs"] and c["d"] == d and c["g"] >= l for c in cells)]
            xany = min(crit_g(G, l) for l in ne)
            x0 = F(1, G["k"] + 1)
            per[d] = dict(x_star=xs, x_any=xany, x_zero=x0)
    if rule == "rule4":
        x_star = max(p["x_star"] for p in per.values())  # every certified group must keep its cut
        x_any = min(p["x_any"] for p in per.values())     # some group keeps some cut
        x_zero = min(p["x_zero"] for p in per.values())
        Kc = cert_groups
    else:
        K = cert_groups
        UK = sum(gr[d]["u"] for d in K)
        crit = lambda l: sum(F(gr[d]["u"], UK) * crit_g(gr[d], l) for d in K)
        x_star = crit(lam[K[0]])
        ne = [l for l in L if l != INF and any(c["cal"] and not c["obs"] and c["d"] in K and c["g"] >= l for c in cells)]
        x_any = min(crit(l) for l in ne)
        x_zero = sum(F(gr[d]["u"], UK) * F(1, gr[d]["k"] + 1) for d in K)
        Kc = K
    UK = sum(gr[d]["u"] for d in Kc)
    w = F(UK, U)
    G_same, G_any, G_zero = gamma_from_x(eps, x_star), gamma_from_x(eps, x_any), gamma_from_x(eps, x_zero)
    R_same, R_any, R_zero = gamma_Rcert(eps, x_star, w), gamma_Rcert(eps, x_any, w), gamma_Rcert(eps, x_zero, w)
    res.update(rule_scale=dict(criterion_at_cut=fr(x_star), min_criterion_nonempty_cut=fr(x_any),
                               zero_failure_criterion=fr(x_zero),
                               Gamma_max_same_cut=fr(G_same), Gamma_max_any_nonempty_cut=fr(G_any),
                               Gamma_zero_failure_condition_fails_above=fr(G_zero)),
               Rcert_scale=dict(UK_over_U=fr(w), Rcert_bound_at_Gamma1=fr(w * x_star),
                                Gamma_max_same_cut=fr(R_same) if not isinstance(R_same, str) else R_same,
                                Gamma_max_any_nonempty_cut=fr(R_any) if not isinstance(R_any, str) else R_any,
                                Gamma_zero_failure_condition_fails_above=fr(R_zero) if not isinstance(R_zero, str) else R_zero,
                                formula="largest Gamma with (U_K/U) h_Gamma(x*) <= eps: Gamma = odds(eps U/U_K)/odds(x*)"),
               formula="largest Gamma with eps_Gamma >= x*, eps_Gamma = eps/(Gamma-(Gamma-1)eps); equivalently "
                       "h_Gamma(x*) <= eps, Gamma = [eps/(1-eps)] / [x*/(1-x*)]")
    # direct check: run the tilt-adjusted rule (level eps_Gamma; CG gate at eps and at eps_Gamma) on a Gamma grid
    tiny = F(1, 10**9)
    probes = sorted({F(1), F(21, 20), F(11, 10), F(6, 5), G_same - tiny, G_same, G_same + tiny, F(13, 10), F(3, 2), F(2)}
                    | ({R_same - tiny, R_same, R_same + tiny} if not isinstance(R_same, str) else set()))
    scan = []
    for Gm in probes:
        if Gm < 1:
            continue
        r = eps_gamma(eps, Gm)
        variants = {"gate_at_eps": rule_thresholds(rule, gr, L, r, gate_level=eps)} if rule == "CG" else {}
        variants["default"] = rule_thresholds(rule, gr, L, r)
        row = dict(Gamma=fr(Gm), eps_Gamma=fr(r))
        for vname, lv in variants.items():
            ct = cut(cells, lv)
            row[vname] = dict(cal_eligible=ct["cal_eligible"], cal_total=ct["cal_total"], same_cut=(ct["ids"] == base["ids"]))
        # R_cert-scale tilt-adjusted run: level r_R solving w h_Gamma(r_R) = eps, i.e. r_R = eps_Gamma at eps/w
        if w * 1 > eps:
            rR = eps_gamma(eps / w, Gm)
            lvR = rule_thresholds(rule, gr, L, rR, gate_level=(eps if rule == "CG" else None))
            ctR = cut(cells, lvR)
            row["Rcert_scale_run"] = dict(level=fr(rR), cal_eligible=ctR["cal_eligible"], same_cut=(ctR["ids"] == base["ids"]),
                                          bound=fr(w * h(Gm, x_star)) if ctR["ids"] else None)
        scan.append(row)
    # consistency assertions: survives at Gamma*, gone just above
    def surv(Gm, scale):
        r = eps_gamma(eps, Gm) if scale == "rule" else eps_gamma(eps / w, Gm)
        return cut(cells, rule_thresholds(rule, gr, L, r, gate_level=(eps if (rule == "CG" and scale != "rule") else None)))["ids"] == base["ids"]
    assert surv(G_same, "rule") and not surv(G_same + tiny, "rule")
    if not isinstance(R_same, str):
        assert surv(R_same, "Rcert") and not surv(R_same + tiny, "Rcert")
    assert h(G_same, x_star) == eps and eps_gamma(eps, G_same) == x_star
    res["scan"] = scan
    return res


def main():
    eps_list = [F(1, 5), F(1, 10)]
    out = dict(analysis="GAMMA: tilt tolerance of the real certified cuts (POST HOC)",
               proposition="Supplement Proposition S16 (prop:v3gamma) with Lemma S15; extension to rule (4) and CG as derived in J_gamma_tolerance.md",
               inputs={os.path.relpath(p, UPD): sha(p) for p in (H18, XS)}, certificates=[])
    for ens in (1, 2):
        cells = load_h18(ens)
        for rule in ("rule4", "CG", "rule3"):
            for eps in eps_list:
                if eps != F(1, 5):
                    # recorded cut flags exist for eps = 0.2 only; at 0.1 report the certificate status without the cut check
                    gr = groups(cells); L = grid(cells)
                    lam = rule_thresholds(rule, gr, L, eps)
                    out["certificates"].append(dict(certificate=f"henrys2018_original_split_e{ens}", rule=rule, eps=fr(eps),
                                                    certified_at_Gamma1=any(v != INF for v in lam.values())))
                    continue
                out["certificates"].append(analyse(f"henrys2018_original_split_e{ens}", cells, rule, eps,
                                                   "primary" if ens == 1 else "second ensemble (reported)"))
    xs = load_xs()
    out["certificates"].append(analyse("cross_season_2016to2018_e1", xs, "rule3", F(1, 5), "primary (ensemble 1)"))
    gr = groups(xs); L = grid(xs)
    out["certificates"].append(dict(certificate="cross_season_2016to2018_e1", rule="rule3", eps=fr(F(1, 10)),
                                    certified_at_Gamma1=rule_thresholds("rule3", gr, L, F(1, 10))[F("42.9")] != INF))
    out["script_sha256"] = sha(os.path.abspath(__file__))
    out["python"] = sys.version.split()[0]
    with open(os.path.join(HERE, "GAMMA.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=1, default=lambda o: float(o) if isinstance(o, F) else str(o))
    for c in out["certificates"]:
        if c.get("certified_at_Gamma1") and "rule_scale" in c:
            rs, rc = c["rule_scale"], c["Rcert_scale"]
            g = lambda v: v if isinstance(v, str) else v["fraction"] + f" = {v['decimal']:.6f}"
            print(f"{c['certificate']:34s} {c['rule']:5s} eps={c['eps']['fraction']}: x*={rs['criterion_at_cut']['fraction']} "
                  f"Gamma_same={g(rs['Gamma_max_same_cut'])} any={g(rs['Gamma_max_any_nonempty_cut'])} "
                  f"zero-fail={g(rs['Gamma_zero_failure_condition_fails_above'])} | Rcert: U_K/U={rc['UK_over_U']['fraction']} "
                  f"Gamma_same={g(rc['Gamma_max_same_cut'])}  cut eligible={c['cut_at_Gamma1']['cal_eligible']}")
        else:
            print(f"{c['certificate']:34s} {c['rule']:5s} eps={c['eps']['fraction']}: certified at Gamma=1: {c['certified_at_Gamma1']}")


if __name__ == "__main__":
    main()
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

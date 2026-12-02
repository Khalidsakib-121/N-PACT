"""PROJ v3 generator v1.2b (Oracle; round R4). DERIVED from v3gen_v12.py by _make_v12b.py (EO families observe
the field-fixed productivity pattern incl. the latent field; terrain does not). Original v1.2 docstring:
 NEW module; v3gen.py (v1.1, 3abf9512) is imported and NOT edited.

Why v1.2 (Developer finding, R4): in v1.1 the truth of A-field worlds is built FROM the observed covariates
(v3gen.py:519, prod = Uz.mean(1), including the Sentinel-2 columns; A-synth uses U = the truth fields themselves), so a
simulated "satellite gain" is circular. v1.2 builds the truth from LATENT fields only and gives the analyst NOISY
PROXIES of the latent drivers, with calibrated fidelities. Spec: GENERATOR_SPEC_v12.md.

Truth (all geometries):
    L_prod, L_resp : independent standardized Matern(1.5) latent fields (field-fixed, stream 'latent')
    latent, yl     : the v1.1 unexplained field and year field (unchanged roles)
    prod := L_prod ; slope_like := L_resp   (replace v1.1's Uz.mean(1) / Fc mixture and the terrain column)
    het = prod sqrt(1-fu) + (sqrt(.7) latent + sqrt(.3) yl) sqrt(fu)   (v1.1 form, fu = frac_unexplained)
    P, a*, b, a_std, noise, designs D1-D5, knobs K*: exactly the v1.1 code path.
Proxies (what an analyst may see), family f in {T terrain, P prior-season EO, S pre-application S2}, n_f columns each:
    Z_fj = rho_f sig_f + sqrt(1 - rho_f^2) eta_fj,  sig_f = std(cos phi_f L_prod + sin phi_f L_resp),
    eta_fj = independent Matern field (range proxy_range_f) ORTHOGONALIZED in-sample to (1, L_prod, L_resp) and
    standardized, so corr(Z_fj, sig_f) = rho_f EXACTLY in every world ("fidelity"; rho_f = 0 -> exactly uninformative
    about the drivers, still spatially structured).
Pairing by construction: generate(cfg, rep, year, arm) computes the SAME world for every arm; `arm` only selects
which proxy columns are exposed as w.U (w.U_full keeps all). Streams 'latent', 'response', 'noise', 'design',
'split', 'delivery' are keyed WITHOUT the proxy parameters (Config12.truth_key), so a rho/phi grid (value-of-imagery
curve) is also paired: only the proxies change. Stream 'proxies' is keyed by (field key, proxy parameters, rep).
Calibration: rho_T, rho_P, rho_S, phi_* are PLACEHOLDERS until the Developer relays the development-field estimates
(Evaluation); they are configuration fields, logged with the grid. No run before A12 is frozen.
"""
from __future__ import annotations

import dataclasses
import hashlib
import json
import math
from dataclasses import dataclass

import numpy as np

import v3gen as base  # v1.1, unchanged

GEN_VERSION = "1.2b"
NS = "V3"
STREAMS12 = ("geometry", "latent", "proxies", "response", "noise", "design", "split", "delivery")
FAMILIES = ("T", "P", "S")
ARMS = {"T": ("T",), "TP": ("T", "P"), "TPS": ("T", "P", "S"), "TS": ("T", "S"), "none": ()}


@dataclass(frozen=True)
class Config12(base.Config):
    # proxy fidelities and directions (PLACEHOLDERS until calibration is relayed)
    rho_T: float = 0.5
    rho_P: float = 0.6
    rho_S: float = 0.4
    phi_T: float = 1.0          # radians from L_prod toward L_resp (terrain mostly informs the response driver)
    phi_P: float = 0.0
    phi_S: float = 0.0
    n_T: int = 4                # columns per family (independent proxy noise per column)
    n_P: int = 1
    n_S: int = 2
    proxy_range_T: float = 150.0
    proxy_range_P: float = 150.0
    proxy_range_S: float = 100.0

    PROXY_PARAMS = ("rho_T", "rho_P", "rho_S", "phi_T", "phi_P", "phi_S", "n_T", "n_P", "n_S",
                    "proxy_range_T", "proxy_range_P", "proxy_range_S")

    def truth_key(self) -> str:
        """config key WITHOUT the proxy parameters: identical truth, design and split across any proxy grid."""
        d = {k: v for k, v in dataclasses.asdict(self).items() if k not in self.PROXY_PARAMS}
        return hashlib.sha256(json.dumps(d, sort_keys=True).encode()).hexdigest()[:16]

    def proxy_key(self) -> str:
        d = {k: getattr(self, k) for k in self.PROXY_PARAMS}
        return hashlib.sha256(json.dumps(d, sort_keys=True).encode()).hexdigest()[:16]


def rng12(cfg: Config12, rep: int, year: int, stream: str, shared_across_years: bool = False):
    assert stream in STREAMS12, stream
    if stream in ("geometry", "latent"):
        tag = f"field|{cfg.field_key()}|{rep}|{stream}"
    elif stream == "proxies":
        tag = f"proxy|{cfg.field_key()}|{cfg.proxy_key()}|{rep}"
    else:
        y = "all" if shared_across_years else str(year)
        tag = f"cfg|{cfg.truth_key()}|{rep}|{y}|{stream}"
    h = hashlib.sha256(f"{NS}|{GEN_VERSION}|{tag}".encode()).digest()
    return np.random.default_rng(np.random.SeedSequence(int.from_bytes(h[:16], "little")))


def _std(v):
    s = v.std()
    return (v - v.mean()) / (s if s > 0 else 1.0)


def family_signal(cfg, f, L_prod, L_resp, latent):
    """T: terrain direction in span(L_prod, L_resp); EO families (P, S): field-fixed productivity H_ff rotated
    toward L_resp by phi_f."""
    phi = getattr(cfg, f"phi_{f}")
    if f == "T":
        return _std(math.cos(phi) * L_prod + math.sin(phi) * L_resp)
    fu = cfg.frac_unexplained
    Hff = _std(math.sqrt(1 - fu) * L_prod + math.sqrt(0.7 * fu) * latent)
    return _std(math.cos(phi) * Hff + math.sin(phi) * L_resp)


def proxies(cfg: Config12, xy, L_prod, L_resp, rep, latent=None):
    rp = rng12(cfg, rep, 0, "proxies")
    cols, names = [], []
    for f in FAMILIES:          # fixed order; every family is ALWAYS drawn (arm-independent draws)
        rho, phi, nf, rg = (getattr(cfg, f"rho_{f}"), getattr(cfg, f"phi_{f}"), getattr(cfg, f"n_{f}"),
                            getattr(cfg, f"proxy_range_{f}"))
        assert 0.0 <= rho <= 1.0, (f, rho)
        sig = family_signal(cfg, f, L_prod, L_resp, latent)
        eta = base.rff_field(xy, rg, rp, nf, cfg.rff_features) if nf > 0 else np.zeros((0, len(xy)))
        B = np.column_stack([np.ones(len(xy)), L_prod, L_resp, latent])
        for j in range(nf):
            # noise orthogonalized to (1, L_prod, L_resp) in-sample, so corr(Z, sig) = rho EXACTLY in every world
            e = eta[j] - B @ np.linalg.lstsq(B, eta[j], rcond=None)[0]
            cols.append(rho * sig + math.sqrt(max(0.0, 1 - rho ** 2)) * _std(e))
            names.append(f"{f}{j + 1}")
    return (np.column_stack(cols) if cols else np.zeros((len(xy), 0))), names


def generate(cfg: Config12, rep: int, year: int = 0, arm: str = "TPS", d5_pi_draws: int = 0) -> base.World:
    assert arm in ARMS, arm
    rates = np.asarray(cfg.rates, float)
    R = len(rates)
    geo = base.build_geo(cfg)
    xy, cluster = geo.xy, geo.cluster
    n, G = len(xy), int(cluster.max() + 1)
    # ---- latent truth drivers (field-fixed; never from observed covariates)
    rl = rng12(cfg, rep, year, "latent", shared_across_years=True)
    latent = base.rff_field(xy, cfg.latent_range, rl, 1, cfg.rff_features)[0]
    Lf = base.rff_field(xy, cfg.latent_range, rl, 2, cfg.rff_features)
    L_prod, L_resp = _std(Lf[0]), _std(Lf[1] - (Lf[1] @ _std(Lf[0])) / len(xy) * _std(Lf[0]))   # orthogonalized
    prod, slope_like = L_prod.copy(), L_resp.copy()
    # ---- proxies (all families drawn, arm-independent)
    U_full, U_names_full = proxies(cfg, xy, L_prod, L_resp, rep, latent)
    # ---- groups (strata / zones) at cluster level  (v1.1 rule, on the latent productivity)
    if geo.zone_c is not None:
        group_c = geo.zone_c.astype(int)
    else:
        pm = np.array([prod[cluster == c].mean() for c in range(G)])
        cx = np.array([xy[cluster == c, 0].mean() for c in range(G)])
        terc = np.digitize(pm, np.quantile(pm, [1 / 3, 2 / 3]))
        zone = np.digitize(cx, np.quantile(cx, np.linspace(0, 1, cfg.n_zones + 1)[1:-1])) if cfg.n_zones > 1 else 0 * terc
        group_c = terc if cfg.design == "D4" else terc * cfg.n_zones + zone
    # ---- response surface (v1.1 form)
    rr = rng12(cfg, rep, year, "response")
    yl = base.rff_field(xy, cfg.latent_range, rr, 1, cfg.rff_features)[0]
    het = prod * math.sqrt(1 - cfg.frac_unexplained) + (math.sqrt(0.7) * latent + math.sqrt(0.3) * yl) * math.sqrt(cfg.frac_unexplained)
    P = np.maximum(cfg.year_factor * (cfg.P0 + cfg.P_sd * het), 0.5)
    zA = -0.5 * het + 0.5 * slope_like
    zA = zA - zA.mean()
    cm = np.array([zA[cluster == c].mean() for c in range(G)])
    exp_c0 = np.nonzero(geo.experimental)[0]
    sc = cm[exp_c0].std() if len(exp_c0) > 1 and cm[exp_c0].std() > 0 else 1.0
    wdev = zA - cm[cluster]
    sw = wdev.std() if wdev.std() > 0 else 1.0
    astar = np.clip(cfg.astar0 + cfg.year_astar_shift
                    + cfg.astar0 * (cfg.astar_cv * (cm[cluster] - cm[exp_c0].mean()) / sc + cfg.astar_within_cv * wdev / sw),
                    20.0, 240.0)
    b = 0.5 * P / astar ** 2
    if cfg.astd_mode != "file":
        exp_c = np.nonzero(geo.experimental)[0]
        a_c = np.array([astar[cluster == c].mean() for c in exp_c])
        if cfg.astd_mode == "quantile":
            target = float(np.quantile(a_c, cfg.astd_quantile))
            if cfg.astd_round == "up":
                above = np.nonzero(rates >= target - 1e-9)[0]
                geo.base_rate_index = int(above[0]) if len(above) else len(rates) - 1
            else:
                geo.base_rate_index = int(np.argmin(np.abs(rates - target)))
        elif cfg.astd_mode == "median":
            geo.base_rate_index = int(np.argmin(np.abs(rates - float(np.median(a_c)))))
        else:
            raise ValueError(cfg.astd_mode)
    rn = rng12(cfg, rep, year, "noise")
    lev = {"iid": 0, "mid": 1, "high": 2}[cfg.dependence]
    if geo.kind == "B":
        Zs = base.car_sample(geo.W, cfg.car_rho[lev], rn, 1 + R)
    else:
        rng_m = (0.0, cfg.noise_range, 3 * cfg.noise_range)[lev]
        Zs = base.rff_field(xy, rng_m, rn, 1 + R, cfg.rff_features)
    Zs = math.sqrt(1 - cfg.nugget_frac) * Zs + math.sqrt(cfg.nugget_frac) * rn.standard_normal((1 + R, n))
    eps_s, eps_r = Zs[0], Zs[1:]
    ks = cfg.shared_noise

    def sd_at(a):
        if cfg.hetero == "dose":
            return cfg.sigma0 * (1 + cfg.kh * a / 200.0)
        if cfg.hetero == "plateau":
            return cfg.sigma0 * P / cfg.P0
        return cfg.sigma0 * np.ones_like(a)

    def noise_at(a_eff):
        k = np.clip(np.searchsorted(rates, a_eff) - 1, 0, R - 2)
        t = np.clip((a_eff - rates[k]) / (rates[k + 1] - rates[k]), 0, 1)
        ar = np.arange(n)
        er = (1 - t) * eps_r[k, ar] + t * eps_r[k + 1, ar]
        return sd_at(a_eff) * (math.sqrt(ks) * eps_s + math.sqrt(1 - ks) * er)

    rd = rng12(cfg, rep, year, "delivery")
    dnoise, nnoise = rd.standard_normal(n), rd.standard_normal(n)

    def effective_rate(Acl):
        a = rates[Acl[cluster]].astype(float)
        if cfg.lag_m > 0:
            a_new = a.copy()
            step = float(np.median(np.linalg.norm(xy[geo.pass_prev[geo.pass_prev >= 0]] - xy[geo.pass_prev >= 0], axis=1))) \
                if (geo.pass_prev >= 0).any() else 1.0
            depth = np.zeros(n, int)
            for _ in range(n):
                upd = (geo.pass_prev >= 0) & (depth <= depth[np.maximum(geo.pass_prev, 0)])
                if not upd.any():
                    break
                depth[upd] = depth[geo.pass_prev[upd]] + 1
            for i in np.argsort(depth, kind="stable"):
                p = geo.pass_prev[i]
                if p >= 0:
                    a_new[i] = a[i] + (a_new[p] - a[i]) * math.exp(-step / cfg.lag_m)
            a = a_new
        if cfg.deliv_cv > 0:
            a = np.maximum(a * (1 + cfg.deliv_cv * dnoise), 0.0)
        if cfg.spill_m > 0:
            out = a.copy()
            unit_m = cfg.cell_m if geo.kind == "A-synth" else (180.0 if geo.kind == "B" else 0.0)
            for i in range(n):
                other = [j for j in geo.nb[i] if cluster[j] != cluster[i]]
                if not other:
                    continue
                dist = geo.bdist[i] * unit_m + 0.5 * unit_m if unit_m else 0.0
                wgt = cfg.spill_w * max(0.0, 1 - dist / cfg.spill_m)
                out[i] = (1 - wgt) * a[i] + wgt * np.mean(a[other])
            a = out
        return a

    def outcome(Acl):
        a_eff = effective_rate(Acl)
        yv = base._response(cfg, a_eff, P, astar, b) + noise_at(a_eff)
        if cfg.outcome == "yield":
            return yv
        return 0.2 + 0.7 * (1 - np.exp(-np.maximum(yv, 0) / 3.0)) + cfg.ndvi_sd * nnoise

    Y_po = np.stack([outcome(np.full(G, k)) for k in range(R)], axis=1)
    A, pi, adm, dinfo = base._design(cfg, geo, group_c, rng12(cfg, rep, year, "design"))
    if cfg.design == "D5" and d5_pi_draws > 0:
        cnt = np.zeros((G, R))
        for t in range(d5_pi_draws):
            h = hashlib.sha256(f"{NS}|{GEN_VERSION}|{cfg.truth_key()}|{rep}|{year}|design-mc|{t}".encode()).digest()
            At, _, _, _ = base._design(cfg, geo, group_c, np.random.default_rng(np.random.SeedSequence(int.from_bytes(h[:16], "little"))))
            cnt[np.arange(G), At] += 1
        pi = cnt / d5_pi_draws
        dinfo["pi_mc_draws"] = d5_pi_draws
    pa = pi.copy()
    if cfg.pi_analyst == "pooled":
        e = geo.experimental
        pa[e] = np.bincount(A[e], minlength=R) / e.sum()
    rs = rng12(cfg, rep, year, "split")
    train_c = np.zeros(G, bool)
    E = np.nonzero(geo.experimental)[0]
    train_c[rs.choice(E, int(round(cfg.train_frac * len(E))), replace=False)] = True
    keep = [j for j, nm in enumerate(U_names_full) if nm[0] in ARMS[arm]]
    U, U_names = U_full[:, keep], [U_names_full[j] for j in keep]
    w = base.World(cfg, rep, year, rates, xy, cluster, group_c, geo.experimental.copy(), geo.base_rate_index, U, U_names,
                   geo.bdist >= cfg.buffer_cells if geo.kind != "A-field" else np.ones(n, bool), train_c, P, astar, Y_po,
                   A, outcome(A), pi, pa,
                   {"design": cfg.design, **dinfo, "config_key": cfg.key(), "truth_key": cfg.truth_key(),
                    "proxy_key": cfg.proxy_key(), "gen_version": GEN_VERSION, "arm": arm, "n_units": n,
                    "n_clusters": G, "geometry": cfg.geometry,
                    "proxy_fidelity_realized": {nm: float(np.corrcoef(U_full[:, j], family_signal(
                        cfg, nm[0], L_prod, L_resp, latent))[0, 1]) for j, nm in enumerate(U_names_full)}})
    w.U_full, w.U_names_full = U_full, U_names_full
    w.L_prod, w.L_resp, w.L_lat = L_prod, L_resp, latent   # latent drivers (truth side; never an analyst covariate)
    cand = sorted({min(max(geo.base_rate_index + o, 0), R - 1) for o in cfg.candidate_offsets}) if cfg.candidate_offsets \
        else list(range(R))
    w.info["candidate_rate_index"] = cand
    w._outcome, w._admissible = outcome, adm
    return w

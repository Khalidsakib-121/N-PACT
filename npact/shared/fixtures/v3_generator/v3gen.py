"""PROJ v3 semi-synthetic known-truth generator (Oracle; shared module; numpy/scipy only).

Spec: GENERATOR_SPEC.md. Frozen configuration grid: CONFIG_GRID.json (make_grid.py). Public API:
    cfg = Config(geometry="A-synth" | "A-field:<fy>" | "B:<mine>", design="D1".."D5", knobs ...)
    w = generate(cfg, rep, year=0)
    w.Y_po[i, k]      potential outcome of unit i under rate index k, field-wide constant assignment (the exact
                      per-unit table when interference and lag are off)
    w.outcome_fn(A)   exact outcomes of all units for ANY cluster assignment A (rate indices), all knobs active
    w.A, w.Y          realized assignment and observed outcomes;  w.pi true marginal design probabilities
    w.admissible(A)   True iff A has positive probability under the design (exact)
    w.d_star(tau), w.eonr_index(cost_ratio), oracle_policy(w, tau)
Seeds: namespace "V3"; independent streams per (config key, rep, year, stream), streams =
    geometry | covariates | response | noise | design | split | delivery.   No common random numbers.
"""
from __future__ import annotations

import csv
import dataclasses
import hashlib
import json
import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
NS = "V3"
STREAMS = ("geometry", "covariates", "response", "noise", "design", "split", "delivery")
GEN_VERSION = "1.1"     # V3-A1c: standard rate from the optimum distribution; EONR dispersion as a CV


# ------------------------------------------------------------------------------------------------------ config
@dataclass(frozen=True)
class Config:
    geometry: str = "A-synth"           # "A-synth" | "A-field:<field-year>" | "B:<mine id>"
    # A-synth layout (metres)
    field_w: int = 360
    field_l: int = 810
    pass_w: int = 30
    seg_l: int = 90
    cell_m: int = 10                    # A-synth: units are cell_m squares inside plots (clusters)
    n_clusters_B: int = 60              # B: design clusters by deterministic k-means on node coordinates
    rates: tuple = (0.0, 40.0, 80.0, 120.0, 160.0, 200.0)
    base_rate_index: int = 3            # standard (base) rate a_std, as an index into rates (astd_mode="file")
    astd_mode: str = "quantile"         # V3-A1c: "quantile" = a_std is the smallest atom >= the astd_quantile of the
                                        # experimental clusters' optimum a* (farmer rate above the optimum in
                                        # low-response zones); "median" = no-room scenario (atom nearest the median
                                        # a*); "file" = base_rate_index / the A-field file's base rate
    astd_quantile: float = 0.8
    astd_round: str = "nearest"         # "nearest" atom to the quantile, or "up" (smallest atom >= it)
    candidate_offsets: tuple = ()       # prescription candidate set as offsets from the base index (empty = all
                                        # rates); (0, -1) reproduces the real-data binary restriction {a_std, one
                                        # step lower}. The design is unchanged: this restricts the policies only.
    # designs
    design: str = "D3"                  # D1 Bernoulli | D2 complete (field-wide) | D3 stratified, random count
                                        # allocation | D4 prescription mode + check cells | D5 rate-jump restricted
    d1_pi: tuple = ()                   # D1: probability vector over rates (empty = uniform)
    d4_check_frac: float = 0.25         # D4: share of each zone's clusters that are randomized check cells
    d4_zone_rate_index: tuple = (2, 3, 4)   # D4: prescription rate index per zone (zones ordered by productivity)
    d5_max_jump: int = 2                # D5: max |rate-index jump| between consecutive clusters along a pass /
    d5_no_equal: bool = False           #     adjacent clusters (B); optionally forbid equal neighbours
    d5_counts: str = "D3"               # D5: count structure, D3 (stratified) or D2 (field-wide)
    d5_sweeps: int = 200                # D5: Metropolis sweeps over within-count transpositions
    n_zones: int = 2                    # A-synth / B strata = productivity terciles x zones
    # covariates and latent fields (Matern nu = 1.5 via random Fourier features; ranges in metres)
    cov_ranges: tuple = (50.0, 150.0, 400.0)
    latent_range: float = 150.0
    rff_features: int = 400
    # response: quadratic-plateau Y(a) = P - b (a* - min(a, a*))^2 (family knob)
    family: str = "qp"                  # qp | lp | mitscherlich | qp_decline
    P0: float = 6.0                     # t/ha
    P_sd: float = 1.0
    astar0: float = 130.0
    astar_cv: float = 0.30              # V3-A1c: CV of the site-specific optimum ACROSS design cells (sd = cv * astar0)
    astar_within_cv: float = 0.10       # V3-A1c: additional within-cell variation of a* (units inside a cell)
    frac_unexplained: float = 0.4       # variance share of the latent driver (not in U)
    decline: float = 2e-5
    # noise
    sigma0: float = 0.35
    dependence: str = "mid"             # field dependence: iid | mid | high  (range 0 / noise_range / 3x; B: CAR rho)
    noise_range: float = 100.0
    car_rho: tuple = (0.0, 0.4, 0.8)    # B: CAR rho for iid / mid / high
    nugget_frac: float = 0.3
    hetero: str = "none"                # none | dose | plateau
    kh: float = 1.0
    shared_noise: float = 1.0           # share of noise variance common to all rates (rank-invariance knob)
    # stress knobs
    spill_m: float = 0.0                # interference distance (m), 0 = off
    spill_w: float = 0.3
    lag_m: float = 0.0                  # applicator lag along the pass (m), 0 = off
    deliv_cv: float = 0.0
    outcome: str = "yield"              # yield | ndvi
    ndvi_sd: float = 0.02
    year_factor: float = 1.0
    year_astar_shift: float = 0.0
    pi_analyst: str = "true"            # true | pooled (wrong-pi branch: analyst ignores strata/zones)
    train_frac: float = 0.3             # protocol section 1: 30% TRAIN / 70% CAL of experimental clusters
    buffer_cells: int = 1

    def key(self) -> str:
        return hashlib.sha256(json.dumps(dataclasses.asdict(self), sort_keys=True).encode()).hexdigest()[:16]

    FIELD_PARAMS = ("geometry", "field_w", "field_l", "pass_w", "seg_l", "cell_m", "n_clusters_B", "cov_ranges",
                    "latent_range", "rff_features", "frac_unexplained", "n_zones")

    def field_key(self) -> str:
        """Key of the FIELD (layout, covariates, field-fixed latent driver): shared by every configuration with the
        same geometry and covariate parameters, so that designs, knobs and years are applied to the same field."""
        d = {k: getattr(self, k) for k in self.FIELD_PARAMS}
        return hashlib.sha256(json.dumps(d, sort_keys=True).encode()).hexdigest()[:16]


def rng_for(cfg: Config, rep: int, year: int, stream: str, shared_across_years: bool = False):
    """Field streams ('geometry', 'covariates') are keyed by (field key, rep) only; all other streams by
    (full config key, rep, year, stream)."""
    assert stream in STREAMS, stream
    if stream in ("geometry", "covariates"):
        tag = f"field|{cfg.field_key()}|{rep}|{stream}"
    else:
        y = "all" if shared_across_years else str(year)
        tag = f"cfg|{cfg.key()}|{rep}|{y}|{stream}"
    h = hashlib.sha256(f"{NS}|{GEN_VERSION}|{tag}".encode()).digest()
    return np.random.default_rng(np.random.SeedSequence(int.from_bytes(h[:16], "little")))


# ------------------------------------------------------------------------------------------------------ fields
def rff_field(xy, length, rng, n_fields=1, n_feat=400):
    """Approximate Matern(nu=1.5) Gaussian fields at arbitrary points via random Fourier features; each field is
    standardized to mean 0, sd 1 over the points. length <= 0 gives iid N(0,1)."""
    n = len(xy)
    if length <= 0:
        return rng.standard_normal((n_fields, n))
    nu = 1.5
    out = np.empty((n_fields, n))
    for f in range(n_fields):
        z = rng.standard_normal((n_feat, 2))
        v = rng.chisquare(2 * nu, size=n_feat)
        om = z / length / np.sqrt(v / (2 * nu))[:, None]          # multivariate t_{2nu}: Matern spectral law
        b = rng.uniform(0, 2 * math.pi, n_feat)
        g = np.sqrt(2.0 / n_feat) * np.cos(xy @ om.T + b[None, :]).sum(1)
        out[f] = (g - g.mean()) / g.std()
    return out


def car_sample(W, rho, rng, size=1):
    n = W.shape[0]
    if rho <= 0:
        return rng.standard_normal((size, n))
    dinv = 1.0 / np.sqrt(np.maximum(W.sum(1), 1.0))
    Q = np.eye(n) - rho * (W * dinv[:, None] * dinv[None, :])
    L = np.linalg.cholesky(Q)
    X = np.linalg.solve(L.T, rng.standard_normal((n, size))).T
    return X / np.sqrt(np.diag(np.linalg.inv(Q)))[None, :]


# ------------------------------------------------------------------------------------------------------ geometry
@dataclass
class Geo:
    kind: str
    xy: np.ndarray                 # (n,2) metres
    cluster: np.ndarray            # (n,) cluster id 0..G-1
    nb: list                       # unit neighbour lists
    bdist: np.ndarray              # (n,) hops (cells) to a cluster boundary
    pass_prev: np.ndarray          # (n,) previous unit along the pass (-1 = none / not applicable)
    pairs: np.ndarray              # (k,2) cluster pairs subject to the D5 constraint
    experimental: np.ndarray       # (G,) bool, randomized clusters
    base_rate_index: int
    U_obs: np.ndarray | None       # (n,p) observed covariates from file, or None (synthetic)
    U_names: list
    zone_c: np.ndarray | None      # (G,) strata/zones from file, or None (computed)
    W: np.ndarray | None = None    # unit adjacency (B: for CAR)


def _geo_A_synth(cfg):
    nx, ny = cfg.field_w // cfg.cell_m, cfg.field_l // cfg.cell_m
    assert cfg.field_w % cfg.pass_w == 0 and cfg.field_l % cfg.seg_l == 0 and cfg.pass_w % cfg.cell_m == 0 \
        and cfg.seg_l % cfg.cell_m == 0, "layout must tile the field"
    ix, iy = np.meshgrid(np.arange(nx), np.arange(ny))
    ix, iy = ix.ravel(), iy.ravel()
    pw, sl = cfg.pass_w // cfg.cell_m, cfg.seg_l // cfg.cell_m
    npass, nseg = nx // pw, ny // sl
    pas, seg = ix // pw, iy // sl
    cluster = pas * nseg + seg
    xy = np.c_[(ix + 0.5) * cfg.cell_m, (iy + 0.5) * cfg.cell_m].astype(float)
    bdist = np.minimum(np.minimum(ix - pas * pw, (pas + 1) * pw - 1 - ix), np.minimum(iy - seg * sl, (seg + 1) * sl - 1 - iy))
    idx = -np.ones((ny, nx), int)
    idx[iy, ix] = np.arange(len(ix))
    nb = []
    for i in range(len(ix)):
        x, y = ix[i], iy[i]
        nb.append([idx[yy, xx] for xx, yy in ((x - 1, y), (x + 1, y), (x, y - 1), (x, y + 1)) if 0 <= xx < nx and 0 <= yy < ny])
    pass_prev = np.where(iy > 0, idx[np.maximum(iy - 1, 0), ix], -1)        # driving direction: increasing y
    pairs = np.array([(p * nseg + s, p * nseg + s + 1) for p in range(npass) for s in range(nseg - 1)], int)
    G = npass * nseg
    return Geo("A-synth", xy, cluster, nb, bdist, pass_prev, pairs, np.ones(G, bool), cfg.base_rate_index, None,
               [], None)


def exp_flags(rows):
    return np.array([int(float(r.get("is_experimental", 1))) == 1 for r in rows])


def _geo_A_field(cfg, fy):
    d = HERE / "fields"
    with open(d / f"{fy}_cells.csv", newline="") as f:
        rows = list(csv.DictReader(f))
    n = len(rows)
    xy = np.array([[float(r["x_m"]), float(r["y_m"])] for r in rows])
    xy = xy - xy.min(0)
    covn = sorted(k for k in rows[0] if k.startswith("cov_"))
    U = np.array([[float(r[k]) if r[k] not in ("", "nan", "NA") else np.nan for k in covn] for r in rows])
    keep = ~np.all(np.isnan(U), axis=0)                       # drop covariates missing on every cell
    U, covn = U[:, keep], [c for c, k in zip(covn, keep) if k]
    U = np.where(np.isnan(U), np.nanmean(U, 0)[None, :], U)
    ids = {r["cell_id"]: k for k, r in enumerate(rows)}
    nb = [[] for _ in range(n)]
    pass_prev = -np.ones(n, int)
    pairs = []
    with open(d / f"{fy}_adj.csv", newline="") as f:
        for r in csv.DictReader(f):
            u, v = ids[r["u"]], ids[r["v"]]
            nb[u].append(v); nb[v].append(u)
            if str(r.get("along_pass", "0")) == "1":
                pairs.append((u, v))
    # pass predecessor from pass_id / pass_order when available
    if "pass_id" in rows[0] and "pass_order" in rows[0]:
        by = {}
        for k, r in enumerate(rows):
            if r["pass_id"] not in ("", "NA"):
                by.setdefault(r["pass_id"], []).append((float(r["pass_order"]), k))
        for lst in by.values():
            lst.sort()
            for (o1, k1), (o2, k2) in zip(lst[:-1], lst[1:]):
                pass_prev[k2] = k1
    exp = exp_flags(rows)
    base = [float(r["base_rate"]) for r in rows if r.get("base_rate") not in (None, "", "NA")]
    bri = int(np.argmin(np.abs(np.asarray(cfg.rates) - np.median(base)))) if base else cfg.base_rate_index
    # file zones are used as design strata only if they partition the EXPERIMENTAL cells into >= 2 groups
    # (labels that merely separate the randomized region from base blocks are not strata)
    zones = np.array([r.get("stratum_or_zone", "") for r in rows])
    zone_c = None
    if np.all((zones != "") & (zones != "NA")) and len(np.unique(zones[exp_flags(rows)])) >= 2:
        _, zone_c = np.unique(zones, return_inverse=True)
    return Geo("A-field", xy, np.arange(n), nb, np.zeros(n, int), pass_prev, np.array(pairs, int).reshape(-1, 2),
               exp, bri, U, [k[4:] for k in covn], zone_c)


def _geo_B(cfg, mine):
    d = HERE / "mdb_graphs"
    with open(d / f"mine_{mine}_nodes.csv", newline="") as f:
        rows = list(csv.DictReader(f))
    xy = np.array([[float(r["x_m"]), float(r["y_m"])] for r in rows])
    xy = xy - xy.min(0)
    n = len(xy)
    with open(d / f"mine_{mine}_edges.csv", newline="") as f:
        E = np.array([[int(r["u"]), int(r["v"])] for r in csv.DictReader(f)])
    W = np.zeros((n, n))
    W[E[:, 0], E[:, 1]] = W[E[:, 1], E[:, 0]] = 1.0
    h = hashlib.sha256(f"{NS}|Bclusters|{mine}|{cfg.n_clusters_B}".encode()).digest()
    r0 = np.random.default_rng(int.from_bytes(h[:8], "little"))
    C = xy[r0.choice(n, cfg.n_clusters_B, replace=False)]
    for _ in range(60):
        lab = np.argmin(((xy[:, None, :] - C[None, :, :]) ** 2).sum(-1), axis=1)
        C = np.array([xy[lab == k].mean(0) if (lab == k).any() else C[k] for k in range(len(C))])
    _, cluster = np.unique(lab, return_inverse=True)
    G = int(cluster.max() + 1)
    nb = [list(np.nonzero(W[i])[0]) for i in range(n)]
    bdist = np.full(n, 10 ** 6)
    front = [i for i in range(n) if any(cluster[j] != cluster[i] for j in nb[i])]
    bdist[front] = 0
    hop = 0
    while front:
        hop += 1
        nxt = [j for i in front for j in nb[i] if bdist[j] > hop]
        for j in nxt:
            bdist[j] = hop
        front = sorted(set(nxt))
    # D5 constraint along a serpentine pseudo-pass route over cluster centroids (the applicator route analogue of
    # geometry A): bands of centroid y, alternating x direction; consecutive clusters on the route are constrained
    cen = np.array([xy[cluster == c].mean(0) for c in range(G)])
    nb_ = max(1, int(round(math.sqrt(G))))
    band = np.minimum((np.argsort(np.argsort(cen[:, 1])) * nb_) // G, nb_ - 1)
    route = []
    for bnd in range(nb_):
        mem = np.nonzero(band == bnd)[0]
        mem = mem[np.argsort(cen[mem, 0])]
        route.extend(mem if bnd % 2 == 0 else mem[::-1])
    pairs = np.array([(route[k], route[k + 1]) for k in range(len(route) - 1)], int)
    return Geo("B", xy, cluster, nb, bdist, -np.ones(n, int), pairs, np.ones(G, bool),
               cfg.base_rate_index, None, [], None, W)


def build_geo(cfg):
    g = cfg.geometry
    if g == "A-synth":
        return _geo_A_synth(cfg)
    if g.startswith("A-field:"):
        return _geo_A_field(cfg, g.split(":", 1)[1])
    if g.startswith("B:"):
        return _geo_B(cfg, g.split(":", 1)[1])
    raise ValueError(g)


# ------------------------------------------------------------------------------------------------------ designs
def _balanced_counts(n, R, rng):
    c = np.full(R, n // R)
    c[rng.choice(R, n % R, replace=False)] += 1
    return c


def _design(cfg, geo, groups, rng):
    """Returns A (cluster rate indices), pi (G x R), admissible(A), info. Non-experimental clusters get the base
    rate deterministically. groups: (G,) stratum (D3/D5) or zone (D4) labels."""
    R = len(cfg.rates)
    G = len(geo.experimental)
    E = np.nonzero(geo.experimental)[0]
    A = np.full(G, geo.base_rate_index, int)
    pi = np.zeros((G, R))
    pi[:, geo.base_rate_index] = 1.0
    fixed_ok = lambda A_: bool(np.all(A_[~geo.experimental] == geo.base_rate_index))
    info = {}
    if cfg.design == "D1":
        p = np.full(R, 1.0 / R) if not cfg.d1_pi else np.asarray(cfg.d1_pi, float)
        A[E] = rng.choice(R, size=len(E), p=p)
        pi[E] = p
        return A, pi, fixed_ok, {"p": p.tolist()}
    if cfg.design in ("D2", "D3") or cfg.design == "D5":
        stratified = cfg.design == "D3" or (cfg.design == "D5" and cfg.d5_counts == "D3")
        gl = groups[E] if stratified else np.zeros(len(E), int)
        counts = {}
        for s in np.unique(gl):
            idx = E[gl == s]
            c = _balanced_counts(len(idx), R, rng)          # random count allocation (remainder at random)
            counts[int(s)] = c
            A[idx] = rng.permutation(np.repeat(np.arange(R), c))
            pi[idx] = 1.0 / R                                 # E[count]/n = 1/R for every rate
        info["counts"] = {k: v.tolist() for k, v in counts.items()}
        info["count_rule"] = "per group: floor(n/R) each + remainder to a uniformly random subset of rates"
        gmap = {int(s): E[gl == s] for s in np.unique(gl)}
        R_ = R

        def counts_feasible(A_):
            """support of the count law: every group's counts are a balanced vector (differences <= 1)"""
            for s, idx in gmap.items():
                c = np.bincount(A_[idx], minlength=R_)
                if c.sum() != len(idx) or c.max() - c.min() > 1 or c.min() != len(idx) // R_:
                    return False
            return True
        if cfg.design != "D5":
            return A, pi, (lambda A_: fixed_ok(A_) and counts_feasible(A_)), info
        pairs = geo.pairs

        def layout_ok(A_):
            if len(pairs) == 0:
                return True
            dd = np.abs(A_[pairs[:, 0]] - A_[pairs[:, 1]])
            ok = dd <= cfg.d5_max_jump
            if cfg.d5_no_equal:
                ok &= dd >= 1
            return bool(np.all(ok))

        def viol(A_):
            dd = np.abs(A_[pairs[:, 0]] - A_[pairs[:, 1]]) if len(pairs) else np.zeros(0)
            bad = dd > cfg.d5_max_jump
            if cfg.d5_no_equal:
                bad |= dd < 1
            return int(bad.sum())
        groups_list = [idx for idx in gmap.values() if len(idx) >= 2]
        # count law of D5 = the D3 rule CONDITIONED on the counts admitting a layout (found by the annealer): if
        # no admissible layout is found for the drawn counts, the counts are redrawn (up to 50 attempts)
        attempts = 0
        while True:
            v, it, T0, NIT = viol(A), 0, 2.0, 100000
            while v > 0 and it < NIT:                          # annealed search for an admissible start
                idx = groups_list[rng.integers(len(groups_list))]
                i, j = rng.choice(idx, 2, replace=False)
                it += 1
                if A[i] == A[j]:
                    continue
                A[i], A[j] = A[j], A[i]
                v2 = viol(A)
                T = max(1e-3, T0 * (1 - it / NIT))
                if v2 <= v or rng.random() < math.exp(-(v2 - v) / T):
                    v = v2
                else:
                    A[i], A[j] = A[j], A[i]
            if v == 0:
                break
            attempts += 1
            if attempts >= 50:
                raise RuntimeError("D5: no admissible layout found after 50 count draws; relax d5_max_jump")
            for s in np.unique(gl):                            # redraw the counts and the starting permutation
                idx = E[gl == s]
                c = _balanced_counts(len(idx), R, rng)
                counts[int(s)] = c
                A[idx] = rng.permutation(np.repeat(np.arange(R), c))
        info["counts"] = {k: v_.tolist() for k, v_ in counts.items()}
        info["d5_count_redraws"] = attempts
        acc, tot = 0, cfg.d5_sweeps * len(E)
        for _ in range(tot):                                   # uniform Metropolis on the admissible class
            idx = groups_list[rng.integers(len(groups_list))]
            i, j = rng.choice(idx, 2, replace=False)
            A[i], A[j] = A[j], A[i]
            if layout_ok(A):
                acc += 1
            else:
                A[i], A[j] = A[j], A[i]
        info.update(pairs=len(pairs), mcmc_accept=acc / max(1, tot),
                    pi_note="D5 marginals are not closed-form; pi holds the count-design marginals 1/R and is "
                            "replaced by Monte Carlo estimates if generate(d5_pi_draws>0)")
        return A, pi, (lambda A_: fixed_ok(A_) and counts_feasible(A_) and layout_ok(A_)), info
    if cfg.design == "D4":
        zones = np.unique(groups[E])
        zr = list(cfg.d4_zone_rate_index)
        # zones ordered by label (computed zones: productivity terciles 0 < 1 < 2); with more zones than entries,
        # zone rank r of nz maps to zr[floor(r * len(zr) / nz)]
        zrate = {int(z): zr[min(len(zr) - 1, (r * len(zr)) // len(zones))] for r, z in enumerate(zones)}
        counts = {}
        for z in zones:
            idx = E[groups[E] == z]
            rz = zrate[int(z)]
            k = int(round(cfg.d4_check_frac * len(idx)))
            chk = rng.choice(idx, k, replace=False)
            cc = _balanced_counts(k, R, rng)
            A[idx] = rz
            A[chk] = rng.permutation(np.repeat(np.arange(R), cc))
            counts[int(z)] = (rz, k, cc)
            pi[idx] = (k / len(idx)) * (1.0 / R)
            pi[idx, rz] += 1 - k / len(idx)
        info["zones"] = {int(z): {"rate_index": int(v[0]), "n_check": int(v[1])} for z, v in counts.items()}
        info["equivalence"] = ("D4 assignments with given per-zone rate counts are equiprobable: D4 is a stratified "
                               "complete randomization with skewed counts (see GENERATOR_SPEC.md)")
        zmap = {int(z): (E[groups[E] == z], counts[int(z)][0], counts[int(z)][1]) for z in zones}
        R_ = R

        def adm(A_):
            if not fixed_ok(A_):
                return False
            for z, (idx, rz, k) in zmap.items():
                c = np.bincount(A_[idx], minlength=R_)
                cc = c.copy(); cc[rz] -= len(idx) - k            # implied check counts
                if cc.min() < 0 or cc.sum() != k or cc.max() - cc.min() > 1 or cc.min() != k // R_:
                    return False
            return True
        return A, pi, adm, info
    raise ValueError(cfg.design)


# ------------------------------------------------------------------------------------------------------ world
@dataclass
class World:
    cfg: Config
    rep: int
    year: int
    rates: np.ndarray
    xy: np.ndarray
    cluster: np.ndarray
    group_c: np.ndarray            # (G,) strata (D2/D3/D5 and analysis) or zones (D4)
    experimental: np.ndarray       # (G,)
    base_rate_index: int
    U: np.ndarray
    U_names: list
    interior: np.ndarray
    train_c: np.ndarray            # (G,) experimental clusters in TRAIN (30%); the other experimental ones are CAL
    P: np.ndarray
    astar: np.ndarray
    Y_po: np.ndarray
    A: np.ndarray
    Y: np.ndarray
    pi: np.ndarray
    pi_analyst: np.ndarray
    info: dict = field(default_factory=dict)
    _outcome: object = None
    _admissible: object = None

    @property
    def n_clusters(self):
        return len(self.group_c)

    def outcome_fn(self, A):
        return self._outcome(np.asarray(A))

    def admissible(self, A):
        return bool(self._admissible(np.asarray(A)))

    def d_star(self, tau):
        tau = np.broadcast_to(np.asarray(tau, float), (len(self.Y_po),))
        ok = self.Y_po >= tau[:, None]
        return np.where(ok.any(1), ok.argmax(1), len(self.rates))

    def eonr_index(self, cost_ratio=0.004):
        return np.argmax(self.Y_po - cost_ratio * self.rates[None, :], axis=1)


def _response(cfg, a, P, astar, b):
    if cfg.family == "qp":
        return P - b * (astar - np.minimum(a, astar)) ** 2
    if cfg.family == "qp_decline":
        return P - b * (astar - np.minimum(a, astar)) ** 2 - cfg.decline * np.maximum(a - astar, 0) ** 2
    if cfg.family == "lp":
        return P - (0.5 * P / astar) * (astar - np.minimum(a, astar))
    if cfg.family == "mitscherlich":
        return P * (1 - 0.5 * np.exp(-math.log(10.0) / astar * a))
    raise ValueError(cfg.family)


def generate(cfg: Config, rep: int, year: int = 0, d5_pi_draws: int = 0) -> World:
    rates = np.asarray(cfg.rates, float)
    R = len(rates)
    geo = build_geo(cfg)
    xy, cluster = geo.xy, geo.cluster
    n, G = len(xy), int(cluster.max() + 1)
    # ---- covariates (field-fixed: shared across years)
    rc = rng_for(cfg, rep, year, "covariates", shared_across_years=True)
    latent = rff_field(xy, cfg.latent_range, rc, 1, cfg.rff_features)[0]
    if geo.U_obs is not None:
        Uz = (geo.U_obs - geo.U_obs.mean(0)) / np.where(geo.U_obs.std(0) > 0, geo.U_obs.std(0), 1)
        prod = Uz.mean(1) if Uz.shape[1] else np.zeros(n)
        U, U_names = geo.U_obs.copy(), list(geo.U_names)
        slope_like = Uz[:, min(1, Uz.shape[1] - 1)] if Uz.shape[1] else np.zeros(n)
    else:
        Fc = np.stack([rff_field(xy, r, rc, 1, cfg.rff_features)[0] for r in cfg.cov_ranges])
        prod = 0.6 * Fc[0] + 0.4 * Fc[2]
        prev = (prod - prod.mean()) / prod.std() * math.sqrt(1 - cfg.frac_unexplained) + latent * math.sqrt(cfg.frac_unexplained)
        prev_obs = np.tanh(0.8 * prev) + 0.1 * rc.standard_normal(n)
        U, U_names = np.c_[Fc.T, prev_obs], ["elev", "slope", "ec", "prev_ndvi"]
        slope_like = Fc[1]
    prod = (prod - prod.mean()) / (prod.std() if prod.std() > 0 else 1)
    # ---- groups (strata / zones) at cluster level
    if geo.zone_c is not None:
        group_c = geo.zone_c.astype(int)
    else:
        pm = np.array([prod[cluster == c].mean() for c in range(G)])
        cx = np.array([xy[cluster == c, 0].mean() for c in range(G)])
        terc = np.digitize(pm, np.quantile(pm, [1 / 3, 2 / 3]))
        zone = np.digitize(cx, np.quantile(cx, np.linspace(0, 1, cfg.n_zones + 1)[1:-1])) if cfg.n_zones > 1 else 0 * terc
        group_c = terc if cfg.design == "D4" else terc * cfg.n_zones + zone
    # ---- response surface (year-specific part)
    rr = rng_for(cfg, rep, year, "response")
    yl = rff_field(xy, cfg.latent_range, rr, 1, cfg.rff_features)[0]
    het = prod * math.sqrt(1 - cfg.frac_unexplained) + (math.sqrt(0.7) * latent + math.sqrt(0.3) * yl) * math.sqrt(cfg.frac_unexplained)
    P = np.maximum(cfg.year_factor * (cfg.P0 + cfg.P_sd * het), 0.5)
    # a* dispersion calibrated at the DESIGN-CELL level: the sd of the experimental clusters' mean a* equals
    # astar_cv * astar0 (the scale at which on-farm trials estimate EONR); unit-level variation is larger
    zA = -0.5 * het + 0.5 * slope_like
    zA = zA - zA.mean()
    cm = np.array([zA[cluster == c].mean() for c in range(G)])        # between-cell component
    exp_c0 = np.nonzero(geo.experimental)[0]
    sc = cm[exp_c0].std() if len(exp_c0) > 1 and cm[exp_c0].std() > 0 else 1.0
    wdev = zA - cm[cluster]                                            # within-cell component
    sw = wdev.std() if wdev.std() > 0 else 1.0
    astar = np.clip(cfg.astar0 + cfg.year_astar_shift
                    + cfg.astar0 * (cfg.astar_cv * (cm[cluster] - cm[exp_c0].mean()) / sc + cfg.astar_within_cv * wdev / sw),
                    20.0, 240.0)
    b = 0.5 * P / astar ** 2
    # ---- standard rate a_std (V3-A1c)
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
    # ---- noise
    rn = rng_for(cfg, rep, year, "noise")
    lev = {"iid": 0, "mid": 1, "high": 2}[cfg.dependence]
    if geo.kind == "B":
        Zs = car_sample(geo.W, cfg.car_rho[lev], rn, 1 + R)
    else:
        rng_m = (0.0, cfg.noise_range, 3 * cfg.noise_range)[lev]
        Zs = rff_field(xy, rng_m, rn, 1 + R, cfg.rff_features)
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

    rd = rng_for(cfg, rep, year, "delivery")
    dnoise, nnoise = rd.standard_normal(n), rd.standard_normal(n)

    def effective_rate(Acl):
        a = rates[Acl[cluster]].astype(float)
        if cfg.lag_m > 0:
            # exponential lag along the pass: distance since the last rate change, accumulated over units
            a_new = a.copy()
            step = float(np.median(np.linalg.norm(xy[geo.pass_prev[geo.pass_prev >= 0]] - xy[geo.pass_prev >= 0], axis=1))) \
                if (geo.pass_prev >= 0).any() else 1.0
            depth = np.zeros(n, int)                      # position along the pass: predecessors processed first
            for _ in range(n):
                upd = (geo.pass_prev >= 0) & (depth <= depth[np.maximum(geo.pass_prev, 0)])
                if not upd.any():
                    break
                depth[upd] = depth[geo.pass_prev[upd]] + 1
            order = np.argsort(depth, kind="stable")
            for i in order:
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
        yv = _response(cfg, a_eff, P, astar, b) + noise_at(a_eff)
        if cfg.outcome == "yield":
            return yv
        return 0.2 + 0.7 * (1 - np.exp(-np.maximum(yv, 0) / 3.0)) + cfg.ndvi_sd * nnoise

    Y_po = np.stack([outcome(np.full(G, k)) for k in range(R)], axis=1)
    A, pi, adm, dinfo = _design(cfg, geo, group_c, rng_for(cfg, rep, year, "design"))
    if cfg.design == "D5" and d5_pi_draws > 0:
        cnt = np.zeros((G, R))
        for t in range(d5_pi_draws):
            h = hashlib.sha256(f"{NS}|{cfg.key()}|{rep}|{year}|design-mc|{t}".encode()).digest()
            At, _, _, _ = _design(cfg, geo, group_c, np.random.default_rng(np.random.SeedSequence(int.from_bytes(h[:16], "little"))))
            cnt[np.arange(G), At] += 1
        pi = cnt / d5_pi_draws
        dinfo["pi_mc_draws"] = d5_pi_draws
    if cfg.pi_analyst == "pooled":
        pa = pi.copy()
        e = geo.experimental
        pa[e] = np.bincount(A[e], minlength=R) / e.sum()
    else:
        pa = pi.copy()
    rs = rng_for(cfg, rep, year, "split")
    train_c = np.zeros(G, bool)
    E = np.nonzero(geo.experimental)[0]
    train_c[rs.choice(E, int(round(cfg.train_frac * len(E))), replace=False)] = True
    w = World(cfg, rep, year, rates, xy, cluster, group_c, geo.experimental.copy(), geo.base_rate_index, U, U_names,
              geo.bdist >= cfg.buffer_cells if geo.kind != "A-field" else np.ones(n, bool), train_c, P, astar, Y_po,
              A, outcome(A), pi, pa,
              {"design": cfg.design, **dinfo, "config_key": cfg.key(), "gen_version": GEN_VERSION, "n_units": n,
               "n_clusters": G, "geometry": cfg.geometry})
    if cfg.candidate_offsets:
        cand = sorted({min(max(geo.base_rate_index + o, 0), R - 1) for o in cfg.candidate_offsets})
    else:
        cand = list(range(R))
    w.info["candidate_rate_index"] = cand
    w._outcome, w._admissible = outcome, adm
    return w


def oracle_policy(w: World, tau) -> np.ndarray:
    """Oracle per-unit rate index: the smallest rate reaching tau; len(rates) means unreachable (defer)."""
    return w.d_star(tau)

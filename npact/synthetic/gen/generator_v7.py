"""N-PACT synthetic winter-wheat benchmark, generator v7 (data only: no learner, no threshold, no certification).

Derived from the author's generator_v6.py (sha256 a8e1c7ff...). Every change below was made BEFORE the method was run on any
reported v7 field; v6 itself and the DEV-seed fields served as a disclosed development (pilot) set.
  1. Terrain: elevation is built from the same latent surfaces (t, s) that drive yield potential, and slope / aspect are derived
     from that elevation raster (v6 drew an unrelated random raster).
  2. No `split` column and no repeated-assignment table: the released N-PACT code makes its own assignment-independent hash split,
     and the design expectation of the risk is estimated for EVERY field by re-drawing the calibration assignment (protocol).
  3. Field ids are opaque (FY001...); scenario labels live only in the manifest. LF line endings, 17 significant digits.
  4. N-limited scenario made clearly limited: in v6 the mean yield loss from the standard rate to 80 kg N/ha was 5.8% of yield,
     barely above the method's 5% tolerance, so it could not serve as a negative control. Here: soil N shift -25 (v6: -16),
     response-rate factor 0.55 (v6: 0.73), plateau shift +25 (v6: +12).
  5. Information level as an explicit design factor, crossed with the response scenario: a level is a pair
     (proxy_mult, noise_mult); proxy_mult scales the measurement noise of the pre-treatment proxies (base NDVI noise 0.045,
     previous-yield noise 0.24) and noise_mult scales the unexplained cell-level yield shock and the dose-specific residuals.
     v6's separate `noisy_imagery` scenario (NDVI noise 0.065 = proxy_mult 1.44) becomes the low-information level.
The yield model, the dose grid (20.4, 40, 60, 80, 97.3 kg N/ha; the three intermediate rates are illustrative) and the D2 design
(a uniform permutation of equal counts over the five rates) are those of v6.

Usage: python -I generator_v7.py --master <seed text> --out <new dir> --levels high:0.25:0.25,low:1.44:1.0
                                 [--scenarios surplus,heterogeneous,limited] [--sizes 300,600] [--reps 6]
"""
import argparse, hashlib, json, pathlib, sys
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter

RATES = np.array([20.4, 40.0, 60.0, 80.0, 97.3])
ALL_SCENARIOS = ("surplus", "heterogeneous", "limited")
COVARIATES = ["terrain_elevation_m", "terrain_slope_deg", "terrain_northness", "terrain_eastness",
              "preapplication_sentinel2_ndvi_median", "preapplication_landsat_ndvi_median",
              "previous_fallow_peak_ndvi", "previous_crop_yield_t_ha"]
CELL_M = 40.0
SOIL_SHIFT = {"surplus": 19.0, "heterogeneous": 0.0, "limited": -25.0}
K_FACTOR = {"surplus": 1.0, "heterogeneous": 1.0, "limited": 0.55}
PLATEAU_SHIFT = {"surplus": -8.0, "heterogeneous": 0.0, "limited": 25.0}


def seed(master, tag):
    return int.from_bytes(hashlib.sha256(f"{master}:{tag}".encode()).digest()[:8], "big") % (2 ** 32)


def surface(rng, side, n, sigma):
    """Smooth random surface on the side x side grid, standardised over the field's first n cells. Returns (grid, cells)."""
    g = gaussian_filter(rng.normal(size=(side, side)), sigma=sigma, mode="reflect")
    v = g.ravel()[:n]
    g = (g - v.mean()) / max(v.std(), 1e-8)
    return g, g.ravel()[:n]


def create(master, sc, level, proxy_mult, noise_mult, n, rep):
    tag = f"{sc}_{level}_n{n}_r{rep:02d}"
    rg = np.random.default_rng(seed(master, tag + ":potential"))
    ra = np.random.default_rng(seed(master, tag + ":assignment"))
    side = int(np.ceil(np.sqrt(n))); x = np.arange(n) % side; y = np.arange(n) // side
    S, s = surface(rg, side, n, 3); _, w = surface(rg, side, n, 5); T, t = surface(rg, side, n, 6); _, e = surface(rg, side, n, 2)
    elev_grid = 850.0 + 17.0 * T + 4.0 * S
    gy, gx = np.gradient(elev_grid, CELL_M, CELL_M); gx = gx.ravel()[:n]; gy = gy.ravel()[:n]
    slope = np.degrees(np.arctan(np.hypot(gx, gy))); direction = np.arctan2(gy, gx)
    north = np.cos(direction); east = np.sin(direction); elev = elev_grid.ravel()[:n]
    soil = np.clip(45 + 13 * s + 5 * w + SOIL_SHIFT[sc], 4, 105)
    if sc == "heterogeneous":
        soil = np.clip(soil + 15 * np.sin(4 * np.pi * x / side), 4, 105)
    moisture = np.clip(.55 + .12 * w + .035 * s, .2, .9)
    ymax = np.clip(3.55 + 1.25 * moisture + .22 * s + .10 * t, 2.2, 5.3)
    k = np.clip(.016 + .004 * moisture + .002 * s, .009, .029) * K_FACTOR[sc]
    if sc == "heterogeneous":
        k = k * np.clip(1 + .28 * s, .55, 1.45)
    plateau = np.clip(92 + 12 * w + 7 * s + PLATEAU_SHIFT[sc], 60, 125)
    shared = noise_mult * (.085 * e + rg.normal(0, .09, n))          # unexplained cell-level shock, common to all rates
    dose_intercept = noise_mult * rg.normal(0, .018, n)
    dose_slope = noise_mult * rg.normal(0, .012, n)
    dose_curve = noise_mult * rg.normal(0, .006, n)
    cols = []
    for a in RATES:
        effective = np.minimum(a, plateau)
        ybase = ymax * (1 - np.exp(-k * (effective + soil)))
        z = (a - RATES.mean()) / (RATES.max() - RATES.min())
        residual = dose_intercept + dose_slope * z + dose_curve * (z * z - .08)
        penalty = .00018 * np.maximum(a - plateau, 0.) * (.35 + .25 * np.maximum(s, -1))
        cols.append(np.maximum(.2, ybase + shared + residual - penalty))
    truth = np.column_stack(cols)
    noise = proxy_mult * .045
    pre = np.clip(.48 + .095 * (moisture - .55) / .12 + .060 * (soil - 45) / 25 + .025 * t, .12, .83)
    landsat = np.clip(pre + .012 * surface(rg, side, n, 2)[1] + rg.normal(0, noise, n), .04, .96)
    sentinel = np.clip(pre + .008 + .014 * surface(rg, side, n, 2)[1] + rg.normal(0, noise, n), .04, .96)
    fallow = np.clip(.20 + .13 * moisture + .025 * s + rg.normal(0, noise, n), .04, .95)
    previous = np.clip(3 + .6 * moisture + .14 * s + rg.normal(0, proxy_mult * .24, n), 1.4, 5.6)
    assign = np.repeat(np.arange(len(RATES)), n // len(RATES)); ra.shuffle(assign)
    obs = pd.DataFrame(dict(cell_x=x, cell_y=y, cell_width_m=CELL_M, cell_height_m=CELL_M, stratum="whole_field",
                            assigned_n_kg_ha=RATES[assign], standard_n_kg_ha=RATES[-1], observed_yield_t_ha=truth[np.arange(n), assign],
                            assignment_probability=.2, terrain_elevation_m=elev, terrain_slope_deg=slope, terrain_northness=north,
                            terrain_eastness=east, preapplication_sentinel2_ndvi_median=sentinel, preapplication_landsat_ndvi_median=landsat,
                            previous_fallow_peak_ndvi=fallow, previous_crop_yield_t_ha=previous))
    ev = pd.DataFrame(dict(latent_soil_n_kg_ha=soil, latent_moisture=moisture, latent_plateau_n_kg_ha=plateau, latent_ymax_t_ha=ymax, latent_k=k))
    for j in range(len(RATES)):
        ev[f"Y_potential_rate_{j}_t_ha"] = truth[:, j]
    meta = dict(source_generator_id=tag, scenario_label=f"{sc}_{level}", response_scenario=sc, information_level=level,
                proxy_mult=proxy_mult, noise_mult=noise_mult, replicate=rep, n=n,
                rate_counts={str(a): int((assign == j).sum()) for j, a in enumerate(RATES)},
                assignment_seed=seed(master, tag + ":assignment"), potential_seed=seed(master, tag + ":potential"))
    return obs, ev, meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--master", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--levels", required=True, help="comma list of name:proxy_mult:noise_mult")
    ap.add_argument("--reps", type=int, default=6); ap.add_argument("--sizes", default="300,600")
    ap.add_argument("--scenarios", default=",".join(ALL_SCENARIOS))
    a = ap.parse_args()
    out = pathlib.Path(a.out); assert not out.exists(), "output folder exists: refuse to overwrite"
    sizes = [int(v) for v in a.sizes.split(",")]; scen = a.scenarios.split(",")
    levels = [(p.split(":")[0], float(p.split(":")[1]), float(p.split(":")[2])) for p in a.levels.split(",")]
    assert all(s in ALL_SCENARIOS for s in scen) and all(n % len(RATES) == 0 for n in sizes) and len({l[0] for l in levels}) == len(levels)
    O, V, M = [], [], []
    i = 0
    for sc in scen:
        for (lv, pm, nm) in levels:
            for n in sizes:
                for rep in range(1, a.reps + 1):
                    i += 1; fy = f"FY{i:03d}"
                    o, v, m = create(a.master, sc, lv, pm, nm, n, rep)
                    ids = [f"{fy}_c{j:04d}" for j in range(n)]
                    o.insert(0, "design_cell_id", ids); o.insert(0, "field_year", fy)
                    v.insert(0, "design_cell_id", ids); v.insert(0, "field_year", fy)
                    O.append(o); V.append(v); M.append(dict(field_year=fy, **m))
    obs = pd.concat(O, ignore_index=True); tru = pd.concat(V, ignore_index=True)
    assert obs.design_cell_id.is_unique and (obs.design_cell_id == tru.design_cell_id).all()
    assert obs.notna().all().all() and tru.notna().all().all()
    assert not any(c.startswith(("latent_", "Y_potential")) for c in obs.columns)
    assert (obs.groupby(["field_year", "assigned_n_kg_ha"]).size().groupby(level=0).nunique() == 1).all()
    idx = np.searchsorted(RATES, obs.assigned_n_kg_ha.to_numpy())
    pot = tru[[f"Y_potential_rate_{j}_t_ha" for j in range(len(RATES))]].to_numpy()
    assert np.array_equal(obs.observed_yield_t_ha.to_numpy(), pot[np.arange(len(obs)), idx])
    assert ((obs.terrain_northness ** 2 + obs.terrain_eastness ** 2 - 1).abs() < 1e-9).all()
    out.mkdir(parents=True)
    kw = dict(index=False, float_format="%.17g", lineterminator="\n")
    obs.to_csv(out / "OBSERVED_trials.csv", **kw); tru.to_csv(out / "EVALUATOR_ONLY_potential_yields.csv", **kw)
    man = dict(generator="generator_v7.py", generator_sha256=hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest(), master=a.master,
               rates_kg_n_ha=RATES.tolist(), standard_rate_kg_n_ha=float(RATES[-1]),
               design="D2: uniform permutation of equal counts over the five rates within each field (one stratum)",
               split="none in the data: the released N-PACT code applies its own assignment-independent hash split (30% training)",
               scenarios=scen, sizes=sizes, reps=a.reps, levels=[dict(name=l[0], proxy_mult=l[1], noise_mult=l[2]) for l in levels], primary=M)
    allow = dict(treatment_input="assigned_n_kg_ha", outcome="observed_yield_t_ha", pre_treatment_covariates=COVARIATES,
                 grouping_only=["field_year", "design_cell_id", "stratum"],
                 excluded_from_learning=["assignment_probability", "standard_n_kg_ha", "cell_x", "cell_y", "cell_width_m", "cell_height_m"])
    with open(out / "design_manifest.json", "w", encoding="utf-8", newline="\n") as fh:
        fh.write(json.dumps(man, indent=1) + "\n")
    with open(out / "FEATURE_ALLOWLIST.json", "w", encoding="utf-8", newline="\n") as fh:
        fh.write(json.dumps(allow, indent=1) + "\n")
    files = ["OBSERVED_trials.csv", "EVALUATOR_ONLY_potential_yields.csv", "design_manifest.json", "FEATURE_ALLOWLIST.json"]
    with open(out / "SHA256SUMS.txt", "w", encoding="utf-8", newline="\n") as fh:
        for f in files:
            fh.write(hashlib.sha256((out / f).read_bytes()).hexdigest() + "  " + f + "\n")
    print(json.dumps(dict(fields=len(M), cells=int(len(obs)), out=str(out), master=a.master, levels=a.levels), indent=1))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()

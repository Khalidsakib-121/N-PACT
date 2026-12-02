"""Writes CONFIG_GRID.json: the frozen controlled-study grid of V3 protocol section 3 (S).
Usage: python make_grid.py [--fields fy1,fy2,...]   (A-field layouts are added when their files are in fields/)."""
import argparse
import dataclasses
import hashlib
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from v3_generator.v3gen import GEN_VERSION, Config  # noqa: E402

DESIGNS = ["D1", "D2", "D3", "D4", "D5"]
# one-at-a-time knob settings around the base (protocol: dependence, heteroscedasticity, response misspecification,
# interference, year shift, wrong-pi)
KNOBS = {
    "K0_base": {},
    "K1_dep_iid": {"dependence": "iid"},
    "K2_dep_high": {"dependence": "high"},
    "K3_hetero_dose": {"hetero": "dose"},
    "K4_family_lp": {"family": "lp"},
    "K5_family_mitscherlich": {"family": "mitscherlich"},
    "K6_family_qp_decline": {"family": "qp_decline"},
    "K7_interference": {"spill_m": "GEOM"},
    "K8_year_shift": {"year_factor": 0.85, "year_astar_shift": 20.0, "_eval_year": 1},
    "K9_wrong_pi": {"pi_analyst": "pooled"},
    "K10_binary_candidates": {"candidate_offsets": (0, -1)},     # real-data restriction {a_std, one step lower}
    "K11_no_room": {"astd_mode": "median"},                      # V3-A1c: a_std at the median optimum
}
SPILL = {"A": 15.0, "B": 270.0}
R_MIN = 500


def grid(fields):
    geoms = ["A-synth", "B:B0CF", "B:6D7C"] + [f"A-field:{f}" for f in fields]
    out = []
    for g in geoms:
        for d in DESIGNS:
            for kn, kv in KNOBS.items():
                kv = dict(kv)
                eval_year = kv.pop("_eval_year", 0)
                if kv.get("spill_m") == "GEOM":
                    kv["spill_m"] = SPILL["B" if g.startswith("B:") else "A"]
                cfg = Config(geometry=g, design=d, **kv)
                entry = {"id": f"{g}|{d}|{kn}", "geometry": g, "design": d, "knob": kn,
                         "config": dataclasses.asdict(cfg), "config_key": cfg.key(), "field_key": cfg.field_key(),
                         "R_min": R_MIN, "eval_year": eval_year}
                if eval_year:
                    entry["note"] = ("transport test: TRAIN/CAL on year 0 of the K0_base config of the same geometry "
                                     "and design; evaluate on year 1 of this config (same field, shifted response)")
                out.append(entry)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--fields", default="")
    a = ap.parse_args()
    fields = [f for f in a.fields.split(",") if f]
    for f in fields:
        assert (HERE / "fields" / f"{f}_cells.csv").exists(), f
    g = grid(fields)
    code = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (HERE / "v3gen.py", HERE / "make_grid.py")}
    doc = {"generator_version": GEN_VERSION, "code_sha256": code, "n_configs": len(g), "designs": DESIGNS,
           "knobs": {k: {kk: vv for kk, vv in v.items()} for k, v in KNOBS.items()}, "R_min": R_MIN,
           "seed_namespace": "V3", "configs": g}
    p = HERE / "CONFIG_GRID.json"
    p.write_text(json.dumps(doc, indent=1), encoding="utf-8")
    print(len(g), "configs;", "sha256", hashlib.sha256(p.read_bytes()).hexdigest())

"""Acceptance checks of protocol v1, section 3, on a generated v7 dataset (truth-side and design-only; no learner).
delta here = 5% of the median observed yield of ALL cells of the field (the method uses the training cells; the method is not run here).
VERSION b (= a with the expected number of fields as a third argument). Usage: python -I accept_v7_b.py <dataset_dir> <out_json> <n_fields>     exit 0 = accepted, 1 = STOP"""
import hashlib, json, pathlib, sys
import numpy as np
import pandas as pd

sys.stdout.reconfigure(encoding="utf-8")
D = pathlib.Path(sys.argv[1]); OUT = pathlib.Path(sys.argv[2]); assert not OUT.exists()
RATES = np.array([20.4, 40.0, 60.0, 80.0, 97.3]); BASE = 4
POT = [f"Y_potential_rate_{j}_t_ha" for j in range(5)]
man = json.loads((D / "design_manifest.json").read_text(encoding="utf-8")); meta = {m["field_year"]: m for m in man["primary"]}
o = pd.read_csv(D / "OBSERVED_trials.csv"); t = pd.read_csv(D / "EVALUATOR_ONLY_potential_yields.csv")
chk = {}
chk["checksums"] = all(hashlib.sha256((D / l.split(None, 1)[1].strip()).read_bytes()).hexdigest() == l.split()[0]
                       for l in (D / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines() if l.strip())
m = o.merge(t, on=["field_year", "design_cell_id"], validate="one_to_one"); m["a"] = np.searchsorted(RATES, m.assigned_n_kg_ha.to_numpy())
NEXP = int(sys.argv[3]); chk["fields_expected"] = m.field_year.nunique() == NEXP == len(meta)
chk["equal_counts_per_rate"] = bool((m.groupby(["field_year", "a"]).size().groupby(level=0).nunique() == 1).all())
chk["observed_equals_potential_at_assigned_rate"] = bool(np.array_equal(m.observed_yield_t_ha.to_numpy(), m[POT].to_numpy()[np.arange(len(m)), m.a.to_numpy()]))
chk["no_truth_column_in_observed"] = not any(c.startswith(("latent_", "Y_potential")) or "scenario" in c or c == "split" for c in o.columns)
rows = []
for fy, z in m.groupby("field_year"):
    Y = z[POT].to_numpy(); delta = 0.05 * float(np.median(z.observed_yield_t_ha))
    dstar = (Y >= (Y[:, [BASE]] - delta)).argmax(1)
    rows.append(dict(field_year=fy, response=meta[fy]["response_scenario"], level=meta[fy]["information_level"], n=len(z),
                     loss80_over_delta=float((Y[:, 4] - Y[:, 3]).mean() / delta), oracle_saving=float((RATES[BASE] - RATES[dstar]).mean())))
F = pd.DataFrame(rows)
lim = F[F.response == "limited"]; sur = F[F.response == "surplus"]
chk["limited_loss80_ge_1p5_delta_every_field"] = bool((lim.loss80_over_delta >= 1.5).all())
chk["surplus_oracle_saving_ge_20_every_field"] = bool((sur.oracle_saving >= 20.0).all())
rep = {"checks": chk, "limited_loss80_over_delta_min": float(lim.loss80_over_delta.min()), "surplus_oracle_saving_min": float(sur.oracle_saving.min()),
       "by_cell": json.loads(F.groupby(["response", "level", "n"])[["loss80_over_delta", "oracle_saving"]].mean().round(3).reset_index().to_json(orient="records")),
       "accepted": all(chk.values())}
OUT.write_text(json.dumps(rep, indent=1), encoding="utf-8")
print(json.dumps({k: v for k, v in rep.items() if k != "by_cell"}, indent=1))
sys.exit(0 if rep["accepted"] else 1)

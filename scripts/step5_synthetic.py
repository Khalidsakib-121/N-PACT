"""Step 5 - synthetic benchmark with known potential yields (dataset v7): regenerate the data, run and score fields, recompute the
benchmark summary numbers.

The 108 final fields (75,600 cells) are not shipped: they are regenerated exactly from the generator and its master seed, and their
checksums are compared with data/synthetic/final/data/SHA256SUMS.txt (frozen with the dataset). The frozen per-field outputs the
paper's numbers come from are shipped in data/synthetic/ (FIELDS.csv, SCORES.csv, ORACLE_SCORES.csv, tables, Amendment-1 tables).
  1 generate  npact/synthetic/gen/generator_v7.py --master NPACT-V7-FINAL-20261122 ... -> outputs/step5/final_data (about 1 min)
  2 run       npact/synthetic/eval/npact_runner_b.py on --fields (default FY001 surplus/high/300 cells and FY073 limited/high/300)
              with the released code npact/evaluation/v3 (sha256-pinned; 16-order ensemble; hash split; rule (3)); about 20 s per field
  3 score     npact/synthetic/eval/npact_score_b.py (2,000 re-draws of the calibration assignment per field); about 2 s per field
              rows compared with the frozen data/synthetic/final/run/SCORES.csv; decisions with expected/step5/DECISIONS_FY001_FY073.csv
  4 tables    npact/synthetic/tools/final_tables_a.py on the frozen SCORES.csv -> TABLE_M/S/ALL/RESPONSE (== frozen tables)
  5 values    make_syn_values_a.py -> syn_values.tex (every SYN- number of the paper) and make_am1_values_b.py -> am1_values.tex
              (Amendment-1 SYA- numbers); both == expected/step5/
Options: --all-fields (all 108 fields; about 6 min with --workers 6), --oracle (also the separately written scorer + comparison),
--skip-generate (reuse outputs/step5/final_data). Amendment-1 data (72 small fields):
  python -I -B npact/synthetic/gen/generator_v7.py --master NPACT-V7-AMEND1-20261122 --out <new dir> --levels high:0.25:0.25,low:1.44:1.0
         --scenarios surplus,heterogeneous,limited --sizes 100,150 --reps 6     (checksums: data/synthetic/amend1/data/SHA256SUMS.txt)
Usage: python -I -B scripts/step5_synthetic.py [--fields FY001,FY073] [--workers 1] [--all-fields] [--oracle] [--skip-generate]"""
import argparse
import csv
import shutil
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _repo  # noqa: E402

GEN_ARGS = ["--master", "NPACT-V7-FINAL-20261122", "--levels", "high:0.25:0.25,low:1.44:1.0", "--scenarios", "surplus,heterogeneous,limited",
            "--sizes", "300,600,1200", "--reps", "6"]
FIN = _repo.SYND / "final"


def rows(p, key=("field_year", "eps")):
    with open(p, newline="", encoding="utf-8") as fh:
        return {tuple(r[k] for k in key): r for r in csv.DictReader(fh)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fields", default="FY001,FY073"); ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--all-fields", action="store_true"); ap.add_argument("--oracle", action="store_true"); ap.add_argument("--skip-generate", action="store_true")
    a = ap.parse_args()
    out = _repo.out_dir("step5"); data = out / "final_data"; run = out / "run"; checks = []
    # 1 generate
    if not a.skip_generate:
        if data.exists():
            shutil.rmtree(data)
        _repo.run([_repo.SYN / "gen" / "generator_v7.py", "--out", data] + GEN_ARGS)
    got = (data / "SHA256SUMS.txt").read_text(encoding="utf-8").split("\n"); want = (FIN / "data" / "SHA256SUMS.txt").read_text(encoding="utf-8").split("\n")
    checks.append(("regenerated dataset checksums == frozen SHA256SUMS.txt (4 files)", got == want, [l[:16] + " " + l[66:] for l in got if l]))
    # 2 run + 3 score (subset or all)
    if run.exists():
        shutil.rmtree(run)
    flds = [] if a.all_fields else ["--fields", a.fields]
    _repo.run([_repo.SYN / "eval" / "npact_runner_b.py", "--observed", data / "OBSERVED_trials.csv", "--allowlist", data / "FEATURE_ALLOWLIST.json",
               "--out", run, "--released", _repo.V3, "--workers", a.workers] + flds)
    _repo.run([_repo.SYN / "eval" / "npact_score_b.py", "--decisions", run / "DECISIONS.csv", "--fields", run / "FIELDS.csv",
               "--truth", data / "EVALUATOR_ONLY_potential_yields.csv", "--manifest", data / "design_manifest.json", "--out", run / "SCORES.csv",
               "--observed", data / "OBSERVED_trials.csv", "--released", _repo.V3])
    S, S0 = rows(run / "SCORES.csv"), rows(FIN / "run" / "SCORES.csv")
    bad = [k for k in S if S[k] != S0.get(k)]
    checks.append((f"SCORES rows ({len(S)} field x eps) == frozen data/synthetic/final/run/SCORES.csv", len(S) > 0 and not bad, bad or "identical"))
    F, F0 = rows(run / "FIELDS.csv", ("field_year",)), rows(FIN / "run" / "FIELDS.csv", ("field_year",))
    checks.append(("FIELDS rows == frozen FIELDS.csv", all(F[k] == F0.get(k) for k in F), sorted(F)))
    if not a.all_fields and a.fields == "FY001,FY073":
        D, D0 = rows(run / "DECISIONS.csv", ("field_year", "design_cell_id")), rows(_repo.EXPECTED / "step5" / "DECISIONS_FY001_FY073.csv", ("field_year", "design_cell_id"))
        checks.append(("DECISIONS (600 cells) == expected/step5/DECISIONS_FY001_FY073.csv", D == D0, f"{len(D)} cells"))
    if a.oracle:
        _repo.run([_repo.SYN / "oracle" / "oracle_score_a.py", "--decisions", run / "DECISIONS.csv", "--truth", data / "EVALUATOR_ONLY_potential_yields.csv",
                   "--manifest", data / "design_manifest.json", "--fields", run / "FIELDS.csv", "--out", run / "ORACLE_SCORES.csv"])
        try:
            _repo.run([_repo.SYN / "tools" / "compare_scores_a.py", run / "SCORES.csv", run / "ORACLE_SCORES.csv", run / "COMPARE.json"]); ok = True
        except Exception:
            ok = False
        checks.append(("official scorer == separately written scorer (compare_scores_a)", ok, "COMPARE.json"))
    # 4 tables from the frozen scores
    tab = out / "tables"
    _repo.run([_repo.SYN / "tools" / "final_tables_a.py", FIN / "run" / "SCORES.csv", FIN / "data" / "design_manifest.json", tab])
    for t in ("TABLE_ALL.csv", "TABLE_M.csv", "TABLE_RESPONSE.csv", "TABLE_S.csv"):
        checks.append((f"{t} == frozen data/synthetic/final/tables/{t}", _repo.sha(tab / t) == _repo.sha(FIN / "tables" / t), _repo.sha(tab / t)[:16]))
    # 5 number ledgers of the benchmark
    val = out / "values"
    if val.exists():
        shutil.rmtree(val)
    _repo.run([_repo.SYN / "tools" / "make_syn_values_a.py", val])
    _repo.run([_repo.SYN / "tools" / "make_am1_values_b.py", val, val / "syn_values.tex"])
    for t in ("syn_values.tex", "am1_values.tex"):
        g = (val / t).read_text(encoding="utf-8").splitlines(); e = (_repo.EXPECTED / "step5" / t).read_text(encoding="utf-8").splitlines()
        checks.append((f"{t} == expected/step5/{t} ({len(e)} lines)", g == e, f"{sum(x != y for x, y in zip(g, e))} differing lines"))
    return _repo.report("step5", checks)


if __name__ == "__main__":
    sys.exit(main())

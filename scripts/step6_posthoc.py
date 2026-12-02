"""Step 6: post hoc, exploratory real-field analyses (paper Sec. on real-field evidence; Supplement I; analyses A, C, D, E, F, G, H, I, J).
Thin dispatcher over the ported scripts in npact/posthoc/<analysis>/ (path edits only; every edit is marked [release]).

  python -I -B scripts/step6_posthoc.py list                     what each analysis does, inputs, outputs, runtime, paper element
  python -I -B scripts/step6_posthoc.py run <analysis> [step]    run all steps of <analysis> (or one named step) in order
  python -I -B scripts/step6_posthoc.py check <analysis>         compare the outputs with the frozen copies (where one is shipped); exit 1 if an output is missing

Outputs go to outputs/step6/<analysis>/ (set NPACT_OUT to redirect). Stage-2 scripts read the frozen, sha-pinned stage-1 files in
data/posthoc_inputs/ by default (a fresh stage-1 run writes new .npz/.json files whose checksums differ by their time stamps)."""
import gzip
import json
import math
import os
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
PH = REPO / "npact" / "posthoc"
FROZEN = REPO / "data" / "posthoc"
OUT6 = REPO / "outputs" / "step6"
PY = [sys.executable, "-I", "-B"]

# analysis -> (paper element, runtime, inputs, [(step name, script, args, output files)], frozen comparisons)
A = {
    "feasibility": ("A: outcome-free feasibility map (Fig. 3, ledger U7-FM-*)", "< 1 min",
                    "data/real/runs (design cells, rate atoms, region; yield finiteness only)",
                    [("map", "feasibility/probe_feas.py", ["{out}/feas_map.json"], ["feas_map.json"]),
                     ("transport", "feasibility/probe_transport.py", [], []),
                     ("fixed", "feasibility/probe_fixed.py", [], [])],
                    [("feas_map.json", "A_probes/feas_map.json")]),
    "practical": ("C: practical significance (US$/ha, emissions) and planning lookup (ledger U7-PL-*, U7-EC-*, U7-TODO-ec/em/pl-*)", "~ 1-3 min",
                  "npact/posthoc/practical/y3a_certifiability_exact.py, data/posthoc_inputs/practical/Y3A_CERTIFIABILITY.json.gz",
                  [("lookup", "practical/planning_lookup.py", [], ["PLANNING_LOOKUP.json", "planning_lookup.csv", "planning_min_cells.csv"]),
                   ("tables", "practical/planning_tables_md.py", [], []),
                   ("economics", "practical/economics_environment.py", [], ["ECON_ENV.json"])],
                  [("planning_min_cells.csv", "practical/outputs/planning_min_cells.csv"), ("ECON_ENV.json", "practical/outputs/ECON_ENV.json"),
                   ("PLANNING_LOOKUP.json", "practical/outputs/PLANNING_LOOKUP.json.gz")]),
    "plasmode": ("D: real-field plasmode, 2,688 worlds on the 8 field-years (ledger U7-PM-*)", "summarize < 1 min; selfcheck ~15 min; run ~1.4 h with 12 workers",
                 "data/real, npact/synthetic/gen/generator_v7.py; summarize: data/posthoc/runs/plasmode/PLASMODE_WORLDS.jsonl.gz unless a fresh run exists",
                 [("summarize", "plasmode/summarize_plasmode.py", [], ["PLASMODE_SUMMARY.json", "PLASMODE_BY_FIELD.csv", "PLASMODE_TABLES.md", "PLASMODE_TABLE.tex"]),
                  ("prespec", "plasmode/prespec_lofo.py", [], ["PRESPEC_LOFO.json"]),
                  ("selfcheck", "plasmode/selfcheck.py", ["{out}/SELFCHECK.json"], ["SELFCHECK.json"]),
                  ("run", "plasmode/run_plasmode.py", ["run", "--spec", str(PH / "plasmode" / "PLASMODE_SPEC.md"), "--spec-sha",
                                                       "852f0667f19ade5c72935937e54eeb1c20c49fdd137c72fe1cb46f32bc5765c0", "--reps", "16", "--workers", "12"],
                   ["PLASMODE_WORLDS.jsonl.gz", "PLASMODE_CELLS.jsonl.gz"])],
                 [("PLASMODE_SUMMARY.json", "runs/plasmode/PLASMODE_SUMMARY.json.gz")]),
    "crossseason": ("E: cross-season test henrys 2016 -> 2018 (ledger U7-XS-*)", "stage1 ~1 min, selfcheck ~1 min, stage2 < 1 min (6 workers)",
                    "data/real (henrys 2016 A3 core, DEV pool, henrys 2018 design; stage 2 and selfcheck read H18_OUT_112.csv)",
                    [("stage1", "crossseason/xs_stage1.py", [], ["XS_STAGE1.json", "XS_STAGE1_Q.npz", "XS_STAGE1_CELLS.csv"]),
                     ("selfcheck", "crossseason/xs_selfcheck.py", [], ["XS_SELFCHECK.json"]),
                     ("stage2", "crossseason/xs_stage2.py", [], ["XS_STAGE2.json", "XS_STAGE2_CELLS.csv"])],
                    [("XS_STAGE2.json", "runs/crossseason/XS_STAGE2.json"), ("XS_STAGE2_CELLS.csv", "runs/crossseason/XS_STAGE2_CELLS.csv"),
                     ("XS_SELFCHECK.json", "runs/crossseason/XS_SELFCHECK.json"), ("XS_STAGE1.json", "runs/crossseason/XS_STAGE1.json")]),
    "y4c": ("F: real-yield placebo completion (Y4C), 19 units (ledger U7-Y4C-*)", "exact/report < 1 min; run ~1.5 h with 6 workers; summary needs the original Y4 parts",
            "data/real; exact/report read the frozen data/posthoc/runs/y4c rows/summary unless fresh ones exist; summary/diag need $NPACT_Y4_ORIG (not shipped)",
            [("exact", "y4c/r7_y4c_exact_t1tau.py", [], ["Y4C_EXACT_T1TAU.json"]),
             ("report", "y4c/r7_y4c_report_tables.py", [], ["Y4C_REPORT_TABLES.md", "Y4C_TABLE_S27C.tex"]),
             ("run", "y4c/r7_y4c_runner.py", ["run", "--B", "12", "--M", "4000", "--workers", "6", "--wall-hours", "3.0"], ["Y4C_ROWS_<utc>.jsonl.gz"]),
             ("summary", "y4c/r7_y4c_summary.py", ["<Y4C_ROWS file>"], ["Y4C_SUMMARY.json", "Y4C_TABLES.md"]),
             ("diag", "y4c/r7_y4c_diag_u5.py", [], ["Y4C_DIAG_U5.json"])],
            [("Y4C_EXACT_T1TAU.json", "runs/y4c/Y4C_EXACT_T1TAU.json.gz")]),
    "effect": ("G: design-based yield effect of the cut (real) and equal-depth comparison (ledger U7-G-*)", "real < 1 min; plasmode ~2 min (needs PLASMODE_CELLS)",
               "data/real/runs/a12/henrys2018_prep, data/posthoc_inputs/crossseason; plasmode part: PLASMODE_CELLS.jsonl.gz from a plasmode run (not shipped, 5.6 MB)",
               [("real", "effect/eff_real.py", [], ["EFFECT_REAL.json", "EFFECT_REAL_ROWS.csv"]),
                ("plasmode", "effect/eff_plasmode.py", ["--workers", "12"], ["EFFECT_PLASMODE_COVERAGE.json", "DEPTH.json", "DEPTH_BY_RATE.csv"])],
               [("EFFECT_REAL.json", "runs/effect/EFFECT_REAL.json")]),
    "h18rules": ("H: per-group rule (4) and count-gated rule on henrys 2018 (ledger U7-H18R-*, U7-H18-*)", "stage1 ~1 min, stage2/indep < 1 min, gate_enum ~1 min, gate_search minutes",
                 "data/real; data/posthoc_inputs/henrys2018/H18_GROUP_TABLE.json (step 2 output); stage 2 reads data/posthoc_inputs/h18rules",
                 [("stage1", "h18rules/h18r_stage1.py", [], ["H18R_STAGE1.json", "H18R_STAGE1_Q.npz", "H18R_STAGE1_CELLS.csv"]),
                  ("stage2", "h18rules/h18r_stage2.py", [], ["H18R_STAGE2.json", "H18R_STAGE2_CELLS.csv"]),
                  ("indep", "h18rules/h18r_indep.py", [], ["H18R_INDEP.json"]),
                  ("gate_enum", "h18rules/h18r_gate_enum.py", [], ["H18R_GATE_ENUM.json"]),
                  ("gate_search", "h18rules/h18r_gate_search.py", [], ["H18R_GATE_SEARCH.json"])],
                 [("H18R_STAGE2.json", "runs/h18rules/H18R_STAGE2.json"), ("H18R_GATE_ENUM.json", "runs/h18rules/H18R_GATE_ENUM.json")]),
    "bugcheck": ("I: missing-yield code check (frozen module) and the corrected rule", "< 10 s", "npact/frozen/v3_core.py, npact/evaluation/v3/v3_core.py; data/real henrys 2018 outcome files",
                 [("check", "bugcheck/missing_yield_bugcheck.py", [], ["MISSING_YIELD_BUGCHECK.json", "MISSING_YIELD_CORRECTED.json"])],
                 [("MISSING_YIELD_BUGCHECK.json", "runs/bugcheck/MISSING_YIELD_BUGCHECK.json")]),
    "gamma": ("J: design-tilt tolerance Gamma* = 5/4 (ledger U7-J-*)", "< 1 min",
              "data/posthoc_inputs/h18rules/H18R_STAGE2_CELLS.csv, data/posthoc_inputs/crossseason/XS_STAGE2_CELLS.csv",
              [("main", "gamma/gamma_main.py", [], ["GAMMA.json"]), ("indep", "gamma/gamma_indep.py", [], ["GAMMA_INDEP.json"])],
              [("GAMMA.json", "runs/gamma/GAMMA.json")]),
    "evid": ("rule (3) against the random budget rule, by outcome-free feasibility (Sec. V-C, supplement Table S26); post hoc, exploratory, not blind",
             "< 1 min", "data/posthoc/runs/evid/EVID_WORLDS.csv.gz (per-world extract of the Y1 rows; the raw Y1 files are not shipped)",
             [("budget", "evid/evid_budget.py", ["--worlds", str(FROZEN / "runs" / "evid" / "EVID_WORLDS.csv.gz"), "--out", "{out}"],
               ["EVID_BUDGET.json", "EVID_BUDGET_GROUPS.csv", "EVID_BUDGET_CONFIGS.csv"])],
             [("EVID_BUDGET.json", "runs/evid/EVID_BUDGET.json"), ("EVID_BUDGET_GROUPS.csv", "runs/evid/EVID_BUDGET_GROUPS.csv"),
              ("EVID_BUDGET_CONFIGS.csv", "runs/evid/EVID_BUDGET_CONFIGS.csv")]),
    "evid_gate": ("count-gated pooled rule on 3,000 stored second-generator worlds (supplement Table S27); post hoc, exploratory, not blind",
                  "1-2 min", "data/posthoc/runs/evid_gate/EVID_T4_WORLDS.csv.gz (compact extract of the Y1 cell file; the raw file is not shipped)",
                  [("gate", "evid/gate/evid_gate.py", ["--worlds", str(FROZEN / "runs" / "evid_gate" / "EVID_T4_WORLDS.csv.gz"), "--out", "{out}"],
                    ["EVID_T4.json", "EVID_T4_GROUPS.csv", "EVID_T4_CONFIGS.csv"])],
                  [("EVID_T4.json", "runs/evid_gate/EVID_T4.json"), ("EVID_T4_GROUPS.csv", "runs/evid_gate/EVID_T4_GROUPS.csv"),
                   ("EVID_T4_CONFIGS.csv", "runs/evid_gate/EVID_T4_CONFIGS.csv")]),
}
EXPLICIT = {("feasibility", "transport"), ("feasibility", "fixed"), ("plasmode", "prespec"), ("plasmode", "selfcheck"), ("plasmode", "run"),
            ("y4c", "run"), ("y4c", "summary"), ("y4c", "diag"), ("effect", "plasmode"), ("h18rules", "gate_search")}   # long, or need unshipped inputs
VOLATILE = {"created_utc", "wall_s", "utc", "utc_start", "utc_end", "python", "pins", "inputs", "inputs_sha256", "code_sha256", "script_sha256",
            "lib_sha256", "files_opened_n", "outputs_sha256", "cells_sha256", "summary_script_sha256", "rows_file", "rows_sha256",
            "production_verdict_sha256", "y3a_source_sha256", "stage1_sha256", "meta"}


def out_dir(name):
    return Path(os.environ.get("NPACT_OUT") or (OUT6 / name))


def run(name, only=None):
    od = out_dir(name); od.mkdir(parents=True, exist_ok=True); rc = 0
    for step, script, args, _ in A[name][3]:
        if only and step != only:
            continue
        if not only and (name, step) in EXPLICIT:
            print(f"[skip] {name}/{step}: long or needs inputs that are not shipped; run it explicitly: step6_posthoc.py run {name} {step}")
            continue
        cmd = PY + [str(PH / script)] + [a.replace("{out}", str(od)) for a in args]
        print(">>", " ".join(cmd), flush=True)
        r = subprocess.run(cmd, cwd=str(od)); rc = rc or r.returncode
        if r.returncode:
            print(f"[fail] {name}/{step} exit {r.returncode}"); break
    return rc


def _load(p):
    p = Path(p)
    if p.suffix == ".gz":
        with gzip.open(p, "rt", encoding="utf-8") as f:
            return f.read()
    return p.read_text(encoding="utf-8")


def _cmp(a, b, path=""):
    """differences between two JSON values, ignoring VOLATILE keys; floats equal within 1e-12 (relative)."""
    if isinstance(a, dict) and isinstance(b, dict):
        out = []
        for k in sorted(set(a) | set(b)):
            if k in VOLATILE:
                continue
            if k not in a or k not in b:
                out.append(f"{path}/{k}: missing on one side"); continue
            out += _cmp(a[k], b[k], f"{path}/{k}")
        return out
    if isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            return [f"{path}: length {len(a)} != {len(b)}"]
        return [d for i, (x, y) in enumerate(zip(a, b)) for d in _cmp(x, y, f"{path}[{i}]")]
    if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        if (math.isnan(a) and math.isnan(b)) or a == b or abs(a - b) <= 1e-12 * max(1.0, abs(a), abs(b)):
            return []
        return [f"{path}: {a} != {b}"]
    return [] if a == b else [f"{path}: {str(a)[:60]} != {str(b)[:60]}"]


def check(name):
    od = out_dir(name); bad = 0
    for mine, frozen in A[name][4]:
        p, q = od / mine, FROZEN / frozen
        if not p.exists():
            print(f"[not run] {mine}"); bad += 1; continue
        if mine.endswith(".json"):
            a, b = json.loads(_load(p)), json.loads(_load(q))
            if name in ("evid", "evid_gate"):        # the stored "checks" also hold checks against the raw Y1 files, which the compact run cannot repeat
                raw = sorted(set(b["checks"]) - set(a["checks"])); b["checks"] = {k: v for k, v in b["checks"].items() if k not in raw}
                print("[note] checks against unshipped raw files, stored but not rerun:", ", ".join(raw))
            if name == "bugcheck":                   # the stored output names the archived module; the released frozen copy has a redacted name in its docstring
                print(f"[note] v3_core_sha256 not compared: stored {b.pop('v3_core_sha256')[:8]} (archived original), here {a.pop('v3_core_sha256')[:8]} (released copy)")
            d = _cmp(a, b)
        else:
            d = [] if _load(p).replace("\r\n", "\n") == _load(q).replace("\r\n", "\n") else ["text differs"]
        print(("[PASS] " if not d else "[DIFF] ") + f"{mine} vs data/posthoc/{frozen}" + ("" if not d else f": {len(d)} differences, e.g. {d[:3]}"))
        bad += bool(d)
    return 1 if bad else 0


def main():
    if len(sys.argv) < 2 or sys.argv[1] not in ("list", "run", "check"):
        print(__doc__); return 2
    if sys.argv[1] == "list":
        for k, (paper, rt, inp, steps, _) in A.items():
            print(f"\n== {k}: {paper}\n   runtime: {rt}\n   inputs : {inp}")
            for step, script, args, outs in steps:
                print(f"   {step:11s} python -I -B npact/posthoc/{script} {' '.join(args)}  ->  {', '.join(outs) or 'stdout only'}")
        print("\nOutputs: outputs/step6/<analysis>/ (NPACT_OUT overrides). Default 'run <analysis>' runs the short steps; long ones by name.")
        return 0
    name = sys.argv[2] if len(sys.argv) > 2 else None
    if name not in A:
        print("analysis must be one of:", ", ".join(A)); return 2
    if sys.argv[1] == "run":
        return run(name, sys.argv[3] if len(sys.argv) > 3 else None)
    return check(name)


if __name__ == "__main__":
    sys.exit(main())

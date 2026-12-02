# Test record

**Release 1.1.0, corrected module** (`v3_core.py` sha256 `e02f363d…` at the time of this table; the code of the released file is the same, see "Re-run after the project name was removed"). All steps below ran again on 3 Dec 2026, on a fresh copy of this repository made without `outputs/` and without the unpacked generator files. CPython 3.12.10 with the pinned packages of `requirements.txt` (numpy 2.2.6, pandas 2.3.3, scipy 1.15.3, scikit-learn 1.7.2, matplotlib 3.10.8; lightgbm not installed), Windows 11 (x64). `expected/` is unchanged since 1.0.0 (apart from the creation date inside `step8/FigFeasMap.pdf`), so in every step that calls the module, the output of the corrected module is compared with the output of the frozen one. Steps `gamma`, `practical`, `effect` (real part), `evid`, `evid_gate`, 7 and 8 do not call the rules of `v3_core.py`; their results say nothing about the correction. Where a step only summarizes frozen rows (`plasmode`, Table IV in step 4, the Amendment-1 values), the rows still come from the frozen module.

**Order of the work.** The long re-run used a copy made before the documentation, `protocols/`, `run_manifests/` and the analyses `evid` and `evid_gate` were added. The method code, the pins, the tests and the data did not change afterwards (file comparison). The later changes to code are the docstring of `npact/posthoc/_paths.py` and the two new entries in `scripts/step6_posthoc.py`. `evid` and `evid_gate` ran in later fresh copies.

**Wall times** were measured on a fully loaded machine (100% CPU from unrelated jobs). They are much longer than on an idle desktop; see `README.md`.

**How to read the table.** Every command below was `python -I -B <script>` from the repository root. A step passes only if every check prints `[PASS]` and the script exits with 0. The checks are listed in each script's docstring and written to `outputs/<step>/CHECKS.json`. No `__pycache__` folder was created.

| Step | Command | What was compared | Result | Wall time |
|---|---|---|---|---|
| T | `tests/test_missing_yield.py` | The first seven tests of the missing-yield correction. (1) Toy example, rules (3), (4) and (5), NaN and −inf: the corrected module counts a failure. (2) The same check fails on the frozen module. (3) 3,000 random instances with complete yields: identical thresholds and decisions in both modules. (4) 500 instances with missing yields away from the recommended rate: identical. (5) 1,000 instances with random missing yields: the corrected module equals the definition, and rule (3) equals an exact-fraction recomputation. (6) Module checksums. (7) AST comparison: only the two `fail =` statements differ. `--module frozen` exits with 1, as it should. | PASS (7/7) | 57 s |
| 1 | `scripts/step1_rule3_toy.py` | Rule (3) and rule (4) of `v3_core.py` against exact fractions. Floor 13/66, so the smallest margin is certified. One observed failure, so λ̂ moves to the next margin. henrys 2018 counts give floor 9/44 = 0.2045 > 0.20, so λ̂ = ∞. Rule (4) gives 1/6 and 1/1. Output equals `expected/step1/STEP1_TOY.json`. | PASS (5/5) | 118 s |
| 2 | `scripts/step2_h18_groups.py` | `H18_GROUP_TABLE.json` is byte-identical to the archived file (sha256 `1dfcfbe3…`): 74 CAL cells, 27 recommended a lower rate, groups (k, u) = (5, 21) and (0, 1), floor 9/44 = 0.2045, λ̂ re-derived = logged = ∞. | PASS (4/4) | 22 s |
| 3 | `scripts/step3_h18_verdict.py` | The full production analysis of henrys 2018 (two 64-order ensembles). Every field equals the archived `H18_VERDICT.json` except run provenance (file path, wall time, date): δ = 3.3069, ε = 0.10 infeasible by design, ε = 0.20 λ̂ = ∞, nothing prescribed, INCONCLUSIVE, ensembles agree. | PASS (3/3) | 906 s |
| 4 | `scripts/step4_simulation.py` | (a) One confirmatory world (H2, `A-field:sec1east_2017\|D2\|K0_base`, rep 1005, arm T) was regenerated and analysed. Its R_cert of rule (3) is 0.057971… (ε = 0.10) and 0.101449… (ε = 0.20), equal to the archived `validity.csv` values. (b) `A12_SLOTS.csv` (Table IV slot values) and `A12_DECISION.json` were rebuilt from `A12_INFER.json` and are identical to `expected/step4/`. | PASS (4/4) | 349 s |
| 5 | `scripts/step5_synthetic.py --oracle` | **Data:** all 108 fields regenerated; the checksums of OBSERVED, EVALUATOR_ONLY, manifest and allow-list equal the frozen `SHA256SUMS.txt`. **Fields:** FY001 and FY073 were run and scored; DECISIONS (600 cells), FIELDS and SCORES rows equal the frozen files, and the official and clean-room scorers agree. **Derived outputs:** TABLE_M/S/ALL/RESPONSE equal the frozen tables; `syn_values.tex` (402 values) and `am1_values.tex` (313 values) equal `expected/step5/`. | PASS (11/11) | 752 s |
| 6 gamma | `scripts/step6_posthoc.py run gamma`, `check gamma` | `GAMMA.json` equals the frozen copy (Γ* = 5/4). | PASS | 19 s |
| 6 feasibility | `run feasibility`, `check feasibility` | `feas_map.json` equals `data/posthoc/A_probes/feas_map.json`. | PASS | 33 s |
| 6 practical | `run practical`, `check practical` | `planning_min_cells.csv`, `ECON_ENV.json` and `PLANNING_LOOKUP.json` equal the frozen copies (planning self-test passed). | PASS | 30 s |
| 6 plasmode | `run plasmode` (summary of the frozen 2,688 worlds), `check plasmode` | `PLASMODE_SUMMARY.json` equals the frozen copy. | PASS | 23 s |
| 6 crossseason | `run crossseason` (stage 1, self-check, stage 2), `check crossseason` | `XS_STAGE1.json`, `XS_SELFCHECK.json`, `XS_STAGE2.json` and `XS_STAGE2_CELLS.csv` equal the frozen copies. | PASS | 420 s |
| 6 y4c | `run y4c` (exact check and report tables), `check y4c` | `Y4C_EXACT_T1TAU.json` equals the frozen copy. | PASS | 24 s |
| 6 effect | `run effect` (real part), `check effect` | `EFFECT_REAL.json` equals the frozen copy. | PASS | 749 s |
| 6 h18rules | `run h18rules` (stage 1, stage 2, independent check, gate enumeration), `check h18rules` | `H18R_STAGE2.json` and `H18R_GATE_ENUM.json` equal the frozen copies. | PASS | 681 s |
| 6 bugcheck | `run bugcheck`, `check bugcheck` | The frozen module gives the archived `MISSING_YIELD_BUGCHECK.json` (missing = success, toy threshold 1). The corrected module treats both encodings as failures (toy threshold 10). | PASS | 13 s |
| 6 evid | `run evid`, `check evid` | `EVID_BUDGET.json`, `EVID_BUDGET_GROUPS.csv` and `EVID_BUDGET_CONFIGS.csv` equal the stored files. **Left out:** three entries of the stored `checks` block (`input_hashes`, `max_abs_diff_vs_Y1_SUMMARY`, `max_abs_diff_per_config_D_vs_Y1_SUMMARY`). They compare with raw Y1 files that are not shipped, so they were not rerun. | PASS (3/3) | 2 s |
| 6 evid_gate | `run evid_gate`, `check evid_gate` | `EVID_T4.json`, `EVID_T4_GROUPS.csv` and `EVID_T4_CONFIGS.csv` equal the stored files. **Left out:** one entry of the stored `checks` block (`rules_3_and_4_against_stored_rows`), for the same reason. | PASS (3/3) | 29 s |
| 7 | `scripts/step7_ledger.py` | `updates_values.tex` (323 lines, U7-* keys, including `U7-H18-floor` = 0.2045) is identical line by line to the R7 manuscript ledger in `expected/step7/`. | PASS (2/2) | 2 s |
| 8 | `scripts/step8_figure.py` | The plotted values equal `expected/step8/FIG_VALUES.json` (henrys 2018 actual groups P_feas 0.3136 / 0.00075). `FigFeasMap.pdf` is identical to the manuscript figure apart from the creation date and its cross-reference offset. | PASS (2/2) | 11 s |
| 6 extra | `run feasibility transport`, `run h18rules gate_search` | No stored copy is shipped. Compared with the development archive: the 8 result lines of `transport` (timings left out) and `H18R_GATE_SEARCH.json` are identical. | PASS | 686 s |
| 5 full | `scripts/step5_synthetic.py --all-fields --workers 6 --oracle` | All 108 fields run and scored again with the corrected module: all 216 SCORES rows and 108 FIELDS rows equal the frozen files. The other checks are those of step 5, without the 600-cell DECISIONS check, which exists only for the two-field run. | PASS (10/10) | 1161 s |

**Comparison rules.** Comparisons are exact: byte checksums, string equality of CSV rows, or equality of parsed JSON. The only fields left out are the run's own timestamp, wall time and file path. The step-6 `check` commands also ignore timing and provenance fields.

## Re-run after the project name was removed (the released files)

The table above was recorded before a project name was replaced by `PROJ` (see `CHANGELOG.md`). At that time `v3_core.py` was `e02f363d…` (corrected) and the frozen file was the archived original `8d22507c…`. The released files are `4ef7c2b3…` (corrected) and `08e6fe25…` (frozen copy). The released frozen copy equals the archived original except for the redacted name in the docstring (line 1): lines 2 to the end are byte-identical, and the AST without docstrings is identical. This was checked against the archived file. `test_frozen_copy_has_the_code_of_the_archived_original`, the eighth test, repeats it with checksums recorded from that file.

All steps below ran in a fresh copy of the released code and data; only this file was written afterwards. Every comparison passed, so the outputs are unchanged.

| Step | Checks passed | Wall time |
|---|---|---|
| Regression tests | 8/8 | 28 s |
| Same, `--module frozen` (must fail) | exit 1, 0/8, as intended | 3 s |
| Step 1 | 5/5 | 3 s |
| Step 2 | 4/4 | 4 s |
| Step 3 | 3/3 | 219 s |
| Step 4 | 4/4 | 15 s |
| Step 5, two fields, without `--oracle` | 10/10 | 51 s |
| Step 5, two fields, `--oracle` | 11/11 | 38 s |
| Step 6 `gamma` (run, check) | 1/1 | 1 s |
| Step 6 `feasibility` (run, check) | 1/1 | 2 s |
| Step 6 `practical` (run, check) | 3/3 | 6 s |
| Step 6 `bugcheck` (run, check) | 1/1 | 3 s |
| Step 6 `evid` (run, check) | 3/3 | 4 s |
| Step 6 `evid_gate` (run, check) | 3/3 | 4 s |
| Step 6 `h18rules` (run, check) | 2/2 | 108 s |
| Step 6 `plasmode` (run, check) | 1/1 | 4 s |
| Step 6 `crossseason` (run, check) | 4/4 | 89 s |
| Step 6 `y4c` (run, check) | 1/1 | 2 s |
| Step 6 `effect` (run, check) | 1/1 | 124 s |
| Step 7 | 2/2 | 1 s |
| Step 8 | 2/2 | 2 s |

Not repeated after the name removal: step 5 `--all-fields`, `feasibility transport` and `h18rules gate_search`. The checksum pins of `r7_y4c_runner.py`, `run_plasmode.py`, `npact_runner_cmp_a.py`, `npact_score_cmp_a.py`, `npact_skill_a.py` and `eff_plasmode.py`, which these steps do not reach, were compared with the files and hold.

## Not re-run with the corrected module

For these runs the only evidence is the equivalence test: with complete yields both modules return the same thresholds and decisions (3,000 random instances), and the yields in these runs are complete.

- **Controlled simulation:** the 60-configuration confirmatory A12 study and the 385-configuration first-generator grid (the A12 study took about 16 h on 20–22 workers). Step 4 reruns one world with the corrected module and rebuilds Table IV from the frozen inference.
- **Long post hoc runs:** `plasmode run` (about 1.4 h, 12 workers; its 2,688 worlds are summarized from the frozen rows), `plasmode selfcheck`, `y4c run` (about 1.5 h, 6 workers), the original placebo (Y4) and the other r6 simulations.
- **Amendment-1 synthetic fields:** the values were recomputed from the frozen scores; the runs were not repeated.

## Not runnable from this repository

- `y4c summary` and `y4c diag` (they need the original Y4 per-draw files) and `effect plasmode` (it needs `PLASMODE_CELLS.jsonl.gz`, written by `plasmode run`).
- `evid_check.py` and `evid_gate_check.py` (they need the raw Y1 files). Their stored outputs are `EVID_CHECK.json` and `EVID_T4_CHECK.json`.
- **Extraction of the derived real-field files from the raw public data.** The raw data are not redistributed; the extraction modules are included for provenance.

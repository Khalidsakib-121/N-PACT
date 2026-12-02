# Changelog

## 1.1.0 (3 Dec 2026)

### Correction: a missing yield at the recommended rate is a failure

**Error.** In rules (3), (4) and (5), `npact/evaluation/v3/v3_core.py` scored a calibration cell that was observed at its recommended rate but had no recorded yield as a *success*. Amendment A12 (section 9, item 1) and Proposition S32 require a *failure*. The filter `np.isfinite(Y)` removed the failure for both encodings of a missing yield (NaN and −inf).

**Change.** Two statements; everything else in the module is unchanged apart from comments and docstrings. The line numbers are kept, because archived outputs cite them.

| Line | Function | Frozen | Corrected |
|---|---|---|---|
| 217 | `_fc_cells` (rules (3) and (4)) | `fail = O & np.isfinite(Y) & (Y < tau)` | `fail = O & ~(np.isfinite(Y) & (Y >= tau))` |
| 275 | `crc_restricted` (rule (5)) | `fail = np.isfinite(Y[O]) & (Y[O] < tau[O])` | `fail = ~(np.isfinite(Y[O]) & (Y[O] >= tau[O]))` |

| Module | SHA-256 |
|---|---|
| Archived frozen original (all archived runs used it; not shipped) | `8d22507c958a599a0308f2683537b5b531c311381c64781dacb76e8ae301531a` |
| `npact/frozen/v3_core.py` (released copy: equals the archived original except for a redacted name in the docstring) | `08e6fe2593c928edb103804a35ebffb5347a56d8a8628f3e18d5b2904c9385a9` |
| `npact/evaluation/v3/v3_core.py` (corrected; same redacted name) | `4ef7c2b31679fc7a6e57461f535c0ebdd26b07669402c4f9d787cc87144f2653` |

**Effect on reported results: none.** In every analysis that applied a rule to recorded yields, no calibration cell observed at its recommended rate had a missing yield. henrys 2018 has no missing yield. Its 5 m sensitivity has three, at or above the standard rate, which is never a recommended lower rate. Earlier field-years drop missing yields before the rule. Simulated, synthetic and plasmode yields are complete.

**Evidence.**
- `tests/test_missing_yield.py`: the missing-yield check fails on the frozen module and passes on the corrected one, for rules (3), (4) and (5) and both encodings. On 3,000 random instances with complete yields, both modules return identical thresholds and decisions.
- The steps in `TESTS.md` were re-run with the corrected module and match `expected/` and `data/posthoc/`.
- The long simulations were **not** re-run. For them the evidence is the equivalence test, because their yields are complete.

**Not changed, and why.**
- `ht_terms` (inverse-probability comparators) counts a missing yield as zero loss. Proposition S32 does not cover these comparators, and the paper states no missing-yield rule for them. Every caller passes complete yields (`FieldData.Y` is documented as finite). Do not use it with missing yields.
- `per_dose_cqr` calibrates prediction bands on recorded yields only. It is not one of rules (3)–(5).
- `v3_a12_h18*.py`, `r5_h18_group_table.py` and `h18r_stage2.py` pass −inf for a missing yield and document it as a failure. With the corrected module this is now what happens, so these files did not need a change.
- `r6_y4_placebo_v3.py` and `r6_y4_rules.py` stay byte-identical, because other files pin them. The pin on `8d22507c` inside `r6_y4_placebo_v3.py` is in its `main()`. That production run cannot start here, because its source files are at paths that are not shipped. Only its functions are imported.

**Checksum pins.** Each live pin now requires exactly the corrected module and is marked `[release 1.1.0]`: `xs_common.py`, `plasmode_lib.py`, `r7_y4c_runner.py`, `npact_runner_b.py`, `npact_score_b.py`, `npact_score_cmp_a.py`, `npact_skill_a.py`. Two files pin an edited file and were updated: `npact_runner_cmp_a.py` and `eff_plasmode.py`. Specifications, logs and run records keep `8d22507c`: they state what the past runs used.

### Project name removed for anonymous review
A project name was replaced by `PROJ` in 16 files (comments, docstrings, documents, log text, folder names, two file names listed in a manifest, and the HTTP User-Agent string in `v3_covariates.py`). In `V3_amendment_A5` a benchmark name next to it was replaced too, and one sentence on citing an earlier manuscript version was redacted.
- **Frozen module.** The released copy differs from the archived original only in line 1, inside the docstring. Lines 2 to the end are byte-identical, and the AST without docstrings is identical. Both were checked against the archived file; `tests/test_missing_yield.py` repeats the check with checksums recorded from it.
- **Records.** `protocols/SOURCE_RECORD.json` gives, for each changed file that comes from the archive, the sha256 of the archived original and of the released copy. Records that state `8d22507c` are unchanged.
- **Pins.** The live pins name the new checksums. `xs_common.py`, `r7_y4c_runner.py` and `run_plasmode.py` keep the logged checksum of their specification for the records and check the shipped file against its own checksum.
- **Renamed files:** `V3_protocol`, `V3_amendment_A5`, `V3_amendment_A12` and `CODE_MANIFEST_R6` now carry `.redacted`.
- `check bugcheck` prints the module checksum as not compared: the stored output names the archived module. Every other field is compared.

### Other changes
- `step6_posthoc.py check <name>` now exits with 1 when an output is missing (it exited with 0). Its list prints Table S26 and Table S27.
- `expected/step8/FigFeasMap.pdf` has a fixed UTC creation date. Step 8 ignores this date when it compares.
- Removed `npact/posthoc/crossseason/verify_integrator.py`: no step called it, and it could not run without an argument.
- `npact_runner_cmp_a.py` pinned the pre-release checksum of `npact_runner_b.py` (`fa3b7d5f`), so it could not start in 1.0.0. Fixed.
- `xs_rule.py`: the docstring said that the archived run scored a missing yield as a failure in the rule. That was wrong for that run; the docstring now says so.
- `missing_yield_bugcheck.py` examines the frozen module, as the archived check did, and then runs the same example on the corrected module. The archived output is now shipped and compared.
- `step1_rule3_toy.py` compares every field except the recorded module checksum. `expected/` was not changed, except the PDF date below.
- Added the post hoc analysis `evid` (rule (3) against the random budget rule, grouped by outcome-free feasibility): code and redacted specification in `npact/posthoc/evid/`, stored outputs in `data/posthoc/runs/evid/`, command in step 6. The compact run reads a per-world extract. The stored `checks` block of `EVID_BUDGET.json` has three more entries (`input_hashes`, `max_abs_diff_vs_Y1_SUMMARY`, `max_abs_diff_per_config_D_vs_Y1_SUMMARY`) that need the raw Y1 rows. `check evid` prints them as not rerun and compares everything else.
- Added the post hoc analysis `evid_gate` (count-gated pooled rule on stored second-generator worlds): `npact/posthoc/evid/gate/`, `data/posthoc/runs/evid_gate/`, command in step 6. One stored `checks` entry of `EVID_T4.json` (`rules_3_and_4_against_stored_rows`) needs the raw rows and is not rerun. The validation script is not shipped, because it needs the full simulation project; its output `T4_VALIDATION.json` is.
- Added `T1_COVERAGE.csv` and `T1_COVERAGE_GEN2.csv`, the record behind the coverage count. The classifying script is not shipped: it reads the development archive.
- Added: `protocols/`, `run_manifests/`, `tests/`, `tools/make_release_manifest.py`, `RELEASE_MANIFEST.json`, `VERSION`, `.gitattributes`.

## 1.0.0 (2 Dec 2026)
First anonymized reviewer repository.

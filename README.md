N-PACT: design-based risk control for learned nitrogen prescriptions — code and data
Code and data for "N-PACT: Design-Based Risk Control for Learned Nitrogen Prescriptions" (submitted to IEEE Transactions on Artificial Intelligence). Release version: `VERSION`. Changes: `CHANGELOG.md`. Test record: `TESTS.md`.
The method was called CertiN while the code was written. Module and policy names still say CertiN or V3 (`V3-CRC` = rule (3)), because later code pins their checksums. `PROJ` stands for a project name that was removed for anonymous review.
Quick start for reviewers
CPython 3.12, 64-bit (tested: 3.12.10 on Windows 11). Run every command from the repository root. Keep the clone path short on Windows.
```
pip install -r requirements.txt                        # do NOT install lightgbm: it would switch the learner
python -I -B tools/make\_release\_manifest.py --check    # files = RELEASE\_MANIFEST.json, prints the release digest
python -I -B tests/test\_missing\_yield.py               # missing-yield regression tests, about 15 s
python -I -B scripts/step1\_rule3\_toy.py                # rules (3) and (4) on a worked example
python -I -B scripts/step2\_h18\_groups.py               # henrys 2018: groups, counts, floor 0.2045
python -I -B scripts/step3\_h18\_verdict.py              # henrys 2018: full frozen verdict, 2-6 min
```
Each step prints `\[PASS]`/`\[FAIL]` per check, writes to `outputs/`, and exits with 0 only if all checks pass.
From paper elements to commands
`S x.py` stands for `python -I -B -W ignore scripts/x.py`. Runtimes are for one core of an idle desktop.
Paper element	Command	Level
Rules (3) and (4), worked example	`S step1\_rule3\_toy.py` (2 s)	recomputed
Table II, henrys 2018: counts, floor 9/44 = 0.2045	`S step2\_h18\_groups.py` (5 s)	recomputed from the logged cell table
Table II, henrys 2018: verdict (ε = 0.10 infeasible by design; ε = 0.20 no cut)	`S step3\_h18\_verdict.py` (2–6 min)	recomputed from the derived field files, learner included
Table II, earlier field-years; Fig. 2	–	ledger values only; the cell data are in `data/real/`
Fig. 3 (feasibility map)	`S step6\_posthoc.py run feasibility`, then `S step8\_figure.py` (1 min)	recomputed
Tables III and IV (controlled study)	`S step4\_simulation.py` (1 min)	one world recomputed; the table is rebuilt from the frozen inference `A12\_INFER.json`
Table V (budget rule); Table VII (numbers)	–	ledger values only, except three numbers recomputed by the next row
Section V-C, budget rule by feasibility group; supplement Table S26 (post hoc, exploratory, not blind)	`S step6\_posthoc.py run evid`, then `check evid` (< 1 min)	recomputed from a per-world extract, `EVID\_WORLDS.csv.gz`; also gives the pooled savings 4.83 and 7.09 kg N/ha and the count 18 of 24 of Table V
Supplement Table S27, count-gated pooled rule on 3,000 stored second-generator worlds (post hoc, exploratory, not blind)	`S step6\_posthoc.py run evid\_gate`, then `check evid\_gate` (1–2 min)	recomputed from a compact extract, `EVID\_T4\_WORLDS.csv.gz`; `npact/posthoc/evid/gate/NOTES.txt` says what was validated and how
Coverage of the 385 first-generator configurations by Theorem 1 (strict count 259; supplement Table S8)	–	record only: `data/posthoc/runs/evid/T1\_COVERAGE.csv`; `T1\_COVERAGE\_GEN2.csv` for the second generator. Use the column `reason\_code` for the strict 259; the column `coverage` also counts the 15 of limitation 3
Fig. 4, Table VI and the synthetic-benchmark tables of the supplement	`S step5\_synthetic.py` (1 min); all 108 fields: `--all-fields --workers 6` (5 min)	data regenerated; fields rerun and rescored; tables and 715 ledger values recomputed
Post hoc real-field analyses: plasmode, cross-season, placebo completion, yield effect, rule (4) and count gate, planning and economics, design tilt	`S step6\_posthoc.py run <name>`, then `check <name>`; `list` shows all names and runtimes	recomputed, or rebuilt from the frozen rows where the run is long
Ledger of the R7 post hoc numbers (`U7-\*`)	`S step7\_ledger.py` (10 s)	recomputed from `data/posthoc/`; the later `U8-\*` lines are not built by this step
Missing-yield handling (Proposition S32)	`tests/test\_missing\_yield.py`; `S step6\_posthoc.py run bugcheck`	recomputed
Table I summarizes the other elements, and Fig. 1 is a diagram. `data/posthoc/claims\_values.tex.gz` lists the earlier printed numbers with their source files.
Full simulation runs (the controlled study took about 16 h on 20–22 workers; not part of the tests): `S step4\_simulation.py --commands` prints the commands.
Long or input-dependent post hoc steps are skipped by default and run by name: `run plasmode run` (about 1.4 h, 12 workers), `run y4c run` (about 1.5 h, 6 workers), `run plasmode selfcheck` (needs step 5 `--all-fields`; set `NPACT\_V7\_FINAL`). `y4c summary`, `y4c diag` and `effect plasmode` need files that are not shipped.
Contents
Path	Content
`scripts/`	One script per step. They set paths, call the code and compare with `expected/`.
`npact/evaluation/`	Method and pipeline. `v3/v3\_core.py` holds rules (3) `crc\_fixedcount`, (4) `crc\_fixedcount\_percell` and (5) `crc\_restricted`.
`npact/frozen/v3\_core.py`	The frozen module of the archived runs. This released copy (sha256 `08e6fe25…`) equals the archived original (sha256 `8d22507c…`) except for a project name in the docstring (line 1), removed for anonymous review. The executable code is identical (`tests/test\_missing\_yield.py`). Only the tests and the bug check load it.
`npact/shared/`, `npact/synthetic/`, `npact/posthoc/`, `npact/ledger/`	Simulation generator; synthetic benchmark; post hoc analyses with their specifications; number ledger.
`protocols/`, `run\_manifests/`	See the next section.
`data/`	Derived field files, frozen simulation and synthetic outputs, frozen post hoc outputs.
`expected/`	Reference outputs. Not changed since 1.0.0, except the creation date inside `step8/FigFeasMap.pdf` (now a fixed UTC date).
`tests/`, `tools/`	Regression tests; release-manifest tool.
Archived modules are byte copies, except lines marked `\[release]` (paths) or `\[release 1.1.0]` (the correction and its pins), and except the files in which a project name was replaced by `PROJ`. `protocols/SOURCE\_RECORD.json` lists those files with the sha256 of the archived original and of the released copy.
Protocols and run manifests
Frozen protocol and amendments: `protocols/V3\_protocol.redacted.md` and `V3\_amendment\_A0` to `A12\_M1`. A1 and A1c have no separate file in the archive; `GENERATOR\_SPEC.md` names them in its title. Also the rules written before outcomes (`V3\_FROZEN\_RULES\_cells\_covariates.md`, `V3\_EVAL\_LOG.redacted.md.gz`) and the inference rulings `DEV\_R4\_38\*`.
Post hoc specifications: `protocols/r5\_specs/` and `protocols/r6\_specs/`. Three r6 specifications that code reads are in `npact/shared/protocols/r6\_specs/`. The R7 specifications are in `npact/posthoc/\*/\*\_SPEC.md`, with `npact/posthoc/UPDATES\_FREEZE\_LOG.md`. The budget-rule analysis has `npact/posthoc/evid/EVID\_SPEC.redacted.md` (one role word removed), the gated-rule analysis has `npact/posthoc/evid/gate/EVID\_SPEC\_T4.md`, and both are logged in `npact/posthoc/evid/EVID\_FREEZE\_LOG.md`. That log also records one relaxed validation condition: rule (4) could not be compared with stored cell decisions, because none were stored. The synthetic-benchmark protocol is in `npact/synthetic/protocol/`.
Old numbers: table and section numbers inside specifications, logs and code comments are those of earlier drafts. "Table S21" in the frozen EVID specifications is Table S25 in the submitted supplement.
Decision log: `V3\_FREEZE\_LOG\_EXTRACT.md` holds every log row that contains the checksum of a file shipped here, or of its archived original (149 of 3,666 rows, verbatim). The full log (1,526,911 bytes, sha256 `9d019265…`, in full in `SOURCE\_RECORD.json`) is not included. Most of it is free-text working notes on the manuscript and packaging, which could not be anonymized safely.
Redactions: a redacted protocol, log or manifest has `.redacted` in its name. Local paths were replaced; in three files a phrase that could identify the authors was also removed (`V3\_amendment\_A4`, `V3\_amendment\_A5`, `EVID\_SPEC`). A project name was replaced by `PROJ` in 16 files. Code and specification files that code imports or reads keep their file names. `protocols/SOURCE\_RECORD.json` gives the sha256 of the archived original and of the copy for each added file, and for each older copy that differs from the archive (line endings, local paths).
Run manifests: `run\_manifests/` holds run headers, post-run checks and code checksums of the production runs. `CODE\_MANIFEST\_R6.redacted.json.gz` is the manifest of the full development archive, whose digest starts with `a521b554295f`. In this copy two file names were changed (`PROJ`), so that digest belongs to the original. It is not the digest of this release; that one is in `RELEASE\_MANIFEST.json`.
Role terminology: "Developer", "Evaluation", "Oracle", "Literature" and "Manuscript" denote working sessions rather than individual people. Several sessions are referred to as "agents" in the archived records. "PI" denotes the author who directed these sessions. An "Oracle" or "clean-room" check denotes a separately written re-implementation for computational verification, not a replication by a separate team.
Known limitations
Missing yields (corrected in 1.1.0). Rules (3)–(5) in the archived runs scored a missing yield at the recommended rate as a success. No reported result changes; `CHANGELOG.md` gives the scope and the evidence. The long simulations were not re-run with the corrected module.
D5 layouts come from an approximate sampler. Rule (5) uses swap weights for a uniform law on admissible layouts. Most simulated D5 worlds were drawn by a swap-chain sampler with a different law. These runs are empirical checks, not cases of Theorem S14. Only the small exact enumerations and the exact-law rerun (Y6b, four configurations) use the stated law.
Theorem 1 does not cover all 385 configurations. `T1\_COVERAGE.csv` classifies them from the code; this classification had no frozen specification. Strictly covered: 259 (252 `T1\_BASE`, 7 `T1\_K9\_D2`). Another 15 need a short extra argument (7 `T1\_K9\_D1`, 8 `T1\_K7\_BUFFER`). The other 111 are covered by neither theorem: 77 D5, 20 with interference (K7) and 14 with ignored strata (K9). For these the simulation is only an empirical check.
K9 pooling. Seven first-generator D5 configurations (knob `K9\_wrong\_pi`) ignore the count strata by design of the knob. Swaps can then cross strata, so the weights are not the design's weights even under the exact law. These seven are outside Theorem S14 but are among the 385 reported configurations.
Comparators assume complete yields. `ht\_terms` would count a missing yield as zero loss.
Not reproducible from this repository alone: items marked "ledger values only" or "record only" above, the full per-world simulation rows, `evid\_check.py`, `evid\_gate\_check.py`, the validation behind `T4\_VALIDATION.json`, and four stored entries of the `checks` blocks in `EVID\_BUDGET.json` (three) and `EVID\_T4.json` (one) (they need raw rows; `check evid` and `check evid\_gate` name the entries and compare everything else), the original placebo (Y4) draws, and the extraction from raw data.
Driver version. The first simulation stage ran with an earlier `v3\_sim\_driver.py` (`8eb0abae`, see `run\_manifests/SIM\_stage1\_RUN\_META.json`). The shipped file (`3e381916`) is the stage-2 version. The evaluation log says that, before the stage-2 launch, the driver gained `--grid`, `--ufeat` and `--supp`, "logic unchanged".
Data sources
Raw data are not redistributed.
OFPEDATA: P. B. Hegedus and B. D. Maxwell, R data package 1.1.0, https://github.com/paulhegedus/OFPEDATA, commit `ae70c5d8ad4fe154fd4b746a7ec43f3031a6e0a9`. Put the files in `npact/07\_literature/open\_db\_sweep/`. The package documentation gives the 2018 as-applied rate both as urea product (lb/ac) and as lb N/ac; the article reports both readings.
Sentinel-2 L2A (Copernicus, ESA) and Landsat 8/9 Collection 2 L2 (USGS): Microsoft Planetary Computer, collections `sentinel-2-l2a` and `landsat-c2-l2`.
Copernicus GLO-30 DEM (ESA): https://copernicus-dem-30m.s3.amazonaws.com/.
Extraction from raw data also needs `requirements-extraction.txt`. `data/real/Y4\_SOURCE\_MANIFEST.json` gives the checksums of the derived files. The 108 synthetic fields (36 MB) are regenerated by step 5 and checked against `data/synthetic/final/data/SHA256SUMS.txt`; the 72 Amendment-1 fields regenerate with the command in the step 5 docstring.
License and citation
MIT (`LICENSE`), © N-PACT authors. Derived data remain under the providers' terms. Cite the article; the full citation will be added after review. Selected archival identifiers were redacted for review, as described above.

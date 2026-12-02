"""Repository-relative locations for the post hoc analyses of step 6 (new helper of the code release; no analysis logic).

Every ported post hoc script imports this module instead of the absolute paths of the original work folders.
  V3, R6        frozen modules (npact/evaluation/v3, npact/evaluation/r6); byte copies, except v3_core.py (corrected in 1.1.0; a name removed) and v3_covariates.py (a name removed)
  REAL, RUNS    derived real-field data (data/real = the relayed y4_source tree: Y4_SOURCE_MANIFEST.json + runs/...)
  V4X, PREP     data/real/runs/a12/v4_real_export, data/real/runs/a12/henrys2018_prep
  FROZEN        frozen post hoc outputs (data/posthoc, read by the ledger of step 7)
  FROZEN_IN     frozen intermediate files that a later stage reads with a pinned sha (data/posthoc_inputs)
  out_dir(a)    output folder of analysis a: $NPACT_OUT if set, else outputs/step6/<a>
redirect() points the hard-wired data locations of the frozen modules (r6_y4_placebo_v3.SRC / MAN / PY35, v3_realdata.RUNS,
v3_a12_h18.X_DIR / P_DIR) to data/real at run time, so that the modules themselves stay byte-identical (their sha256 are pinned)."""
import os
import sys
from pathlib import Path

POSTHOC = Path(__file__).resolve().parent
REPO = POSTHOC.parents[1]
NPACT = REPO / "npact"
V3 = NPACT / "evaluation" / "v3"
R6 = NPACT / "evaluation" / "r6"
R6_SPECS = NPACT / "shared" / "protocols" / "r6_specs"
GEN_V7 = NPACT / "synthetic" / "gen" / "generator_v7.py"
REAL = REPO / "data" / "real"
MANIFEST = REAL / "Y4_SOURCE_MANIFEST.json"
RUNS = REAL / "runs"
V4X = RUNS / "a12" / "v4_real_export"
PREP = RUNS / "a12" / "henrys2018_prep"
PY35 = RUNS / "a12" / "covariates_r4" / "PREV_YIELD_sec35middle_2018.csv"
FROZEN = REPO / "data" / "posthoc"
FROZEN_IN = REPO / "data" / "posthoc_inputs"
FREEZE_LOG = POSTHOC / "UPDATES_FREEZE_LOG.md"


def add_code_paths():
    for p in (str(R6), str(V3)):
        if p not in sys.path:
            sys.path.insert(0, p)


def out_dir(analysis):
    p = Path(os.environ.get("NPACT_OUT") or (REPO / "outputs" / "step6" / analysis)).resolve()
    p.mkdir(parents=True, exist_ok=True)
    return p


def redirect():
    """Set the data-location globals of the frozen modules to data/real (call after add_code_paths; safe to call twice)."""
    add_code_paths()
    import r6_y4_placebo_v3 as Y
    import v3_a12_h18 as H
    import v3_realdata as RD
    Y.SRC, Y.MAN, Y.PY35 = REAL, MANIFEST, PY35
    RD.RUNS = RUNS
    H.X_DIR, H.P_DIR = V4X, PREP
    return Y, H, RD

"""Repository-relative locations shared by the step scripts (no analysis logic).

The modules in npact/evaluation/ are copies of the archived originals (v3_core.py: corrected in 1.1.0; v3_core.py and v3_covariates.py: a name removed), sha256-pinned, and keep
their original, module-relative data locations. The step scripts point those locations at data/ at run time (redirect_real).
"""
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
NPACT = REPO / "npact"
V3 = NPACT / "evaluation" / "v3"            # frozen method, learner, simulation driver, real-data and A12 modules
R5 = NPACT / "evaluation" / "r5"
R6 = NPACT / "evaluation" / "r6"
GEN = NPACT / "shared" / "fixtures" / "v3_generator"
SYN = NPACT / "synthetic"                   # synthetic benchmark code (generator, runner, scorers, tools)
LEDGER = NPACT / "ledger"
DATA = REPO / "data"
REAL = DATA / "real"                        # derived real-field files (the relayed y4_source tree + henrys 2018 cell tables)
RUNS = REAL / "runs"
V4X = RUNS / "a12" / "v4_real_export"
PREP = RUNS / "a12" / "henrys2018_prep"
SIMD = DATA / "simulation"
SYND = DATA / "synthetic"
POSTHOC = DATA / "posthoc"
EXPECTED = REPO / "expected"


def out_dir(step):
    p = Path(os.environ.get("NPACT_OUT") or (REPO / "outputs" / step)).resolve()
    p.mkdir(parents=True, exist_ok=True)
    return p


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def unpack_fixtures():
    """The generator grid (CONFIG_GRID.json) and the geometry-B graphs are shipped gzip-compressed to keep the repository small.
    Unpack each one next to its .gz on first use and check its sha256 against PACKED_SHA256.txt (the archived originals)."""
    import gzip
    for line in (GEN / "PACKED_SHA256.txt").read_text(encoding="utf-8").splitlines():
        if not line or line.startswith("#"):
            continue
        h, rel = line.split("  ", 1); p = GEN / rel
        if not p.exists():
            with gzip.open(str(p) + ".gz", "rb") as fi:
                b = fi.read()
            assert hashlib.sha256(b).hexdigest() == h, f"unpacked {rel}: sha256 mismatch"
            p.write_bytes(b)
        assert sha(p) == h, f"{rel}: sha256 != PACKED_SHA256.txt"


def use_v3():
    unpack_fixtures()
    for p in (str(R6), str(V3)):
        if p not in sys.path:
            sys.path.insert(0, p)


def redirect_real():
    """Point the hard-wired data folders of the frozen real-data modules at data/real (modules stay byte-identical)."""
    use_v3()
    import v3_realdata as RD
    import v3_a12_h18 as H
    RD.RUNS = RUNS
    H.X_DIR, H.P_DIR = V4X, PREP
    return RD, H


def run(cmd, **kw):
    """Run a command with this interpreter in isolated mode; stream its output; raise on failure."""
    cmd = [sys.executable, "-I", "-B"] + [str(c) for c in cmd]
    print("$ " + " ".join(f'"{c}"' if " " in c else c for c in cmd[3:]), flush=True)
    subprocess.run(cmd, check=True, **kw)


def report(step, checks):
    """checks: list of (name, ok, detail). Prints a table, writes <out>/CHECKS.json, exits 1 if any check failed."""
    ok_all = all(ok for _, ok, _ in checks)
    for name, ok, detail in checks:
        print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}")
    print(f"{step}: {'ALL CHECKS PASS' if ok_all else 'SOME CHECKS FAILED'}")
    (out_dir(step) / "CHECKS.json").write_text(json.dumps([{"check": n, "pass": bool(o), "detail": str(d)} for n, o, d in checks], indent=1),
                                               encoding="utf-8")
    return 0 if ok_all else 1

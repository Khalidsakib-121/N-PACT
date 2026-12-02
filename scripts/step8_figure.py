"""Step 8 - Fig. 3 (outcome-free feasibility map, P_feas at rho = 1/2, eps = 0.20 and 0.10, nine real field-years).

Runs npact/ledger/fig_feasmap.py unchanged on data/posthoc/A_probes/feas_map.json (design only; no yields) and the two henrys 2018
values of the R6 ledger (claims_values.tex, decompressed to outputs/step8/). SOURCE_DATE_EPOCH is fixed so that the PDF is
reproducible byte for byte on the same matplotlib version.
Usage: python -I -B scripts/step8_figure.py        Runtime: < 10 s        Output: outputs/step8/FigFeasMap.pdf
Check: the plotted values (printed by the script) equal expected/step8/FIG_VALUES.json; the PDF with its creation date removed is
compared with expected/step8/FigFeasMap.pdf (informative: it can differ with another matplotlib / font version)."""
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _repo  # noqa: E402


def strip_date(b):
    """drop the creation date and the cross-reference offset that shifts with its length"""
    return re.sub(rb"startxref\n\d+", b"", re.sub(rb"/CreationDate \([^)]*\)", b"", b))


def main():
    out = _repo.out_dir("step8"); cv = out / "claims_values.tex"
    with gzip.open(_repo.POSTHOC / "claims_values.tex.gz", "rb") as fi, open(cv, "wb") as fo:
        shutil.copyfileobj(fi, fo)
    pdf = out / "FigFeasMap.pdf"; env = {**os.environ, "SOURCE_DATE_EPOCH": "1764547200"}
    r = subprocess.run([sys.executable, "-I", "-B", str(_repo.LEDGER / "fig_feasmap.py"), str(_repo.POSTHOC / "A_probes" / "feas_map.json"), str(cv), str(pdf)],
                       check=True, capture_output=True, text=True, env=env)
    print(r.stdout.strip())
    F = json.loads((_repo.POSTHOC / "A_probes" / "feas_map.json").read_text(encoding="utf-8"))
    vals = {"henrys2018_actual_groups": r.stdout.strip().split("henrys2018 actual ", 1)[1],
            "rows": [{"field_year": x["field_year"], **{f"{k}_{e}": x[f"{k}_P_{e}_rho0.5"] if k != "asrun" or not x[f"asrun_ruledout_{e}"] else 0.0
                                                        for k in ("asrun", "bal2") for e in ("0.2", "0.1")}} for x in F]}
    (out / "FIG_VALUES.json").write_text(json.dumps(vals, indent=1), encoding="utf-8")
    exp = _repo.EXPECTED / "step8"
    checks = [("plotted values == expected/step8/FIG_VALUES.json", vals == json.loads((exp / "FIG_VALUES.json").read_text(encoding="utf-8")), vals["henrys2018_actual_groups"])]
    same = strip_date(pdf.read_bytes()) == strip_date((exp / "FigFeasMap.pdf").read_bytes())
    checks.append(("PDF == expected/step8/FigFeasMap.pdf apart from the creation date (matplotlib 3.10.8)", same, pdf.name))
    return _repo.report("step8", checks)


if __name__ == "__main__":
    sys.exit(main())

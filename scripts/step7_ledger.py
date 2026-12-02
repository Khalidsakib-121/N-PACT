"""Step 7 - number ledger: regenerate updates_values.tex (every post hoc R7 number of the main text and supplement, U7-* keys).

Runs npact/ledger/r7_ledger.py (path edits only) on the frozen post hoc outputs in data/posthoc/ (plasmode worlds, placebo-completion
rows, cross-season, feasibility map, planning lookup, economics, per-group rule, yield effect, depth, Gamma) and the R6 ledger
data/posthoc/claims_values.tex.gz (three raw values). Every value is recomputed from the raw or frozen-summary file and written with
its source as a comment.
Usage: python -I -B scripts/step7_ledger.py        Runtime: < 10 s
Output: outputs/step7/updates_values.tex, identical (line by line) to expected/step7/updates_values.tex."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import _repo  # noqa: E402


def main():
    out = _repo.out_dir("step7") / "updates_values.tex"
    import subprocess
    subprocess.run([sys.executable, "-I", "-B", str(_repo.LEDGER / "r7_ledger.py"), str(out)], check=True, stdout=subprocess.DEVNULL)
    g = out.read_text(encoding="utf-8").splitlines(); e = (_repo.EXPECTED / "step7" / "updates_values.tex").read_text(encoding="utf-8").splitlines()
    nd = [i for i, (x, y) in enumerate(zip(g, e)) if x != y]
    keys = {l.split("}{")[0][10:]: l.split("}{")[1].split("}%")[0] for l in g if l.startswith("\\claimval{")}
    for k in ("U7-H18-floor", "U7-H18-k", "U7-H18-u", "U7-H18-U", "U7-PM-nw", "U7-XS-ncut", "U7-J-gamma", "U7-EC-usdha"):
        print(f"  {k} = {keys.get(k)}")
    checks = [(f"{len(g)} lines == expected/step7/updates_values.tex ({len(e)} lines)", len(g) == len(e) and not nd, f"differing lines: {nd[:10]}"),
              ("henrys 2018 pooled floor printed as 0.2045", keys.get("U7-H18-floor") == "0.2045", keys.get("U7-H18-floor"))]
    return _repo.report("step7", checks)


if __name__ == "__main__":
    sys.exit(main())

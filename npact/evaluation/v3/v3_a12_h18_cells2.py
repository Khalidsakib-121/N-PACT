"""R4 henrys 2018 STEP 5 (5)/(6) WRAPPER for the logged defect of step (5) (V3_EVAL_LOG): the pinned v3_a12_h18_cells.main (d47166a3)
l.148 prints meta["cells_sha256"], a key its own export() does not return, so the run aborts AFTER export() has written its three files.
NEW module; nothing pinned is edited. It repeats EXACTLY the pinned run branch (the --go flag and the 'GO henrys_2018' line asserted the
same way; export(outcomes, verdict, tag, P_DIR, sens=(tag == "E1_5M")) unchanged) and prints the written paths with their sha256
computed from disk instead of the missing key.
Usage (after the Developer logs it): python -I -W ignore v3/v3_a12_h18_cells2.py --go --outcomes <csv> --verdict <json> --tag E1|E1_5M"""
import argparse
import hashlib
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    assert sha(HERE / "v3_a12_h18_cells.py").startswith("d47166a3"), "pinned cells sha"
    import v3_a12_h18_cells as C
    ap = argparse.ArgumentParser(); ap.add_argument("--go", action="store_true"); ap.add_argument("--outcomes", required=True); ap.add_argument("--verdict", required=True)
    ap.add_argument("--tag", required=True, choices=("E1", "E1_5M")); a = ap.parse_args()
    assert a.go, "--go required"; txt = C.X.EXTLOG.read_text(encoding="utf-8") if C.X.EXTLOG.exists() else ""; assert f"GO {C.X.FY}" in txt, "no GO line"
    fc, fm, meta = C.export(a.outcomes, a.verdict, a.tag, C.P_DIR, sens=(a.tag == "E1_5M"))
    print("written", fc, sha(fc), fm, sha(fm))


if __name__ == "__main__":
    main()

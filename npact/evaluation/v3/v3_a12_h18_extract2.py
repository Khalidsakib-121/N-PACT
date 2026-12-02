"""R4 henrys 2018 STEP 5 (1) WRAPPER for the logged defect of 2026-11-12T11:21:29Z (V3_EVAL_LOG): the frozen v3_cell_outcomes.YEAR
(2158e163, l.33-34) has no 'henrys_2018' key, so v3_a12_h18_extract.run (4c4364d1) stops at yield_points l.95 (KeyError).
NEW module; NOTHING pinned is edited. It sets, IN MEMORY only, v3_cell_outcomes.YEAR['henrys_2018'] = 2018, which is the year filter
already pre-stated in the extract module's frozen docstring (l.6: "-> year filter 2018 (R10: one harvest date)") and in A12 s9.4.7 (5)
R10, and then calls the pinned v3_a12_h18_extract.run(go=True) unchanged (same GO-line assertion, same outputs, same manifest).
Asserts: the pinned shas of v3_a12_h18_extract.py and v3_cell_outcomes.py; that 'henrys_2018' is absent from the frozen YEAR before
the in-memory addition (so the wrapper adds, never overrides); and that no other YEAR entry changes.
Usage (after the Developer logs this module): python -I -W ignore v3/v3_a12_h18_extract2.py run --go"""
import hashlib
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    assert sha(HERE / "v3_a12_h18_extract.py").startswith("4c4364d1") and sha(HERE / "v3_cell_outcomes.py").startswith("2158e163"), "pinned shas"
    import v3_cell_outcomes as CO
    import v3_a12_h18_extract as X
    before = dict(CO.YEAR); assert X.FY == "henrys_2018" and X.FY not in before, "YEAR already has henrys_2018: wrapper not needed"
    CO.YEAR[X.FY] = 2018
    assert {k: v for k, v in CO.YEAR.items() if k != X.FY} == before
    X.run("--go" in sys.argv)


if __name__ == "__main__":
    assert len(sys.argv) > 1 and sys.argv[1] == "run", "usage: run --go"
    main()

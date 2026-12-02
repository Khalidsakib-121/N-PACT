"""R4 OPTION B (DEV-R4-54): generator namespace "V4" per A12 s0.4 (V3_amendment_A12.md l.49). NEW module; NOTHING pinned is edited.
Importing this module sets, IN MEMORY, before any generate():
  v3gen_v12b.NS = "V4"  (pinned b6087bd6, l.41 default "V3"): enters every v1.2b stream hash (l.85 rng12, l.249 design-MC) and the D6 CAL
                        permutation tag (d6_design_b l.174 reads g12.NS at call time);
  v3gen.NS      stays "V3" (base v1.1, l.28 default "V3"; asserted): of its NS uses only l.260 is reached from v1.2b (base.build_geo -> _geo_B: the
                        geometry-B CLUSTER LAYOUT hash "NS|Bclusters|mine|n"); l.123 rng_for and l.647 are base.generate-only (not used).
                        RULING (Developer, DEV-R4-54): NOT changed. The B layout is a fixed geometry property on which c_B and the frozen
                        grid were built, not a random R4 stream; SET_BASE = False keeps base NS "V3" and the B layouts identical to v3.
Every NS entry point imports this module FIRST; spawn workers re-import the entry script (as __mp_main__), so every worker sets NS
before it unpickles a task. assert_ns() is called in the parent and at the start of every task."""
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent; FIX = HERE.parent.parent / "shared" / "fixtures"
for p in (FIX / "cert_design", FIX / "v3_generator", FIX):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))
import v3gen_v12b as G12  # noqa: E402
import v3gen as BASE  # noqa: E402

TARGET = "V4"; SET_BASE = False                     # Developer ruling (DEV-R4-54): base NS stays "V3" (B layouts = v3)
assert G12.NS in ("V3", TARGET) and BASE.NS in ("V3", TARGET), (G12.NS, BASE.NS)
G12.NS = TARGET
if SET_BASE:
    BASE.NS = TARGET


def assert_ns():
    assert G12.NS == TARGET, f"v3gen_v12b.NS is {G12.NS!r}, expected {TARGET!r}"
    assert BASE.NS == (TARGET if SET_BASE else "V3"), f"v3gen.NS is {BASE.NS!r}, expected {'V4' if SET_BASE else 'V3'}"
    return True

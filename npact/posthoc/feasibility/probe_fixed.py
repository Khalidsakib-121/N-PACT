"""Read-only probe of a FIXED-LEARNER real-yield placebo (learner fitted once on other field-years only, so (P) holds and the
calibration assignment can be re-drawn without refitting). Artificial tables: T0 sharp null, T1 = Y4 harm (2*delta0),
T3 = large harm (30% of median). Rules: R3 (N-PACT), NOPLUS1, UNCERT. Writes nothing; prints timings and summaries."""
import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); import _paths as PP  # noqa: E402  [release] repository-relative paths
PP.redirect()   # [release] frozen modules read data/real (r6_y4_placebo_v3.SRC)
import numpy as np
import r6_y4_placebo_v3 as Y
import r6_y4_rules as RL
import v3_core as K
import v3_a12_symm as SY
Y._init(Y.UNITS)
M = int(sys.argv[1]) if len(sys.argv) > 1 else 5000
for uid in sys.argv[2].split(",") if len(sys.argv) > 2 else ("U8", "U2"):
    u = [x for x in Y.UNITS if x[0] == uid][0]; P, pool = Y.get_pop(u)
    t0 = time.perf_counter()
    rs = np.array([P["d_L"] / P["a_std"], 1.0]); n = len(P["ids"])
    Mdl = SY.SymQM(pool[0], pool[1], SY.perms(9, 64, "V4-perm")[:16]); Q = Mdl.predict_grid(P["X"], rs)
    delta = K.DELTA_FRAC * float(np.median(Q[:, 1, 1]))
    tau, d, g = K.prescribe(Q, rs, 1, delta, np.array([True, True])); t1 = time.perf_counter()
    cal = np.ones(n, bool); kC = Y.k_rule(n, None); y0 = P["y"]; D0 = P["delta0"]
    T = {"T0": y0.copy(), "T1": y0 - 2 * D0, "T3": y0 - 6 * D0}
    rng = np.random.default_rng(12345); acc = {}
    for m in range(M):
        A = np.ones(n, int); A[rng.permutation(n)[:kC]] = 0
        for tb, YdL in T.items():
            Yobs = np.where(A == 0, YdL, y0); fail_d = np.where(d == 0, YdL, y0) < tau
            for eps in (0.1, 0.2):
                for rule in ("R3", "NOPLUS1", "UNCERT"):
                    on, _ = RL.certin_map(rule, g, d, A, Yobs, tau, cal, None, 1, eps)
                    R, up, nc, ns = RL.realized(on, d, A, fail_d, cal, 1)
                    a = acc.setdefault((tb, eps, rule), [0.0, 0.0, 0]); a[0] += R; a[1] += R * R; a[2] += int((on & cal).any())
    t2 = time.perf_counter()
    print(uid, u[1], u[2], "n", n, "k_dL", kC, "recommended d_L", int((d == 0).sum()), "tau-y0 median", round(float(np.median(tau - y0)), 2),
          "fit s", round(t1 - t0, 1), f"{M} draws s", round(t2 - t1, 1), flush=True)
    for (tb, eps, rule), (s, s2, ne) in sorted(acc.items()):
        mu = s / M; se = (max(s2 / M - mu * mu, 0) / M) ** .5
        print(f"   {tb} eps {eps} {rule:8s} Rbar {mu:.4f} U95 {mu + 1.645 * se:.4f} nonempty {ne / M:.3f}")
# [N-PACT code release] path edits only, each marked [release]; no algorithm, seed, threshold or formula changed.

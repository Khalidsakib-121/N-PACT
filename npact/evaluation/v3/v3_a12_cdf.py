"""R4 / A12 development helper: shortfall probability from the three predicted quantiles (q10, q50, q90).
p(t) = F_hat(t), F_hat piecewise linear through the knots (q10, 0.1), (q50, 0.5), (q90, 0.9); below q10 and above q90 the
adjacent segment's slope is extended linearly; clipped to [P_MIN, 1 - P_MIN]. Zero-width segments are widened to 1e-9
(a step). Monotone non-decreasing in t; pure function, no randomness."""
import numpy as np

P_MIN = 0.01
KNOTS = np.array([0.1, 0.5, 0.9])


def shortfall_prob(Q3, t):
    """Q3: (n, 3) sorted predicted quantiles at (0.1, 0.5, 0.9); t: (n,) thresholds. Returns P(Y < t) estimates (n,)."""
    Q3 = np.asarray(Q3, float); t = np.asarray(t, float)
    q1, q5, q9 = Q3[:, 0], Q3[:, 1], Q3[:, 2]
    w1 = np.maximum(q5 - q1, 1e-9); w2 = np.maximum(q9 - q5, 1e-9)
    lo = 0.1 + 0.4 * (t - q1) / w1                         # segment 1 (and its extension below q10)
    hi = 0.5 + 0.4 * (t - q5) / w2                         # segment 2 (and its extension above q90)
    p = np.where(t <= q5, lo, hi)
    return np.clip(p, P_MIN, 1 - P_MIN)


if __name__ == "__main__":                                  # self-test
    Q = np.array([[1.0, 2.0, 3.0]] * 7); t = np.array([0.0, 1.0, 1.5, 2.0, 2.5, 3.0, 9.0])
    p = shortfall_prob(Q, t); assert np.allclose(p, [0.01, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99]), p
    assert np.all(np.diff(shortfall_prob(np.array([[1, 1, 1]] * 3, float), np.array([0.5, 1.0, 1.5]))) >= 0)
    print("v3_a12_cdf self-test OK")

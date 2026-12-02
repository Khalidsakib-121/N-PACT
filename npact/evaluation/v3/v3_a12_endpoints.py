"""R4 endpoints shared by EVERY design (D1-D6) in the A12 runner (DEV-R4-14/15). One implementation, used identically.
N_saved_cert = (1 / n_CAL) * sum over CAL cells c with A_c != d_c of (rate[a_std] - rate[d_c]) * 1{prescribed_c}
   (the certified population: CAL cells not observed at their recommendation; denominator n_CAL in all cases; a cell recommended
   a_std contributes 0 because rate[a_std] - rate[a_std] = 0).
N_saved_all  = (1 / n_CAL) * sum over ALL CAL cells of (rate[a_std] - rate[d_c]) * 1{prescribed_c}   (= truth_rows n_saved_cal).
Self-test: python v3_a12_endpoints.py (hand-counted toy worlds)."""
import numpy as np


def n_saved_cert(rates, base, A, d, on, cal):
    rates = np.asarray(rates, float); A = np.asarray(A); d = np.asarray(d); on = np.asarray(on, bool); cal = np.asarray(cal, bool)
    n_cal = int(cal.sum())
    if n_cal == 0:
        return float("nan")
    m = cal & (A != d) & on
    return float(np.sum(rates[base] - rates[d[m]]) / n_cal)


def n_saved_all(rates, base, d, on, cal):
    rates = np.asarray(rates, float); d = np.asarray(d); on = np.asarray(on, bool); cal = np.asarray(cal, bool)
    n_cal = int(cal.sum())
    return float("nan") if n_cal == 0 else float(np.where(on & cal, rates[base] - rates[d], 0.0).sum() / n_cal)


def _selftest():
    rates = [0.0, 50.0, 100.0]; base = 2
    # 6 cells; cal = cells 0..4 (n_CAL 5); cell 5 is TRAIN.
    #   cell: A  d  on   -> counted in cert?  saving
    #   0   : 0  1  1    -> A != d, on      -> 100 - 50 = 50
    #   1   : 1  1  1    -> A == d (observed) -> 0 (in all: 50)
    #   2   : 2  0  1    -> A != d, on      -> 100 - 0 = 100
    #   3   : 2  1  0    -> not prescribed  -> 0
    #   4   : 2  2  0    -> d = a_std       -> 0
    #   5   : 0  0  1    -> TRAIN, excluded
    A = [0, 1, 2, 2, 2, 0]; d = [1, 1, 0, 1, 2, 0]; on = [1, 1, 1, 0, 0, 1]; cal = [1, 1, 1, 1, 1, 0]
    assert n_saved_cert(rates, base, A, d, on, cal) == (50 + 100) / 5, n_saved_cert(rates, base, A, d, on, cal)
    assert n_saved_all(rates, base, d, on, cal) == (50 + 50 + 100) / 5
    # all observed at recommendation -> cert saving 0
    assert n_saved_cert(rates, base, [1, 1], [1, 1], [1, 1], [1, 1]) == 0.0
    # nothing prescribed -> 0; empty CAL -> nan
    assert n_saved_cert(rates, base, [0, 2], [1, 1], [0, 0], [1, 1]) == 0.0
    assert np.isnan(n_saved_cert(rates, base, [0], [1], [1], [0]))
    # d = a_std cells never contribute even if flagged prescribed by mistake
    assert n_saved_cert(rates, base, [0], [2], [1], [1]) == 0.0
    print("v3_a12_endpoints self-test OK (hand-counted toy worlds)")


if __name__ == "__main__":
    _selftest()

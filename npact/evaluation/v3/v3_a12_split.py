"""R4 DEV-R4-16: TRAIN/CAL split and evaluation folds keyed by CELL IDENTITY (all new R4 analyses; frozen v3 results keep theirs).
u_split(c) = first 8 bytes of sha256("V4-split|<key>|<cell_id>") / 2^64 (a uniform on [0, 1)); TRAIN iff u_split < train_frac.
u_fold(c)  = the same with tag "V4-fold"; for CAL cells, fold 'a' iff u_fold < 0.5, else 'b'.
<key> = the field-year (real data) or the world identity (simulation: '<truth_key>|<rep>'); <cell_id> = the cell's stable id
(real: V3_CELLS cell_id; simulation: the cluster index as a string).
Properties (self-tested): deterministic; removing / adding a cell leaves EVERY other cell's split and fold unchanged; different keys
give independent splits; the TRAIN share is ~ Binomial(N, train_frac) (NOT a fixed count, unlike the v3 rule: fold sizes are random).
Self-test: python v3_a12_split.py"""
import hashlib

import numpy as np


def _u(tag, key, cid):
    return int.from_bytes(hashlib.sha256(f"{tag}|{key}|{cid}".encode()).digest()[:8], "little") / 2.0 ** 64


def hash_split(key, cell_ids, train_frac):
    """returns (train bool array, fold array of 'a' / 'b' / '-' for TRAIN cells)."""
    ids = [str(c) for c in cell_ids]
    train = np.array([_u("V4-split", key, c) < train_frac for c in ids], bool)
    fold = np.array(["-" if t else ("a" if _u("V4-fold", key, c) < 0.5 else "b") for c, t in zip(ids, train)], object)
    return train, fold


def _selftest():
    ids = [f"henrys_2018_c{i:05d}" for i in range(500)]
    t1, f1 = hash_split("henrys_2018", ids, 0.3); t2, f2 = hash_split("henrys_2018", ids, 0.3)
    assert (t1 == t2).all() and (f1 == f2).all(), "not deterministic"
    for drop in (0, 7, 250, 499):                                    # removing a cell leaves every other cell unchanged
        keep = [i for i in range(500) if i != drop]; t3, f3 = hash_split("henrys_2018", [ids[i] for i in keep], 0.3)
        assert (t3 == t1[keep]).all() and (f3 == f1[keep]).all(), drop
    ids_plus = ids + ["henrys_2018_c99999"]; t4, f4 = hash_split("henrys_2018", ids_plus, 0.3)  # adding a cell
    assert (t4[:500] == t1).all() and (f4[:500] == f1).all()
    t5, _ = hash_split("other_key", ids, 0.3); assert 0.3 < float((t5 == t1).mean()) < 0.9 and (t5 != t1).any(), "keys not independent"
    big = [str(i) for i in range(20000)]; tb, fb = hash_split("w", big, 0.3)
    assert abs(tb.mean() - 0.3) < 4 * np.sqrt(0.3 * 0.7 / 20000), tb.mean()
    assert abs((fb[~tb] == "a").mean() - 0.5) < 4 * np.sqrt(0.25 / (~tb).sum())
    print("v3_a12_split self-test OK: deterministic; drop/add-invariant; key-independent; TRAIN share %.4f (target 0.3)" % tb.mean())


if __name__ == "__main__":
    _selftest()

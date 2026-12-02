# Y7 (FILLED v1): disagreement of prescribed maps across halves, learners and feature orders (review A11a)

Oracle, 2026-11-14 (UTC). This supersedes the Y7 part of the Y5_Y6_Y7 draft (ad40edff). **Self-contained.** Post hoc,
exploratory, descriptive only. Each map is certified on its own by Theorem 1, so no disagreement measure says anything about
the guarantee.

## 1. Maps

- **Halves:** ensembles A and B (disjoint halves of the column orders) and FULL, from the logged per-cell fixture
  shared/fixtures/r5/X5A_CELL_FIXTURE.csv (39c0dfa3). That is 800 worlds × 2 ε. No rerun.
- **Small rerun on the same 800 worlds:**
  - LinQM, the pre-specified linear quantile learner of X5;
  - the 16 single-order maps: the ensemble's 16 members, each used alone. A single-order map is computed after the P = 16
    fit (Day-0 cost: about 0.03–0.05 s per map after a 3.0–4.5 s fit; about 1 worker-h in total).
- **Identity gate (STOP):** FULL recomputed in the rerun must equal the fixture's FULL map exactly on every world and ε.

## 2. Pairs

- (A, B): the halves.
- (FULL, LinQM): the learner.
- (FULL, single order i), i = 1..16; and (single i, single j), all 120 pairs: the feature order.

## 3. Metrics per world × ε × pair (on the CAL cells)

- d_P: the share of CAL cells whose prescribe/defer status differs.
- d_rate: the share of CAL cells whose recommended rate differs.
- Jaccard J = |P1 ∩ P2| / |P1 ∪ P2| over the prescribed sets. It is undefined when both are empty; that case is counted
  separately as "both empty".
- Cohen's κ for prescribe/defer, undefined if either map is constant.
- Decision flip: the non-empty status differs.

## 4. Summaries

- Mean d_P and d_rate over all worlds. Mean J and κ over the worlds where they are defined, with that number of worlds.
- The shares of worlds that are both empty, one empty, or both non-empty.
- For the order pairs: the mean, and the 10th/50th/90th percentiles over pairs of the per-pair means.
- Intervals: the frozen convention V3_amendment_A12 Sec. 6, cluster = (geometry, rep) for A-field and (rep, mine) for B. The
  t interval is primary; BCa (B = 10,000, seed "R6-Y7-boot") is the sensitivity analysis. No claims.

## 5. Clean room

- **Relay:** per-cell map rows from the rerun (LinQM, the 16 single orders, FULL) → shared/fixtures/r6/y7_cleanroom/.
- The Oracle recomputes every metric from the fixture plus this relay. Pass: 0 mismatches.
- Runtime is recorded at run time.

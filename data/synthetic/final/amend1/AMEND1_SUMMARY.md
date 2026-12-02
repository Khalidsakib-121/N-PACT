# N-PACT V7 synthetic benchmark: Amendment 1 results (post hoc)

All three items are post hoc additions to protocol v1, fixed in `protocol/AMENDMENT_1.md` (sha256 47f948df) before their data or runs.
One run per item. Every number below comes from a logged output (`logs/SYNTH_LOG.md`). The tables after the findings are produced
by a script from the logged csv files, not typed in by hand. Risk = R_cert_mc, the design expectation of N-PACT's certified risk, estimated
from 2,000 re-draws of the calibration assignment.

## Findings

1. **Field size (A1.1): maps appear between 100 and 300 cells, sooner at eps = 0.20.** Fields with a non-empty calibration map, out
   of 36 per size: at eps = 0.10 there are 7 (100 cells), 13 (150), 26 (300), 32 (600) and 30 (1,200); at eps = 0.20 there are
   24, 33, 33, 34 and 33. This matches the stated expectation: fewer maps at 100 and 150 cells, more so at eps = 0.10.
2. **Why maps are empty: nearly always the design, not the observed failures.** At eps = 0.10, the design-only term
   sum_d (u_d/u+)/(k_d+1) alone exceeds eps in 27 of the 29 empty maps at 100 cells and in 23 of 23 at 150 cells. The other two
   empty maps at 100 cells are 1 caused by observed failures and 1 with no eligible cell. Over all sizes and both eps values,
   88 of the 95 empty maps are design-only, 5 are caused by observed failures and 2 have no eligible cell. At 600 and 1,200
   cells, every empty map at eps = 0.10 is in a limited field (4 and 6 maps); at 300 cells, 7 of the 10 are. Few cells are
   recommended a lower rate in limited fields, so each group observed at its rate (k_d) stays small.
3. **Small fields save much less than the known-truth reference.** Surplus fields, high information, eps = 0.20: mean N saved is
   11.4, 21.8, 22.0, 28.4 and 32.0 kg N/ha at 100, 150, 300, 600 and 1,200 cells, against a reference of 33.2 to 34.9. At eps = 0.10
   it is 2.8, 6.9, 11.0, 15.5 and 18.3.
4. **No field size exceeds eps for N-PACT.** Across all 360 field x eps rows (five sizes), no R_cert_mc estimate is above eps by more
   than 3 s.e. The largest estimates are 0.0945 (eps = 0.10) and 0.1946 (eps = 0.20).
5. **The alternatives save more nitrogen than N-PACT, but on N-PACT's risk measure they often exceed eps (A1.2, 108 final fields).**
   Mean N saved at eps = 0.10 / 0.20: N-PACT 5.87 / 13.42, IPW-CRC 8.88 / 15.80, i.i.d. CRC 9.00 / 16.08, LTT-GREG 6.91 / 13.07
   kg N/ha. Paired, IPW-CRC saves more than N-PACT in 97 / 85 of 108 fields and i.i.d. CRC in 106 / 102. LTT-GREG saves more
   on average at eps = 0.10 (by 1.04 kg N/ha; it saves more in 78 fields) but less at eps = 0.20 (N-PACT saves 0.35 kg N/ha more;
   51 vs 50 fields). Field estimates above eps by more than 3 s.e. at eps = 0.10 / 0.20: IPW-CRC 40 / 44, i.i.d. CRC 40 / 36,
   LTT-GREG 32 / 31, N-PACT 0 / 0. Largest estimates: 0.666 (IPW-CRC and LTT-GREG) and 0.551 (i.i.d. CRC). Every alternative
   is reported; none is dropped.
6. **The exceedances are concentrated in limited fields, but not limited to them.** Limited fields account for 32 of 40 (IPW-CRC),
   34 of 40 (i.i.d. CRC) and 31 of 32 (LTT-GREG) exceedances at eps = 0.10. In surplus fields, i.i.d. CRC stayed within eps (0 of
   36 at both eps values) and still saved more (2.2 to 3.1 kg N/ha per scenario cell). IPW-CRC exceeded eps in heterogeneous and
   surplus fields too (8 at eps = 0.10, 13 at eps = 0.20). Read with care: the scored quantity is N-PACT's own risk (the share,
   among calibration cells recommended a lower rate and not observed at it, that are cut and fall short of tau). IPW-CRC and
   LTT-GREG target an inverse-probability-weighted risk over all calibration cells, and i.i.d. CRC a complete-case risk. So these
   numbers show that their maps do not control N-PACT's quantity. They are not a test of each method's own guarantee.
7. **Small fields (A1.2 on 100 / 150 cells): the alternatives' design-only candidate check removes most maps at eps = 0.10.** The
   check fails in 49 of 72 fields at eps = 0.10, and the alternatives then defer every cell. This leaves 23 non-empty maps for each
   alternative, against 20 for N-PACT. At eps = 0.20 the check fails in 1 field, giving 70 / 68 / 70 non-empty maps against 57.
   Estimates above eps by more than 3 s.e. at eps = 0.10 / 0.20: IPW-CRC 7 / 13, i.i.d. CRC 8 / 17, LTT-GREG 4 / 8, N-PACT 0 / 0.
   The largest is 0.996 (LTT-GREG, eps = 0.20).
8. **Cutting carries true yield losses for every method.** On the final fields at eps = 0.10, the share of cut calibration cells whose
   true loss exceeds delta is 0.301 for N-PACT, 0.399 for IPW-CRC, 0.415 for i.i.d. CRC and 0.388 for LTT-GREG. In limited fields
   it is 0.93 to 1.00 for all four methods. This includes N-PACT, whose risk stays within eps there. The reason is that N-PACT
   certifies shortfall below the model target tau, not loss against the standard-rate yield.
9. **Predictive skill (A1.3): the real field-years sit below the low synthetic information level.** Five-fold CV R^2 for the five
   field-years in the A1.3 set: 0.738, 0.667, 0.603, 0.350 and 0.282. The lowest, 0.282, is henrys_2018, the 112-cell confirmatory
   region; its Sentinel-2 NDVI covariate is entirely missing there. For comparison, the low level has a mean R^2 of 0.79 to 0.86 per
   size (range 0.596 to 0.950 over its 90 fields) and the high level 0.91 to 0.95 (range 0.81 to 0.98). All five real field-years
   fall below the low level's mean at every size, and henrys_2018 and sec1west_2019 fall below its lowest field. Smaller fields
   do not explain this: synthetic fields with only 100 cells still reach 0.83 (low) and 0.91 (high).
10. **The field-years outside the A1.3 rule are lower still.** These lack one or two of the eight covariates and are reported
    separately: henrys_2016 0.003, sec1east_2019 0.405, and sec35middle_2016 -1.09 (only 9 cells). So both synthetic levels are
    more informative than the real fields of this study. The benchmark's feasibility and savings results (items 1 to 3) are
    therefore likely optimistic for fields like the real ones.

## Scope notes and deviations

- **A1.3 set.** The rule ("a cell table with the eight covariates, the applied rate and the yield") was applied strictly: 5
  field-years whose project tables hold all eight R4SET9 columns. The 3 v3 field-years lack one or two columns in the project's
  tables, so they are reported separately as context. They are never pooled. Both lists were logged (SKILL_REAL_FIELDS.json, sha256
  60d7e1dd) before any R^2 was computed, and none was dropped afterwards. millview_2019 has covariates but no yield table.
- **Separate scorer.** The separately written scorer's comparisons for the A1.1 small-field scores and the A1.2 comparator scores
  are run by the separate checker and are not part of these files. A1.1 requires both scorers to agree on every row, so that
  agreement still has to be confirmed there.
- **Paired counts.** In the paired N-saved counts, differences within 1e-9 kg N/ha count as equal.
- **Figures.** The A1.1 figure over the five sizes and the A1.4 figure are not produced here.

## Tables

### A1.1 Field size (TABLE_SIZE5.csv, sha256 fe6006c23ff905d2)

Cells: non-empty maps out of 6 fields / mean N saved (kg N/ha, all calibration cells) [known-truth reference saving].

eps = 0.10

| response | information | n = 100 | n = 150 | n = 300 | n = 600 | n = 1200 |
|---|---|---|---|---|---|---|
| surplus | high | 1/6, 2.8 [33.2] | 3/6, 6.9 [33.3] | 6/6, 11.0 [34.0] | 6/6, 15.5 [34.9] | 6/6, 18.3 [34.6] |
| surplus | low | 2/6, 1.0 [34.8] | 2/6, 2.9 [34.4] | 6/6, 4.4 [34.6] | 6/6, 8.7 [34.5] | 6/6, 7.4 [35.4] |
| heterogeneous | high | 0/6, 0.0 [25.3] | 1/6, 1.6 [27.4] | 5/6, 5.5 [27.6] | 6/6, 9.5 [26.7] | 6/6, 7.2 [26.3] |
| heterogeneous | low | 1/6, 1.2 [26.2] | 0/6, 0.0 [27.6] | 4/6, 3.8 [26.5] | 6/6, 4.4 [26.4] | 6/6, 6.3 [25.6] |
| limited | high | 0/6, 0.0 [0.1] | 2/6, 0.6 [0.3] | 1/6, 0.0 [0.6] | 4/6, 0.3 [0.7] | 2/6, 0.2 [0.2] |
| limited | low | 3/6, 2.0 [0.3] | 5/6, 2.3 [0.0] | 4/6, 0.9 [0.0] | 4/6, 1.2 [0.1] | 4/6, 1.1 [0.5] |

eps = 0.20

| response | information | n = 100 | n = 150 | n = 300 | n = 600 | n = 1200 |
|---|---|---|---|---|---|---|
| surplus | high | 5/6, 11.4 [33.2] | 6/6, 21.8 [33.3] | 6/6, 22.0 [34.0] | 6/6, 28.4 [34.9] | 6/6, 32.0 [34.6] |
| surplus | low | 4/6, 9.6 [34.8] | 5/6, 15.6 [34.4] | 6/6, 14.9 [34.6] | 6/6, 19.8 [34.5] | 6/6, 18.1 [35.4] |
| heterogeneous | high | 3/6, 4.3 [25.3] | 6/6, 10.8 [27.4] | 6/6, 17.8 [27.6] | 6/6, 21.5 [26.7] | 6/6, 14.8 [26.3] |
| heterogeneous | low | 5/6, 10.4 [26.2] | 5/6, 5.9 [27.6] | 6/6, 13.9 [26.5] | 6/6, 13.7 [26.4] | 6/6, 13.3 [25.6] |
| limited | high | 2/6, 1.3 [0.1] | 5/6, 3.4 [0.3] | 4/6, 1.1 [0.6] | 5/6, 0.6 [0.7] | 3/6, 0.3 [0.2] |
| limited | low | 5/6, 6.2 [0.3] | 6/6, 8.4 [0.0] | 5/6, 5.1 [0.0] | 5/6, 2.0 [0.1] | 6/6, 2.0 [0.5] |

Empty maps and their cause; design expectation of the risk (all 36 fields of a size; 2,000 re-draws per field).
Design-only = the feasibility term sum_d (u_d/u+)/(k_d+1) at the realized assignment alone exceeds eps (no prescription possible whatever the yields); observed failures = term <= eps, the observed failures keep the bound above eps; no eligible = no calibration cell recommended a lower rate and unobserved at it (u+ = 0).

| eps | n | fields | non-empty | empty | design-only | observed failures | no eligible | largest R_cert_mc | largest s.e. | above eps by > 3 s.e. |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.10 | 100 | 36 | 7 | 29 | 27 | 1 | 1 | 0.0748 | 0.0021 | 0 |
| 0.10 | 150 | 36 | 13 | 23 | 23 | 0 | 0 | 0.0742 | 0.0019 | 0 |
| 0.10 | 300 | 36 | 26 | 10 | 10 | 0 | 0 | 0.0765 | 0.0019 | 0 |
| 0.10 | 600 | 36 | 32 | 4 | 4 | 0 | 0 | 0.0816 | 0.0016 | 0 |
| 0.10 | 1200 | 36 | 30 | 6 | 5 | 1 | 0 | 0.0945 | 0.0018 | 0 |
| 0.20 | 100 | 36 | 24 | 12 | 11 | 0 | 1 | 0.1876 | 0.0028 | 0 |
| 0.20 | 150 | 36 | 33 | 3 | 2 | 1 | 0 | 0.1740 | 0.0034 | 0 |
| 0.20 | 300 | 36 | 33 | 3 | 2 | 1 | 0 | 0.1787 | 0.0031 | 0 |
| 0.20 | 600 | 36 | 34 | 2 | 2 | 0 | 0 | 0.1849 | 0.0032 | 0 |
| 0.20 | 1200 | 36 | 33 | 3 | 2 | 1 | 0 | 0.1946 | 0.0034 | 0 |

### A1.2 Risk-control alternatives (TABLE_CMP.csv, sha256 c4af37dc4c627681)

Per method: non-empty maps / fields; mean share cut; mean N saved (kg N/ha); paired mean difference N-PACT minus method (fields where N-PACT saves more / less / equal); largest and mean R_cert_mc; field x eps estimates above eps by more than 3 s.e. (field:z); share of the cut calibration cells whose true loss exceeds delta (cells pooled). 'final' = the 108 fields (300 / 600 / 1,200 cells) pooled; 'small' = the 72 fields of A1.1 (100 / 150 cells). Fields where the comparators' design-only candidate check fails are deferred entirely by them (count in brackets after the non-empty count).

final fields, eps = 0.10

| scenario | method | non-empty | share cut | N saved | N-PACT minus method (more/less/eq) | R_cert max | R_cert mean | > eps + 3 s.e. | cut cells losing > delta |
|---|---|---|---|---|---|---|---|---|---|
| all | N-PACT | 88/108 | 0.176 | 5.9 | - | 0.0945 | 0.0558 | 0 | 0.301 |
| all | IPW-CRC | 108/108 | 0.278 | 8.9 | -3.01 (4/97/7) | 0.6660 | 0.1696 | 40 (FY023:z=6.59;FY039:z=10.26;FY041:z=8.09;FY048:z=11.59;FY052:z=10.66;FY055:z=32.68;FY058:z=3.59;FY061:z=9.08;FY073:z=86.11;FY074:z=135.36;FY075:z=50.29;FY076:z=66.70;FY078:z=62.59;FY079:z=138.98;FY080:z=97.33;FY081:z=201.80;FY082:z=324.24;FY083:z=230.78;FY084:z=229.56;FY085:z=185.25;FY086:z=425.46;FY087:z=195.61;FY088:z=418.20;FY089:z=412.15;FY091:z=59.62;FY092:z=9.77;FY093:z=92.96;FY094:z=95.55;FY097:z=164.42;FY098:z=107.16;FY099:z=161.48;FY100:z=55.44;FY101:z=151.37;FY102:z=177.02;FY103:z=425.12;FY104:z=115.69;FY105:z=368.11;FY106:z=223.61;FY107:z=104.31;FY108:z=284.19) | 0.399 |
| all | i.i.d. CRC | 107/108 | 0.287 | 9.0 | -3.13 (1/106/1) | 0.5506 | 0.1734 | 40 (FY039:z=44.14;FY048:z=52.58;FY052:z=88.23;FY055:z=141.93;FY061:z=37.79;FY070:z=22.33;FY073:z=6.89;FY074:z=22.23;FY075:z=284.29;FY076:z=191.62;FY078:z=45.64;FY079:z=382.51;FY080:z=499.48;FY081:z=64.83;FY082:z=152.36;FY083:z=148.76;FY084:z=59.14;FY085:z=61.73;FY086:z=102.94;FY087:z=145.25;FY088:z=275.01;FY089:z=198.30;FY091:z=195.31;FY092:z=74.90;FY093:z=273.40;FY094:z=240.51;FY095:z=8.67;FY096:z=41.22;FY097:z=273.53;FY098:z=464.74;FY099:z=58.49;FY100:z=487.65;FY101:z=405.72;FY102:z=227.68;FY103:z=250.87;FY104:z=982.39;FY105:z=623.94;FY106:z=616.97;FY107:z=865.39;FY108:z=131.32) | 0.415 |
| all | LTT-GREG | 108/108 | 0.216 | 6.9 | -1.04 (22/78/8) | 0.6660 | 0.1438 | 32 (FY055:z=7.98;FY073:z=86.11;FY074:z=135.36;FY075:z=32.22;FY076:z=60.49;FY078:z=62.59;FY079:z=103.76;FY080:z=86.82;FY081:z=201.80;FY082:z=338.21;FY083:z=230.78;FY084:z=227.14;FY085:z=185.25;FY086:z=425.46;FY087:z=195.61;FY088:z=418.20;FY089:z=412.15;FY091:z=46.20;FY093:z=43.58;FY094:z=38.13;FY097:z=102.40;FY098:z=100.55;FY099:z=161.48;FY100:z=19.19;FY101:z=132.73;FY102:z=141.90;FY103:z=425.12;FY104:z=78.33;FY105:z=270.78;FY106:z=176.41;FY107:z=87.94;FY108:z=284.19) | 0.388 |
| surplus high | N-PACT | 18/18 | 0.407 | 14.9 | - | 0.0869 | 0.0674 | 0 | 0.169 |
| surplus high | IPW-CRC | 18/18 | 0.474 | 17.7 | -2.73 (2/11/5) | 0.0987 | 0.0914 | 0 | 0.186 |
| surplus high | i.i.d. CRC | 18/18 | 0.481 | 18.0 | -3.07 (0/18/0) | 0.0966 | 0.0884 | 0 | 0.190 |
| surplus high | LTT-GREG | 18/18 | 0.390 | 14.3 | 0.64 (8/8/2) | 0.0756 | 0.0682 | 0 | 0.169 |
| surplus low | N-PACT | 18/18 | 0.195 | 6.8 | - | 0.0902 | 0.0624 | 0 | 0.216 |
| surplus low | IPW-CRC | 18/18 | 0.282 | 10.3 | -3.45 (1/15/2) | 0.1083 | 0.0952 | 1 (FY023:z=6.59) | 0.239 |
| surplus low | i.i.d. CRC | 18/18 | 0.266 | 9.6 | -2.77 (0/18/0) | 0.0978 | 0.0884 | 0 | 0.221 |
| surplus low | LTT-GREG | 18/18 | 0.236 | 8.6 | -1.78 (4/12/2) | 0.0793 | 0.0705 | 0 | 0.236 |
| heterogeneous high | N-PACT | 17/18 | 0.231 | 7.4 | - | 0.0858 | 0.0591 | 0 | 0.328 |
| heterogeneous high | IPW-CRC | 18/18 | 0.348 | 11.5 | -4.15 (0/18/0) | 0.1145 | 0.0991 | 4 (FY039:z=10.26;FY041:z=8.09;FY048:z=11.59;FY052:z=10.66) | 0.358 |
| heterogeneous high | i.i.d. CRC | 18/18 | 0.357 | 11.7 | -4.33 (0/18/0) | 0.1707 | 0.1020 | 3 (FY039:z=44.14;FY048:z=52.58;FY052:z=88.23) | 0.357 |
| heterogeneous high | LTT-GREG | 18/18 | 0.257 | 8.5 | -1.08 (4/11/3) | 0.0879 | 0.0718 | 0 | 0.353 |
| heterogeneous low | N-PACT | 16/18 | 0.155 | 4.9 | - | 0.0832 | 0.0580 | 0 | 0.439 |
| heterogeneous low | IPW-CRC | 18/18 | 0.259 | 8.4 | -3.57 (1/17/0) | 0.1640 | 0.0994 | 3 (FY055:z=32.68;FY058:z=3.59;FY061:z=9.08) | 0.448 |
| heterogeneous low | i.i.d. CRC | 18/18 | 0.252 | 8.3 | -3.42 (1/17/0) | 0.4158 | 0.1112 | 3 (FY055:z=141.93;FY061:z=37.79;FY070:z=22.33) | 0.454 |
| heterogeneous low | LTT-GREG | 18/18 | 0.187 | 6.1 | -1.26 (6/12/0) | 0.1119 | 0.0733 | 1 (FY055:z=7.98) | 0.446 |
| limited high | N-PACT | 7/18 | 0.009 | 0.2 | - | 0.0816 | 0.0265 | 0 | 1.000 |
| limited high | IPW-CRC | 18/18 | 0.090 | 1.6 | -1.40 (0/18/0) | 0.6660 | 0.3260 | 16 (FY073:z=86.11;FY074:z=135.36;FY075:z=50.29;FY076:z=66.70;FY078:z=62.59;FY079:z=138.98;FY080:z=97.33;FY081:z=201.80;FY082:z=324.24;FY083:z=230.78;FY084:z=229.56;FY085:z=185.25;FY086:z=425.46;FY087:z=195.61;FY088:z=418.20;FY089:z=412.15) | 0.993 |
| limited high | i.i.d. CRC | 17/18 | 0.095 | 1.6 | -1.48 (0/17/1) | 0.5506 | 0.2955 | 16 (FY073:z=6.89;FY074:z=22.23;FY075:z=284.29;FY076:z=191.62;FY078:z=45.64;FY079:z=382.51;FY080:z=499.48;FY081:z=64.83;FY082:z=152.36;FY083:z=148.76;FY084:z=59.14;FY085:z=61.73;FY086:z=102.94;FY087:z=145.25;FY088:z=275.01;FY089:z=198.30) | 0.993 |
| limited high | LTT-GREG | 18/18 | 0.075 | 1.3 | -1.14 (0/18/0) | 0.6660 | 0.3136 | 16 (FY073:z=86.11;FY074:z=135.36;FY075:z=32.22;FY076:z=60.49;FY078:z=62.59;FY079:z=103.76;FY080:z=86.82;FY081:z=201.80;FY082:z=338.21;FY083:z=230.78;FY084:z=227.14;FY085:z=185.25;FY086:z=425.46;FY087:z=195.61;FY088:z=418.20;FY089:z=412.15) | 0.991 |
| limited low | N-PACT | 12/18 | 0.060 | 1.0 | - | 0.0945 | 0.0611 | 0 | 0.934 |
| limited low | IPW-CRC | 18/18 | 0.216 | 3.8 | -2.77 (0/18/0) | 0.5291 | 0.3065 | 16 (FY091:z=59.62;FY092:z=9.77;FY093:z=92.96;FY094:z=95.55;FY097:z=164.42;FY098:z=107.16;FY099:z=161.48;FY100:z=55.44;FY101:z=151.37;FY102:z=177.02;FY103:z=425.12;FY104:z=115.69;FY105:z=368.11;FY106:z=223.61;FY107:z=104.31;FY108:z=284.19) | 0.974 |
| limited low | i.i.d. CRC | 18/18 | 0.267 | 4.7 | -3.68 (0/18/0) | 0.5281 | 0.3550 | 18 (FY091:z=195.31;FY092:z=74.90;FY093:z=273.40;FY094:z=240.51;FY095:z=8.67;FY096:z=41.22;FY097:z=273.53;FY098:z=464.74;FY099:z=58.49;FY100:z=487.65;FY101:z=405.72;FY102:z=227.68;FY103:z=250.87;FY104:z=982.39;FY105:z=623.94;FY106:z=616.97;FY107:z=865.39;FY108:z=131.32) | 0.979 |
| limited low | LTT-GREG | 18/18 | 0.152 | 2.7 | -1.62 (0/17/1) | 0.5291 | 0.2654 | 15 (FY091:z=46.20;FY093:z=43.58;FY094:z=38.13;FY097:z=102.40;FY098:z=100.55;FY099:z=161.48;FY100:z=19.19;FY101:z=132.73;FY102:z=141.90;FY103:z=425.12;FY104:z=78.33;FY105:z=270.78;FY106:z=176.41;FY107:z=87.94;FY108:z=284.19) | 0.969 |

final fields, eps = 0.20

| scenario | method | non-empty | share cut | N saved | N-PACT minus method (more/less/eq) | R_cert max | R_cert mean | > eps + 3 s.e. | cut cells losing > delta |
|---|---|---|---|---|---|---|---|---|---|
| all | N-PACT | 100/108 | 0.387 | 13.4 | - | 0.1946 | 0.1546 | 0 | 0.370 |
| all | IPW-CRC | 108/108 | 0.464 | 15.8 | -2.39 (8/85/15) | 0.6660 | 0.2541 | 44 (FY007:z=3.60;FY023:z=10.43;FY031:z=7.39;FY039:z=16.77;FY041:z=11.16;FY043:z=11.10;FY048:z=18.03;FY050:z=3.60;FY052:z=23.68;FY054:z=3.68;FY055:z=51.18;FY061:z=13.65;FY064:z=3.19;FY073:z=18.34;FY074:z=83.49;FY075:z=107.24;FY076:z=244.64;FY079:z=446.32;FY080:z=442.07;FY081:z=127.16;FY082:z=329.14;FY083:z=117.49;FY084:z=161.44;FY085:z=106.50;FY086:z=350.29;FY087:z=64.73;FY088:z=276.14;FY089:z=312.94;FY091:z=197.36;FY092:z=14.82;FY093:z=267.37;FY094:z=222.41;FY097:z=404.71;FY098:z=460.78;FY099:z=80.97;FY100:z=141.30;FY101:z=405.10;FY102:z=381.25;FY103:z=326.05;FY104:z=391.34;FY105:z=675.39;FY106:z=357.17;FY107:z=335.56;FY108:z=175.34) | 0.416 |
| all | i.i.d. CRC | 107/108 | 0.473 | 16.1 | -2.67 (3/102/3) | 0.5506 | 0.2464 | 36 (FY039:z=107.70;FY048:z=126.35;FY052:z=174.49;FY055:z=358.53;FY061:z=69.95;FY070:z=45.41;FY075:z=157.55;FY076:z=149.10;FY079:z=263.13;FY080:z=347.73;FY081:z=26.23;FY082:z=96.54;FY083:z=69.19;FY084:z=28.18;FY085:z=16.64;FY086:z=76.81;FY087:z=39.38;FY088:z=176.57;FY089:z=147.06;FY091:z=107.94;FY092:z=218.31;FY093:z=172.83;FY094:z=122.54;FY095:z=24.72;FY096:z=89.17;FY097:z=186.29;FY098:z=356.19;FY100:z=352.52;FY101:z=282.15;FY102:z=150.44;FY103:z=189.93;FY104:z=742.30;FY105:z=467.56;FY106:z=351.92;FY107:z=596.55;FY108:z=60.22) | 0.417 |
| all | LTT-GREG | 108/108 | 0.391 | 13.1 | 0.35 (51/50/7) | 0.6660 | 0.2232 | 31 (FY055:z=29.05;FY073:z=18.34;FY074:z=83.49;FY075:z=87.03;FY076:z=175.00;FY079:z=448.78;FY080:z=342.20;FY081:z=127.16;FY082:z=329.14;FY083:z=117.49;FY084:z=161.44;FY085:z=106.50;FY086:z=350.29;FY087:z=64.73;FY088:z=276.14;FY089:z=312.94;FY091:z=129.62;FY093:z=44.16;FY094:z=79.06;FY097:z=404.71;FY098:z=544.53;FY099:z=80.97;FY100:z=50.35;FY101:z=405.10;FY102:z=383.35;FY103:z=326.05;FY104:z=105.62;FY105:z=675.39;FY106:z=357.17;FY107:z=213.48;FY108:z=175.34) | 0.403 |
| surplus high | N-PACT | 18/18 | 0.714 | 27.5 | - | 0.1871 | 0.1692 | 0 | 0.236 |
| surplus high | IPW-CRC | 18/18 | 0.743 | 28.7 | -1.18 (4/10/4) | 0.2046 | 0.1863 | 1 (FY007:z=3.60) | 0.237 |
| surplus high | i.i.d. CRC | 18/18 | 0.763 | 29.6 | -2.16 (1/17/0) | 0.1964 | 0.1862 | 0 | 0.245 |
| surplus high | LTT-GREG | 18/18 | 0.667 | 25.5 | 1.99 (13/4/1) | 0.1653 | 0.1478 | 0 | 0.224 |
| surplus low | N-PACT | 18/18 | 0.467 | 17.6 | - | 0.1919 | 0.1650 | 0 | 0.255 |
| surplus low | IPW-CRC | 18/18 | 0.551 | 21.6 | -3.95 (2/13/3) | 0.2186 | 0.1923 | 2 (FY023:z=10.43;FY031:z=7.39) | 0.283 |
| surplus low | i.i.d. CRC | 18/18 | 0.521 | 20.1 | -2.47 (0/18/0) | 0.1995 | 0.1882 | 0 | 0.270 |
| surplus low | LTT-GREG | 18/18 | 0.437 | 16.6 | 1.06 (12/6/0) | 0.1718 | 0.1515 | 0 | 0.258 |
| heterogeneous high | N-PACT | 18/18 | 0.529 | 18.0 | - | 0.1872 | 0.1617 | 0 | 0.394 |
| heterogeneous high | IPW-CRC | 18/18 | 0.615 | 21.6 | -3.55 (0/16/2) | 0.2297 | 0.2011 | 7 (FY039:z=16.77;FY041:z=11.16;FY043:z=11.10;FY048:z=18.03;FY050:z=3.60;FY052:z=23.68;FY054:z=3.68) | 0.409 |
| heterogeneous high | i.i.d. CRC | 18/18 | 0.654 | 22.9 | -4.90 (0/18/0) | 0.3427 | 0.2104 | 3 (FY039:z=107.70;FY048:z=126.35;FY052:z=174.49) | 0.416 |
| heterogeneous high | LTT-GREG | 18/18 | 0.507 | 17.3 | 0.69 (13/3/2) | 0.1919 | 0.1558 | 0 | 0.392 |
| heterogeneous low | N-PACT | 18/18 | 0.405 | 13.7 | - | 0.1839 | 0.1606 | 0 | 0.486 |
| heterogeneous low | IPW-CRC | 18/18 | 0.476 | 16.0 | -2.35 (2/14/2) | 0.3316 | 0.2021 | 3 (FY055:z=51.18;FY061:z=13.65;FY064:z=3.19) | 0.477 |
| heterogeneous low | i.i.d. CRC | 18/18 | 0.487 | 16.5 | -2.88 (1/17/0) | 0.5063 | 0.2147 | 3 (FY055:z=358.53;FY061:z=69.95;FY070:z=45.41) | 0.482 |
| heterogeneous low | LTT-GREG | 18/18 | 0.380 | 12.7 | 0.91 (11/6/1) | 0.2573 | 0.1623 | 1 (FY055:z=29.05) | 0.457 |
| limited high | N-PACT | 12/18 | 0.038 | 0.7 | - | 0.1849 | 0.1100 | 0 | 1.000 |
| limited high | IPW-CRC | 18/18 | 0.105 | 1.8 | -1.16 (0/16/2) | 0.6660 | 0.3569 | 15 (FY073:z=18.34;FY074:z=83.49;FY075:z=107.24;FY076:z=244.64;FY079:z=446.32;FY080:z=442.07;FY081:z=127.16;FY082:z=329.14;FY083:z=117.49;FY084:z=161.44;FY085:z=106.50;FY086:z=350.29;FY087:z=64.73;FY088:z=276.14;FY089:z=312.94) | 0.992 |
| limited high | i.i.d. CRC | 17/18 | 0.095 | 1.6 | -0.99 (1/15/2) | 0.5506 | 0.2955 | 13 (FY075:z=157.55;FY076:z=149.10;FY079:z=263.13;FY080:z=347.73;FY081:z=26.23;FY082:z=96.54;FY083:z=69.19;FY084:z=28.18;FY085:z=16.64;FY086:z=76.81;FY087:z=39.38;FY088:z=176.57;FY089:z=147.06) | 0.993 |
| limited high | LTT-GREG | 18/18 | 0.105 | 1.8 | -1.16 (0/16/2) | 0.6660 | 0.3553 | 15 (FY073:z=18.34;FY074:z=83.49;FY075:z=87.03;FY076:z=175.00;FY079:z=448.78;FY080:z=342.20;FY081:z=127.16;FY082:z=329.14;FY083:z=117.49;FY084:z=161.44;FY085:z=106.50;FY086:z=350.29;FY087:z=64.73;FY088:z=276.14;FY089:z=312.94) | 0.992 |
| limited low | N-PACT | 16/18 | 0.172 | 3.0 | - | 0.1946 | 0.1608 | 0 | 0.966 |
| limited low | IPW-CRC | 18/18 | 0.294 | 5.2 | -2.14 (0/16/2) | 0.5459 | 0.3862 | 16 (FY091:z=197.36;FY092:z=14.82;FY093:z=267.37;FY094:z=222.41;FY097:z=404.71;FY098:z=460.78;FY099:z=80.97;FY100:z=141.30;FY101:z=405.10;FY102:z=381.25;FY103:z=326.05;FY104:z=391.34;FY105:z=675.39;FY106:z=357.17;FY107:z=335.56;FY108:z=175.34) | 0.981 |
| limited low | i.i.d. CRC | 18/18 | 0.320 | 5.7 | -2.61 (0/17/1) | 0.5281 | 0.3836 | 17 (FY091:z=107.94;FY092:z=218.31;FY093:z=172.83;FY094:z=122.54;FY095:z=24.72;FY096:z=89.17;FY097:z=186.29;FY098:z=356.19;FY100:z=352.52;FY101:z=282.15;FY102:z=150.44;FY103:z=189.93;FY104:z=742.30;FY105:z=467.56;FY106:z=351.92;FY107:z=596.55;FY108:z=60.22) | 0.981 |
| limited low | LTT-GREG | 18/18 | 0.252 | 4.4 | -1.41 (2/15/1) | 0.5475 | 0.3665 | 15 (FY091:z=129.62;FY093:z=44.16;FY094:z=79.06;FY097:z=404.71;FY098:z=544.53;FY099:z=80.97;FY100:z=50.35;FY101:z=405.10;FY102:z=383.35;FY103:z=326.05;FY104:z=105.62;FY105:z=675.39;FY106:z=357.17;FY107:z=213.48;FY108:z=175.34) | 0.979 |

small fields, eps = 0.10

| scenario | method | non-empty | share cut | N saved | N-PACT minus method (more/less/eq) | R_cert max | R_cert mean | > eps + 3 s.e. | cut cells losing > delta |
|---|---|---|---|---|---|---|---|---|---|
| all | N-PACT | 20/72 | 0.050 | 1.8 | - | 0.0748 | 0.0150 | 0 | 0.688 |
| all | IPW-CRC | 23/72 [49] | 0.073 | 2.5 | -0.70 (13/22/37) | 0.3136 | 0.0397 | 7 (FY056:z=31.35;FY057:z=50.34;FY058:z=68.23;FY059:z=22.56;FY068:z=55.74;FY071:z=8.38;FY072:z=10.97) | 0.645 |
| all | i.i.d. CRC | 23/72 [49] | 0.089 | 2.8 | -1.03 (13/23/36) | 0.4314 | 0.0387 | 8 (FY048:z=6.47;FY056:z=203.83;FY057:z=124.17;FY058:z=102.19;FY059:z=111.76;FY068:z=83.76;FY071:z=20.28;FY072:z=51.95) | 0.721 |
| all | LTT-GREG | 23/72 [49] | 0.054 | 2.0 | -0.20 (14/21/37) | 0.2300 | 0.0280 | 4 (FY056:z=11.90;FY057:z=36.89;FY058:z=80.28;FY068:z=46.33) | 0.622 |
| surplus high | N-PACT | 4/12 | 0.116 | 4.8 | - | 0.0686 | 0.0117 | 0 | 0.451 |
| surplus high | IPW-CRC | 3/12 [9] | 0.074 | 3.1 | 1.72 (2/3/7) | 0.0979 | 0.0222 | 0 | 0.383 |
| surplus high | i.i.d. CRC | 3/12 [9] | 0.070 | 3.0 | 1.88 (2/3/7) | 0.0699 | 0.0149 | 0 | 0.393 |
| surplus high | LTT-GREG | 3/12 [9] | 0.064 | 2.7 | 2.14 (2/2/8) | 0.0576 | 0.0129 | 0 | 0.390 |
| surplus low | N-PACT | 4/12 | 0.041 | 1.9 | - | 0.0629 | 0.0154 | 0 | 0.373 |
| surplus low | IPW-CRC | 4/12 [8] | 0.091 | 4.3 | -2.31 (3/3/6) | 0.1004 | 0.0315 | 0 | 0.478 |
| surplus low | i.i.d. CRC | 4/12 [8] | 0.084 | 3.9 | -1.91 (3/4/5) | 0.0677 | 0.0213 | 0 | 0.443 |
| surplus low | LTT-GREG | 4/12 [8] | 0.077 | 3.7 | -1.72 (4/3/5) | 0.0686 | 0.0203 | 0 | 0.495 |
| heterogeneous high | N-PACT | 1/12 | 0.011 | 0.8 | - | 0.0288 | 0.0035 | 0 | 1.000 |
| heterogeneous high | IPW-CRC | 3/12 [9] | 0.042 | 1.6 | -0.83 (0/3/9) | 0.1002 | 0.0234 | 0 | 0.537 |
| heterogeneous high | i.i.d. CRC | 3/12 [9] | 0.041 | 1.6 | -0.79 (0/3/9) | 0.0640 | 0.0143 | 0 | 0.538 |
| heterogeneous high | LTT-GREG | 3/12 [9] | 0.043 | 1.7 | -0.89 (0/3/9) | 0.0656 | 0.0155 | 0 | 0.564 |
| heterogeneous low | N-PACT | 1/12 | 0.008 | 0.6 | - | 0.0595 | 0.0112 | 0 | 1.000 |
| heterogeneous low | IPW-CRC | 5/12 [7] | 0.082 | 2.9 | -2.29 (1/5/6) | 0.1010 | 0.0400 | 0 | 0.485 |
| heterogeneous low | i.i.d. CRC | 5/12 [7] | 0.084 | 3.3 | -2.70 (1/5/6) | 0.1113 | 0.0280 | 1 (FY048:z=6.47) | 0.538 |
| heterogeneous low | LTT-GREG | 5/12 [7] | 0.047 | 1.9 | -1.25 (1/5/6) | 0.0703 | 0.0260 | 0 | 0.542 |
| limited high | N-PACT | 2/12 | 0.017 | 0.3 | - | 0.0742 | 0.0171 | 0 | 0.952 |
| limited high | IPW-CRC | 4/12 [8] | 0.050 | 0.9 | -0.63 (2/4/6) | 0.3136 | 0.0715 | 4 (FY056:z=31.35;FY057:z=50.34;FY058:z=68.23;FY059:z=22.56) | 0.969 |
| limited high | i.i.d. CRC | 4/12 [8] | 0.107 | 1.9 | -1.61 (2/4/6) | 0.4314 | 0.0941 | 4 (FY056:z=203.83;FY057:z=124.17;FY058:z=102.19;FY059:z=111.76) | 0.964 |
| limited high | LTT-GREG | 4/12 [8] | 0.036 | 0.7 | -0.40 (2/4/6) | 0.2300 | 0.0570 | 3 (FY056:z=11.90;FY057:z=36.89;FY058:z=80.28) | 0.894 |
| limited low | N-PACT | 8/12 | 0.106 | 2.2 | - | 0.0748 | 0.0310 | 0 | 1.000 |
| limited low | IPW-CRC | 4/12 [8] | 0.098 | 2.0 | 0.13 (5/4/3) | 0.2465 | 0.0492 | 3 (FY068:z=55.74;FY071:z=8.38;FY072:z=10.97) | 1.000 |
| limited low | i.i.d. CRC | 4/12 [8] | 0.149 | 3.2 | -1.04 (5/4/3) | 0.2565 | 0.0595 | 3 (FY068:z=83.76;FY071:z=20.28;FY072:z=51.95) | 1.000 |
| limited low | LTT-GREG | 4/12 [8] | 0.054 | 1.2 | 0.90 (5/4/3) | 0.2262 | 0.0360 | 1 (FY068:z=46.33) | 1.000 |

small fields, eps = 0.20

| scenario | method | non-empty | share cut | N saved | N-PACT minus method (more/less/eq) | R_cert max | R_cert mean | > eps + 3 s.e. | cut cells losing > delta |
|---|---|---|---|---|---|---|---|---|---|
| all | N-PACT | 57/72 | 0.252 | 9.1 | - | 0.1876 | 0.0950 | 0 | 0.665 |
| all | IPW-CRC | 70/72 [1] | 0.405 | 14.8 | -5.67 (4/54/14) | 0.9165 | 0.1930 | 13 (FY035:z=7.54;FY049:z=130.48;FY050:z=18.65;FY056:z=50.83;FY057:z=103.09;FY058:z=41.29;FY062:z=83.65;FY063:z=9.89;FY068:z=74.82;FY069:z=3.25;FY070:z=12.09;FY071:z=12.45;FY072:z=19.87) | 0.655 |
| all | i.i.d. CRC | 68/72 [1] | 0.419 | 14.8 | -5.74 (7/58/7) | 0.4315 | 0.1784 | 17 (FY017:z=16.10;FY035:z=35.67;FY048:z=21.31;FY049:z=16.90;FY050:z=61.80;FY055:z=20.44;FY056:z=100.13;FY057:z=86.99;FY058:z=30.31;FY062:z=29.18;FY063:z=94.19;FY065:z=68.34;FY068:z=30.24;FY069:z=11.80;FY070:z=31.57;FY071:z=65.01;FY072:z=118.57) | 0.664 |
| all | LTT-GREG | 70/72 [1] | 0.348 | 12.7 | -3.57 (14/50/8) | 0.9960 | 0.1618 | 8 (FY049:z=563.85;FY050:z=37.10;FY056:z=19.41;FY057:z=81.53;FY058:z=42.29;FY062:z=138.76;FY063:z=14.78;FY068:z=82.50) | 0.637 |
| surplus high | N-PACT | 11/12 | 0.402 | 16.6 | - | 0.1371 | 0.0874 | 0 | 0.447 |
| surplus high | IPW-CRC | 11/12 [1] | 0.489 | 20.7 | -4.09 (1/8/3) | 0.1903 | 0.1525 | 0 | 0.460 |
| surplus high | i.i.d. CRC | 11/12 [1] | 0.535 | 22.6 | -5.94 (0/10/2) | 0.1627 | 0.1387 | 0 | 0.468 |
| surplus high | LTT-GREG | 11/12 [1] | 0.482 | 20.2 | -3.60 (2/8/2) | 0.1584 | 0.1201 | 0 | 0.448 |
| surplus low | N-PACT | 9/12 | 0.256 | 12.6 | - | 0.1874 | 0.1027 | 0 | 0.491 |
| surplus low | IPW-CRC | 12/12 | 0.449 | 21.3 | -8.74 (1/9/2) | 0.2004 | 0.1730 | 0 | 0.474 |
| surplus low | i.i.d. CRC | 12/12 | 0.444 | 20.7 | -8.12 (2/9/1) | 0.2408 | 0.1574 | 1 (FY017:z=16.10) | 0.461 |
| surplus low | LTT-GREG | 12/12 | 0.363 | 17.2 | -4.55 (4/6/2) | 0.1531 | 0.1308 | 0 | 0.467 |
| heterogeneous high | N-PACT | 9/12 | 0.187 | 7.5 | - | 0.1371 | 0.0737 | 0 | 0.507 |
| heterogeneous high | IPW-CRC | 12/12 | 0.484 | 19.1 | -11.62 (0/11/1) | 0.2163 | 0.1629 | 1 (FY035:z=7.54) | 0.544 |
| heterogeneous high | i.i.d. CRC | 12/12 | 0.446 | 17.4 | -9.91 (1/11/0) | 0.2553 | 0.1516 | 1 (FY035:z=35.67) | 0.526 |
| heterogeneous high | LTT-GREG | 12/12 | 0.424 | 16.3 | -8.75 (2/10/0) | 0.1443 | 0.1277 | 0 | 0.511 |
| heterogeneous low | N-PACT | 10/12 | 0.176 | 8.2 | - | 0.1876 | 0.0897 | 0 | 0.661 |
| heterogeneous low | IPW-CRC | 12/12 | 0.323 | 14.2 | -6.03 (1/10/1) | 0.1981 | 0.1707 | 0 | 0.636 |
| heterogeneous low | i.i.d. CRC | 12/12 | 0.292 | 12.7 | -4.58 (2/10/0) | 0.2471 | 0.1558 | 1 (FY048:z=21.31) | 0.625 |
| heterogeneous low | LTT-GREG | 12/12 | 0.251 | 11.3 | -3.15 (1/11/0) | 0.1583 | 0.1349 | 0 | 0.654 |
| limited high | N-PACT | 7/12 | 0.130 | 2.3 | - | 0.1635 | 0.0861 | 0 | 0.993 |
| limited high | IPW-CRC | 11/12 | 0.275 | 5.0 | -2.65 (0/9/3) | 0.9165 | 0.2551 | 5 (FY049:z=130.48;FY050:z=18.65;FY056:z=50.83;FY057:z=103.09;FY058:z=41.29) | 0.981 |
| limited high | i.i.d. CRC | 9/12 | 0.299 | 5.3 | -3.01 (0/9/3) | 0.4315 | 0.2060 | 6 (FY049:z=16.90;FY050:z=61.80;FY055:z=20.44;FY056:z=100.13;FY057:z=86.99;FY058:z=30.31) | 0.979 |
| limited high | LTT-GREG | 11/12 | 0.236 | 4.3 | -1.97 (1/9/2) | 0.9960 | 0.2472 | 5 (FY049:z=563.85;FY050:z=37.10;FY056:z=19.41;FY057:z=81.53;FY058:z=42.29) | 0.977 |
| limited low | N-PACT | 11/12 | 0.363 | 7.3 | - | 0.1807 | 0.1307 | 0 | 1.000 |
| limited low | IPW-CRC | 12/12 | 0.411 | 8.2 | -0.88 (1/7/4) | 0.5868 | 0.2440 | 7 (FY062:z=83.65;FY063:z=9.89;FY068:z=74.82;FY069:z=3.25;FY070:z=12.09;FY071:z=12.45;FY072:z=19.87) | 0.993 |
| limited low | i.i.d. CRC | 12/12 | 0.498 | 10.2 | -2.87 (2/9/1) | 0.3956 | 0.2606 | 8 (FY062:z=29.18;FY063:z=94.19;FY065:z=68.34;FY068:z=30.24;FY069:z=11.80;FY070:z=31.57;FY071:z=65.01;FY072:z=118.57) | 0.993 |
| limited low | LTT-GREG | 12/12 | 0.333 | 6.7 | 0.60 (4/6/2) | 0.6335 | 0.2099 | 3 (FY062:z=138.76;FY063:z=14.78;FY068:z=82.50) | 0.989 |

### A1.3 Predictive skill (TABLE_SKILL.csv, sha256 e2ab98b2d5317916)

5-fold cross-validated R^2 of the observed cell yield from the eight covariates and the applied rate (released median model, order-symmetrised, 16 orders). Real field-years:

| field-year | set | cells | rates | R^2 | note |
|---|---|---|---|---|---|
| sec1west_2016 | A1.3 set | 115 | 5 | 0.738 |  |
| sec35middle_2018 | A1.3 set | 65 | 5 | 0.603 |  |
| sec1west_2019 | A1.3 set | 68 | 5 | 0.350 |  |
| sec1east_2017 | A1.3 set | 121 | 6 | 0.667 |  |
| henrys_2018 | A1.3 set | 112 | 5 | 0.282 | all-missing covariates: ndvi_pre_median |
| henrys_2016 | outside the A1.3 rule (context) | 150 | 5 | 0.003 | all-missing covariates: ndvi_pre_median;prev_yield_median |
| sec35middle_2016 | outside the A1.3 rule (context) | 9 | 4 | -1.094 | all-missing covariates: prev_yield_median |
| sec1east_2019 | outside the A1.3 rule (context) | 152 | 11 | 0.405 | all-missing covariates: prev_yield_median |

Synthetic fields (18 per information level and size):

| information level | size | fields | mean R^2 | min | max |
|---|---|---|---|---|---|
| high | 100 | 18 | 0.909 | 0.812 | 0.965 |
| high | 150 | 18 | 0.929 | 0.845 | 0.980 |
| high | 300 | 18 | 0.949 | 0.922 | 0.972 |
| high | 600 | 18 | 0.954 | 0.909 | 0.975 |
| high | 1200 | 18 | 0.951 | 0.912 | 0.971 |
| low | 100 | 18 | 0.825 | 0.596 | 0.913 |
| low | 150 | 18 | 0.843 | 0.646 | 0.945 |
| low | 300 | 18 | 0.858 | 0.743 | 0.936 |
| low | 600 | 18 | 0.835 | 0.689 | 0.950 |
| low | 1200 | 18 | 0.793 | 0.599 | 0.893 |
| high | all | 90 | 0.938 | 0.812 | 0.980 |
| low | all | 90 | 0.831 | 0.596 | 0.950 |

